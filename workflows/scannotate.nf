/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK        } from "$projectDir/subworkflows/local/input_check/main"
include { PREPARE_REFERENCE  } from "$projectDir/subworkflows/local/prepare_reference/main"
include { PROCESS_QUERIES    } from "$projectDir/subworkflows/local/process_queries/main"
include { CLASSIFY_CELLTYPES } from "$projectDir/subworkflows/local/classify_celltypes/main"
include { QC_REPORTING       } from "$projectDir/subworkflows/local/qc_reporting/main"
include { GEMMA_UPLOAD       } from "$projectDir/subworkflows/local/gemma_upload/main"

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// CTA protocol: sc-pipeline-<version>-<classifier>-census<census>-ref<tag>-n<subsample_ref>-cutoff<cutoff>
// The tag is params.ref_tag or the first 6 hex chars of SHA-256 over the sorted ref_collections joined by "\n".
def refTag(collections) {
    def text = ((collections ?: []) as List).collect { it.toString() }.sort().join("\n")
    def digest = java.security.MessageDigest.getInstance("SHA-256").digest(text.getBytes("UTF-8"))
    return digest.collect { String.format("%02x", it & 0xff) }.join("").substring(0, 6)
}

def ctaProtocol(p) {
    def tag = p.ref_tag ?: refTag(p.ref_collections)
    def census = p.census_version.toString().replace("-", "")
    return "sc-pipeline-${p.version}-${p.classifier}-census${census}-ref${tag}-n${p.subsample_ref}-cutoff${p.cutoff}"
}

// One-line protocol description that records the settings behind the protocol name (no credentials).
def ctaProtocolDescription(p) {
    def tag = p.ref_tag ?: refTag(p.ref_collections)
    def refs = ((p.ref_collections ?: []) as List).collect { it.toString() }.join(" | ")
    def method = p.classifier == 'seurat' ?
        "classifier: seurat label transfer (normalization: ${p.seurat_normalization}, dims: ${p.seurat_dims}); " :
        "classifier: ${p.classifier} on scVI embeddings (reference and query normalized and embedded with scVI); "
    def text = "Cell type annotations from sc-annotation-pipeline version ${p.version}; " +
        method +
        "CELLxGENE Census version: ${p.census_version}; " +
        "reference collections: ${refs}; " +
        "reference tag: ${tag}; subsample_ref: ${p.subsample_ref}; cutoff: ${p.cutoff}; " +
        "repository: ${workflow.manifest.homePage}"
    return text.replaceAll(/[\r\n]+/, " ")
}

// Preferred CTA level: an explicit params.preferredCtaLevel wins; otherwise subclassmerged for human
// (written for homo_sapiens only) and family for mouse. Resolved here because a default in
// nextflow.config cannot see an organism set by -params-file or the CLI.
def preferredCtaLevel(p) {
    if (p.preferredCtaLevel) {
        if (p.preferredCtaLevel == 'subclassmerged' && p.organism != 'homo_sapiens') {
            log.warn "preferredCtaLevel subclassmerged is written for homo_sapiens only; no ${p.organism} CTA will be preferred"
        }
        return p.preferredCtaLevel
    }
    return p.organism == 'homo_sapiens' ? 'subclassmerged' : 'family'
}

// QC MADs: params.nmads_by_organism[organism], with any keys in params.nmads on top.
// No fallback: an organism without an entry, or any metric left unset, stops the run.
def resolveNmads(p) {
    def keys = ['umi', 'genes', 'counts', 'mito']
    def byOrg = (p.nmads_by_organism ?: [:]) as Map
    def base = byOrg[p.organism] as Map
    def user = (p.nmads ?: [:]) as Map
    if (base == null && !user.keySet().containsAll(keys)) {
        error "No QC nmads configured for organism '${p.organism}'. Set params.nmads_by_organism.${p.organism} " +
            "or pass all of --nmads.umi, --nmads.genes, --nmads.counts and --nmads.mito."
    }
    def nmads = (base ?: [:]) + user
    def missing = keys.findAll { nmads[it] == null }
    if (missing) {
        error "QC nmads for organism '${p.organism}' lack ${missing.join(', ')}. Set them in params.nmads_by_organism.${p.organism} or with --nmads.<key>."
    }
    return nmads.subMap(keys)
}

// input_filtered: is each study's input already filtered (author object) or not (raw GEO MEX)?
// No default and no guessing from labels. With --input the samplesheet needs an input_filtered column
// (true/false per row); with --study_names/--study_paths, --input_filtered applies to every study.
def resolveInputFiltered(p) {
    if (p.input) {
        def header = file(p.input).readLines().find { it.trim() }?.split(',')*.trim() ?: []
        if (!('input_filtered' in header)) {
            error "Samplesheet ${p.input} has no input_filtered column. Add one (true/false per row): true if the " +
                "study is already filtered (e.g. an author h5ad/rds with labels), false if unfiltered (e.g. a GEO MEX). " +
                "Samplesheets written before this column existed must be updated; there is no default."
        }
        if (p.input_filtered != null) {
            error "--input_filtered is set together with --input. Set input_filtered per study in the samplesheet column instead."
        }
        return null
    }
    def text = p.input_filtered?.toString()?.trim()?.toLowerCase()
    if (!(text in ['true', 'false'])) {
        error "input_filtered is not set (got '${p.input_filtered}'). Pass --input_filtered true (studies already " +
            "filtered, e.g. author objects) or --input_filtered false (unfiltered, e.g. GEO MEX), or use a " +
            "samplesheet (--input) with an input_filtered column. There is no default."
    }
    return text == 'true'
}

workflow SCANNOTATE {

    take:
    input         // path: samplesheet CSV (optional)
    study_names   // string: space-separated or file (optional, legacy)
    study_paths   // string: space-separated or file (optional, legacy)

    main:

    nmads = resolveNmads(params)   // fails fast if the organism has no QC MADs
    log.info "QC nmads (${params.organism}): ${nmads}"
    input_filtered = resolveInputFiltered(params)   // fails fast if the setting is missing
    log.info "input_filtered: ${params.input ? 'per study, from the samplesheet column' : input_filtered}"

    //
    // SUBWORKFLOW: Validate inputs and download/prepare studies
    //
    INPUT_CHECK(
        input,
        study_names,
        study_paths,
        params.use_staging,
        input_filtered
    )
    ch_studies        = INPUT_CHECK.out.studies
    ch_input_filtered = INPUT_CHECK.out.input_filtered

    //
    // SUBWORKFLOW: Prepare reference data (scVI model + Census data)
    //
    PREPARE_REFERENCE(
        params.organism,
        params.census_version,
        params.ref_collections,
        params.organ,
        params.subsample_ref,
        file(params.rename_file),
        params.seed,
        params.original_celltype_columns ? file(params.original_celltype_columns) : [],
        params.author_annotations_path ? file(params.author_annotations_path) : []
    )
    ch_model = PREPARE_REFERENCE.out.model_path
    ch_refs  = PREPARE_REFERENCE.out.ref_paths

    //
    // SUBWORKFLOW: Process query data through scVI model
    //
    PROCESS_QUERIES(
        ch_studies,
        ch_model,
        params.process_samples,
        params.seed
    )
    ch_processed = PROCESS_QUERIES.out.processed
    ch_raw       = PROCESS_QUERIES.out.raw

    //
    // SUBWORKFLOW: Classify cell types using random forest
    //
    CLASSIFY_CELLTYPES(
        ch_processed,
        ch_refs,
        params.cutoff,
        file(params.rename_file),
        params.ref_keys,
        params.process_samples
    )
    ch_celltypes = CLASSIFY_CELLTYPES.out.celltypes

    //
    // SUBWORKFLOW: QC analysis and MultiQC reporting
    //
    QC_REPORTING(
        ch_studies,
        ch_input_filtered,
        ch_raw,
        ch_celltypes,
        file(params.gene_mapping),
        file(params.rename_file),
        nmads,
        params.organism,
        file(params.markers_file),
        params.ref_keys,
        file(params.multiqc_config),
        params.census_version,
        params.cutoff,
        params.process_samples,
        params.use_gemma
    )
    ch_clc     = QC_REPORTING.out.clc
    ch_masks   = QC_REPORTING.out.masks
    ch_multiqc = QC_REPORTING.out.multiqc

    //
    // SUBWORKFLOW: Upload results to Gemma (optional)
    //
    // use_gemma is the top-level switch for all Gemma interaction: when false,
    // QC_REPORTING skips fetching per-sample metadata (needed for studies with no
    // matching Gemma entry) and this upload subworkflow is skipped too, so a run needs
    // no Gemma access at all. When use_gemma is true, upload_gemma is a nested switch
    // that opts out of uploading specifically (e.g. read access but no write access, or
    // not wanting to write test runs back to Gemma) while still fetching metadata. The
    // granular upload_cta/clc/mask/multiqc flags select which artifacts to upload when
    // both of the above are on. (Note: downloading studies by name via --study_names is
    // a separate, explicit Gemma fetch and always requires GEMMA_USERNAME/GEMMA_PASSWORD,
    // regardless of these flags.)
    //
    ch_messages = Channel.empty()
    if (params.use_gemma && params.upload_gemma) {
        cta_protocol = params.cta_protocol ?: ctaProtocol(params)
        cta_protocol_description = ctaProtocolDescription(params)
        log.info "CTA protocol: ${cta_protocol}"
        log.info "CTA protocol description: ${cta_protocol_description}"
        preferred_cta_level = preferredCtaLevel(params)
        log.info "Preferred CTA level: ${preferred_cta_level}"
        GEMMA_UPLOAD(
            ch_celltypes,
            ch_clc,
            ch_masks,
            ch_multiqc,
            params.use_staging,
            params.version,
            cta_protocol,
            cta_protocol_description,
            preferred_cta_level,
            nmads,
            params.upload_cta ?: false,
            params.upload_clc ?: false,
            params.upload_mask ?: false,
            params.upload_multiqc ?: false,
            params.process_samples
        )
        ch_messages = GEMMA_UPLOAD.out.messages
    }


    emit:
    celltypes = ch_celltypes
    masks     = ch_masks
    multiqc   = ch_multiqc
    messages  = ch_messages
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
