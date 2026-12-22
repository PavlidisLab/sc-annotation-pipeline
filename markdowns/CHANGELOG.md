# nf-core/scannotate: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

## v2.4.1 - 2026-12-22

### `Changed`

- With `input_filtered` true, Scrublet doublet flags are also left out of the mask and out of `total_outlier`/`non_outlier`; the doublet score and call are still computed and written to the CLC file. With false, doublets are masked as before.

## v2.4.0 - 2026-12-22

### `Added`

- Required per-study configuration `input_filtered` (true/false): a samplesheet column with `--input`, or `--input_filtered` with `--study_names`/`--study_paths`. With true (input already filtered, e.g. an author object with labels), QC metrics are computed and reported but no cell gets a MAD flag (`umi_outlier`, `genes_outlier`, `counts_outlier`, `mito_outlier` false; the mask holds only Scrublet doublets). With false, flags are as before. No default and no guessing from labels: `SCANNOTATE` stops if the samplesheet has no `input_filtered` column (existing samplesheets must add it), if a row has another value, if `--input_filtered` is unset without a samplesheet, or if it is set together with `--input`. `process_QC.py` requires `--input_filtered` and `qc_utils.get_qc_metrics` requires `input_filtered`. Scrublet doublet flagging is unchanged. Test: `tests/test_input_filtered.py`
- `assets/samplesheet.csv`, `assets/test-human-samplesheet.csv` and the local test profiles set `input_filtered` to false; `params.hs.json` and `params.mm.json` list it as `null`

### `Changed`

- QC outlier thresholds are now set per organism in `params.nmads_by_organism` (human: UMI 3, genes 3.5, counts 3, mito 10 MADs; mouse: 2.5, 2.5, 2, 6), replacing 5/5/5/20 for both. Each value flags 1% of author-labeled cells per metric, computed per sample and then per study (`sc-manuscript/documents/qc_audit/data_driven_thresholds/`). The human cutoffs were derived from nine studies, mito from four (`all_human/results/cutoffs_by_rate.tsv`); the mouse cutoffs were derived from seven studies and will be redone on 20. `--nmads` now holds per-metric overrides on top of the organism entry (default `null`). The mask logic and the Scrublet doublet call are unchanged
- No fallback: `SCANNOTATE` stops with an error naming the organism if it has no `nmads_by_organism` entry and `--nmads` does not set all four keys, and `process_QC.py` requires `--nmads` with all four keys (it had a 5/5/5/20 default)
- `params.hs.json`, `params.mm.json` and the test profiles no longer set `nmads`, so they use the organism defaults
- `nextflow_schema.json`: `nmads` keys accept non-integer values; new hidden `nmads_by_organism`
- README `--study_names` and `--study_paths` examples pass `--input_filtered false`
- On human, the MultiQC outlier tables and marker heatmaps use subclassmerged instead of subclass, so they cover subclassmerged, class and family. Composition tables and UMAPs still cover all four levels. Mouse keeps subclass, class and family. `process_QC.py` picks the levels with `qc_utils.outlier_report_keys`. Test: `tests/test_outlier_report_keys.py`
- The subclassmerged descriptions in the MultiQC report (`assets/multiqc_config.yaml`), `README.md`, `nextflow_schema.json` and the `--subclassmerged` help in `scvi_classify.py` and `seurat_classify.py` now say that B cell, T cell, macrophage and myeloid cell are merged into leukocyte (CL:0000738) and the vascular subclasses into brain vascular cell (CL:4023072), and that microglia and deep layer types keep their own labels. The report section titles read "subclass, immune and vascular merged" (was "subclass, vascular merged")

## v2.3.0 - 2026-12-15

### `Added`

- New human level `subclassmerged`: the subclass label, except that the vascular subclasses (endothelial cell, pericyte, vascular leptomeningeal cell, smooth muscle cell, erythroid lineage cell) take their class term, brain vascular cell (CL:4023072), and B cell, T cell, macrophage and myeloid cell take their class term, leukocyte (CL:0000738). Microglia and the deep-layer subclasses keep their own labels, as does every other subclass. This replaces `subclassvasc` (added in #62, reverted in #63), which merged only the vascular subclasses. `scvi_classify.py` and `seurat_classify.py` write `<query>_subclassmerged_cell_type.tsv` when given `--subclassmerged`, which `CLASSIFY_SCVI` and `CLASSIFY_SEURAT` pass for `homo_sapiens` only. The mapping is `classify_utils.subclassmerged_map`, driven by two small dicts (`SUBCLASSMERGED_CLASSES` keyed by class term, `SUBCLASSMERGED_SUBCLASSES` keyed by subclass term) over `assets/rename_cells_homo_sapiens.tsv`; the rename map is unchanged. Test: `tests/test_subclassmerged.py`
- QC and MultiQC report the new level (`process_QC.py` adds any extra `*_cell_type` level found in the classifier output; new MultiQC sections)
- `assets/cell_type_markers.tsv` has `subclassmerged` rows for all 18 human subclassmerged labels, so the level's MultiQC marker heatmap is not empty. Each copies the genes of the matching subclass row; brain vascular cell and PAX6 GABAergic cortical interneuron copy their class rows, and leukocyte uses PTPRC (the leukocyte class marker) as a placeholder
- Audit: `tests/test_marker_performance.py` measures the sensitivity and specificity of every marker row on the pipeline reference (needs the reference copies in `MARKER_REF_DIR`; skipped without them). It is an audit to rerun when the markers or the references change, not a release check. Rows below 0.5 sensitivity or 0.7 specificity (10 rows on the 2024-07-01 `AGGREGATED` references built with `params.hs.json` and `params.mm.json`) are listed in `KNOWN_WEAK` and marked strict xfail; the test docstring says how to rebuild the references and refresh the list

### `Changed`

- `ref_collections` brought in line with `params.hs.json` and `params.mm.json`: the human local, per-sample and upload-off test profiles now include Ma et al. (primate DLPFC), and the defaults in `get_census_adata.py` (mouse), `census_utils.get_census` and `seurat_functions.R` (human) match the params files
- The temporary reference file written by `get_census_adata.py` is now named `AGGREGATED` (was the old default of `--ref_name`), so it is `refs/AGGREGATED.h5ad`
- Human class and family label `immune` (no term) renamed to leukocyte (CL:0000738) in `assets/rename_cells_homo_sapiens.tsv` for B cell, T cell, macrophage and myeloid cell, and in the class and family rows of `assets/cell_type_markers.tsv` (markers unchanged). Subclassmerged now takes leukocyte from the class term, so `SUBCLASSMERGED_SUBCLASSES` is empty. Microglia keep their own label. Test: `tests/test_subclassmerged.py`
- `SETUP_SCVI` retries up to twice. On a fresh checkout the scVI model is downloaded into `.cache/scvi_model` (`storeDir`), and a quick download (mouse) could fail with "Missing output file(s)" although the job exited 0, because the head node did not yet see the stored file.
- Mouse `Prog/IP` now maps to neural progenitor cell (CL:0011020) instead of neural stem cell (CL:0000047) at subclass, class and family (`assets/rename_cells_mus_musculus.tsv`); the marker rows in `assets/cell_type_markers.tsv` follow
- Human L6 CT now maps to L6 corticothalamic-projecting glutamatergic cortical neuron (CL:4023042) instead of corticothalamic-projecting glutamatergic cortical neuron (CL:4023013) at subclass and subclassmerged (`assets/rename_cells_homo_sapiens.tsv`; class and family unchanged). Mouse keeps CL:4023013
- Human near-projecting glutamatergic cortical neuron (CL:4023012) now maps to L5/6 near-projecting glutamatergic neuron (CL:4030067) at subclass and subclassmerged (`assets/rename_cells_homo_sapiens.tsv`; class and family unchanged). The human subclass marker row uses the new name. Mouse keeps CL:4023012
- `params.hs.json` sets `preferredCtaLevel` to `subclassmerged`, which makes it the preferred CTA on human Gemma uploads. Mouse is unchanged (`family`). The `nextflow.config` default is now `null`, which `SCANNOTATE` resolves to `subclassmerged` for `homo_sapiens` and `family` for `mus_musculus`. A run without a params file therefore marks the organism's level as preferred (was `class`). An explicit `--preferredCtaLevel` overrides the organism default. The test profiles no longer set the level; they use the organism default
- `nextflow_schema.json` accepts `subclassmerged` for `preferredCtaLevel`
- The `LOAD_CTA` stub reports the CTA name and whether it would be preferred
- Uploading a new preferred CTA without `-keepCtf` makes Gemma re-create the cell type factor and delete DEAs on the old one (seen on the 2026-12-02 Velmeshev-2019.2 canary); rebuild DEAs after upload
- Pinned all containers to digests instead of `:latest`: `raschwaa/scanpyenv-minimal@sha256:9ae49fec…3c9b53`, `raschwaa/census-minimal@sha256:3417b659…085e03` and `raschwaa/r4.3-seurat@sha256:127b9a7b…1332d` (the images v2.2.0 was tested with). A stub run and full human and mouse runs on 2026-12-15 succeeded with these digests under the `singularity` profile
- Scrublet now always runs per sample (`qc_utils.qc_preprocess`). Before, one sample with fewer than 30 cells made it score the whole cohort with one model; now samples below `min_cells_scrublet` (default 30) are skipped and logged, with `predicted_doublet` False and `doublet_score` NaN for their cells (#60). Test: `tests/test_scrublet_per_sample.py`
- Hardcoded server paths replaced with parameters and script-relative defaults (#67): the module `conda` directives read the new `conda_envs` parameter (also in `nextflow_schema.json`), the R scripts read `CONDA_ENVS`, the Python asset defaults point at this repository's `assets/`, and the `test_*_local` profiles take `gemma_data_dir`. Defaults resolve to the same locations as before
- `assets/cell_type_markers.tsv` marker genes (QC heatmaps only; no effect on classification):
  - Human B cell: MS4A1 (was EBF1, IGKC)
  - Human subclassmerged leukocyte: SKAP1, ITK, CD163 (was the PTPRC placeholder; checked on PsychENCODE MultiomeBrain)
  - Mouse neural progenitor cell: Dcx, Dlx2, Eomes, Neurod1 at all three levels (were Hes5, Nes, Sox2)
  - Mouse hippocampus, chosen by specificity in the mouse reference: CA1-ProS Fibcd1, Wfs1 (were Satb2, Glipr, Dlk1, Dcn), CA3 Bok, Nectin3 (were Bok, Fxydz), DG C1ql2, Dsp (was Prox1)
  - L6b: CTGF/Ctgf renamed to its current symbol CCN2/Ccn2
- QC heatmap markers trimmed in `assets/cell_type_markers.tsv`: 66 of 116 rows now keep the best one or two of their existing genes, ranked by sensitivity and specificity on the 2024-07-01 `AGGREGATED` references (226 genes in total, now 122). No genes were added. The markers feed only the QC heatmaps and do not affect classification. Mouse corticothalamic neurons now pass with Foxp2 alone, so that row left `KNOWN_WEAK` in `tests/test_marker_performance.py`. The proposal, per-row numbers and script are in `/space/grp/rschwartz/rschwartz/marker-trim-proposal/`

### `Fixed`

- Human subclass marker rows under the pipeline labels `corticothalamic-projecting glutamatergic cortical neuron` and `PAX6 GABAergic cortical interneuron`, which the subclass heatmap had missed; every label at every level now gets a heatmap row
- Removed mouse marker rows with no pipeline label and invalid genes (T cell, mature NK T cell, L4 RSP-ACA)
- Removed the remaining mouse marker rows whose cell type is not a pipeline label at their level (11 subclass rows, and `neuron` at class and family)

## v2.2.0 - 2026-10-28

### `Added`

- Added Seurat label transfer as a third classifier (`--classifier seurat`): the reference and each query are converted to Seurat objects, the subclass label is transferred with `FindTransferAnchors` and `TransferData` (PCA projection), and each cell takes its top-scoring subclass or `unknown` below `cutoff`; class and family labels come from the same mapping file as `rf` and `knn`
- Added the processes `REF_PROCESS_SEURAT`, `QUERY_PROCESS_SEURAT`, `PREDICT_SEURAT` and `CLASSIFY_SEURAT`, the scripts `bin/seurat_*.R`, `bin/ref_preprocessing.R`, `bin/predict_seurat.R` and `bin/seurat_classify.py`, and the parameters `seurat_normalization`, `seurat_dims`, `seurat_nfeatures`, `seurat_max_features`, `seurat_k_anchor`, `seurat_k_score` and `seurat_k_weight` (defaults match the annotation benchmark)
- The Seurat R steps run in the `raschwaa/r4.3-seurat` container (`singularity`, `apptainer`, `docker`) or the `r4.3` conda environment; `RETICULATE_PYTHON` is honored when set
- Seurat works with whole-study (default) and per-sample (`--process_samples true`) processing
- Added `classifier` to `nextflow_schema.json`

### `Changed`

- The CTA protocol name and description record `seurat` as the classifier for Seurat runs
- Moved `audit_docs/` out of the pipeline repository (to the benchmark-tracking project)

### `Fixed`

- The empty-sample `.h5ad` written by `process_query_samples.py` also goes through `write_h5ad_safely`, so no query write can replace a staged input

## v2.1.4 - 2026-10-29

### `Fixed`

- Per-sample mode (`--process_samples true`) passed both the processed and the raw `.h5ad` to the classifier; it now passes only the processed file. Results were unaffected because the classifier ignored the extra argument and read the processed file.
- The metadata step emitted every `*sample_meta.tsv` it found, including one inside a staged local study directory; it now emits only `<study>_sample_meta.tsv`.
- QC no longer passes `--rename_file`, which `process_QC.py` never used.

### `Changed`

- All scripts parse arguments strictly (`parse_args`), so an unexpected argument stops the run instead of being ignored.

## v2.1.3 - 2026-10-28

### `Changed`

- Mouse defaults (`params.mm.json`) are now the random forest at 500 cells per subclass, replacing kNN at 100. With the reference subsampled per renamed subclass (v2.1.1), the merged IT subclass gets as many cells as each hippocampal subclass, and kNN called 69% of excitatory neurons in a prefrontal cortex study (GSE124952) hippocampal; the random forest called 10%.

## v2.1.2 - 2026-10-27

### `Fixed`

- Processed queries no longer overwrite a staged `.h5ad` input with the same name; writing through the Nextflow symlink had replaced the original input file.

## v2.1.1 - 2026-10-19

### `Fixed`

- The mouse reference lost two of its three Census datasets (and the Macrophage, Pericyte, Neural stem cell, OPC and CA2-IG-FC subclasses) when their gitignored author label files were absent; it now matches the benchmark reference (26 subclasses).
- The reference is subsampled per renamed subclass rather than per Census `cell_type`, as in the benchmark (applies to human and mouse).

### `Added`

- `assets/REFERENCE_INPUTS.sha256` and `scripts/reference_inputs.sh` record and check the SHA-256 of the reference build inputs, including gitignored files.

### `Changed`

- Removed author label files and `original_celltype_columns.tsv` rows for datasets outside the default `ref_collections`.

## v2.1.0 - 2026-10-15

### `Added`

- Built the CTA protocol from the pipeline configuration: `sc-pipeline-<version>-<classifier>-census<census>-ref<tag>-n<subsample_ref>-cutoff<cutoff>`, with `cta_protocol` (override) and `ref_tag` parameters and `assets/ref_tags.tsv`
- Created the CTA protocol in Gemma from the pipeline (`addProtocol` in `LOAD_CTA`), with a description recording the configuration; an existing protocol is not an error.
- Added `--classifier knn` option for the scVI embedding classifier (`rf` stays the default); process `RF_CLASSIFY` renamed to `CLASSIFY_SCVI`
- Added `use_gemma` master switch, with `upload_gemma` nested under it
- Added full human and mouse test profile matrix and `scripts/run_test_profiles.sh`
- Added support for a pre-combined h5ad as `study_path`
- Added Ma et al. reference collection, rename mappings and markers for human immune, vascular and erythroid cell types
- Added class and family marker heatmaps and QC outlier mask and tables to MultiQC
- Added Apache-2.0 license, `audit_docs/`, and a script to clean stale-version Gemma CTAs (`scripts/cleanup_stale_ctas.py`)

### `Changed`

- Replaced the workflow diagram with a Mermaid flow diagram (`docs/diagrams/scannotate_flow.mmd`)
- Dropped Tabula Muris Senis from mouse `ref_collections` and mouse `subsample_ref` 100
- Mouse rename map gained `OPC` and `L6 IT Car3` rows
- Merged two human VIP subclass names into `VIP GABAergic interneuron` and remapped `Micro-PVM` to `Microglia`
- `scvi_classify.py` now requires `--ref_path`
- Added container and scVI model caching, and SLURM CPU tiers by process label
- Split `bin/utils.py` into classify, QC, marker and census submodules
- Removed hardcoded Gemma credentials from script defaults
- Gemma credentials are read from the environment (`GEMMA_USERNAME`, `GEMMA_PASSWORD`) and no longer appear on command lines or in work files
- Shortened the README to the essentials; the full text is in git history

### `Fixed`

- `use_staging` now honored in the Gemma metadata fetch and the production gemmapy path
- Fixed sample metadata misalignment in `get_gemma_meta.py`
- Fixed apptainer container resolution
- Fixed MEX ingestion: categorical `sample_name` crash, unrecoverable samples now skipped, blank Ensembl ids dropped
- Fixed dead paths and broken test fixtures
- Cells with zero counts are removed before QC and classification (a sample that loaded empty crashed the QC fit); the number removed per sample is logged
- `get_gemma_meta.py` falls back to the dataset taxon when the platform has none (generic platforms such as `Generic_mouse_ncbiIds` returned a null taxon)

## v2.0.0 - 2026-01-12

### `Added`

- Added samplesheet input support (`--input`) following nf-core conventions
  - CSV format with columns: `sample`, `study_name`, `study_path`
  - Allows mixing studies to download and local paths in a single run
  - Added `assets/schema_input.json` for samplesheet validation
  - Added example samplesheet at `assets/samplesheet.csv`
- Reorganized pipeline to follow nf-core best practices
- Added modular structure with local modules and subworkflows:
  - `INPUT_CHECK` - validates inputs and downloads/prepares studies
  - `PREPARE_REFERENCE` - prepares scVI model and Census reference data
  - `PROCESS_QUERIES` - processes query data through scVI model
  - `CLASSIFY_CELLTYPES` - random forest classification
  - `QC_REPORTING` - QC analysis and MultiQC report generation
  - `GEMMA_UPLOAD` - uploads results to Gemma (optional)
- Added `conf/base.config` for resource management
- Added `conf/modules.config` for module-specific settings
- Added `conf/test.config` for minimal testing
- Added stub blocks to all modules for dry-run testing
- Added `versions.yml` output to all modules for software version tracking
- Added `ref_keys` parameter for specifying reference keys in classification
- Added `preferredCtaLevel` parameter for preferred cell type annotation level
- Added granular Gemma upload controls: `upload_cta`, `upload_clc`, `upload_multiqc`

### `Changed`

- Moved from single `sc-annotate.nf` to modular `main.nf` + `workflows/scannotate.nf`
- Renamed processes to SCREAMING_SNAKE_CASE per nf-core conventions
- Moved asset files from `meta/` to `assets/`
- Reorganized modules into `modules/local/<tool>/main.nf` structure
- Created subworkflows for logical groupings of modules
- GEMMA_UPLOAD subworkflow now has granular control over which outputs to upload

### `Fixed`

### `Dependencies`

### `Deprecated`

- `--study_names` and `--study_paths` parameters are now legacy; use `--input` samplesheet instead

## v1.2.1 - 2024-XX-XX

- Previous stable release before nf-core reorganization
- Added family-level cell type annotations
- Made outlier fields configurable
- Updated QC report configuration
