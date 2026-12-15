process CLASSIFY_SCVI {
    tag "$query_name"
    label 'process_medium'

    conda "/home/rschwartz/anaconda3/envs/scanpyenv"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' :
        'docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' }"

    input:
    tuple val(study_name), val(query_name), path(query_path), path(ref_path)
    val cutoff
    path mapping_file
    val ref_keys

    output:
    tuple val(study_name), val(query_name), path("${query_name}_*_cell_type.tsv"), emit: celltype_files

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def ref_keys_str = ref_keys.join(' ')
    // human only: subclass with vascular subclasses and the four immune subclasses merged (the human Gemma default level)
    def subclassmerged_flag = params.organism == 'homo_sapiens' ? '--subclassmerged' : ''
    """
    python ${projectDir}/bin/scvi_classify.py \\
        --query_path ${query_path} \\
        --ref_path ${ref_path} \\
        --cutoff ${cutoff} \\
        --mapping_file ${mapping_file} \\
        --ref_keys ${ref_keys_str} \\
        ${subclassmerged_flag} \\
        --classifier ${params.classifier} \\
        ${args}
    """

    stub:
    """
    touch ${query_name}_subclass_cell_type.tsv
    touch ${query_name}_class_cell_type.tsv
    touch ${query_name}_family_cell_type.tsv
    if [ "${params.organism}" = "homo_sapiens" ]; then touch ${query_name}_subclassmerged_cell_type.tsv; fi
    """
}
