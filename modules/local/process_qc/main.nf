process PROCESS_QC {
    tag "$query_name"
    label 'process_medium'

    conda "${params.conda_envs}/scanpyenv"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' :
        'docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' }"

    input:
    tuple val(study_name), val(query_name), path(predicted_meta_files), path(study_path), path(sample_meta), val(input_filtered)
    path gene_mapping
    path rename_file
    val nmads
    val organism
    path markers_file
    val cell_type_keys

    output:
    path "**png"                                        , emit: plots
    tuple val(study_name), path("${query_name}/")       , emit: qc_dir
    tuple val(study_name), path("${query_name}*clc.tsv"), emit: clc_files
    tuple val(study_name), path("${query_name}_mask.tsv"), emit: mask_file

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def cell_type_keys_str = cell_type_keys.join(' ')
    def predicted_files_str = predicted_meta_files.join(' ')
    def nmads_json = groovy.json.JsonOutput.toJson(nmads)
    """
    python ${projectDir}/bin/process_QC.py \\
        --query_path ${study_path} \\
        --assigned_celltypes_paths ${predicted_files_str} \\
        --gene_mapping ${gene_mapping} \\
        --nmads '${nmads_json}' \\
        --sample_meta ${sample_meta} \
        --input_filtered ${input_filtered ? 'true' : 'false'} \\
        --organism ${organism} \\
        --markers_file ${markers_file} \\
        --cell_type_keys ${cell_type_keys_str} \\
        ${args}
    """

    stub:
    """
    mkdir -p ${query_name}
    touch ${query_name}/qc_metrics.tsv
    touch ${query_name}_clc.tsv
    echo -e "sample_id\tcell_id\tcategory\tvalue" > ${query_name}_mask.tsv
    touch ${query_name}_plot.png
    """
}
