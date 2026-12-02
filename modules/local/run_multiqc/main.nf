process RUN_MULTIQC {
    tag "$study_name"
    label 'process_single'

    conda "/home/rschwartz/anaconda3/envs/scanpyenv"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' :
        'docker.io/raschwaa/scanpyenv-minimal@sha256:9ae49fec8b61b41ce74d3f5f4ce9d528f7bcbc7677db9cf34496a465523c9b53' }"

    input:
    tuple val(study_name), path(qc_dir)
    path multiqc_config
    val census_version
    val cutoff
    val nmads
    val process_samples

    output:
    tuple val(study_name), path("**multiqc_report.html"), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def use_config_flag = process_samples ? "" : "--config new_config.yaml"
    def nmads_str = nmads.collect { k, v -> "${k}=${v}" }.join(", ")
    """
    # Combine base config with dynamic title
    cp ${multiqc_config} new_config.yaml
    echo 'title: "${study_name} CELLxGENE Census ${census_version} cutoff ${cutoff} MADs: ${nmads_str}"' >> new_config.yaml

    multiqc ${qc_dir} -d ${use_config_flag} ${args}
    """

    stub:
    """
    mkdir -p ${study_name}
    touch ${study_name}/multiqc_report.html
    """
}
