process SUBCLONAL_INTERPRETATION {
    tag "$meta.id"
    label "process_medium"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/53/53da5a4364ce10f58c67142c1b4203f19eeff99b533c3e3a310d0a3b37fb46e8/data':
        'community.wave.seqera.io/library/r-ggforce_r-ggnewscale_r-ggraph_r-ggrepel_pruned:5408b55f63d978d5' }"

    input:
    tuple val(meta), path(mutation_tables), path(results_sigprofiler), path(fit_files), path(joint_table)
    path interpreter_script
    path interpreter_functions

    output:
    tuple val(meta), path("*_scores_clusters.pdf"), emit: report_score
    tuple val(meta), path("*_signature_clusters.pdf"), emit: report_signature
    tuple val(meta), path("*_reliability_matrix.pdf"), emit: report_reliability
    tuple val(meta), path("*_scores.rds"), emit: rds_score
    tuple val(meta), path("*_table_signature.rds"), emit: rds_signature

    tuple val(meta), path("*_diagnostics.rds"), emit: diagnostics
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: [:]
    def prefix = task.ext.prefix ?: "${meta.id}"
    def tools = args.tools ?: ""
    """
    export NXF_TASK_PROCESS='${task.process}'
    Rscript '${interpreter_script}' '${meta.id}' '${tools}' \
        '${mutation_tables.join(" ")}' '${results_sigprofiler.join(" ")}' \
        '${fit_files.join(" ")}' '${joint_table}' '${interpreter_functions}' '${prefix}'
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}_scores_clusters.pdf
    touch ${prefix}_signature_clusters.pdf
    touch ${prefix}_reliability_matrix.pdf
    touch ${prefix}_scores.rds
    touch ${prefix}_table_signature.rds
    touch ${prefix}_diagnostics.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        tidyverse: \$(Rscript -e "cat(as.character(packageVersion('tidyverse')))")
        ggplot2: \$(Rscript -e "cat(as.character(packageVersion('ggplot2')))")
        RColorBrewer: \$(Rscript -e "cat(as.character(packageVersion('RColorBrewer')))")
    END_VERSIONS
    """
}
