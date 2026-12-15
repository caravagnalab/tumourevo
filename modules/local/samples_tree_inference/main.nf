process SAMPLES_TREE {
    tag "$meta.id"
    label "process_low"
    label "error_ignore"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bd/bd0c96e872855f2fa8ba439775d7840fa0d5d1dc3640860edc60cd1f47e0758c/data':
        'community.wave.seqera.io/library/r-ape_r-aplot_r-dplyr_r-ggplot2_pruned:fab207e060b4e10e' }"

    input:
    tuple val(meta), path(ctree_obj)

    output:
    tuple val(meta), path("*.pdf"), optional: true, emit: samples_tree_pdf
    tuple val(meta), path("*.rds"), optional: true, emit: samples_tree_rds
    path "versions.yml"           , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ""
    def prefix = task.ext.prefix ?: "${meta.id}"


    template "main_script.R"

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.pdf
    touch ${prefix}.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ape: \$(Rscript -e "library(ape); cat(as.character(packageVersion('ape')))")
        tibble: \$(Rscript -e "library(tibble); cat(as.character(packageVersion('tibble')))")
        dplyr: \$(Rscript -e "library(dplyr); cat(as.character(packageVersion('dplyr')))")
        ggplot2: \$(Rscript -e "library(ggplot2); cat(as.character(packageVersion('ggplot2')))")
        ggtree: \$(Rscript -e "library(ggtree); cat(as.character(packageVersion('ggtree')))")
        aplot: \$(Rscript -e "library(aplot); cat(as.character(packageVersion('aplot')))")
    END_VERSIONS
    """
}
