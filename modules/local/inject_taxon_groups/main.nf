process INJECT_TAXON_GROUPS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
?         'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/55/556de274e44ba4d47ff903259494c0694133c9da844ff59ff13b1b3ea6cce267/data'
:         'community.wave.seqera.io/library/python:3.14--b68ef4fd08d59ba1' }"

    input:
    tuple val(meta), path(taxdump)
    path taxon_groups

    output:
    tuple val(meta), path('taxdump_grouped'), emit: taxdump
    tuple val(meta), path('taxon_group_ids.json'), emit: group_ids
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    """
    inject_taxon_groups.py \\
        --taxdump ${taxdump} \\
        --groups ${taxon_groups} \\
        --gene ${meta.gene} \\
        --scheme ${meta.scheme} \\
        --output taxdump_grouped \\
        --mapping taxon_group_ids.json
    """

    stub:
    """
    mkdir taxdump_grouped
    echo '{}' > taxon_group_ids.json
    """
}
