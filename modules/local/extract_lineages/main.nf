process EXTRACT_LINEAGES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/55/556de274e44ba4d47ff903259494c0694133c9da844ff59ff13b1b3ea6cce267/data'
        : 'community.wave.seqera.io/library/python:3.14--b68ef4fd08d59ba1'}"

    input:
    tuple val(meta), path(taxdump), path(mapping)

    output:
    tuple val(meta), path('lineages.tsv'), emit: lineages
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    """
    extract_lineages.py \\
        --taxdump ${taxdump} \\
        --mapping ${mapping} \\
        --output lineages.tsv
    """

    stub:
    """
    printf 'taxon_id\\tparent_id\\trank\\ttaxon\\n' > lineages.tsv
    """
}
