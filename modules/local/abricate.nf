process ABRICATE {
    tag "${meta.id}"
    label 'process_medium'
    // abricate v1.4.0
    container 'staphb/abricate@sha256:57961f1bee80bf5643e6d7d7295a4b7a8f871e8021ca8db3ce4989f51da62732'
    publishDir "${params.outdir}/${meta.id}/abricate", mode: params.publish_dir_mode, saveAs: { filename -> filename.equals('versions.yml') ? null : filename }

    input:
    tuple val(meta), path(fasta), val(db_name)

    output:
    tuple val(meta), path("*.abricate.tsv"), emit: report
    path("versions.yml"), emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def datadir = params.abricate_db_dir ? "--datadir ${params.abricate_db_dir}" : ""
    def minid = params.abricate_minid ?: 90
    def mincov = params.abricate_mincov ?: 60
    def container_version = task.container.toString() - "quay.io/biocontainers/abricate:"
    """
    abricate \\
        ${datadir} \\
        --db ${db_name} \\
        --minid ${minid} \\
        --mincov ${mincov} \\
        ${args} \\
        ${fasta} > ${prefix}__${db_name}.abricate.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        abricate: \$(abricate --version 2>&1 | head -n 1 | tr -d '\\r')
        abricate_container: ${container_version}
        database: ${db_name}
        minid: ${minid}
        mincov: ${mincov}
    END_VERSIONS
    """
}
