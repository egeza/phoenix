process SISTR {
    tag "${meta.id}"
    label 'process_medium'
    // Pin amd64 digest from staphb/sistr:1.1.3
    container 'staphb/sistr@sha256:1ed0f675d57a9c1c195655cc2c5b7175a0dab334ccd2a57e30df0f11d45edd97'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.sistr.csv"), emit: tsv
    path("versions.yml"),                 emit: versions

    script:
    def args   = task.ext.args ?: '--qc'
    def prefix = task.ext.prefix ?: "${meta.id}"
    def container_version = "1.1.3"
    def container = task.container.toString() - "staphb/sistr@"
    """
    set -euo pipefail

    input_fasta="${fasta}"
    cleanup_fasta=false
    if [[ "${fasta}" == *.gz ]]; then
        gunzip -c "${fasta}" > "${prefix}.sistr.tmp.fa"
        input_fasta="${prefix}.sistr.tmp.fa"
        cleanup_fasta=true
    fi

    sistr \\
        -i "\${input_fasta}" "${prefix}" \\
        -f csv \\
        -o ${prefix}.sistr.csv \\
        -t ${task.cpus} \\
        ${args}

    if [[ ! -f ${prefix}.sistr.csv ]]; then
        echo "ERROR: SISTR did not produce ${prefix}.sistr.csv" >&2
        exit 1
    fi

    if [[ "\${cleanup_fasta}" == "true" ]]; then
        rm -f "${prefix}.sistr.tmp.fa"
    fi

    sistr_version=\$(sistr --version 2>&1 | head -n 1 | tr -d '\\r' | sed 's/"/\\\\"/g')

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sistr: "\${sistr_version}"
        sistr_container: "${container}"
        sistr_container_tag: "${container_version}"
    END_VERSIONS
    """
}
