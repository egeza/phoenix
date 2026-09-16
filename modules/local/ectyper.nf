process ECTYPER {
    tag "${meta.id}"
    label 'process_medium'
    // Pin amd64 digest from staphb/ectyper:2.0.0
    container 'staphb/ectyper@sha256:0ae617b85ca89d9f5aab023a4e1ab0cba5002fc8c53a6f340954f9da7d7caa36'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.ectyper.tsv"), emit: tsv
    path("versions.yml"),                   emit: versions

    script:
    def args   = task.ext.args ?: '--verify'
    def prefix = task.ext.prefix ?: "${meta.id}"
    def container_version = "2.0.0"
    def container = task.container.toString() - "staphb/ectyper@"
    """
    set -euo pipefail

    input_fasta="${fasta}"
    cleanup_fasta=false
    if [[ "${fasta}" == *.gz ]]; then
        gunzip -c "${fasta}" > "${prefix}.ectyper.tmp.fa"
        input_fasta="${prefix}.ectyper.tmp.fa"
        cleanup_fasta=true
    fi

    ectyper \\
        -i "\${input_fasta}" \\
        -o ectyper_out \\
        ${args}

    if [[ ! -f ectyper_out/output.tsv ]]; then
        echo "ERROR: ECTyper did not produce ectyper_out/output.tsv" >&2
        exit 1
    fi

    cp ectyper_out/output.tsv ${prefix}.ectyper.tsv

    if [[ "\${cleanup_fasta}" == "true" ]]; then
        rm -f "${prefix}.ectyper.tmp.fa"
    fi

    ectyper_version=\$(ectyper --version 2>&1 | head -n 1 | tr -d '\\r' | sed 's/"/\\\\"/g')

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ectyper: "\${ectyper_version}"
        ectyper_container: "${container}"
        ectyper_container_tag: "${container_version}"
    END_VERSIONS
    """
}
