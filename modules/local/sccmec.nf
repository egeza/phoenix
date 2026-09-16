process SCCMEC {
    tag "${meta.id}"
    label 'process_medium'
    // NOTE: no staphb container exists for this tool (checked staphb/sccmec on Docker Hub - not present).
    // `sccmec` (rpetit3) is distributed via bioconda, which biocontainers auto-builds a quay.io image for.
    // Tag + digest confirmed 2026-08-20 against https://quay.io/api/v1/repository/biocontainers/sccmec/tag/?specificTag=1.2.0--hdfd78af_0
    // (user-verified): tag 1.2.0--hdfd78af_0 (no "py" prefix - this build has non-Python deps, unlike
    // kleborate's tag format), manifest_digest sha256:6b8f6b25bd125bbc9b5997fbea9a2a61c56659594af65c47c3790b34d4c34a76.
    container 'quay.io/biocontainers/sccmec@sha256:6b8f6b25bd125bbc9b5997fbea9a2a61c56659594af65c47c3790b34d4c34a76'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.sccmec.tsv"),                emit: tsv
    tuple val(meta), path("*.sccmec.targets.details.tsv"), emit: targets_details, optional: true
    tuple val(meta), path("*.sccmec.regions.details.tsv"), emit: regions_details, optional: true
    path("versions.yml"),                                  emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def container_version = "1.2.0--hdfd78af_0"
    def container = task.container.toString() - "quay.io/biocontainers/sccmec@"
    """
    set -euo pipefail

    input_fasta="${fasta}"
    cleanup_fasta=false
    if [[ "${fasta}" == *.gz ]]; then
        gunzip -c "${fasta}" > "${prefix}.sccmec.tmp.fa"
        input_fasta="${prefix}.sccmec.tmp.fa"
        cleanup_fasta=true
    fi

    sccmec \\
        --input "\${input_fasta}" \\
        --outdir . \\
        --prefix ${prefix} \\
        ${args}

    if [[ ! -f ${prefix}.tsv ]]; then
        echo "ERROR: sccmec did not produce ${prefix}.tsv" >&2
        exit 1
    fi

    cp ${prefix}.tsv ${prefix}.sccmec.tsv
    [[ -f ${prefix}.targets.details.tsv ]] && cp ${prefix}.targets.details.tsv ${prefix}.sccmec.targets.details.tsv || true
    [[ -f ${prefix}.regions.details.tsv ]] && cp ${prefix}.regions.details.tsv ${prefix}.sccmec.regions.details.tsv || true

    if [[ "\${cleanup_fasta}" == "true" ]]; then
        rm -f "${prefix}.sccmec.tmp.fa"
    fi

    # `sccmec --version` support was never confirmed against a real run (only against web docs) - don't let
    # a bad/missing --version flag fail the whole task under `set -euo pipefail` after the real typing
    # output above has already been written successfully. Fall back to the known container tag instead.
    sccmec_version=\$(sccmec --version 2>&1 | head -n 1 | tr -d '\\r' | sed 's/"/\\\\"/g') || sccmec_version="unknown (see ${container_version})"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sccmec: "\${sccmec_version}"
        sccmec_container: "${container}"
        sccmec_container_tag: "${container_version}"
    END_VERSIONS
    """
}
