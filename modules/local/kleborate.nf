process KLEBORATE {
    tag "${meta.id}"
    label 'process_medium'
    container 'staphb/kleborate@sha256:7415777837f8fbfe7e8c222351834d5af0974ad8d37032e8c49e9036b2524b2a'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.kleborate.tsv"), emit: report
    path("versions.yml"), emit: versions

    script:
    def args = task.ext.args ?: '-p kpsc --trim_headers'
    def prefix = task.ext.prefix ?: "${meta.id}"
    def container_version = task.container.toString() - "quay.io/biocontainers/kleborate:"
    """
    export TERM=xterm

    set +e
    kleborate \\
        -a ${fasta} \\
        -o . \\
        ${args} > ${prefix}.kleborate.stdout.log 2> ${prefix}.kleborate.stderr.log
    kleborate_status=\$?
    set -e

    if [ "\${kleborate_status}" -ne 0 ]; then
        cat ${prefix}.kleborate.stderr.log >&2
        exit "\${kleborate_status}"
    fi

    # Kleborate v3 writes its actual results table (incl. K/O locus typing) to a
    # "<complex>_output.txt" file inside -o, not to stdout - stdout is just a
    # sparse progress summary. Grab the real report file instead.
    #
    # NOTE: with -p kpsc, Kleborate's CARD-based AMR submodule *also* drops its
    # own per-hit detail file (e.g. "amr_output.txt" - columns like Gene_symbol/
    # Mutation/Drug_class/ARO accession) that also matches "*_output.txt", and
    # it can sort alphabetically before "klebsiella_pneumo_complex_output.txt".
    # A bare `ls *_output.txt | head -n 1` therefore silently grabs the wrong
    # file. Disambiguate by header instead: the real combined summary (species,
    # MLST, virulence, resistance summary, K_locus, O_locus, ...) always starts
    # with a "strain" column, regardless of which species preset produced it -
    # the per-submodule detail files don't.
    kleborate_output_file=""
    for f in *_output.txt; do
        [ -e "\${f}" ] || continue
        first_col=\$(head -n 1 "\${f}" | cut -f1)
        if [ "\${first_col}" = "strain" ]; then
            kleborate_output_file="\${f}"
            break
        fi
    done
    if [ -z "\${kleborate_output_file}" ]; then
        echo "ERROR: no Kleborate main summary file (*_output.txt with a 'strain' header) found" >&2
        ls -la *_output.txt >&2 || true
        cat ${prefix}.kleborate.stdout.log >&2
        exit 1
    fi
    cp "\${kleborate_output_file}" ${prefix}.kleborate.tsv

    kleborate_version=\$(kleborate --version 2>&1 | head -n 1 | tr -d '\\r' | sed 's/"/\\\\"/g')

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kleborate: "\${kleborate_version}"
        kleborate_container: "${container_version}"
    END_VERSIONS
    """
}
