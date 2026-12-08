// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process TRGT_PLOT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b9/b94772fdcba7aa8027797b0d092a77b272cebc8d566fec3c960a1470e20223cf/data':
        'community.wave.seqera.io/library/trgt:5.1.0--66e3b26326e566e7' }"

    input:
    tuple val(meta) , path(bam), path(bai), path(vcf), path(tbi), val(repeat_id)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)
    tuple val(meta4), path(repeats)

    output:
    tuple val(meta), path("*.{png,pdf,svg}"), emit: plot
    tuple val("${task.process}"), val('trgt'), eval("trgt --version | sed 's/.* //g'"), emit: versions_trgt, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    if [ -z "${repeat_id}" ]; then
        mapfile -t repeat_ids < <(awk -F '\\t' '{ split(\$4,a,";"); gsub("ID=","",a[1]); print a[1] }' "${repeats}")

    else
        IFS=',;' read -r -a repeat_ids <<< "${repeat_id}"
    fi

    for rid in "\${repeat_ids[@]}"; do

        out_png_motifs="${meta.id}_\${rid}_motifs.png"
        out_png_meth="${meta.id}_\${rid}_meth.png"

        trgt plot \\
            ${args} \\
            --genome ${fasta} \\
            --repeats ${repeats} \\
            --spanning-reads ${bam} \\
            --vcf ${vcf} \\
            --repeat-id "\${rid}" \\
            --show motifs \\
            --image \$out_png_motifs \\
            || echo "WARN: trgt plot (motifs) failed for \${rid}, skipped" >&2

        trgt plot \\
            ${args} \\
            --genome ${fasta} \\
            --repeats ${repeats} \\
            --spanning-reads ${bam} \\
            --vcf ${vcf} \\
            --repeat-id "\${rid}" \\
            --show meth \\
            --image \$out_png_meth \\
            || echo "WARN: trgt plot (meth) failed for \${rid}, skipped" >&2
    done
    """

    stub:
    // same names as the script: <id>_<TRID>_motifs.png and <id>_<TRID>_meth.png
    def stub_ids = repeat_id ? repeat_id.toString().tokenize(',;') : ['all']
    def stub_pngs = stub_ids.collect { rid -> "${meta.id}_${rid}_motifs.png ${meta.id}_${rid}_meth.png" }.join(' ')
    """
    touch ${stub_pngs}
    """
}
