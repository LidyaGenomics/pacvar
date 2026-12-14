// Lidya: hybrid capture (--assay capture). PCR duplicate marking with pbmarkdup 1.2.0 on the
// reads, before pbmm2, as PacBio SMRT Link Target Enrichment ("Mark PCR Duplicates ON" for
// hybrid capture; SL-UG p.64) and the HiFiTargetEnrichment workflow run it. Duplicates are
// flagged (0x400), not removed; pbmm2 keeps the flag, and DeepVariant, mosdepth and samtools
// bedcov skip flagged reads. --cross-library: SMRT Link "Identify Duplicates Across
// Sequencing Libraries" ON (default for the application). pbmarkdup prints its duplicate
// table (reads, unique molecules, duplicate reads per library) on stdout: kept as
// <prefix>.pbmarkdup.txt, published under <outdir>/target_qc/.
process PBMARKDUP {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/pbmarkdup:1.2.0--h9ee0642_0'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${prefix}.bam")         , emit: bam
    tuple val(meta), path("${prefix}.pbmarkdup.txt"), emit: summary
    // versions.yml, not an eval output: a new eval output renumbers Nextflow's internal eval
    // variables in every later process and changes the WGS task hashes
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.markdup"
    """
    pbmarkdup \\
        ${args} \\
        --num-threads ${task.cpus} \\
        ${bam} \\
        ${prefix}.bam \\
        > ${prefix}.pbmarkdup.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pbmarkdup: \$(pbmarkdup --version | head -1 | sed 's/pbmarkdup //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.markdup"
    """
    touch ${prefix}.bam
    touch ${prefix}.pbmarkdup.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pbmarkdup: stub
    END_VERSIONS
    """
}
