// Lidya: TRGT coverage dropouts, as in PacBio HiFi-human-WGS-WDL v4.1.0 (tasks/trgt.wdl):
// find_trgt_dropouts.py 0.3.0 (bin/, copied unchanged from PacificBiosciences/wdl-dockerfiles
// commit 1d99ff2f, BSD-3-Clause-Clear) on the sorted spanning BAM, with the sample's XX / XY
// expected-copy-number BED as --ploidybed. Lists every catalog locus where a haplotype has
// fewer than `coverage` spanning reads (FullDropout, HaplotypeDropout, PhasingDropout) or
// where low-quality (rq < 0.99) reads were seen. Feeds TRGT_DISEASE_SUMMARY, which never
// reports a dropped-out disease locus as normal.
process TRGT_DROPOUTS {
    tag "$meta.id"
    label 'process_single'

    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path(bam), path(bai), path(ploidy_bed)
    tuple val(meta2), path(catalog)
    val(coverage)

    output:
    tuple val(meta), path("*.dropouts.txt"), emit: dropouts
    tuple val("${task.process}"), val('find_trgt_dropouts'), val('0.3.0'), emit: versions_dropouts, topic: versions
    tuple val("${task.process}"), val('pysam'), eval("python3 -c 'import pysam; print(pysam.__version__)' 2>/dev/null || echo unknown"), emit: versions_pysam, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.trgt"
    """
    find_trgt_dropouts.py \\
        ${args} \\
        --ploidybed ${ploidy_bed} \\
        --coverage ${coverage} \\
        ${catalog} \\
        ${bam} \\
        > ${prefix}.dropouts.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.trgt"
    """
    printf 'chrom\\tstart\\tend\\ttrid\\texpected_ploidy\\thap1_count\\thap2_count\\tunphased_count\\tfail_read_count\\tdropout\\n' > ${prefix}.dropouts.txt
    """
}
