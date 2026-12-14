// Lidya: hybrid capture (--assay capture) coverage QC against the target BED, with the metric
// set of PacBio SMRT Link Target Enrichment (SL-UG p.66). Inputs: the duplicate-marked aligned
// BAM, mosdepth --by targets.bed --thresholds 10,20,30 (MOSDEPTH_TARGETS: unmapped, secondary,
// QC-fail and duplicate reads excluded), the merged targets and the padded targets
// (CAPTURE_TARGETS). Writes, under <outdir>/target_qc/:
//   <prefix>.target_coverage.tsv  per target: length, mean depth, % bases >= 10x / 20x / 30x
//   <prefix>.target_qc.tsv        per sample: reads, median read length, % duplicates,
//                                 % on-target reads (targets, and targets + padding),
//                                 % on-target bases (targets + padding), mean target
//                                 coverage, % target bases >= 10x / 20x / 30x
// On-target follows SMRT Link: a read is on-target when its alignment overlaps a target, over
// unique mapped reads (primary, not duplicate). Logic in templates/target_qc.py.
process TARGET_QC {
    tag "$meta.id"
    label 'process_single'

    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path(bam), path(bai), path(regions_bed), path(thresholds_bed)
    path(targets)
    path(padded)

    output:
    tuple val(meta), path("*.target_qc.tsv")      , emit: summary
    tuple val(meta), path("*.target_coverage.tsv"), emit: coverage
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // prefix is read by the template
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'target_qc.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'metric\\tvalue\\n' > ${prefix}.target_qc.tsv
    printf 'chrom\\tstart\\tend\\tname\\tlength_bp\\tmean_depth\\tpct_bases_10x\\tpct_bases_20x\\tpct_bases_30x\\n' > ${prefix}.target_coverage.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
