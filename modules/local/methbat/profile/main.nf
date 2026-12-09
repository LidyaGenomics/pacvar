// Lidya: per-region 5mC profile with MethBat, as in PacBio HiFi-human-WGS-WDL v4.1.0
// (tasks/methbat.wdl, methbat_profile): the 5mC pileup BED from METHBAT_PILEUP over a regions
// TSV (default: the CpG islands in assets/methbat/). One row per region with mean methylation
// per haplotype and a summary_label (Methylated, Unmethylated, AlleleSpecificMethylation, ...).
// The nf-core methbat/profile module pins MethBat 0.17.0, whose CLI predates `methbat pileup`
// (it takes a pb-CpG-tools prefix), so this is a local module on the pileup image.
process METHBAT_PROFILE {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/methbat:1.2.0--h9ee0642_0'

    input:
    tuple val(meta), path(pileup), path(pileup_index)
    path(regions)

    output:
    tuple val(meta), path("*.methbat.profile.tsv"), emit: profile
    tuple val("${task.process}"), val('methbat'), eval("methbat --version | sed 's/.* //'"), emit: versions_methbat, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    methbat profile \\
        ${args} \\
        --input-pileup ${pileup} \\
        --input-regions ${regions} \\
        --output-region-profile ${prefix}.methbat.profile.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'chrom\\tstart\\tend\\tregion_label\\tsummary_label\\n' > ${prefix}.methbat.profile.tsv
    """
}
