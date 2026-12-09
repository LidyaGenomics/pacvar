// Lidya: base-modification pileup with MethBat, as in PacBio HiFi-human-WGS-WDL v4.1.0
// (tasks/methbat.wdl, methbat_pileup): on the HiPhase haplotagged BAM, one BED per
// modification with Total, hap1 and hap2 rows. nf-core/modules has no methbat/pileup module.
// The WDL flags (--min-mapq 1 --min-coverage 4 --edge-trimming-size 20
// --phase-set-min-fraction 0.7 --skip-6mA) are set as ext.args in conf/modules.config.
// Outputs: <prefix>.5mC.bed.gz(.tbi) (required: the profile step reads it), <prefix>.5hmC.bed.gz
// (.tbi) (only when the reads carry 5hmC calls), <prefix>.summary.json.
process METHBAT_PILEUP {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/biocontainers/methbat:1.2.0--h9ee0642_0'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.5mC.bed.gz"), path("*.5mC.bed.gz.tbi")         , emit: cpg
    tuple val(meta), path("*.5hmC.bed.gz"), path("*.5hmC.bed.gz.tbi")       , emit: hmc    , optional: true
    tuple val(meta), path("*.summary.json")                                 , emit: summary, optional: true
    tuple val("${task.process}"), val('methbat'), eval("methbat --version | sed 's/.* //'"), emit: versions_methbat, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    methbat pileup \\
        ${args} \\
        --threads ${task.cpus} \\
        --input-bam ${bam} \\
        --output-prefix ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.5mC.bed.gz
    touch ${prefix}.5mC.bed.gz.tbi
    echo "" | gzip > ${prefix}.5hmC.bed.gz
    touch ${prefix}.5hmC.bed.gz.tbi
    echo '{}' > ${prefix}.summary.json
    """
}
