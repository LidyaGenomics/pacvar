// Lidya: pharmacogenomic diplotypes with pb-StarPhase, as in PacBio HiFi-human-WGS-WDL v4.1.0
// (tasks/pbstarphase.wdl): after HiPhase, on the phased small-variant VCF, the phased SV VCF
// (optional, enables SV-aware calls such as CYP2C19 deletions) and the haplotagged BAM
// (enables HLA and CYP2D6 consensus typing). nf-core/modules has no StarPhase module.
// The bioconda image holds the binary only; the database (pbstarphase_<date>.json.gz) is a
// separate reference file, passed as `database`.
// Writes the full JSON and the PharmCAT outside-call TSV (#gene<TAB>diplotype); PharmCAT itself
// is not run (removed from the WDL in v4.0.0).
process PBSTARPHASE_DIPLOTYPE {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/pbstarphase:2.3.0--h9ee0642_0'

    input:
    tuple val(meta), path(vcf), path(vcf_index), path(sv_vcf), path(sv_vcf_index), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai)
    path(database)

    output:
    tuple val(meta), path("*.pbstarphase.json"), emit: json
    tuple val(meta), path("*.pbstarphase.tsv") , emit: pharmcat_tsv
    tuple val("${task.process}"), val('pbstarphase'), eval("pbstarphase --version | sed 's/.* //'"), emit: versions_pbstarphase, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def sv_arg = sv_vcf ? "--sv-vcf ${sv_vcf}" : ''
    def bam_arg = bam ? "--bam ${bam}" : ''
    """
    pbstarphase diplotype \\
        ${args} \\
        --database ${database} \\
        --reference ${fasta} \\
        --vcf ${vcf} \\
        ${sv_arg} \\
        ${bam_arg} \\
        --output-calls ${prefix}.pbstarphase.json \\
        --pharmcat-tsv ${prefix}.pbstarphase.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{"database_metadata": {}, "gene_details": {}}' > ${prefix}.pbstarphase.json
    printf '#gene\\tdiplotype\\n' > ${prefix}.pbstarphase.tsv
    """
}
