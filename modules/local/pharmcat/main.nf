// Lidya: PharmCAT 3.4.0 on the pb-StarPhase diplotypes ("outside calls") plus the HiPhase-phased
// SNV VCF, for phenotypes and CPIC / DPWG / FDA prescribing guidance. PharmCAT is not in PacBio
// HiFi-human-WGS-WDL v4 (dropped in v4.0.0); this follows the WDL v3.3.1 subworkflow
// (wdl-common workflows/pharmcat/pharmcat.wdl), on the current PharmCAT release:
//   1. pharmcat_vcf_preprocessor --missing-to-ref: keeps the PharmCAT positions, renames
//      contigs to chr## and normalises against the GRCh38 FASTA and positions VCF bundled in
//      the pgkb/pharmcat image (no download, version-matched to the jar). PGx positions absent
//      from the (non-gVCF) DeepVariant VCF are written as 0/0.
//   2. Coverage filter (WDL v3.3.1 filter_preprocessed_vcf): records whose region has a mean
//      depth below min_coverage in the haplotagged BAM are removed, so an assumed 0/0 is only
//      kept where there were reads. The WDL used mosdepth --by; here samtools bedcov -j (same
//      default read filter: unmapped, secondary, QC-fail and duplicate reads excluded,
//      deletions not counted) gives the per-region base sum, divided by the region length.
//      When no record passes, the task fails (and is then ignored as an optional step).
//   3. pharmcat with -po <outside calls>: the StarPhase TSV (#gene<TAB>diplotype) without the
//      rows PharmCAT cannot use (NO_MATCH, NO_READS as in the WDL; also Multiple / Unknown,
//      which StarPhase writes for ambiguous calls and PharmCAT would report as undocumented
//      alleles). An outside call overrides PharmCAT's own VCF call for that gene; genes
//      without a usable outside call are called from the VCF.
// Outputs: <prefix>.pharmcat.report.{json,html}, .phenotype.json, .match.json and the outside
// calls actually passed (<prefix>.pharmcat.outside_calls.tsv).
// The BAM / VCF contig names must be chr## (GRCh38 UCSC style), as the preprocessed VCF is.
process PHARMCAT {
    tag "$meta.id"
    label 'process_low'

    // Official PharmGKB image: PharmCAT 3.4.0 jar, preprocessor, bcftools / samtools 1.24, the
    // GRCh38 reference FASTA and the PharmCAT positions VCF. Docker Hub digest (linux/amd64)
    // sha256:5f742b225204dcfb63d1b8ba4ddd4b8e41d266ca692f2b027582ba31992b8a71
    container 'docker.io/pgkb/pharmcat:3.4.0'

    input:
    tuple val(meta), path(vcf), path(vcf_index), path(outside_tsv), path(bam), path(bai)
    val(min_coverage)

    output:
    tuple val(meta), path("*.pharmcat.report.json")   , emit: report_json
    tuple val(meta), path("*.pharmcat.report.html")   , emit: report_html
    tuple val(meta), path("*.pharmcat.phenotype.json"), emit: phenotype_json
    tuple val(meta), path("*.pharmcat.match.json")    , emit: match_json
    tuple val(meta), path("*.pharmcat.outside_calls.tsv"), emit: outside_calls
    tuple val("${task.process}"), val('pharmcat'), eval("pharmcat -V 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -n 1"), emit: versions_pharmcat, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail

    # 1. PharmCAT positions only, chr## contigs, normalised; absent PGx sites = 0/0
    pharmcat_vcf_preprocessor \\
        --missing-to-ref \\
        -vcf ${vcf} \\
        -bf ${prefix} \\
        -o preprocessed

    # 2. drop records whose region has mean depth < ${min_coverage} in the haplotagged BAM
    bcftools index --tbi preprocessed/${prefix}.preprocessed.vcf.bgz
    bcftools query --format '%CHROM\\t%POS0\\t%END\\n' preprocessed/${prefix}.preprocessed.vcf.bgz > targeted.bed
    samtools bedcov -j targeted.bed ${bam} \\
        | awk -v min=${min_coverage} 'BEGIN { OFS = "\\t" } { len = \$3 - \$2; if (len > 0 && \$4 / len >= min) print \$1, \$2, \$3 }' \\
        > sufficient_depth.bed
    if [ ! -s sufficient_depth.bed ]; then
        echo "PharmCAT: no PharmCAT position has mean depth >= ${min_coverage} in ${bam}" >&2
        exit 1
    fi
    bcftools view \\
        --regions-file sufficient_depth.bed \\
        --output-type v \\
        --output ${prefix}.pharmcat.filtered.vcf \\
        preprocessed/${prefix}.preprocessed.vcf.bgz

    # 3. outside calls PharmCAT can use
    awk -F '\\t' 'BEGIN { OFS = "\\t" } /^#/ { print; next } NF >= 2 && \$2 !~ /NO_MATCH|NO_READS|Multiple|Unknown/ { print }' \\
        ${outside_tsv} > ${prefix}.pharmcat.outside_calls.tsv
    po_arg=''
    if grep -qv '^#' ${prefix}.pharmcat.outside_calls.tsv; then
        po_arg='-po ${prefix}.pharmcat.outside_calls.tsv'
    fi

    pharmcat \\
        ${args} \\
        -vcf ${prefix}.pharmcat.filtered.vcf \\
        \$po_arg \\
        -reporterHtml \\
        -reporterJson \\
        -bf ${prefix}.pharmcat \\
        -o .
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{}' > ${prefix}.pharmcat.report.json
    echo '<html></html>' > ${prefix}.pharmcat.report.html
    echo '{}' > ${prefix}.pharmcat.phenotype.json
    echo '{}' > ${prefix}.pharmcat.match.json
    printf '#gene\\tdiplotype\\n' > ${prefix}.pharmcat.outside_calls.tsv
    """
}
