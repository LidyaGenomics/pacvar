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
//      Each record is judged by its own region only (bedcov keeps the input order, so the n-th
//      depth line belongs to the n-th record): a low-depth SNV inside a passing indel's span is
//      removed. The WDL filtered with bcftools view --regions-file, which keeps any record that
//      overlaps a passing region (even with --regions-overlap pos, as the SNV's POS lies in the
//      indel's span). When no record passes, the task fails (and is then ignored as an optional step).
//   3. pharmcat with -po <outside calls>: the StarPhase TSV (#gene<TAB>diplotype) without the
//      rows PharmCAT cannot use (NO_MATCH, NO_READS as in the WDL; also Multiple / Unknown,
//      which StarPhase writes for ambiguous calls and PharmCAT would report as undocumented
//      alleles). An outside call overrides PharmCAT's own VCF call for that gene; genes
//      without a usable outside call are called from the VCF. The genes StarPhase found
//      ambiguous (Multiple / Unknown) are written to <prefix>.pharmcat.starphase_ambiguous.tsv:
//      for them the PharmCAT report shows PharmCAT's own VCF call (which can look more certain
//      than StarPhase was), or no call for genes PharmCAT cannot call from a VCF (CYP2D6, HLA).
//   4. PGx coverage gate (PGX_COVERAGE_GATE, <prefix>.pgx_coverage.tsv): genes with
//      callable = no (low coverage) are left out of the outside calls, so PharmCAT never
//      receives StarPhase's reference diplotype for a gene that had no or few reads. PharmCAT
//      then calls such a gene from the coverage-filtered VCF (positions under min_coverage
//      removed), which can still be a partial call: the gate file, not the PharmCAT report, is
//      the source of truth for those genes (libra shows them as not assessable and ignores
//      their PharmCAT phenotype and guidance). They are listed in
//      <prefix>.pharmcat.low_coverage.tsv.
// Outputs: <prefix>.pharmcat.report.{json,html}, .phenotype.json, .match.json, the outside
// calls actually passed (<prefix>.pharmcat.outside_calls.tsv), the StarPhase-ambiguous
// genes (<prefix>.pharmcat.starphase_ambiguous.tsv) and the outside calls dropped by the
// coverage gate (<prefix>.pharmcat.low_coverage.tsv).
// The BAM / VCF contig names must be chr## (GRCh38 UCSC style), as the preprocessed VCF is.
process PHARMCAT {
    tag "$meta.id"
    label 'process_low'

    // Official PharmGKB image: PharmCAT 3.4.0 jar, preprocessor, bcftools / samtools 1.24, the
    // GRCh38 reference FASTA and the PharmCAT positions VCF. Docker Hub digest (linux/amd64)
    // sha256:5f742b225204dcfb63d1b8ba4ddd4b8e41d266ca692f2b027582ba31992b8a71 (checked 2026-12-09)
    container 'docker.io/pgkb/pharmcat:3.4.0'

    input:
    tuple val(meta), path(vcf), path(vcf_index), path(outside_tsv), path(coverage_tsv), path(bam), path(bai)
    val(min_coverage)

    output:
    tuple val(meta), path("*.pharmcat.report.json")   , emit: report_json
    tuple val(meta), path("*.pharmcat.report.html")   , emit: report_html
    tuple val(meta), path("*.pharmcat.phenotype.json"), emit: phenotype_json
    tuple val(meta), path("*.pharmcat.match.json")    , emit: match_json
    tuple val(meta), path("*.pharmcat.outside_calls.tsv"), emit: outside_calls
    tuple val(meta), path("*.pharmcat.starphase_ambiguous.tsv"), emit: starphase_ambiguous
    tuple val(meta), path("*.pharmcat.low_coverage.tsv"), emit: low_coverage
    tuple val("${task.process}"), val('pharmcat'), eval("pharmcat -version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -n 1"), emit: versions_pharmcat, topic: versions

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
    # one 1/0 flag per record, in record order
    samtools bedcov -j targeted.bed ${bam} \\
        | awk -v min=${min_coverage} '{ len = \$3 - \$2; print (len > 0 && \$4 / len >= min) ? 1 : 0 }' \\
        > depth_flags.txt
    if [ "\$(wc -l < depth_flags.txt)" -ne "\$(wc -l < targeted.bed)" ]; then
        echo "PharmCAT: samtools bedcov returned \$(wc -l < depth_flags.txt) lines for \$(wc -l < targeted.bed) records" >&2
        exit 1
    fi
    if ! grep -qx 1 depth_flags.txt; then
        echo "PharmCAT: no PharmCAT position has mean depth >= ${min_coverage} in ${bam}" >&2
        exit 1
    fi
    bcftools view preprocessed/${prefix}.preprocessed.vcf.bgz \\
        | awk 'NR == FNR { keep[NR] = \$1; next } /^#/ { print; next } { n++; if (keep[n] == 1) print }' depth_flags.txt - \\
        > ${prefix}.pharmcat.filtered.vcf

    # 3. outside calls PharmCAT can use: not the genes the coverage gate found not callable
    #    (column `callable` = no in the gate TSV; the column is found by its header name)
    awk -F '\\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[\$i] = i; if (!("gene" in col) || !("callable" in col)) { print "PharmCAT: no gene / callable column in the coverage gate TSV" > "/dev/stderr"; exit 1 }; next }
                 \$col["callable"] == "no" { print \$col["gene"] }' ${coverage_tsv} > low_coverage_genes.txt
    #    pb-StarPhase brackets linked / hybrid alleles ("*1/[*80+*28]", "*5/[*68 + *4]") and
    #    PharmCAT rejects the bracketed name (UGT1A1 read "n/a", CYP2D6 hybrids "Indeterminate";
    #    staging benchmark 2026-12-12, pacbio_build/benchmark/PGX.md). Drop the brackets, keep the
    #    spaces: "*5/*68 + *4" is the form PharmCAT resolves.
    awk -F '\\t' 'BEGIN { OFS = "\\t" } FILENAME == ARGV[1] { low[\$1] = 1; next } /^#/ { print; next } NF >= 2 && \$2 !~ /NO_MATCH|NO_READS|Multiple|Unknown/ && !(\$1 in low) { gsub(/\\[/, "", \$2); gsub(/\\]/, "", \$2); print }' \\
        low_coverage_genes.txt ${outside_tsv} > ${prefix}.pharmcat.outside_calls.tsv
    # outside calls dropped by the coverage gate, listed for the reviewer
    awk -F '\\t' 'BEGIN { OFS = "\\t" } FILENAME == ARGV[1] { low[\$1] = 1; next } /^#/ { print; next } NF >= 2 && (\$1 in low) { print }' \\
        low_coverage_genes.txt ${outside_tsv} > ${prefix}.pharmcat.low_coverage.tsv
    # genes StarPhase found ambiguous: not passed, listed for the reviewer
    awk -F '\\t' 'BEGIN { OFS = "\\t" } /^#/ { print; next } NF >= 2 && \$2 ~ /Multiple|Unknown/ { print }' \\
        ${outside_tsv} > ${prefix}.pharmcat.starphase_ambiguous.tsv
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
    printf '#gene\\tdiplotype\\n' > ${prefix}.pharmcat.starphase_ambiguous.tsv
    printf '#gene\\tdiplotype\\n' > ${prefix}.pharmcat.low_coverage.tsv
    """
}
