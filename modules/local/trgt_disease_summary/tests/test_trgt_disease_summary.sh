#!/usr/bin/env bash
# Unit test for templates/trgt_disease_summary.py on a hand-made TRGT VCF.
# Run: bash modules/local/trgt_disease_summary/tests/test_trgt_disease_summary.sh
# Needs python3 only. Exit 0 = pass.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
MOD="$(dirname "$HERE")"
ROOT="$(cd "$MOD/../../.." && pwd)"
SCRIPT="$MOD/templates/trgt_disease_summary.py"
TSV="$ROOT/assets/repeats/disease_loci_thresholds.hg38.tsv"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

fail=0
check() { # trid column expected [table]
    local trid="$1" col="$2" want="$3" table="${4:-$OUT/S1.disease_loci.tsv}" got
    got=$(awk -F'\t' -v t="$trid" -v c="$col" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $(h["trid"])==t{print $(h[c])}' "$table")
    if [ "$got" != "$want" ]; then
        echo "FAIL $trid $col: want '$want' got '$got'"; fail=1
    else
        echo "ok   $trid $col = '$got'"
    fi
}

# 1. Template must stay free of characters the Nextflow template engine would interpret.
if grep -n '\\' "$SCRIPT"; then echo "FAIL: backslash in template"; fail=1; fi
if grep -n '\$' "$SCRIPT" | grep -v '"\${vcf}", "\${thresholds}", "\${prefix}", "\${meta.id}", "\${min_support}", "\${dropouts}", "\${karyotype}", "\${catalog}", "\${meta2.id}", "\${meta2.genome_wide}"' | grep -v 'write_versions("\${task.process}")'; then
    echo "FAIL: dollar sign outside the placeholder line"; fail=1
fi

# 2. Run as Nextflow would (placeholders filled in, no argv).
sed -e "s#\${vcf}#$HERE/tiny.trgt.vcf#" -e "s#\${thresholds}#$TSV#" -e "s#\${prefix}#$OUT/S1#" \
    -e "s#\${meta.id}#S1#" -e "s#\${min_support}#2#" \
    -e "s#\${dropouts}#$HERE/tiny.trgt.dropouts.txt#" -e "s#\${karyotype}#XX#" -e "s#\${catalog}##" -e "s#\${meta2.id}#shipped.bed#" -e "s#\${meta2.genome_wide}#false#" -e "s#\${task.process}#TRGT_DISEASE_SUMMARY#" "$SCRIPT" > "$OUT/rendered.py"
(cd "$OUT" && python3 "$OUT/rendered.py")
grep -q '^"TRGT_DISEASE_SUMMARY":' "$OUT/versions.yml" && echo "ok   versions.yml" || { echo "FAIL versions.yml"; fail=1; }

rows=$(($(wc -l < "$OUT/S1.disease_loci.tsv") - 1))
loci=$(($(wc -l < "$TSV") - 1))
[ "$rows" -eq "$loci" ] && echo "ok   one row per locus ($rows)" || { echo "FAIL rows $rows != loci $loci"; fail=1; }

check HD_HTT allele1_repeat_count 19
check HD_HTT allele2_repeat_count 42
check HD_HTT allele1_status normal
check HD_HTT status full_mutation
check HD_HTT allele2_support_reads 10
check FXS_FMR1 status premutation
check FXS_FMR1 premutation_range 55-200
check FXS_FMR1 intermediate_range 45-54
check CANVAS_RFC1 allele1_repeat_count 0
check CANVAS_RFC1 allele2_repeat_count 500
check CANVAS_RFC1 status full_mutation
check CANVAS_RFC1 flags monoallelic_recessive,motif_dependent_review
check CHNG3_MIR7-2 allele1_status normal
check CHNG3_MIR7-2 allele2_status full_mutation
# locus status is no_call: HaplotypeDropout at this locus (strict rule, see below)
check CHNG3_MIR7-2 status no_call
check ADTKD_MUC1 status no_call
check ADTKD_MUC1 flags motif_dependent_review,range_not_defined
check SCA1_ATXN1 status normal
# CCD_RUNX2: MOTIFS=CAG,GCN, pathogenic GCN (polyalanine). Only the GCN tract counts (17,
# normal); the CAG tract before it is a different codon and must not be added (it gave 36,
# a false full mutation, on HG002 2026-12-15).
check CCD_RUNX2 allele1_repeat_count 17
check CCD_RUNX2 allele2_repeat_count 17
check CCD_RUNX2 status normal
check SCA1_ATXN1 flags matched_by_coordinates
check FRDA_FXN status no_call
check FRDA_FXN flags no_genotype
check DM1_DMPK status no_call
check DM1_DMPK flags low_support
check SBMA_AR genotype 1
check SBMA_AR allele2_length_bp ""
check SBMA_AR status full_mutation
check OPDM5_ABCD3 status intermediate
check OPDM5_ABCD3 flags between_normal_and_pathogenic_ranges
check SCA3_ATXN3 status no_call
check SCA3_ATXN3 flags not_genotyped,possible_dropout
check SCA3_ATXN3 dropout FullDropout
check HD_HTT dropout ""
check HD_HTT karyotype XX
check HD_HTT trgt_catalog shipped.bed
check HD_HTT trgt_catalog_genome_wide false
# one allele with no reads must not hide behind the other (review case: 0/0, SD 20,0)
check SCA7_ATXN7 allele1_status normal
check SCA7_ATXN7 allele2_status no_call
check SCA7_ATXN7 status no_call
check SCA7_ATXN7 flags low_support
# find_trgt_dropouts.py, strict rule (owner decision 2026-12-09): any dropout at a disease
# locus is no_call whatever the genotype, with the specific flag kept.
# haplotype dropout at a homozygous normal call is not normal
check FTDALS1_C9orf72 status no_call
check FTDALS1_C9orf72 flags haplotype_dropout,possible_dropout
check FTDALS1_C9orf72 dropout HaplotypeDropout
# haplotype dropout at a heterozygous call (both alleles seen, one a full mutation): no_call,
# the allele statuses stay readable
check CHNG3_MIR7-2 status no_call
check CHNG3_MIR7-2 allele2_status full_mutation
check CHNG3_MIR7-2 flags haplotype_dropout,possible_dropout
check CHNG3_MIR7-2 dropout HaplotypeDropout
# phasing dropout: homozygous and heterozygous calls are both no_call
check DM2_CNBP status no_call
check DM2_CNBP flags phasing_dropout,possible_dropout
check DM2_CNBP dropout PhasingDropout
check SCA6_CACNA1A status no_call
check SCA6_CACNA1A flags phasing_dropout,possible_dropout
check SCA6_CACNA1A dropout PhasingDropout
# partial genotype
check HSAN-VIII_PRDM12 status no_call
check HSAN-VIII_PRDM12 flags partial_genotype
# carriers: AR, and XR in an XX sample; AD,AR is not flagged
check GDPAG_GLS status full_mutation
check GDPAG_GLS flags monoallelic_recessive
check FRAXE_AFF2 status full_mutation
check FRAXE_AFF2 flags monoallelic_recessive
check SCA2_ATXN2 status full_mutation
check SCA2_ATXN2 flags ""

plot_ids=$(cat "$OUT/S1.disease_loci.plot_ids.txt")
want_ids="OPDM5_ABCD3,ADTKD_MUC1,HD_HTT,CANVAS_RFC1,OLD_SCA1_ID,CCD_RUNX2,CHNG3_MIR7-2,DM1_DMPK,SBMA_AR,FXS_FMR1,SCA6_CACNA1A,SCA7_ATXN7,DM2_CNBP,FTDALS1_C9orf72,GDPAG_GLS,SCA2_ATXN2,HSAN-VIII_PRDM12,FRAXE_AFF2"
# order follows the thresholds TSV; compare as sets
if [ "$(tr ',' '\n' <<< "$plot_ids" | sort)" == "$(tr ',' '\n' <<< "$want_ids" | sort)" ]; then
    echo "ok   plot ids"
else
    echo "FAIL plot ids: $plot_ids"; fail=1
fi

# 3. argv entry point gives the same table
python3 "$SCRIPT" "$HERE/tiny.trgt.vcf" "$TSV" "$OUT/argv" S1 2 "$HERE/tiny.trgt.dropouts.txt" XX "" shipped.bed false
if cmp "$OUT/S1.disease_loci.tsv" "$OUT/argv.disease_loci.tsv"; then echo "ok   argv entry point"; else echo "FAIL argv entry point"; fail=1; fi

# 4. XR carrier flag only in XX samples
python3 "$SCRIPT" "$HERE/tiny.trgt.vcf" "$TSV" "$OUT/xy" S1 2 "$HERE/tiny.trgt.dropouts.txt" XY
got=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $(h["trid"])=="FRAXE_AFF2"{print $(h["flags"])}' "$OUT/xy.disease_loci.tsv")
[ -z "$got" ] && echo "ok   FRAXE_AFF2 XY flags = ''" || { echo "FAIL FRAXE_AFF2 XY flags '$got'"; fail=1; }

# 5. no dropouts table (TRGT_DROPOUTS failed): runs; heterozygous calls keep their status,
#    calls that are not heterozygous at a diploid locus are no_call; every row is flagged
python3 "$SCRIPT" "$HERE/tiny.trgt.vcf" "$TSV" "$OUT/nodrop" S1 2 && echo "ok   runs without a dropouts file"
python3 "$SCRIPT" "$HERE/tiny.trgt.vcf" "$TSV" "$OUT/nodropxy" S1 2 "[]" XY
check HD_HTT status full_mutation "$OUT/nodrop.disease_loci.tsv"
check HD_HTT flags dropout_check_unavailable "$OUT/nodrop.disease_loci.tsv"
check SCA1_ATXN1 status no_call "$OUT/nodrop.disease_loci.tsv"
check SCA1_ATXN1 flags dropout_check_unavailable,matched_by_coordinates,possible_dropout "$OUT/nodrop.disease_loci.tsv"
check SBMA_AR status full_mutation "$OUT/nodropxy.disease_loci.tsv"
check SBMA_AR flags dropout_check_unavailable "$OUT/nodropxy.disease_loci.tsv"

# 6. with the catalog the VCF was made with: genome-wide style (Adotto IDs around STRchive
#    v2.4.4 IDs). Loci the catalog lacks are not_in_catalog; a catalog locus missing from
#    the VCF is not_genotyped; an older STRchive ID matches; coordinates need half the locus.
#    The VCF and dropouts use the catalog TRIDs, as TRGT and find_trgt_dropouts.py do.
CAT="$OUT/catalog.bed.gz"
gzip -c "$HERE/tiny.catalog.bed" > "$CAT"
sed 's/CHNG3_MIR7-2/pre-MIR7-2_CHNG3/' "$HERE/tiny.trgt.vcf" > "$OUT/cat.trgt.vcf"
sed 's/CHNG3_MIR7-2/pre-MIR7-2_CHNG3/' "$HERE/tiny.trgt.dropouts.txt" > "$OUT/cat.dropouts.txt"
python3 "$SCRIPT" "$OUT/cat.trgt.vcf" "$TSV" "$OUT/cat" S1 2 "$OUT/cat.dropouts.txt" XX "$CAT"
T="$OUT/cat.disease_loci.tsv"
rows=$(($(wc -l < "$T") - 1))
[ "$rows" -eq "$loci" ] && echo "ok   catalog: one row per locus ($rows)" || { echo "FAIL catalog rows $rows"; fail=1; }
check HD_HTT status full_mutation "$T"
check HD_HTT flags "" "$T"
check SCA1_ATXN1 status normal "$T"
check SCA1_ATXN1 flags matched_by_coordinates "$T"
check CHNG3_MIR7-2 status no_call "$T"
check CHNG3_MIR7-2 flags haplotype_dropout,matched_by_previous_id,possible_dropout "$T"
check SCA3_ATXN3 status no_call "$T"
check SCA3_ATXN3 flags not_genotyped,possible_dropout "$T"
check FXS_FMR1 status not_in_catalog "$T"
check FXS_FMR1 flags not_in_catalog "$T"
check FXS_FMR1 genotype "" "$T"
check FXS_FMR1 pathogenic_range 201-2000 "$T"
# an Adotto locus covering under half of the disease locus is not a match
check SCA2_ATXN2 status not_in_catalog "$T"
cat_ids=$(cat "$OUT/cat.disease_loci.plot_ids.txt")
case ",$cat_ids," in
    *,FXS_FMR1,*|*,SCA2_ATXN2,*) echo "FAIL catalog plot ids: $cat_ids"; fail=1 ;;
    *,pre-MIR7-2_CHNG3,*) echo "ok   catalog plot ids use catalog TRIDs" ;;
    *) echo "FAIL catalog plot ids: $cat_ids"; fail=1 ;;
esac

# 7. review case: a disease locus matched only by coordinates to a generic Adotto locus with
#    other boundaries and without the pathogenic motif (HD_HTT, CAG, pathogenic 36-250 vs an
#    Adotto CCG locus 300 bp wide, AL 300,330) must not get a status from length / motif_len.
#    Same boundaries but no pathogenic motif in MOTIFS: also no_call. Same boundaries and
#    the pathogenic motif: scored from MC.
printf 'chr4\t3074800\t3075100\tID=chr4_3074800_3075100_CCG;MOTIFS=CCG;STRUC=(CCG)n\n' > "$OUT/hd.bed"
{
    printf '##fileformat=VCFv4.2\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
    printf 'chr4\t3074801\t.\tN\t.\t.\t.\tTRID=chr4_3074800_3075100_CCG;END=3075100;MOTIFS=CCG;STRUC=(CCG)n\tGT:AL:ALLR:SD:MC:MS:AP:AM\t1/2:300,330:.:12,11:100,110:.:.:.\n'
} > "$OUT/hd.vcf"
python3 "$SCRIPT" "$OUT/hd.vcf" "$TSV" "$OUT/hd" S1 2 "[]" XX "$OUT/hd.bed" adotto_test.bed.gz true
T="$OUT/hd.disease_loci.tsv"
check HD_HTT status no_call "$T"
check HD_HTT allele1_status no_call "$T"
check HD_HTT allele2_status no_call "$T"
check HD_HTT flags coordinate_match_unverified,count_from_length,dropout_check_unavailable,matched_by_coordinates,pathogenic_motif_not_in_catalog "$T"
check HD_HTT trgt_catalog adotto_test.bed.gz "$T"
check HD_HTT trgt_catalog_genome_wide true "$T"
check FXS_FMR1 trgt_catalog adotto_test.bed.gz "$T"
# coordinate match with other boundaries but the pathogenic motif present: still no_call
printf 'chr4\t3074800\t3075100\tID=chr4_3074800_3075100_CAG;MOTIFS=CAG;STRUC=(CAG)n\n' > "$OUT/hd2.bed"
sed 's/_CCG/_CAG/g; s/MOTIFS=CCG/MOTIFS=CAG/; s/(CCG)n/(CAG)n/' "$OUT/hd.vcf" > "$OUT/hd2.vcf"
python3 "$SCRIPT" "$OUT/hd2.vcf" "$TSV" "$OUT/hd2" S1 2 "[]" XX "$OUT/hd2.bed" adotto_test.bed.gz true
check HD_HTT status no_call "$OUT/hd2.disease_loci.tsv"
check HD_HTT flags coordinate_match_unverified,dropout_check_unavailable,matched_by_coordinates "$OUT/hd2.disease_loci.tsv"
# ID match (same boundaries) whose MOTIFS lack the pathogenic motif (STRchive v2.4.4 list)
printf 'chr4\t3074876\t3074969\tID=HD_HTT;MOTIFS=CCG;STRUC=<TR>\n' > "$OUT/hd3.bed"
sed 's/chr4_3074800_3075100_CCG/HD_HTT/; s/END=3075100/END=3074969/; s/3074801/3074877/' "$OUT/hd.vcf" > "$OUT/hd3.vcf"
python3 "$SCRIPT" "$OUT/hd3.vcf" "$TSV" "$OUT/hd3" S1 2 "[]" XX "$OUT/hd3.bed" adotto_test.bed.gz true
check HD_HTT status no_call "$OUT/hd3.disease_loci.tsv"
check HD_HTT flags count_from_length,dropout_check_unavailable,pathogenic_motif_not_in_catalog "$OUT/hd3.disease_loci.tsv"

# 8. the shipped STRchive catalog (the same 82 loci build_trgt_catalog.sh puts into the
#    genome-wide adotto_strchive_v2.29.1 catalog): every disease locus matches by its own ID
#    with the thresholds coordinates, so no fallback flag appears on any row.
python3 "$SCRIPT" "$HERE/tiny.trgt.vcf" "$TSV" "$OUT/shipped" S1 2 "$HERE/tiny.trgt.dropouts.txt" XX \
    "$ROOT/assets/repeats/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed" STRchive-disease-loci.v2.29.1.hg38.TRGT.bed false
T="$OUT/shipped.disease_loci.tsv"
fallback=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $(h["flags"]) ~ /matched_by|not_in_catalog|coordinate_match_unverified|catalog_boundaries_differ/ {print $(h["trid"])}' "$T")
[ -z "$fallback" ] && echo "ok   shipped catalog: all loci by ID, no fallback flags" || { echo "FAIL shipped catalog fallback rows: $fallback"; fail=1; }
check HD_HTT status full_mutation "$T"
# 9. right ID, other boundaries (an older STRchive definition: start 69 bp later, as
#    CCD_RUNX2 in v2.4.4): not scored
printf 'chr4\t3074945\t3074969\tID=HD_HTT;MOTIFS=CAG,CCG;STRUC=<TR>\n' > "$OUT/hd4.bed"
{
    printf '##fileformat=VCFv4.2\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
    printf 'chr4\t3074946\t.\tN\t.\t.\t.\tTRID=HD_HTT;END=3074969;MOTIFS=CAG,CCG;STRUC=<TR>\tGT:AL:ALLR:SD:MC:MS:AP:AM\t1/2:57,126:.:12,11:19_0,42_0:.:.:.\n'
} > "$OUT/hd4.vcf"
python3 "$SCRIPT" "$OUT/hd4.vcf" "$TSV" "$OUT/hd4" S1 2 "[]" XX "$OUT/hd4.bed" old.bed.gz true
check HD_HTT status no_call "$OUT/hd4.disease_loci.tsv"
check HD_HTT allele2_status no_call "$OUT/hd4.disease_loci.tsv"
check HD_HTT flags catalog_boundaries_differ,dropout_check_unavailable "$OUT/hd4.disease_loci.tsv"
# same ID within the tolerance (9 bp, as CPEO_POLG in v2.4.4): scored
printf 'chr4\t3074885\t3074969\tID=HD_HTT;MOTIFS=CAG,CCG;STRUC=<TR>\n' > "$OUT/hd5.bed"
python3 "$SCRIPT" "$OUT/hd4.vcf" "$TSV" "$OUT/hd5" S1 2 "[]" XX "$OUT/hd5.bed" old.bed.gz true
check HD_HTT status full_mutation "$OUT/hd5.disease_loci.tsv"
check HD_HTT flags dropout_check_unavailable "$OUT/hd5.disease_loci.tsv"

[ "$fail" -eq 0 ] && echo "PASS" || { echo "FAILED"; exit 1; }
