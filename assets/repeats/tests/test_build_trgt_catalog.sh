#!/usr/bin/env bash
# Unit test for assets/repeats/build_trgt_catalog.py on a hand-made Adotto file and the
# shipped STRchive v2.29.1 catalog (no download).
# Run: bash assets/repeats/tests/test_build_trgt_catalog.sh
# Needs python3 and bgzip. Exit 0 = pass.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPEATS="$(dirname "$HERE")"
PY="$REPEATS/build_trgt_catalog.py"
STR="$REPEATS/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed"
TSV="$REPEATS/disease_loci_thresholds.hg38.tsv"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
fail=0
ok() { echo "ok   $1"; }
bad() { echo "FAIL $1"; fail=1; }

# Adotto-like loci: one overlapping HD_HTT (chr4:3074876-3074969), one book-ended to it,
# one far away, unsorted and on chr10 (natural order puts chr10 after chr4)
{
    printf 'chr10\t100\t200\tID=chr10_100_200_CA;MOTIFS=CA;STRUC=(CA)n\n'
    printf 'chr4\t3074800\t3074900\tID=chr4_3074800_3074900_CAG;MOTIFS=CAG;STRUC=(CAG)n\n'
    printf 'chr4\t3074969\t3075000\tID=chr4_3074969_3075000_CCG;MOTIFS=CCG;STRUC=(CCG)n\n'
} | gzip -c > "$OUT/adotto.bed.gz"

run() { # out_dir adotto
    mkdir -p "$1"
    python3 -I "$PY" --adotto "$2" --strchive "$STR" --thresholds "$TSV" --out-dir "$1" --name t > "$1/log" 2>&1
}

run "$OUT/a" "$OUT/adotto.bed.gz" && ok "build" || { bad "build: $(cat "$OUT/a/log")"; }
B="$OUT/a/t.nofail.hg38.bed.gz"
n=$(gzip -dc "$B" | wc -l | tr -d ' ')
[ "$n" = "85" ] && ok "85 loci (82 STRchive + 3 Adotto, overlapping one kept)" || bad "loci $n"
gzip -dc "$B" | grep -q 'chr4_3074800_3074900_CAG' && ok "overlapping Adotto locus kept (PacBio recipe)" || bad "overlapping Adotto locus dropped"
gzip -dc "$B" | grep -q 'chr4_3074969_3075000_CCG' && ok "book-ended Adotto locus kept" || bad "book-ended locus dropped"
grep -q $'chr4\t3074800\t3074900\tchr4_3074800_3074900_CAG\tHD_HTT' "$OUT/a/t.hg38.overlapping_adotto_loci.tsv" && ok "overlap list" || bad "overlap list"
[ "$(gzip -dc "$B" | grep -c INCLUDE_FAIL_READS || true)" = "0" ] && ok "nofail has no tag" || bad "nofail tag"
tagged=$(gzip -dc "$OUT/a/t.hg38.bed.gz" | grep INCLUDE_FAIL_READS | awk -F'\t' '{split($4,a,";"); print a[1]}' | sed 's/^ID=//' | sort | tr '\n' ,)
[ "$tagged" = "CANVAS_RFC1,FRDA_FXN,SCA27B_FGF14," ] && ok "three fail-reads loci tagged" || bad "tagged $tagged"
order=$(gzip -dc "$B" | cut -f1 | uniq | tr '\n' ' ')
case "$order" in "chr1 chr2 chr3 chr4 chr5 "*"chr9 chr10 "*"chrX ") ok "natural chromosome order" ;; *) bad "order $order" ;; esac
python3 -c 'import json,sys; c=json.load(open(sys.argv[1]))["counts"]; sys.exit(0 if c["catalog_loci"]==85 and c["adotto_loci_overlapping_strchive"]==1 and c["thresholds_loci_in_catalog_by_id_same_coordinates"]==82 else 1)' \
    "$OUT/a/t.hg38.manifest.json" && ok "manifest counts" || bad "manifest counts"
run "$OUT/b" "$OUT/adotto.bed.gz"
cmp -s "$OUT/a/t.nofail.hg38.bed.gz" "$OUT/b/t.nofail.hg38.bed.gz" && cmp -s "$OUT/a/t.hg38.manifest.json" "$OUT/b/t.hg38.manifest.json" \
    && ok "deterministic" || bad "two builds differ"

# failures: each must exit non-zero
expect_fail() { # name adotto_lines expected_message
    printf "$2" | gzip -c > "$OUT/$1.bed.gz"
    if run "$OUT/$1" "$OUT/$1.bed.gz"; then bad "$1 accepted"; elif grep -q "$3" "$OUT/$1/log"; then ok "$1 rejected"; else bad "$1: $(cat "$OUT/$1/log")"; fi
}
expect_fail chrM 'chrM\t100\t200\tID=m;MOTIFS=CA;STRUC=(CA)n\n' "not in chr1-22"
expect_fail dup_id 'chr10\t100\t200\tID=HD_HTT;MOTIFS=CA;STRUC=(CA)n\n' "duplicate TRIDs"
expect_fail overlap 'chr10\t100\t200\tID=a;MOTIFS=CA;STRUC=(CA)n\nchr10\t150\t250\tID=b;MOTIFS=CA;STRUC=(CA)n\n' "overlapping"
expect_fail bad_motif 'chr10\t100\t200\tID=a;MOTIFS=CX;STRUC=(CX)n\n' "not A/C/G/T/N"
expect_fail struc 'chr10\t100\t200\tID=a;MOTIFS=CA;STRUC=(CAG)n\n' "STRUC motif"
expect_fail no_struc 'chr10\t100\t200\tID=a;MOTIFS=CA\n' "missing STRUC"
expect_fail empty_locus 'chr10\t200\t200\tID=a;MOTIFS=CA;STRUC=(CA)n\n' "start 200 end 200"

[ "$fail" -eq 0 ] && echo "PASS" || { echo "FAILED"; exit 1; }
