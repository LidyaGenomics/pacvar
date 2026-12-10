#!/usr/bin/env bash
# Unit test for templates/pgx_coverage_gate.py on hand-made mosdepth outputs.
# Run: bash modules/local/pgx_coverage_gate/tests/test_pgx_coverage_gate.sh   (needs python3 only)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="$(dirname "$HERE")/templates/pgx_coverage_gate.py"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
cd "$OUT"
fail=0
cell() { # file gene column
    awk -F'\t' -v g="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==g {print $(h[c])}' "$1"
}
check() { # file gene column expected
    local got; got=$(cell "$1" "$2" "$3")
    if [ "$got" != "$4" ]; then echo "FAIL $2 $3: want '$4' got '$got'"; fail=1; else echo "ok   $2 $3 = '$got'"; fi
}

if grep -n '\\' "$SCRIPT"; then echo "FAIL: backslash in template"; fail=1; fi
if grep -n '\$' "$SCRIPT" | grep -v 'write_versions("\${task.process}")' | grep -v '"\${starphase_json}", "\${bed}"'; then
    echo "FAIL: dollar sign outside the placeholder lines"; fail=1
fi

# rendered as Nextflow would (no argv)
sed -e "s#\${starphase_json}#$HERE/starphase.json#" -e "s#\${bed}#$HERE/genes.bed#" \
    -e "s#\${not_gated}#$HERE/not_gated.tsv#" -e "s#\${regions_bed}#$HERE/s.regions.bed.gz#" \
    -e "s#\${thresholds_bed}#$HERE/s.thresholds.bed.gz#" -e "s#\${prefix}#S1#" \
    -e "s#\${min_mean_depth}#10#" -e "s#\${min_depth}#10#" -e "s#\${min_fraction}#0.9#" \
    -e "s#\${task.process}#PGX_COVERAGE_GATE#" "$SCRIPT" > rendered.py
python3 rendered.py 2> err.txt
grep -q '^"PGX_COVERAGE_GATE":' versions.yml && echo "ok   versions.yml" || { echo "FAIL versions.yml"; fail=1; }
T=S1.pgx_coverage.tsv
[ "$(wc -l < $T | tr -d ' ')" = 6 ] && echo "ok   6 lines (header + 5 genes)" || { echo "FAIL line count"; fail=1; }
[ "$(sed -n 2p $T | cut -f1)" = CYP2C19 ] && echo "ok   StarPhase order" || { echo "FAIL order"; fail=1; }
check $T NAT2 callable yes
check $T NAT2 reason .
check $T NAT2 fraction_at_min_depth 1.0000
check $T CYP2C19 callable no
check $T CYP2C19 mean_depth 0.00
check $T CYP2C19 reason "mean depth 0.0x is under 10.0x; 0.0% of the gene has 10 or more reads, under 90%"
check $T VKORC1 callable no
check $T VKORC1 reason "50.0% of the gene has 10 or more reads, under 90%"
check $T CYP2D6 callable no
check $T CYP2D6 reason "mean depth 8.0x is under 10.0x"
check $T CYP2D6 fraction_at_min_depth 0.9276
check $T HLA-DRB3 callable not_gated
check $T HLA-DRB3 reason "alternate locus only"
grep -q 'not callable (low coverage): CYP2C19, CYP2D6, VKORC1' err.txt && echo "ok   stderr names the genes" || { echo "FAIL stderr"; cat err.txt; fail=1; }

# a StarPhase gene with no region and no reason fails (exit 1)
printf '#gene\treason\n' > empty.tsv
if python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" empty.tsv "$HERE/s.regions.bed.gz" "$HERE/s.thresholds.bed.gz" S2 10 10 0.9 2> err2.txt; then
    echo "FAIL: unknown gene passed"; fail=1
else
    grep -q 'without a gate region or a not-gated reason: HLA-DRB3' err2.txt && echo "ok   unknown gene fails" || { echo "FAIL message"; cat err2.txt; fail=1; }
fi
[ ! -e S2.pgx_coverage.tsv ] && echo "ok   no TSV on failure" || { echo "FAIL TSV written on failure"; fail=1; }

# a region mosdepth did not report fails
printf 'chr8\t18391281\t18401218\tNAT2\t31.20\n' | gzip > short.regions.bed.gz
if python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" "$HERE/not_gated.tsv" short.regions.bed.gz "$HERE/s.thresholds.bed.gz" S3 10 10 0.9 2> err3.txt; then
    echo "FAIL: missing mosdepth region passed"; fail=1
else
    grep -q 'mosdepth reported no depth for CYP2C19' err3.txt && echo "ok   missing region fails" || { echo "FAIL message"; cat err3.txt; fail=1; }
fi

# the shipped assets cover the 35 genes of the pbstarphase_20261030 database
ASSETS="$(cd "$HERE/../../../../assets/pgx" && pwd)"
n=$( (cut -f4 "$ASSETS/starphase_genes.hg38.bed"; grep -v '^#' "$ASSETS/starphase_genes_not_gated.tsv" | cut -f1) | sort -u | wc -l | tr -d ' ')
[ "$n" = 35 ] && echo "ok   assets list 35 genes" || { echo "FAIL assets list $n genes"; fail=1; }

exit $fail
