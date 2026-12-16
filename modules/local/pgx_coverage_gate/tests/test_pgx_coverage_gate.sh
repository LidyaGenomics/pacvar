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
    -e "s#\${basis}#whole_gene#" -e "s#\${panel_regions}##" \
    -e "s#\${task.process}#PGX_COVERAGE_GATE#" "$SCRIPT" > rendered.py
python3 rendered.py 2> err.txt
grep -q '^"PGX_COVERAGE_GATE":' versions.yml && echo "ok   versions.yml" || { echo "FAIL versions.yml"; fail=1; }
T=S1.pgx_coverage.tsv
[ "$(wc -l < $T | tr -d ' ')" = 7 ] && echo "ok   7 lines (header + 6 genes)" || { echo "FAIL line count"; fail=1; }
[ "$(sed -n 2p $T | cut -f1)" = CYP2C19 ] && echo "ok   StarPhase order" || { echo "FAIL order"; fail=1; }
check $T NAT2 callable yes
check $T NAT2 reason .
check $T NAT2 fraction_at_min_depth 1.0000
check $T CYP2C19 callable no
check $T CYP2C19 mean_depth 0.00
check $T CYP2C19 reason "mean depth 0.0x is under 10.0x; 0.0% of the gene has 10 or more reads, under 90%"
check $T VKORC1 callable no
check $T VKORC1 reason "50.0% of the gene has 10 or more reads, under 90%"
check $T CYP2C9 callable no
check $T CYP2C9 reason "mean depth 8.0x is under 10.0x"
check $T CYP2C9 fraction_at_min_depth 0.9276
# CYP2D6 *5/*5 (no reads over the gene by definition) is StarPhase's own read-based call: not gated
check $T CYP2D6 callable not_gated
check $T CYP2D6 mean_depth .
check $T HLA-DRB3 callable not_gated
check $T HLA-DRB3 reason "alternate locus only"
[ "$(head -1 $T)" = "$(printf 'gene\tchrom\tstart\tend\tlength_bp\tmean_depth\tfraction_at_min_depth\tmin_mean_depth\tmin_depth\tmin_fraction\tcallable\treason')" ] \
    && echo "ok   WGS header unchanged (12 columns)" || { echo "FAIL WGS header"; head -1 $T; fail=1; }
grep -q 'not callable (low coverage): CYP2C19, CYP2C9, VKORC1' err.txt && echo "ok   stderr names the genes" || { echo "FAIL stderr"; cat err.txt; fail=1; }

# --assay capture (basis panel_targets): each gene judged over the panel targets inside it.
# NAT2: two targets, 500 bp at 40x (all >= 10x) and 500 bp at 6x (none) -> mean 23x, 50% -> no
# CYP2C19: one 1000 bp target at 30x, 950 bp >= 10x -> yes (the whole gene had 0x in WGS terms)
# CYP2C9: no panel target -> no, not on the panel
# VKORC1: one 200 bp target at 12x, 180 bp >= 10x (exactly 90%) -> yes
printf 'chr8\t18391281\t18391781\tNAT2\nchr8\t18400000\t18400500\tNAT2\nchr10\t94800000\t94801000\tCYP2C19\nchr16\t31092000\t31092200\tVKORC1\n' > panel.bed
printf 'chr8\t18391281\t18391781\tNAT2\t40.00\nchr8\t18400000\t18400500\tNAT2\t6.00\nchr10\t94800000\t94801000\tCYP2C19\t30.00\nchr16\t31092000\t31092200\tVKORC1\t12.00\n' | gzip > p.regions.bed.gz
{ printf '#chrom\tstart\tend\tregion\t10X\n'; printf 'chr8\t18391281\t18391781\tNAT2\t500\nchr8\t18400000\t18400500\tNAT2\t0\nchr10\t94800000\t94801000\tCYP2C19\t950\nchr16\t31092000\t31092200\tVKORC1\t180\n'; } | gzip > p.thresholds.bed.gz
python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" "$HERE/not_gated.tsv" p.regions.bed.gz p.thresholds.bed.gz P 10 10 0.9 panel_targets panel.bed 2> errP.txt \
    || { echo "FAIL capture run"; cat errP.txt; fail=1; }
P=P.pgx_coverage.tsv
[ "$(head -1 $P | tr '\t' '\n' | tail -3 | tr '\n' ' ')" = "coverage_basis panel_targets panel_target_bp " ] \
    && echo "ok   capture header adds coverage_basis, panel_targets, panel_target_bp" || { echo "FAIL capture header"; head -1 $P; fail=1; }
check $P NAT2 callable no
check $P NAT2 mean_depth 23.00
check $P NAT2 fraction_at_min_depth 0.5000
check $P NAT2 panel_targets 2
check $P NAT2 panel_target_bp 1000
check $P NAT2 length_bp 9937
check $P NAT2 coverage_basis "panel targets in the gene"
check $P NAT2 reason "50.0% of the panel target bases in the gene have 10 or more reads, under 90%"
check $P CYP2C19 callable yes
check $P CYP2C19 mean_depth 30.00
check $P CYP2C19 fraction_at_min_depth 0.9500
check $P CYP2C9 callable no
check $P CYP2C9 mean_depth .
check $P CYP2C9 panel_targets 0
check $P CYP2C9 reason "not on the panel: no panel target in this gene"
check $P VKORC1 callable yes
check $P VKORC1 fraction_at_min_depth 0.9000
check $P CYP2D6 callable not_gated
check $P CYP2D6 panel_targets .
# a mean under the threshold over the targets names the panel targets
printf 'chr16\t31092000\t31092200\tVKORC1\t9.00\n' > lowmean.tmp
zcat < p.regions.bed.gz | grep -v VKORC1 | cat - lowmean.tmp | gzip > q.regions.bed.gz
python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" "$HERE/not_gated.tsv" q.regions.bed.gz p.thresholds.bed.gz Q 10 10 0.9 panel_targets panel.bed 2> /dev/null
check Q.pgx_coverage.tsv VKORC1 reason "mean depth over the panel targets 9.0x is under 10.0x"
# panel_targets without the panel BED, or an unknown basis, fails
if python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" "$HERE/not_gated.tsv" p.regions.bed.gz p.thresholds.bed.gz R 10 10 0.9 panel_targets "" 2> errR.txt; then
    echo "FAIL: panel_targets without a BED passed"; fail=1
else
    grep -q 'basis panel_targets needs the panel regions BED' errR.txt && echo "ok   panel basis needs the BED" || { echo "FAIL message"; cat errR.txt; fail=1; }
fi
if python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" "$HERE/not_gated.tsv" p.regions.bed.gz p.thresholds.bed.gz R 10 10 0.9 exome panel.bed 2> errR2.txt; then
    echo "FAIL: unknown basis passed"; fail=1
else
    grep -q 'basis must be one of whole_gene, panel_targets' errR2.txt && echo "ok   unknown basis fails" || { echo "FAIL message"; cat errR2.txt; fail=1; }
fi

# a StarPhase gene with no region and no reason fails (exit 1)
printf '#gene\treason\n' > empty.tsv
if python3 "$SCRIPT" "$HERE/starphase.json" "$HERE/genes.bed" empty.tsv "$HERE/s.regions.bed.gz" "$HERE/s.thresholds.bed.gz" S2 10 10 0.9 2> err2.txt; then
    echo "FAIL: unknown gene passed"; fail=1
else
    grep -q 'without a gate region or a not-gated reason: CYP2D6, HLA-DRB3' err2.txt && echo "ok   unknown gene fails" || { echo "FAIL message"; cat err2.txt; fail=1; }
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

# the shipped assets never gate the read-typed genes (CYP2D6, HLA): StarPhase calls the CYP2D6 *5
# deletion from the reads, so a *5/*5 or *4/*5 Poor Metabolizer has no or half depth over CYP2D6
if cut -f4 "$ASSETS/starphase_genes.hg38.bed" | grep -E '^(CYP2D6|HLA-)'; then
    echo "FAIL: CYP2D6 / HLA in the gated BED"; fail=1
else
    echo "ok   CYP2D6 / HLA not in the gated BED"
fi
for dip in '*5/*5' '*4/*5'; do
    # every gated gene at 30x; mosdepth has no CYP2D6 row at all (not measured), whatever its depth
    awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,"30.00"}' "$ASSETS/starphase_genes.hg38.bed" | gzip > a.regions.bed.gz
    { printf '#chrom\tstart\tend\tregion\t10X\n'; awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,$3-$2}' "$ASSETS/starphase_genes.hg38.bed"; } | gzip > a.thresholds.bed.gz
    python3 - "$ASSETS" "$dip" > a.json <<'PY'
import json, sys
genes = [l.split()[3] for l in open(sys.argv[1] + "/starphase_genes.hg38.bed") if l.strip()]
genes += [l.split()[0] for l in open(sys.argv[1] + "/starphase_genes_not_gated.tsv") if l.strip() and not l.startswith("#")]
details = {g: {"diplotypes": [{"diplotype": "*1/*1"}]} for g in genes}
details["CYP2D6"] = {"diplotypes": [{"diplotype": sys.argv[2]}]}
print(json.dumps({"pbstarphase_version": "2.3.0", "gene_details": details}))
PY
    python3 "$SCRIPT" a.json "$ASSETS/starphase_genes.hg38.bed" "$ASSETS/starphase_genes_not_gated.tsv" a.regions.bed.gz a.thresholds.bed.gz A 10 10 0.9 2> errA.txt \
        || { echo "FAIL shipped assets run ($dip)"; cat errA.txt; fail=1; }
    check A.pgx_coverage.tsv CYP2D6 callable not_gated
    check A.pgx_coverage.tsv HLA-B callable not_gated
    [ "$(awk -F'\t' '$11=="no"' A.pgx_coverage.tsv | wc -l | tr -d ' ')" = 0 ] && echo "ok   $dip: no gene not callable" || { echo "FAIL $dip: a gene not callable"; fail=1; }
done

exit $fail
