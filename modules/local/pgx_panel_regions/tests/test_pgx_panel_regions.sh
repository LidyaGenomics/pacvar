#!/usr/bin/env bash
# Unit test for templates/pgx_panel_regions.py.
# Run: bash modules/local/pgx_panel_regions/tests/test_pgx_panel_regions.sh   (needs python3 only)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="$(dirname "$HERE")/templates/pgx_panel_regions.py"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
cd "$OUT"
fail=0
if grep -n '\\' "$SCRIPT"; then echo "FAIL: backslash in template"; fail=1; fi
if grep -n '\$' "$SCRIPT" | grep -v 'write_versions("\${task.process}")' | grep -v '"\${genes}", "\${targets}"'; then
    echo "FAIL: dollar sign outside the placeholder lines"; fail=1
fi
printf 'chr1\t1000\t2000\tGENEA\nchr1\t5000\t6000\tGENEB\nchr2\t100\t200\tGENEC\n' > genes.bed
# a target straddling GENEA's start, one inside GENEA, one spanning all of GENEB, one off-gene
printf 'chr1\t900\t1100\tt1\nchr1\t1500\t1600\tt2\nchr1\t4000\t7000\tt3\nchr3\t1\t50\tt4\n' > targets.bed
sed -e "s#\${genes}#genes.bed#" -e "s#\${targets}#targets.bed#" -e "s#\${task.process}#PGX_PANEL_REGIONS#" "$SCRIPT" > rendered.py
python3 rendered.py
want=$(printf 'chr1\t1000\t1100\tGENEA\nchr1\t1500\t1600\tGENEA\nchr1\t5000\t6000\tGENEB\n')
[ "$(cat pgx_panel_regions.bed)" = "$want" ] && echo "ok   targets clipped to genes; GENEC (no target) has no row" || { echo "FAIL regions"; cat pgx_panel_regions.bed; fail=1; }
grep -q '^"PGX_PANEL_REGIONS":' versions.yml && echo "ok   versions.yml" || { echo "FAIL versions.yml"; fail=1; }
rm pgx_panel_regions.bed
printf 'chr3\t1\t50\tt4\n' > off.bed
if python3 "$SCRIPT" genes.bed off.bed 2> err.txt; then echo "FAIL: no overlap passed"; fail=1
else grep -q 'no panel target overlaps any pb-StarPhase gene' err.txt && echo "ok   no overlap fails" || { echo "FAIL message"; cat err.txt; fail=1; }; fi
[ ! -e pgx_panel_regions.bed ] && echo "ok   no BED on failure" || { echo "FAIL BED written"; fail=1; }
exit $fail
