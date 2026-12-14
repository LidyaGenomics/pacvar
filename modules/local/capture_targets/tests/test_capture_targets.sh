#!/usr/bin/env bash
# Unit test for templates/capture_targets.py (and the Nextflow template rules for it).
# Run: bash modules/local/capture_targets/tests/test_capture_targets.sh   (needs python3 only)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="$(dirname "$HERE")/templates/capture_targets.py"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
cd "$OUT"
fail=0
ok() { echo "ok   $1"; }
bad() { echo "FAIL $1"; fail=1; }

# Nextflow template rules: no backslash, no dollar sign outside the placeholder lines
if grep -n '\\' "$SCRIPT"; then bad "backslash in template"; fi
if grep -n '\$' "$SCRIPT" | grep -v 'write_versions("\${task.process}")' | grep -v 'run("\${bed}", "\${fai}", int("\${padding}"))'; then
    bad "dollar sign outside the placeholder lines"
fi

printf 'chr1\t1000\nchr2\t500\nchrUn_KI270302v1\t100\nchrX\t800\n' > ref.fai

# rendered as Nextflow would (no argv): merge, names, padding clipped to the contig ends
printf 'track name=x\n# comment\nchr1\t100\t200\tA\nchr1\t150\t300\tB\nchr1\t300\t400\tC\nchr2\t5\t10\nchrX\t700\t790\tG\n' > good.bed
sed -e "s#\${bed}#good.bed#" -e "s#\${fai}#ref.fai#" -e "s#\${padding}#50#" -e "s#\${task.process}#CAPTURE_TARGETS#" "$SCRIPT" > rendered.py
python3 rendered.py
[ "$(cat targets.bed)" = "$(printf 'chr1\t100\t400\tA,B,C\nchr2\t5\t10\tchr2:5-10\nchrX\t700\t790\tG')" ] && ok "targets.bed merged" || { bad "targets.bed"; cat targets.bed; }
[ "$(cat targets.padded.bed)" = "$(printf 'chr1\t50\t450\nchr2\t0\t60\nchrX\t650\t800')" ] && ok "targets.padded.bed padded and clipped" || { bad "targets.padded.bed"; cat targets.padded.bed; }
grep -q "target_bases	395" targets.summary.tsv && ok "summary target_bases" || bad "summary"
[ -s versions.yml ] && ok "versions.yml" || bad "versions.yml"

# every problem is an error, nothing is dropped
printf 'chr1\t10\t5\nchrUn_KI270302v1\t1\t10\nchr1\t1\t1001\nchr9\t1\t2\nchr1\tx\t3\nchr2\n' > bad.bed
if python3 "$SCRIPT" bad.bed ref.fai 50 2> err.txt; then bad "bad BED accepted"; else
    for want in "line 1: start" "line 2: contig chrUn_KI270302v1 is not a primary" "line 3: end 1001 is past" "line 4: contig chr9 is not in the reference" "line 5: start / end are not integers" "line 6: fewer than 3"; do
        grep -q "$want" err.txt && ok "error: $want" || bad "missing error: $want"
    done
fi
printf '# only a header\n' > empty.bed
if python3 "$SCRIPT" empty.bed ref.fai 50 2> err.txt; then bad "empty BED accepted"; else grep -q "no target intervals" err.txt && ok "empty BED refused" || bad "empty BED message"; fi
if python3 "$SCRIPT" good.bed ref.fai -1 2> err.txt; then bad "negative padding accepted"; else ok "negative padding refused"; fi

exit $fail
