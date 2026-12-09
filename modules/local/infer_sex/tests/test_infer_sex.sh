#!/usr/bin/env bash
# Unit test for templates/infer_sex.py on hand-made mosdepth summaries.
# Run: bash modules/local/infer_sex/tests/test_infer_sex.sh   (needs python3 only)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="$(dirname "$HERE")/templates/infer_sex.py"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
cd "$OUT"
fail=0
field() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $(h[c])}' "$1"; }
check() { # file column expected
    local got; got=$(field "$1" "$2")
    if [ "$got" != "$3" ]; then echo "FAIL $1 $2: want '$3' got '$got'"; fail=1; else echo "ok   $1 $2 = '$got'"; fi
}

if grep -n '\\' "$SCRIPT"; then echo "FAIL: backslash in template"; fail=1; fi
if grep -n '\$' "$SCRIPT" | grep -v '"\${summary}", "\${meta.id}", "\${prefix}", "\${threshold}", "\${given_karyotype}", "\${given_sex}"' | grep -v 'write_versions("\${task.process}")'; then
    echo "FAIL: dollar sign outside the placeholder line"; fail=1
fi

# male, inferred (rendered as Nextflow would, no argv)
sed -e "s#\${summary}#$HERE/male.mosdepth.summary.txt#" -e "s#\${meta.id}#M1#" -e "s#\${prefix}#M1#" \
    -e "s#\${threshold}#0.1#" -e "s#\${given_karyotype}##" -e "s#\${given_sex}##" -e "s#\${task.process}#INFER_SEX#" "$SCRIPT" > rendered.py
python3 rendered.py
grep -q '^"INFER_SEX":' versions.yml && echo "ok   versions.yml" || { echo "FAIL versions.yml"; fail=1; }
check M1.sex.tsv inferred_sex MALE
check M1.sex.tsv karyotype XY
check M1.sex.tsv source inferred
check M1.sex.tsv chrY_autosome_ratio 0.4667
[ "$(cat karyotype.txt)" = XY ] && echo "ok   karyotype.txt XY" || { echo "FAIL karyotype.txt"; fail=1; }

# female, inferred (chrY 0.6 / 30 = 0.02, below 0.1)
python3 "$SCRIPT" "$HERE/female.mosdepth.summary.txt" F1 F1 0.1
check F1.sex.tsv inferred_sex FEMALE
check F1.sex.tsv karyotype XX
[ "$(cat karyotype.txt)" = XX ] && echo "ok   karyotype.txt XX" || { echo "FAIL karyotype.txt"; fail=1; }

# samplesheet sex overrides, mismatch reported
python3 "$SCRIPT" "$HERE/female.mosdepth.summary.txt" F2 F2 0.1 "" male
check F2.sex.tsv karyotype XY
check F2.sex.tsv source samplesheet_sex
check F2.sex.tsv samplesheet_inferred_mismatch yes

# samplesheet karyotype wins over sex
python3 "$SCRIPT" "$HERE/male.mosdepth.summary.txt" M2 M2 0.1 XX male
check M2.sex.tsv karyotype XX
check M2.sex.tsv source samplesheet_karyotype

# empty summary: undetermined, XX default
: > empty.txt
python3 "$SCRIPT" empty.txt E1 E1 0.1 2> err.txt
check E1.sex.tsv inferred_sex undetermined
check E1.sex.tsv karyotype XX
check E1.sex.tsv source default_xx_undetermined
python3 -c "import json; d=json.load(open('M1.sex.json')); assert d['karyotype']=='XY'" && echo "ok   json"

[ "$fail" -eq 0 ] && echo "PASS" || { echo "FAILED"; exit 1; }
