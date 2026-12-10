#!/bin/bash
# Failure-model scenarios (pacbio_build/design/FAILURE_MODEL.md 3.1): one stub run per class.
# Branch failures must exit 0 with the expected branch_status.tsv rows; a core failure must
# exit non-zero. A failed row names the task that failed (pacvar 86ddcd0); ok / blocked rows
# name the branch's summary step. Usage: run_fail_matrix.sh <pacvar_dir> [scenario ...]
set -uo pipefail
RIG="$(cd "$(dirname "$0")" && pwd)"; P="$1"; shift
DB="$RIG/in/pbstarphase_stub_db.json.gz"
fail=0
row() { # tag branch step status [blocked_by]
  local f="$RIG/runs/$1/out/pipeline_info/S1.branch_status.tsv"
  local want="$2	$3	$4	${5:-}"
  if [ -f "$f" ] && cut -f1-4 "$f" | grep -qxF "$want"; then echo "  ok   $want"; else echo "  FAIL missing row [$want] in $f"; fail=1; fi
}
run() { # tag fake_fail expected_exit [starphase_db [extra args]]
  local tag="fm-$1"; rm -rf "$RIG/runs/$tag"
  FAKE_FAIL="$2" "$RIG/run_stub.sh" "$P" "$tag" --starphase_db "${4:-$DB}" "${@:5}" > /dev/null 2>&1; local rc=$?
  if { [ "$3" = 0 ] && [ $rc = 0 ]; } || { [ "$3" != 0 ] && [ $rc != 0 ]; }; then echo "$tag: exit $rc ok"; else echo "$tag: exit $rc, expected $3"; fail=1; fi
}
SC="${*:-deepvariant sawfish hiphase methbat trgt mitorsaw multiqc config hificnv nosv pgxgate pgxdepth core}"
for s in $SC; do case $s in
  deepvariant) run $s DEEPVARIANT_RUNDEEPVARIANT 0
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT failed; row fm-$s sv SAWFISH_JOINTCALL blocked snv
    row fm-$s phasing HIPHASE blocked snv; row fm-$s methylation METHBAT_PILEUP blocked phasing
    row fm-$s repeats TRGT_DISEASE_SUMMARY blocked phasing; row fm-$s pgx PBSTARPHASE_DIPLOTYPE blocked phasing,sv
    row fm-$s mito MITORSAW_HAPLOTYPE ok; row fm-$s paralogs PARAPHASE ok; row fm-$s kivvi_kiv2 KIVVI_KIV2 ok ;;
  sawfish) run $s SAWFISH_DISCOVER 0
    row fm-$s sv SAWFISH_DISCOVER failed; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok
    row fm-$s phasing HIPHASE ok; row fm-$s methylation METHBAT_PILEUP ok; row fm-$s repeats TRGT_DISEASE_SUMMARY ok
    row fm-$s pgx PBSTARPHASE_DIPLOTYPE blocked sv; row fm-$s pgx_pharmcat PHARMCAT blocked pgx
    grep -q "co_phased_sv=false" "$RIG/runs/fm-$s/out/pipeline_info/S1.branch_status.tsv" && echo "  ok   co_phased_sv=false" || { echo "  FAIL co_phased_sv"; fail=1; } ;;
  hiphase) run $s HIPHASE 0
    row fm-$s phasing HIPHASE failed; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s sv SAWFISH_JOINTCALL ok
    row fm-$s methylation METHBAT_PILEUP blocked phasing; row fm-$s repeats TRGT_DISEASE_SUMMARY blocked phasing
    row fm-$s pgx PBSTARPHASE_DIPLOTYPE blocked phasing ;;
  methbat) run $s METHBAT_PILEUP 0
    row fm-$s methylation METHBAT_PILEUP failed; row fm-$s methylation_profile METHBAT_PROFILE blocked methylation
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s sv SAWFISH_JOINTCALL ok; row fm-$s repeats TRGT_DISEASE_SUMMARY ok ;;
  trgt) run $s TRGT_DROPOUTS 0
    row fm-$s repeats TRGT_DROPOUTS failed; row fm-$s repeats_plots TRGT_PLOT blocked repeats
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s methylation METHBAT_PILEUP ok; row fm-$s pgx PBSTARPHASE_DIPLOTYPE ok ;;
  mitorsaw) run $s MITORSAW_HAPLOTYPE 0
    row fm-$s mito MITORSAW_HAPLOTYPE failed; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok ;;
  multiqc) run $s MULTIQC 0
    row fm-$s qc MULTIQC failed; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok ;;
  config) run $s '' 0 /nonexistent/pbstarphase.json.gz --trgt_catalog /nonexistent/catalog.bed.gz
    row fm-$s repeats TRGT_GENOTYPE failed; row fm-$s repeats_plots TRGT_PLOT blocked repeats
    row fm-$s pgx PBSTARPHASE_DIPLOTYPE failed; row fm-$s pgx_pharmcat PHARMCAT blocked pgx
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s methylation METHBAT_PILEUP ok ;;
  hificnv) run $s HIFICNV 0 '' --skip_hificnv false
    row fm-$s hificnv HIFICNV failed; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s sv SAWFISH_JOINTCALL ok ;;
  nosv) run $s '' 0 '' --skip_sv true
    # O-F3: no sawfish SV calls -> StarPhase does not run, pgx blocked by sv (never ok)
    row fm-$s sv SAWFISH_JOINTCALL not_requested; row fm-$s pgx PBSTARPHASE_DIPLOTYPE blocked sv
    row fm-$s pgx_pharmcat PHARMCAT blocked pgx; row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok
    row fm-$s phasing HIPHASE ok ;;
  pgxgate) run $s PGX_COVERAGE_GATE 0
    # the PGx coverage gate is part of pgx: no gate file -> pgx failed, PharmCAT blocked
    row fm-$s pgx PGX_COVERAGE_GATE failed; row fm-$s pgx_pharmcat PHARMCAT blocked pgx
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s phasing HIPHASE ok ;;
  pgxdepth) run $s MOSDEPTH_PGX 0
    # mosdepth over the PGx genes is a pgx step, not the core MOSDEPTH
    row fm-$s pgx MOSDEPTH_PGX failed; row fm-$s pgx_pharmcat PHARMCAT blocked pgx
    row fm-$s snv DEEPVARIANT_RUNDEEPVARIANT ok; row fm-$s repeats TRGT_DISEASE_SUMMARY ok ;;
  core) run $s MOSDEPTH 1
    # a core failure still writes branch_status.tsv (the core row only) and core_failure.tsv
    row fm-$s alignment MOSDEPTH failed
    f="$RIG/runs/fm-$s/out/pipeline_info/core_failure.tsv"
    if [ -f "$f" ] && cut -f1-3,5 "$f" | grep -qxF "alignment	MOSDEPTH	failed	1" && cut -f6 "$f" | grep -qE '^[0-9a-f]{2}/[0-9a-f]{6}$'; then echo "  ok   core_failure.tsv"; else echo "  FAIL core_failure.tsv"; fail=1; fi ;;
esac; done
[ $fail = 0 ] && echo "ALL SCENARIOS PASS" || echo "SCENARIO FAILURES"
exit $fail
