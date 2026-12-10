#!/bin/bash
# Usage: run_stub.sh <pacvar_dir> <tag> [extra nextflow args...]
# Stub run of pacvar WGS workflow with fake tool binaries. Exit code = nextflow exit code.
set -uo pipefail
RIG="$(cd "$(dirname "$0")" && pwd)"
P="$1"; TAG="$2"; shift 2
export NXF_HOME="$RIG/home" NXF_VER=25.10.4 PATH="$RIG/fakebin:$PATH"
W="$RIG/runs/$TAG"; mkdir -p "$W"; cd "$W"
printf 'sample,bam\nS1,%s\n' "$RIG/in/s1.bam" > "$W/samplesheet.csv"
"$RIG/nextflow" run "$P" -stub -c "$RIG/stub.config" \
  --input "$W/samplesheet.csv" --fasta "$RIG/in/ref.fa" --fasta_fai "$RIG/in/ref.fa.fai" \
  --expected_cn "$P/assets/sawfish/expected_cn/expected_cn.hg38.XY.bed" \
  --cnv_excluded_regions "$P/assets/sawfish/cnv_excluded_regions/annotation_and_common_cnv.hg38.bed.gz" \
  --skip_fiberseq true --skip_m6A_predict true --outdir "$W/out" \
  --workflow wgs --skip_demultiplexing true --igenomes_ignore true --skip_ensemblvep true -w "$W/work" "$@" > "$W/log.txt" 2>&1
rc=$?; tail -25 "$W/log.txt"; echo "exit=$rc out=$W/out"; exit $rc
