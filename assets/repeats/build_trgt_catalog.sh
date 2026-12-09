#!/usr/bin/env bash
#
# Lidya: build the genome-wide TRGT catalog the PacBio way (adotto_strchive_20250827 recipe,
# PacBio HiFi-human-WGS-WDL v4.1.0) but with STRchive v2.29.1, so every disease locus of
# assets/repeats/disease_loci_thresholds.hg38.tsv is in the catalog under its own TRID.
#
#   assets/repeats/build_trgt_catalog.sh <out_dir>
#
# Writes into <out_dir>:
#   inputs/adotto_repeats.hg38.bed.gz                    Adotto (Zenodo 8329210), sha256 checked
#   inputs/STRchive-disease-loci.hg38.TRGT.bed           STRchive v2.29.1, sha256 checked
#   adotto_strchive_v2.29.1.hg38.bed.gz                  ;INCLUDE_FAIL_READS kept (as PacBio ships)
#   adotto_strchive_v2.29.1.nofail.hg38.bed.gz           tag stripped: pass this as --trgt_catalog
#   adotto_strchive_v2.29.1.hg38.overlapping_adotto_loci.tsv  Adotto loci overlapping a STRchive locus (kept)
#   adotto_strchive_v2.29.1.hg38.manifest.json           inputs, versions, checksums, counts
#
# Only difference from PacBio's file (see build_trgt_catalog.py): STRchive v2.29.1 (82 loci)
# instead of v2.4.4 (73). Adotto loci that overlap a STRchive locus are kept, as PacBio does.
# The three loci PacBio tags ;INCLUDE_FAIL_READS (CANVAS_RFC1,
# FRDA_FXN, SCA27B_FGF14) are tagged the same way; the WDL strips the tag before the main
# TRGT run (the fail-reads rescue is optional and pacvar does not run it), so the nofail file
# is the one TRGT reads.
#
# Needs: curl, python3 (3.6+), bgzip (htslib), sha256sum or shasum. Downloads ~18 MB.
# Writes nothing outside <out_dir>; uploads nothing.

set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"

ADOTTO_URL="https://zenodo.org/records/8329210/files/adotto_repeats.hg38.bed.gz?download=1"
ADOTTO_FILE="adotto_repeats.hg38.bed.gz"
ADOTTO_SHA256="c9deb43b5e80b7b50e42df4b5a23a06dc8c79d5309f04cb75b0307e4c16652c3"   # md5 9cfe0da4028cf7f7502162ee090199e4 (Zenodo)
ADOTTO_VERSION="Zenodo 8329210 v0.0.2 (2023-05-30), CC-BY-4.0"

STRCHIVE_COMMIT="fc170ec35586a8d9a75ff5147a8adcc62b96ae15"   # tag v2.29.1
STRCHIVE_URL="https://raw.githubusercontent.com/dashnowlab/STRchive/${STRCHIVE_COMMIT}/data/catalogs/STRchive-disease-loci.hg38.TRGT.bed"
STRCHIVE_FILE="STRchive-disease-loci.hg38.TRGT.bed"
STRCHIVE_SHA256="723b51ae9ec013dc6cc29bdadea6821a49dd1cde02bea1e1ab74becbedef9077"
STRCHIVE_VERSION="v2.29.1 (2026-11-30, commit ${STRCHIVE_COMMIT}), CC-BY-4.0"

THRESHOLDS="${HERE}/disease_loci_thresholds.hg38.tsv"
NAME="adotto_strchive_v2.29.1"

OUT_DIR="${1:?usage: build_trgt_catalog.sh <out_dir>}"
IN_DIR="${OUT_DIR}/inputs"

sha256() {
    if command -v sha256sum > /dev/null 2>&1; then
        sha256sum "$1" | cut -d ' ' -f 1
    else
        shasum -a 256 "$1" | cut -d ' ' -f 1
    fi
}

fetch() { # url file sha256
    local url="$1" dest="${IN_DIR}/$2" want="$3" got
    if [ -s "${dest}" ] && [ "$(sha256 "${dest}")" = "${want}" ]; then
        echo "ok   ${dest} (already downloaded)"
        return
    fi
    curl -fsSL --retry 3 -o "${dest}.part" "${url}"
    got="$(sha256 "${dest}.part")"
    if [ "${got}" != "${want}" ]; then
        rm -f "${dest}.part"
        echo "sha256 mismatch for ${url}: got ${got}, want ${want}" >&2
        exit 1
    fi
    mv "${dest}.part" "${dest}"
    echo "ok   ${dest} sha256 ${want}"
}

for tool in curl python3 bgzip; do
    command -v "${tool}" > /dev/null 2>&1 || { echo "${tool} not found" >&2; exit 1; }
done
mkdir -p "${IN_DIR}"

fetch "${ADOTTO_URL}" "${ADOTTO_FILE}" "${ADOTTO_SHA256}"
fetch "${STRCHIVE_URL}" "${STRCHIVE_FILE}" "${STRCHIVE_SHA256}"

# the shipped 82-locus catalog must be the same STRchive file
if [ "$(sha256 "${HERE}/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed")" != "${STRCHIVE_SHA256}" ]; then
    echo "assets/repeats/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed is not STRchive v2.29.1" >&2
    exit 1
fi

# -I: do not import anything from the current directory or the download folder
python3 -I "${HERE}/build_trgt_catalog.py" \
    --adotto "${IN_DIR}/${ADOTTO_FILE}" \
    --strchive "${IN_DIR}/${STRCHIVE_FILE}" \
    --thresholds "${THRESHOLDS}" \
    --out-dir "${OUT_DIR}" --name "${NAME}" \
    --input-info "adotto_url=${ADOTTO_URL}" "adotto_version=${ADOTTO_VERSION}" \
                 "strchive_url=${STRCHIVE_URL}" "strchive_version=${STRCHIVE_VERSION}" \
                 "builder=pacvar assets/repeats/build_trgt_catalog.sh"

echo "ok   ${OUT_DIR}/${NAME}.nofail.hg38.bed.gz sha256 $(sha256 "${OUT_DIR}/${NAME}.nofail.hg38.bed.gz")"
echo "pass it as --trgt_catalog (stage it on the reference volume: docs/usage.md)"
