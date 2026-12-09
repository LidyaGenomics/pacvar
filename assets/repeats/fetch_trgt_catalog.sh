#!/usr/bin/env bash
#
# Lidya: fetch PacBio's genome-wide TRGT catalog (PacBio HiFi-human-WGS-WDL v4.1.0 default; pacvar
# builds its own with STRchive v2.29.1 instead: build_trgt_catalog.sh),
# check it and write the copy pacvar uses (--trgt_catalog).
#
#   assets/repeats/fetch_trgt_catalog.sh <out_dir>
#
# Writes into <out_dir>:
#   adotto_strchive_20250827.hg38.bed.gz         as distributed (sha256 checked)
#   adotto_strchive_20250827.nofail.hg38.bed.gz  ;INCLUDE_FAIL_READS stripped, bgzipped:
#                                                pass this one as --trgt_catalog
#
# The catalog (937,195 loci: Adotto + STRchive v2.4.4, 18.6 MB) is only distributed inside the
# 3.16 GB reference bundle hifi-wdl-resources-v4.0.0-GRCh38.tar (Zenodo record 21517827,
# doi:10.5281/zenodo.21517827, CC-BY-4.0). The script reads only its 18.6 MB member with an
# HTTP range request (offset and size below, read from the tar headers on 2026-12-09); if the
# server ignores ranges it streams the tar and extracts the member instead.
#
# The WDL strips the ;INCLUDE_FAIL_READS tag (CANVAS_RFC1, FRDA_FXN, SCA27B_FGF14) before the
# main TRGT run: the tag only asks for a fail-reads rescue, which pacvar does not run yet.
#
# Needs: curl, sha256sum or shasum, gzip, bgzip (htslib).

set -euo pipefail

URL="https://zenodo.org/records/21517827/files/hifi-wdl-resources-v4.0.0-GRCh38.tar?download=1"
MEMBER="hifi-wdl-resources-v4.0.0-GRCh38/GRCh38/trgt/adotto_strchive_20250827.hg38.bed.gz"
OFFSET=3145375232
SIZE=18572456
SHA256="e10bb3ba113749d08467ebfd6f2eb69a93c4b8187652c30121416deaeb37d56e"
LOCI=937195

OUT_DIR="${1:?usage: fetch_trgt_catalog.sh <out_dir>}"
RAW="${OUT_DIR}/adotto_strchive_20250827.hg38.bed.gz"
NOFAIL="${OUT_DIR}/adotto_strchive_20250827.nofail.hg38.bed.gz"

sha256() {
    if command -v sha256sum > /dev/null 2>&1; then
        sha256sum "$1" | cut -d ' ' -f 1
    else
        shasum -a 256 "$1" | cut -d ' ' -f 1
    fi
}

command -v bgzip > /dev/null 2>&1 || { echo "bgzip (htslib) not found" >&2; exit 1; }
mkdir -p "${OUT_DIR}"

if [ -s "${RAW}" ] && [ "$(sha256 "${RAW}")" = "${SHA256}" ]; then
    echo "already downloaded: ${RAW}"
else
    tmp="${RAW}.part"
    echo "downloading ${SIZE} bytes (HTTP range) from ${URL}"
    curl -fsSL --retry 3 -r "${OFFSET}-$((OFFSET + SIZE - 1))" -o "${tmp}" "${URL}" || true
    if [ ! -s "${tmp}" ] || [ "$(wc -c < "${tmp}" | tr -d ' ')" != "${SIZE}" ] || [ "$(sha256 "${tmp}")" != "${SHA256}" ]; then
        echo "range request did not give the member; streaming the 3.16 GB tar instead"
        curl -fsSL --retry 3 "${URL}" | tar -xOf - "${MEMBER}" > "${tmp}"
    fi
    got="$(sha256 "${tmp}")"
    if [ "${got}" != "${SHA256}" ]; then
        rm -f "${tmp}"
        echo "sha256 mismatch: got ${got}, want ${SHA256}" >&2
        exit 1
    fi
    mv "${tmp}" "${RAW}"
fi
echo "ok   ${RAW} sha256 ${SHA256}"

# strip the tag (only on the lines that have it), keep sort order, bgzip
gzip -dc "${RAW}" | sed 's/;INCLUDE_FAIL_READS$//' | bgzip -c > "${NOFAIL}.part"
mv "${NOFAIL}.part" "${NOFAIL}"

loci="$(gzip -dc "${NOFAIL}" | grep -vc '^#' || true)"
tagged="$(gzip -dc "${NOFAIL}" | grep -c 'INCLUDE_FAIL_READS' || true)"
dups="$(gzip -dc "${NOFAIL}" | awk -F '\t' '{ split($4, f, ";"); print f[1] }' | sort | uniq -d | wc -l | tr -d ' ')"
[ "${loci}" = "${LOCI}" ] || { echo "expected ${LOCI} loci, found ${loci}" >&2; exit 1; }
[ "${tagged}" = "0" ] || { echo "${tagged} lines still carry INCLUDE_FAIL_READS" >&2; exit 1; }
[ "${dups}" = "0" ] || { echo "${dups} duplicate TRIDs" >&2; exit 1; }
echo "ok   ${NOFAIL}: ${loci} loci, no INCLUDE_FAIL_READS, no duplicate TRIDs, sha256 $(sha256 "${NOFAIL}")"
echo "pass it as --trgt_catalog ${NOFAIL}"
