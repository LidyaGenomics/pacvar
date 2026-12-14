#!/bin/bash
# Mirror PacVar pipeline images to Huawei SWR (Lidya fork).
# Uses crane for reliable registry-to-registry copy (no Docker daemon quirks).
#
# Prerequisites:
#   docker login swr.tr-west-1.myhuaweicloud.com -u <org>@<ak> -p <login_key>
#   (crane reads credentials from ~/.docker/config.json)
#
# Usage:
#   bash mirror_images_to_swr.sh
#
# The target name is the last path element of the source image with the same tag;
# the k8s profile in nextflow.config references exactly these names. When a module's
# container changes, update both lists.

set -euo pipefail

SWR_REGISTRY="swr.tr-west-1.myhuaweicloud.com/lidyagenomics"

# Install crane if not present
if ! command -v crane &>/dev/null; then
    echo "Installing crane..."
    curl -sL "https://github.com/google/go-containerregistry/releases/latest/download/go-containerregistry_Linux_x86_64.tar.gz" | tar -xz -C /tmp crane
    CRANE="/tmp/crane"
else
    CRANE="crane"
fi

# All container images used by pacvar 1.2.0 + the Lidya QC modules.
# Images for steps that are off by default (VEP, Fiber-seq, GATK, HiFiCNV, LIMA,
# pbmerge) are mirrored too, so turning them on never fails on an image pull.
IMAGES=(
    # alignment, sorting
    "quay.io/biocontainers/pbmm2:26.2.99--h9ee0642_0"
    "community.wave.seqera.io/library/htslib_samtools:1.23.1--5b6bb4ede7e612e5"
    "quay.io/biocontainers/lima:2.12.0--h9ee0642_1"
    "quay.io/biocontainers/pbtk:3.1.1--h9ee0642_0"
    # --assay capture (hybrid capture): PCR duplicate marking
    "quay.io/biocontainers/pbmarkdup:1.2.0--h9ee0642_0"
    # small variants
    "docker.io/google/deepvariant:1.10.0"
    "community.wave.seqera.io/library/gatk4_gcnvkernel:edb12e4f0bf02cd3"
    # structural variants and copy number
    "community.wave.seqera.io/library/sawfish:2.3.1--1e964dca544b9188"
    "community.wave.seqera.io/library/pbsv:2.11.0--c85e7f17330a07c9"
    "community.wave.seqera.io/library/hificnv:1.0.1--b7e433ac6789e2d2"
    # phasing, methylation, repeats, fiber-seq
    "quay.io/biocontainers/hiphase:1.7.1--h9ee0642_0"
    "quay.io/biocontainers/pb-cpg-tools:3.0.0--h9ee0642_0"
    "community.wave.seqera.io/library/trgt:5.1.0--66e3b26326e566e7"
    "quay.io/biocontainers/fibertools-rs:0.7.1--h3b373d1_0"
    # paralogous genes (Paraphase 4.1.0, nf-core image with minimap2 + samtools)
    "community.wave.seqera.io/library/minimap2_paraphase_samtools:a8b6d83e5ede5c2a"
    # pharmacogenomics (pb-StarPhase 2.3.0; binary only, the database is a reference file)
    "quay.io/biocontainers/pbstarphase:2.3.0--h9ee0642_0"
    # PharmCAT 3.4.0 on the StarPhase calls (official image; bundles the GRCh38 FASTA and the
    # PharmCAT positions VCF, ~2 GB; Docker Hub linux/amd64 digest sha256:5f742b22...b8a71)
    "docker.io/pgkb/pharmcat:3.4.0"
    # mitochondria (MitorSaw 0.2.14)
    "quay.io/biocontainers/mitorsaw:0.2.14--h9ee0642_0"
    # LPA KIV2 and FSHD D4Z4 repeat copy number (Kivvi 1.1.0, nf-core module image)
    "community.wave.seqera.io/library/kivvi:1.1.0--0ab7895bae051106"
    # methylation pileup and CpG-island profile (MethBat 1.2.0, next to pb-CpG-tools)
    "quay.io/biocontainers/methbat:1.2.0--h9ee0642_0"
    # annotation
    "community.wave.seqera.io/library/ensembl-vep_perl-math-cdf:1e13f65f931a6954"
    # VCF handling
    "community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a"
    "community.wave.seqera.io/library/htslib:1.21--ff8e28a189fbecaa"
    "quay.io/biocontainers/bcftools:1.20--h8b25389_0"
    "quay.io/nf-core/ubuntu:22.04"
    # Lidya local python steps (sex inference, TRGT disease-locus table)
    "quay.io/biocontainers/python:3.12.12"
    # PacBio find_trgt_dropouts.py (TRGT coverage dropouts) needs pysam
    "quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0"
    # QC
    "community.wave.seqera.io/library/fastqc:0.13.0--b342db7b694c9af4"
    "community.wave.seqera.io/library/multiqc:1.35--c17fb751507e9dfc"
    "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    "community.wave.seqera.io/library/htslib_mosdepth_gzip:4108dd38be84e40a"
    "community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8"
)

for SOURCE in "${IMAGES[@]}"; do
    # e.g. "quay.io/biocontainers/trgt:5.0.0--h9ee0642_0" -> "trgt" and "5.0.0--h9ee0642_0"
    IMAGE_WITH_TAG="${SOURCE##*/}"
    IMAGE_NAME="${IMAGE_WITH_TAG%%:*}"
    TAG="${IMAGE_WITH_TAG#*:}"

    TARGET="${SWR_REGISTRY}/${IMAGE_NAME}:${TAG}"

    if "${CRANE}" manifest "${TARGET}" > /dev/null 2>&1; then
        echo "Already in SWR: ${IMAGE_NAME}:${TAG}"
        continue
    fi

    echo "============================================"
    echo "Mirroring: ${SOURCE}"
    echo "       To: ${TARGET}"
    echo "============================================"

    "${CRANE}" copy --platform linux/amd64 "${SOURCE}" "${TARGET}"

    if "${CRANE}" manifest "${TARGET}" > /dev/null 2>&1; then
        echo "Verified: ${IMAGE_NAME}:${TAG}"
    else
        echo "ERROR: Verification failed for ${IMAGE_NAME}:${TAG}"
        exit 1
    fi

    echo ""
done

echo "All images mirrored successfully!"
