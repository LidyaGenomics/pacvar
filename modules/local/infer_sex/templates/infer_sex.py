#!/usr/bin/env python3
#
# Lidya: sex / karyotype from a mosdepth summary, as PacBio HiFi-human-WGS-WDL v4.1.0 does it
# (tasks/mosdepth.wdl): autosome depth = mean of the chr1..chr22 means, chrY ratio =
# chrY mean / autosome depth; MALE when the ratio is above the threshold (0.1 for GRCh38),
# FEMALE otherwise, undetermined when autosome depth is 0. The chrX ratio is reported for
# information only, as in the WDL it does not take part in the decision.
#
# A samplesheet value wins over the inferred one: column `karyotype` (XX / XY) first, then
# column `sex` (male / female, M / F, XX / XY). With neither and an undetermined inference
# the karyotype defaults to XX (the WDL default) and the source says so.
#
# Writes <prefix>.sex.tsv and <prefix>.sex.json and prints the final karyotype (XX or XY) to
# karyotype.txt. This file is a Nextflow template: no dollar signs or backslashes outside the
# two placeholder lines at the bottom.

import json
import re
import sys

TAB = chr(9)
NL = chr(10)

AUTOSOME = re.compile("(chr)?[0-9]{1,2}")
CHRX = re.compile("(chr)?X")
CHRY = re.compile("(chr)?Y")

SEX_TO_KARYOTYPE = {
    "MALE": "XY", "M": "XY", "XY": "XY",
    "FEMALE": "XX", "F": "XX", "XX": "XX",
}


def mean(values):
    return sum(values) / len(values) if values else 0.0


def read_summary(path):
    auto, chrx, chry = [], [], []
    with open(path) as handle:
        for line in handle:
            cols = line.rstrip(NL).split(TAB)
            if len(cols) < 4 or cols[0] == "chrom":
                continue
            try:
                depth = float(cols[3])
            except ValueError:
                continue
            if AUTOSOME.fullmatch(cols[0]):
                auto.append(depth)
            elif CHRX.fullmatch(cols[0]):
                chrx.append(depth)
            elif CHRY.fullmatch(cols[0]):
                chry.append(depth)
    return mean(auto), mean(chrx), mean(chry)


def infer(summary, sample, prefix, threshold, samplesheet_karyotype, samplesheet_sex):
    auto, chrx, chry = read_summary(summary)
    if auto > 0:
        y_ratio = chry / auto
        x_ratio = chrx / auto
        inferred = "MALE" if y_ratio > threshold else "FEMALE"
    else:
        y_ratio = None
        x_ratio = None
        inferred = "undetermined"
    inferred_karyotype = SEX_TO_KARYOTYPE.get(inferred, "")

    given_k = (samplesheet_karyotype or "").strip().upper()
    given_s = (samplesheet_sex or "").strip().upper()
    if given_k in ("XX", "XY"):
        karyotype, source, given = given_k, "samplesheet_karyotype", given_k
    elif given_s in SEX_TO_KARYOTYPE:
        karyotype, source, given = SEX_TO_KARYOTYPE[given_s], "samplesheet_sex", SEX_TO_KARYOTYPE[given_s]
    elif inferred_karyotype:
        karyotype, source, given = inferred_karyotype, "inferred", ""
    else:
        karyotype, source, given = "XX", "default_xx_undetermined", ""

    mismatch = ""
    if given and inferred_karyotype:
        mismatch = "yes" if given != inferred_karyotype else "no"

    def r(v):
        return "" if v is None else "{:.4f}".format(v)

    result = {
        "sample": sample,
        "inferred_sex": inferred,
        "chrY_autosome_ratio": r(y_ratio),
        "chrX_autosome_ratio": r(x_ratio),
        "autosome_depth": "{:.2f}".format(auto),
        "chrX_depth": "{:.2f}".format(chrx),
        "chrY_depth": "{:.2f}".format(chry),
        "max_norm_female_chrY_depth": str(threshold),
        "samplesheet_value": given,
        "karyotype": karyotype,
        "source": source,
        "samplesheet_inferred_mismatch": mismatch,
        "method": "mosdepth chrY / autosome mean depth (PacBio HiFi-human-WGS-WDL v4.1.0)",
    }
    with open(prefix + ".sex.tsv", "w") as out:
        out.write(TAB.join(result.keys()) + NL)
        out.write(TAB.join(result.values()) + NL)
    with open(prefix + ".sex.json", "w") as out:
        json.dump(result, out, indent=2)
        out.write(NL)
    with open("karyotype.txt", "w") as out:
        out.write(karyotype + NL)
    if source == "default_xx_undetermined":
        sys.stderr.write("Sex is not defined for " + sample + ". Defaulting to karyotype XX" + NL)
    return result


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL)


def main(argv):
    if len(argv) < 4:
        sys.stderr.write("usage: infer_sex.py <mosdepth.summary.txt> <sample> <prefix> <threshold> [karyotype] [sex]" + NL)
        return 2
    infer(argv[0], argv[1], argv[2], float(argv[3]),
          argv[4] if len(argv) > 4 else "", argv[5] if len(argv) > 5 else "")
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(main(sys.argv[1:]))
    write_versions("${task.process}")
    sys.exit(main(["${summary}", "${meta.id}", "${prefix}", "${threshold}", "${given_karyotype}", "${given_sex}"]))
