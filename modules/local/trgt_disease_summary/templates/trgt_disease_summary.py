#!/usr/bin/env python3
#
# Lidya: one row per known repeat-disease locus from a TRGT VCF.
#
# Inputs: TRGT genotype VCF (sorted, bgzipped or plain), the thresholds TSV
# (assets/repeats/disease_loci_thresholds.hg38.tsv), output prefix, sample name and the
# minimum number of supporting reads for a call.
# Outputs: <prefix>.disease_loci.tsv and <prefix>.disease_loci.plot_ids.txt (comma-joined
# TRIDs that TRGT genotyped, for plotting).
#
# Repeat counts are copies of the pathogenic motif taken from FORMAT/MC, because the
# STRchive ranges are in repeat units of the pathogenic motif, not in bp. Motifs match when
# one is a rotation of the other, with N as a wildcard. If no catalog motif matches, the
# count falls back to allele length / motif length and the row is flagged.
#
# This file is a Nextflow template: it must contain no dollar signs and no backslashes, so
# TAB and newline are written as chr(9) and chr(10).

import gzip
import sys

TAB = chr(9)
NL = chr(10)

STATUS_RANK = {"no_call": 0, "normal": 1, "intermediate": 2, "premutation": 3, "full_mutation": 4}

OUT_COLUMNS = [
    "sample", "trid", "gene", "disease", "inheritance", "chrom", "start", "end",
    "reference_motif", "pathogenic_motifs", "genotype",
    "allele1_length_bp", "allele1_repeat_count", "allele1_support_reads", "allele1_status",
    "allele2_length_bp", "allele2_repeat_count", "allele2_support_reads", "allele2_status",
    "normal_range", "intermediate_range", "premutation_range", "pathogenic_range",
    "status", "flags", "threshold_source",
]


def to_int(value):
    if value is None:
        return None
    value = value.strip()
    if value in ("", "."):
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def fmt_range(lo, hi):
    if lo is None and hi is None:
        return ""
    return "{}-{}".format("" if lo is None else lo, "" if hi is None else hi)


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def motif_match(a, b):
    """True when b equals a rotation of a; N in either motif matches any base."""
    a = a.upper()
    b = b.upper()
    if not a or len(a) != len(b):
        return False
    for shift in range(len(a)):
        rot = a[shift:] + a[:shift]
        if all(x == y or x == "N" or y == "N" for x, y in zip(rot, b)):
            return True
    return False


def read_thresholds(path):
    loci = []
    with open(path) as handle:
        header = handle.readline().rstrip(NL).split(TAB)
        for line in handle:
            line = line.rstrip(NL)
            if not line:
                continue
            row = dict(zip(header, line.split(TAB)))
            for key in ("benign_min", "benign_max", "normal_min", "normal_max",
                        "intermediate_min", "intermediate_max", "premutation_min",
                        "premutation_max", "pathogenic_min", "pathogenic_max", "motif_len",
                        "start_hg38_bed0", "end_hg38"):
                row[key] = to_int(row.get(key, ""))
            loci.append(row)
    return loci


def read_vcf(path, sample_name):
    """Return list of records: dict(chrom, pos, end, trid, motifs, fmt)."""
    records = []
    sample_idx = None
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip(NL)
            if not line or line.startswith("##"):
                continue
            cols = line.split(TAB)
            if line.startswith("#"):
                samples = cols[9:]
                sample_idx = samples.index(sample_name) if sample_name in samples else 0
                continue
            if len(cols) < 10:
                continue
            info = {}
            for item in cols[7].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v
            keys = cols[8].split(":")
            values = cols[9 + (sample_idx or 0)].split(":")
            fmt = dict(zip(keys, values))
            pos = int(cols[1])
            end = to_int(info.get("END")) or (pos + len(cols[3]) - 1)
            records.append({
                "chrom": cols[0],
                "pos": pos,
                "end": end,
                "trid": info.get("TRID", cols[2]),
                "motifs": [m for m in info.get("MOTIFS", "").split(",") if m],
                "fmt": fmt,
            })
    return records


def find_record(locus, by_trid, records):
    rec = by_trid.get(locus["trid"])
    if rec is not None:
        return rec, False
    start = locus["start_hg38_bed0"]
    end = locus["end_hg38"]
    if start is None or end is None:
        return None, False
    for rec in records:
        if rec["chrom"] == locus["chrom"] and rec["pos"] <= end and rec["end"] > start:
            return rec, True
    return None, False


def allele_counts(rec, locus):
    """Per allele: (length_bp, repeat_count, support, counted_from_length)."""
    fmt = rec["fmt"]
    gt = fmt.get("GT", ".")
    called = [a for a in gt.replace("|", "/").split("/") if a not in (".", "")]
    if not called:
        return gt, []
    lengths = fmt.get("AL", "").split(",")
    supports = fmt.get("SD", "").split(",")
    mcs = fmt.get("MC", "").split(",")
    patho = [m for m in locus.get("pathogenic_motifs", "").split(",") if m]
    idx = [i for i, m in enumerate(rec["motifs"]) if any(motif_match(p, m) for p in patho)]
    out = []
    for i in range(len(called)):
        length = to_int(lengths[i]) if i < len(lengths) else None
        support = to_int(supports[i]) if i < len(supports) else None
        count = None
        from_length = False
        if idx and i < len(mcs) and mcs[i] not in ("", "."):
            parts = mcs[i].split("_")
            vals = [to_int(parts[j]) for j in idx if j < len(parts)]
            vals = [v for v in vals if v is not None]
            if vals:
                count = sum(vals)
        if count is None and length is not None and locus.get("motif_len"):
            count = int(round(length / float(locus["motif_len"])))
            from_length = True
        out.append((length, count, support, from_length))
    return gt, out


def classify(count, locus, flags):
    pmin = locus["pathogenic_min"]
    pmax = locus["pathogenic_max"]
    if count is None:
        return "no_call"
    if pmin is None:
        flags.add("range_not_defined")
        return "no_call"
    bmin = locus["benign_min"]
    if pmax is not None and bmin is not None and pmax < bmin:
        # contraction locus: the pathogenic range lies below the normal range
        return "full_mutation" if count <= pmax else "normal"
    if count >= pmin:
        return "full_mutation"
    if locus["premutation_min"] is not None and locus["premutation_max"] is not None:
        if locus["premutation_min"] <= count <= locus["premutation_max"]:
            return "premutation"
    if locus["intermediate_min"] is not None and locus["intermediate_max"] is not None:
        if locus["intermediate_min"] <= count <= locus["intermediate_max"]:
            return "intermediate"
    uppers = [v for v in (locus["benign_max"], locus["normal_max"]) if v is not None]
    if uppers and count > max(uppers):
        flags.add("between_normal_and_pathogenic_ranges")
        return "intermediate"
    return "normal"


def summarise(vcf_path, thresholds_path, prefix, sample_name, min_support):
    loci = read_thresholds(thresholds_path)
    records = read_vcf(vcf_path, sample_name)
    by_trid = {r["trid"]: r for r in records}
    plot_ids = []
    rows = []
    for locus in loci:
        flags = set()
        patho = [m for m in locus.get("pathogenic_motifs", "").split(",") if m]
        ref_motif = locus.get("reference_motif", "")
        if patho and ref_motif and not all(motif_match(ref_motif, p) for p in patho):
            flags.add("motif_dependent_review")
        rec, by_coord = find_record(locus, by_trid, records)
        genotype = ""
        alleles = []
        if rec is None:
            flags.add("not_genotyped")
        else:
            if by_coord:
                flags.add("matched_by_coordinates")
            genotype, alleles = allele_counts(rec, locus)
            if not alleles:
                flags.add("no_genotype")
            else:
                plot_ids.append(rec["trid"])
        statuses = []
        total_support = 0
        for length, count, support, from_length in alleles:
            if from_length:
                flags.add("count_from_length")
            total_support += support or 0
            statuses.append(classify(count, locus, flags))
        if alleles and total_support < min_support:
            flags.add("low_support")
            statuses = ["no_call" for _ in statuses]
        if not alleles or "range_not_defined" in flags or "no_call" in statuses:
            status = "no_call"
        else:
            status = max(statuses, key=lambda s: STATUS_RANK[s])

        def allele_field(i, j):
            if i >= len(alleles):
                return ""
            v = alleles[i][j]
            return "" if v is None else str(v)

        row = {
            "sample": sample_name,
            "trid": locus["trid"],
            "gene": locus.get("gene", ""),
            "disease": locus.get("disease", ""),
            "inheritance": locus.get("inheritance", ""),
            "chrom": locus.get("chrom", ""),
            "start": "" if locus["start_hg38_bed0"] is None else str(locus["start_hg38_bed0"]),
            "end": "" if locus["end_hg38"] is None else str(locus["end_hg38"]),
            "reference_motif": ref_motif,
            "pathogenic_motifs": locus.get("pathogenic_motifs", ""),
            "genotype": genotype,
            "allele1_length_bp": allele_field(0, 0),
            "allele1_repeat_count": allele_field(0, 1),
            "allele1_support_reads": allele_field(0, 2),
            "allele1_status": statuses[0] if len(statuses) > 0 else "",
            "allele2_length_bp": allele_field(1, 0),
            "allele2_repeat_count": allele_field(1, 1),
            "allele2_support_reads": allele_field(1, 2),
            "allele2_status": statuses[1] if len(statuses) > 1 else "",
            "normal_range": fmt_range(locus["benign_min"] if locus["benign_min"] is not None else locus["normal_min"],
                                      max([v for v in (locus["benign_max"], locus["normal_max"]) if v is not None], default=None)),
            "intermediate_range": fmt_range(locus["intermediate_min"], locus["intermediate_max"]),
            "premutation_range": fmt_range(locus["premutation_min"], locus["premutation_max"]),
            "pathogenic_range": fmt_range(locus["pathogenic_min"], locus["pathogenic_max"]),
            "status": status,
            "flags": ",".join(sorted(flags)),
            "threshold_source": locus.get("threshold_source", ""),
        }
        rows.append(row)

    with open(prefix + ".disease_loci.tsv", "w") as out:
        out.write(TAB.join(OUT_COLUMNS) + NL)
        for row in rows:
            out.write(TAB.join(row[c] for c in OUT_COLUMNS) + NL)
    with open(prefix + ".disease_loci.plot_ids.txt", "w") as out:
        out.write(",".join(plot_ids) + NL)


def main(argv):
    if len(argv) < 4:
        sys.stderr.write("usage: trgt_disease_summary.py <vcf> <thresholds.tsv> <prefix> <sample> [min_support]" + NL)
        return 2
    min_support = int(argv[4]) if len(argv) > 4 and argv[4] else 2
    summarise(argv[0], argv[1], argv[2], argv[3], min_support)
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(main(sys.argv[1:]))
    sys.exit(main(["${vcf}", "${thresholds}", "${prefix}", "${meta.id}", "${min_support}"]))
