#!/usr/bin/env python3
#
# Lidya: capture coverage QC (SMRT Link Target Enrichment metric set). See ../main.nf.
# mosdepth regions.bed.gz: chrom start end name mean_depth (one row per target, BED order).
# mosdepth thresholds.bed.gz: header '#chrom start end region 10X 20X 30X', bases >= each
# threshold per target. Reads are counted from the BAM with pysam.
#
# This file is a Nextflow template: no dollar signs or backslashes outside the placeholder
# lines at the bottom.

import bisect
import gzip
import statistics
import sys

TAB = chr(9)
NL = chr(10)
THRESHOLDS = (10, 20, 30)


def read_bed(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            cols = line.rstrip(NL).split(TAB)
            if len(cols) >= 3 and cols[0] and not cols[0].startswith("#"):
                rows.append((cols[0], int(cols[1]), int(cols[2]), cols[3] if len(cols) > 3 else ""))
    return rows


def index(intervals):
    """chrom -> (starts, ends) of sorted, non-overlapping intervals."""
    by_chrom = {}
    for chrom, start, end, _name in intervals:
        by_chrom.setdefault(chrom, []).append((start, end))
    out = {}
    for chrom, ivs in by_chrom.items():
        ivs.sort()
        out[chrom] = ([s for s, _e in ivs], [e for _s, e in ivs])
    return out


def overlap(idx, chrom, start, end):
    """Bases of [start, end) inside the indexed intervals (intervals do not overlap)."""
    if chrom not in idx:
        return 0
    starts, ends = idx[chrom]
    i = bisect.bisect_right(ends, start)
    total = 0
    while i < len(starts) and starts[i] < end:
        total += min(end, ends[i]) - max(start, starts[i])
        i += 1
    return total


def pct(num, den):
    return "NA" if den == 0 else "%.2f" % (100.0 * num / den)


def run(bam_path, regions_path, thresholds_path, targets_path, padded_path, prefix):
    import pysam

    targets = read_bed(targets_path)
    padded = read_bed(padded_path)
    t_idx = index(targets)
    p_idx = index(padded)

    means = {}
    with gzip.open(regions_path, "rt") as handle:
        for line in handle:
            c = line.rstrip(NL).split(TAB)
            means[(c[0], int(c[1]), int(c[2]))] = float(c[-1])
    above = {}
    with gzip.open(thresholds_path, "rt") as handle:
        header = handle.readline().rstrip(NL).split(TAB)
        cols = [header.index(str(t) + "X") for t in THRESHOLDS]
        for line in handle:
            c = line.rstrip(NL).split(TAB)
            above[(c[0], int(c[1]), int(c[2]))] = [int(c[i]) for i in cols]

    missing = [t for t in targets if (t[0], t[1], t[2]) not in means or (t[0], t[1], t[2]) not in above]
    if missing:
        sys.stderr.write("mosdepth output has no row for " + str(len(missing)) + " target(s), first " + repr(missing[0]) + NL)
        return 1

    total_bases = 0
    depth_bases = 0.0
    above_total = [0 for _t in THRESHOLDS]
    with open(prefix + ".target_coverage.tsv", "w") as out:
        out.write(TAB.join(["chrom", "start", "end", "name", "length_bp", "mean_depth"] + ["pct_bases_" + str(t) + "x" for t in THRESHOLDS]) + NL)
        for chrom, start, end, name in targets:
            key = (chrom, start, end)
            length = end - start
            total_bases += length
            depth_bases += means[key] * length
            for i, n in enumerate(above[key]):
                above_total[i] += n
            out.write(TAB.join([chrom, str(start), str(end), name, str(length), "%.2f" % means[key]] + [pct(n, length) for n in above[key]]) + NL)

    primary = mapped = dups = unique = on_t = on_p = 0
    span_bases = on_p_bases = 0
    lengths = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            primary += 1
            lengths.append(read.query_length or read.infer_read_length() or 0)
            if read.is_unmapped:
                continue
            mapped += 1
            if read.is_duplicate:
                dups += 1
                continue
            unique += 1
            chrom, start, end = read.reference_name, read.reference_start, read.reference_end
            span_bases += end - start
            if overlap(t_idx, chrom, start, end) > 0:
                on_t += 1
            ov = overlap(p_idx, chrom, start, end)
            if ov > 0:
                on_p += 1
                on_p_bases += ov

    rows = [
        ("reads", primary),
        ("mapped_reads", mapped),
        ("median_read_length", int(statistics.median(lengths)) if lengths else "NA"),
        ("duplicate_reads", dups),
        ("pct_duplicate_reads", pct(dups, mapped)),
        ("unique_mapped_reads", unique),
        ("on_target_reads", on_t),
        ("pct_on_target_reads", pct(on_t, unique)),
        ("on_target_reads_padded", on_p),
        ("pct_on_target_reads_padded", pct(on_p, unique)),
        ("pct_on_target_bases_padded", pct(on_p_bases, span_bases)),
        ("targets", len(targets)),
        ("target_bases", total_bases),
        ("mean_target_coverage", "%.2f" % (depth_bases / total_bases) if total_bases else "NA"),
    ]
    rows += [("pct_target_bases_" + str(t) + "x", pct(above_total[i], total_bases)) for i, t in enumerate(THRESHOLDS)]
    rows += [("targets_mean_below_" + str(t) + "x", sum(1 for c, s, e, _n in targets if means[(c, s, e)] < t)) for t in THRESHOLDS]
    with open(prefix + ".target_qc.tsv", "w") as out:
        out.write("metric" + TAB + "value" + NL)
        for k, v in rows:
            out.write(k + TAB + str(v) + NL)
    return 0


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    import pysam
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL + "    pysam: " + pysam.__version__ + NL)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(run(*sys.argv[1:7]))
    write_versions("${task.process}")
    sys.exit(run("${bam}", "${regions_bed}", "${thresholds_bed}", "${targets}", "${padded}", "${prefix}"))
