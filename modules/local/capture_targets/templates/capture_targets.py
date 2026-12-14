#!/usr/bin/env python3
#
# Lidya: hybrid capture targets. Validates the panel BED against the reference .fai, then writes
#   targets.bed         sorted, overlapping / touching targets merged, names joined with ','
#   targets.padded.bed  each target padded by <padding> bp on both sides, clipped to the
#                       contig, then merged (3 columns)
#   targets.summary.tsv counts and sizes
# Any problem is an error naming the BED line: no line is dropped or repaired silently.
# Primary contigs only (chr1-22, X, Y, M with or without 'chr'), because the SV filter
# downstream keeps primary contigs only and a target elsewhere would lose its SV calls.
#
# This file is a Nextflow template: no dollar signs or backslashes outside the placeholder
# lines at the bottom.

import re
import sys

TAB = chr(9)
NL = chr(10)
PRIMARY = re.compile("(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)")  # used with fullmatch


def read_fai(path):
    lengths = {}
    order = {}
    with open(path) as handle:
        for i, line in enumerate(handle):
            cols = line.rstrip(NL).split(TAB)
            if len(cols) >= 2 and cols[0]:
                lengths[cols[0]] = int(cols[1])
                order[cols[0]] = i
    return lengths, order


def read_bed(path, lengths):
    targets = []
    errors = []
    with open(path) as handle:
        for n, raw in enumerate(handle, start=1):
            line = raw.rstrip(NL).rstrip(chr(13))
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            cols = line.split(TAB)
            if len(cols) < 3:
                errors.append("line " + str(n) + ": fewer than 3 tab-separated columns")
                continue
            chrom = cols[0]
            try:
                start = int(cols[1])
                end = int(cols[2])
            except ValueError:
                errors.append("line " + str(n) + ": start / end are not integers")
                continue
            name = cols[3].strip() if len(cols) > 3 and cols[3].strip() else chrom + ":" + str(start) + "-" + str(end)
            if chrom not in lengths:
                errors.append("line " + str(n) + ": contig " + chrom + " is not in the reference")
            elif not PRIMARY.fullmatch(chrom):
                errors.append("line " + str(n) + ": contig " + chrom + " is not a primary contig (chr1-22, X, Y, M)")
            elif start < 0 or end <= start:
                errors.append("line " + str(n) + ": start must be >= 0 and below end")
            elif end > lengths[chrom]:
                errors.append("line " + str(n) + ": end " + str(end) + " is past the end of " + chrom + " (" + str(lengths[chrom]) + ")")
            else:
                targets.append((chrom, start, end, name))
    return targets, errors


def merge(intervals, order, names=True):
    """Sort by reference order, merge overlapping or touching intervals."""
    merged = []
    for chrom, start, end, name in sorted(intervals, key=lambda t: (order[t[0]], t[1], t[2])):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            last = merged[-1]
            label = last[3] if (not names or name in last[3].split(",")) else last[3] + "," + name
            merged[-1] = (chrom, last[1], max(last[2], end), label)
        else:
            merged.append((chrom, start, end, name))
    return merged


def run(bed, fai, padding):
    if padding < 0:
        sys.stderr.write("target padding must be >= 0, got " + str(padding) + NL)
        return 1
    lengths, order = read_fai(fai)
    targets, errors = read_bed(bed, lengths)
    if errors:
        sys.stderr.write("Invalid target BED " + bed + " (" + str(len(errors)) + " problem(s)):" + NL)
        for e in errors[:50]:
            sys.stderr.write("  " + e + NL)
        return 1
    if not targets:
        sys.stderr.write("Target BED " + bed + " has no target intervals" + NL)
        return 1
    merged = merge(targets, order)
    padded = merge([(c, max(0, s - padding), min(lengths[c], e + padding), "") for c, s, e, _n in merged], order, names=False)
    with open("targets.bed", "w") as out:
        for c, s, e, n in merged:
            out.write(TAB.join([c, str(s), str(e), n]) + NL)
    with open("targets.padded.bed", "w") as out:
        for c, s, e, _n in padded:
            out.write(TAB.join([c, str(s), str(e)]) + NL)
    rows = [
        ("input_bed", bed),
        ("input_intervals", str(len(targets))),
        ("targets_after_merge", str(len(merged))),
        ("target_bases", str(sum(e - s for _c, s, e, _n in merged))),
        ("padding_bp", str(padding)),
        ("padded_regions", str(len(padded))),
        ("padded_bases", str(sum(e - s for _c, s, e, _n in padded))),
    ]
    with open("targets.summary.tsv", "w") as out:
        out.write("metric" + TAB + "value" + NL)
        for k, v in rows:
            out.write(k + TAB + v + NL)
    return 0


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(run(sys.argv[1], sys.argv[2], int(sys.argv[3])))
    write_versions("${task.process}")
    sys.exit(run("${bed}", "${fai}", int("${padding}")))
