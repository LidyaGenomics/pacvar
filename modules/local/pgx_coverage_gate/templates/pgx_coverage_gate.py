#!/usr/bin/env python3
#
# Lidya: PGx coverage gate. pb-StarPhase types most genes from the small-variant VCF alone and
# reports the reference diplotype (for example *1/*1, Normal metabolizer) for a gene that has no
# reads at all, because a non-gVCF has no record there either way. Only CYP2D6 and HLA, typed
# from the BAM, report NO_READS. This step decides per StarPhase gene whether the gene was
# covered well enough to trust a call, from mosdepth --by over the gene regions
# (assets/pgx/starphase_genes.hg38.bed, MANE v1.5 Select transcript spans) with
# --thresholds <min_depth>:
#
#   callable = yes  when mean depth >= min_mean_depth AND the fraction of gene bases at
#                   >= min_depth reads is >= min_fraction
#   callable = no   otherwise (the reason names the failed condition and the numbers)
#   callable = not_gated  for the genes listed in starphase_genes_not_gated.tsv: CYP2D6 and HLA,
#                   which StarPhase types from the reads and says NO_READS itself. CYP2D6 must
#                   not be gated: StarPhase calls the *5 whole-gene deletion from the reads, so a
#                   *5/*5 (or *4/*5) Poor Metabolizer has no (or half) depth over the gene.
#
# Defaults 10x / 10x / 0.9 (docs/output.md "PGx coverage gate" gives the reasoning).
#
# Basis (argument basis):
#   whole_gene     (WGS) each gene is judged over its whole span in the gene BED; the TSV has
#                  the 12 columns below.
#   panel_targets  (--assay capture) each gene is judged over the panel targets inside it
#                  (panel_regions: PGX_PANEL_REGIONS rows, several per gene, mosdepth measured
#                  them), with the same thresholds: mean depth is the length-weighted mean over
#                  those targets and the fraction is over their bases. A gated gene without any
#                  panel target is callable = no, reason "not on the panel". The TSV gets three
#                  more columns: coverage_basis, panel_targets (number of targets in the gene)
#                  and panel_target_bp (bases judged); length_bp stays the gene length.
#
# A StarPhase gene that is in neither asset file, or a region mosdepth did not report, fails the
# step (exit 1): never an unmeasured gene passed as callable.
#
# Writes <prefix>.pgx_coverage.tsv (header + one row per StarPhase gene, StarPhase order).
# This file is a Nextflow template: no dollar signs or backslashes outside the placeholder lines
# at the bottom.

import gzip
import json
import sys

TAB = chr(9)
NL = chr(10)

COLUMNS = ["gene", "chrom", "start", "end", "length_bp", "mean_depth", "fraction_at_min_depth",
           "min_mean_depth", "min_depth", "min_fraction", "callable", "reason"]
PANEL_COLUMNS = COLUMNS + ["coverage_basis", "panel_targets", "panel_target_bp"]
BASES = ("whole_gene", "panel_targets")
PANEL_BASIS = "panel targets in the gene"


class GateError(Exception):
    pass


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def starphase_genes(path):
    with open(path) as handle:
        data = json.load(handle)
    details = data.get("gene_details") if isinstance(data, dict) else None
    if not isinstance(details, dict):
        raise GateError(path + ": no gene_details object")
    return list(details.keys())


def read_bed(path):
    """{gene: (chrom, start, end)} of the gene-region BED."""
    regions = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip(NL).split(TAB)
            if len(cols) < 4:
                raise GateError(path + ": fewer than 4 columns: " + line.strip())
            if cols[3] in regions:
                raise GateError(path + ": gene " + cols[3] + " listed twice")
            regions[cols[3]] = (cols[0], int(cols[1]), int(cols[2]))
    return regions


def read_not_gated(path):
    out = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip(NL).split(TAB)
            out[cols[0]] = cols[1] if len(cols) > 1 and cols[1] else "not measured"
    return out


def read_mosdepth(path, value_col):
    """{(chrom, start, end, name): value} from a mosdepth regions / thresholds BED."""
    out = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip(NL).split(TAB)
            if len(cols) <= value_col:
                raise GateError(path + ": short line: " + line.strip())
            out[(cols[0], int(cols[1]), int(cols[2]), cols[3])] = float(cols[value_col])
    return out


def read_panel_regions(path):
    """{gene: [(chrom, start, end)]} of the PGX_PANEL_REGIONS BED (several rows per gene)."""
    out = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip(NL).split(TAB)
            if len(cols) < 4:
                raise GateError(path + ": fewer than 4 columns: " + line.strip())
            out.setdefault(cols[3], []).append((cols[0], int(cols[1]), int(cols[2])))
    return out


def fmt(value, digits):
    return ("{:." + str(digits) + "f}").format(value)


def gate(starphase_json, bed, not_gated_tsv, regions_bed, thresholds_bed, prefix,
         min_mean_depth, min_depth, min_fraction, basis="whole_gene", panel_regions=""):
    if basis not in BASES:
        raise GateError("basis must be one of " + ", ".join(BASES) + ", not " + repr(basis))
    panel = basis == "panel_targets"
    if panel and not panel_regions:
        raise GateError("basis panel_targets needs the panel regions BED")
    targets = read_panel_regions(panel_regions) if panel else {}
    genes = starphase_genes(starphase_json)
    regions = read_bed(bed)
    not_gated = read_not_gated(not_gated_tsv)
    means = read_mosdepth(regions_bed, 4)
    at_depth = read_mosdepth(thresholds_bed, 4)
    both = sorted(set(regions) & set(not_gated))
    if both:
        raise GateError("genes both gated and not gated: " + ", ".join(both))
    unknown = [g for g in genes if g not in regions and g not in not_gated]
    if unknown:
        raise GateError("pb-StarPhase genes without a gate region or a not-gated reason: "
                        + ", ".join(unknown) + " (add them to assets/pgx)")
    rows = []
    for gene in genes:
        base = {"gene": gene, "min_mean_depth": fmt(min_mean_depth, 1), "min_depth": str(min_depth),
                "min_fraction": fmt(min_fraction, 2)}
        if panel:
            base["coverage_basis"] = PANEL_BASIS
        if gene in not_gated:
            base.update({"chrom": ".", "start": ".", "end": ".", "length_bp": ".",
                         "mean_depth": ".", "fraction_at_min_depth": ".",
                         "callable": "not_gated", "reason": not_gated[gene],
                         "panel_targets": ".", "panel_target_bp": "."})
            rows.append(base)
            continue
        chrom, start, end = regions[gene]
        length = end - start
        if panel:
            segments = targets.get(gene, [])
            if not segments:
                base.update({"chrom": chrom, "start": str(start), "end": str(end),
                             "length_bp": str(length), "mean_depth": ".",
                             "fraction_at_min_depth": ".", "callable": "no",
                             "reason": "not on the panel: no panel target in this gene",
                             "panel_targets": "0", "panel_target_bp": "0"})
                rows.append(base)
                continue
        else:
            segments = [(chrom, start, end)]
        judged = 0
        depth_bp = 0.0
        bases_at = 0.0
        for c, s, e in segments:
            key = (c, s, e, gene)
            if key not in means or key not in at_depth:
                raise GateError("mosdepth reported no depth for " + gene + " " + c + ":"
                                + str(s) + "-" + str(e))
            judged += e - s
            depth_bp += means[key] * (e - s)
            bases_at += at_depth[key]
        mean = depth_bp / judged if judged > 0 else 0.0
        if not panel:
            mean = means[(chrom, start, end, gene)]
        fraction = bases_at / judged if judged > 0 else 0.0
        where = "of the panel target bases in the gene" if panel else "of the gene"
        failed = []
        if mean < min_mean_depth:
            failed.append(("mean depth over the panel targets " if panel else "mean depth ")
                          + fmt(mean, 1) + "x is under " + fmt(min_mean_depth, 1) + "x")
        if fraction < min_fraction:
            failed.append(fmt(100 * fraction, 1) + "% " + where + " " + ("have " if panel else "has ")
                          + str(min_depth) + " or more reads, under " + fmt(100 * min_fraction, 0) + "%")
        if panel:
            base.update({"panel_targets": str(len(segments)), "panel_target_bp": str(judged)})
        base.update({"chrom": chrom, "start": str(start), "end": str(end), "length_bp": str(length),
                     "mean_depth": fmt(mean, 2), "fraction_at_min_depth": fmt(fraction, 4),
                     "callable": "no" if failed else "yes",
                     "reason": "; ".join(failed) if failed else "."})
        rows.append(base)
    columns = PANEL_COLUMNS if panel else COLUMNS
    with open(prefix + ".pgx_coverage.tsv", "w") as out:
        out.write(TAB.join(columns) + NL)
        for row in rows:
            out.write(TAB.join(row[c] for c in columns) + NL)
    return rows


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL)


def main(argv):
    if len(argv) not in (9, 11):
        sys.stderr.write("usage: pgx_coverage_gate.py <pbstarphase.json> <genes.bed> <not_gated.tsv> "
                         "<mosdepth.regions.bed.gz> <mosdepth.thresholds.bed.gz> <prefix> "
                         "<min_mean_depth> <min_depth> <min_fraction> [<basis> <panel_regions.bed>]" + NL)
        return 2
    basis = argv[9] if len(argv) == 11 else "whole_gene"
    panel_regions = argv[10] if len(argv) == 11 else ""
    try:
        rows = gate(argv[0], argv[1], argv[2], argv[3], argv[4], argv[5],
                    float(argv[6]), int(argv[7]), float(argv[8]), basis, panel_regions)
    except (GateError, ValueError, OSError) as exc:
        sys.stderr.write("PGx coverage gate: " + str(exc) + NL)
        return 1
    low = [r["gene"] for r in rows if r["callable"] == "no"]
    if low:
        sys.stderr.write("PGx coverage gate: not callable (low coverage): " + ", ".join(low) + NL)
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(main(sys.argv[1:]))
    write_versions("${task.process}")
    sys.exit(main(["${starphase_json}", "${bed}", "${not_gated}", "${regions_bed}", "${thresholds_bed}", "${prefix}", "${min_mean_depth}", "${min_depth}", "${min_fraction}", "${basis}", "${panel_regions}"]))
