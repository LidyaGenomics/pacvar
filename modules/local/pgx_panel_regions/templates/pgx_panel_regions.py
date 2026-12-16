#!/usr/bin/env python3
#
# Lidya --assay capture: per-gene panel target regions for the PGx coverage gate.
#   genes    assets/pgx/starphase_genes.hg38.bed (chrom, start, end, gene), one row per gene
#   targets  CAPTURE_TARGETS targets.bed (sorted, merged, unpadded panel targets)
# Writes pgx_panel_regions.bed: every target overlapping a gene, clipped to the gene span,
# with the gene name in column 4, in gene-BED order then position. A gene without any target
# gets no row. No overlap at all is an error (exit 1).
#
# This file is a Nextflow template: no dollar signs or backslashes outside the placeholder
# lines at the bottom.

import sys

TAB = chr(9)
NL = chr(10)


class RegionsError(Exception):
    pass


def read_bed(path, need_name):
    rows = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            cols = line.rstrip(NL).split(TAB)
            if len(cols) < (4 if need_name else 3):
                raise RegionsError(path + ": too few columns: " + line.strip())
            rows.append((cols[0], int(cols[1]), int(cols[2]), cols[3] if need_name else ""))
    return rows


def panel_regions(genes_bed, targets_bed):
    genes = read_bed(genes_bed, True)
    targets = read_bed(targets_bed, False)
    out = []
    for chrom, gstart, gend, gene in genes:
        hits = sorted((max(s, gstart), min(e, gend)) for c, s, e, _ in targets
                      if c == chrom and s < gend and e > gstart)
        for start, end in hits:
            out.append((chrom, start, end, gene))
    if not out:
        raise RegionsError("no panel target overlaps any pb-StarPhase gene in " + genes_bed
                           + ": the panel has no PGx gene the coverage gate could judge")
    with open("pgx_panel_regions.bed", "w") as handle:
        for row in out:
            handle.write(TAB.join(str(v) for v in row) + NL)
    return out


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL)


def main(argv):
    if len(argv) != 2:
        sys.stderr.write("usage: pgx_panel_regions.py <genes.bed> <targets.bed>" + NL)
        return 2
    try:
        panel_regions(argv[0], argv[1])
    except (RegionsError, ValueError, OSError) as exc:
        sys.stderr.write("PGx panel regions: " + str(exc) + NL)
        return 1
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(main(sys.argv[1:]))
    write_versions("${task.process}")
    sys.exit(main(["${genes}", "${targets}"]))
