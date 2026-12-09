#!/usr/bin/env python3
#
# Lidya: merge the Adotto genome-wide repeat catalog with the STRchive disease-locus TRGT
# catalog into one TRGT repeat catalog, check it and write a manifest.
# Called by build_trgt_catalog.sh (pinned downloads and sha256 checks happen there).
#
#   build_trgt_catalog.py --adotto adotto_repeats.hg38.bed.gz \
#       --strchive STRchive-disease-loci.hg38.TRGT.bed \
#       --thresholds disease_loci_thresholds.hg38.tsv \
#       --out-dir <dir> --name adotto_strchive_v2.29.1 [--bgzip bgzip] [--input-info k=v ...]
#
# Recipe: PacBio's adotto_strchive_20250827 (README.md in the trgt/ folder of
# hifi-wdl-resources-v4.0.0-GRCh38.tar) concatenates Adotto and STRchive v2.4.4, tags
# CANVAS_RFC1, FRDA_FXN and SCA27B_FGF14 with ;INCLUDE_FAIL_READS and sorts. Same recipe here
# (owner decision 2026-12-09: follow PacBio exactly), with one difference: STRchive v2.29.1
# instead of v2.4.4, so every disease locus of the thresholds TSV is in the catalog under its
# current TRID and with its current boundaries and motifs. Like PacBio, Adotto loci that overlap
# a STRchive locus are KEPT (TRGT genotypes those repeats under both IDs; the disease summary
# reads the STRchive ID). They are listed, for the record, in <name>.hg38.overlapping_adotto_loci.tsv.
# Sort order: chr1..chr22, chrX, chrY (the GRCh38 no-alt FASTA order bedtools sort -faidx
# gives), then start, end, TRID. Same inputs give byte-identical BED content; the manifest
# records the sha256 of the uncompressed BED as well, because bgzip output can differ
# between htslib / zlib builds.
#
# Outputs:
#   <name>.hg38.bed.gz                     as PacBio distributes it (;INCLUDE_FAIL_READS kept)
#   <name>.nofail.hg38.bed.gz              tag stripped, as the WDL runs TRGT: --trgt_catalog
#   <name>.hg38.overlapping_adotto_loci.tsv
#   <name>.hg38.manifest.json              inputs, versions, checksums, locus counts, checks
#
# Checks (any failure exits 1 and writes no output): 4 columns, integer start < end,
# chromosome in chr1-22, chrX, chrY; ID, MOTIFS and STRUC present; motifs made of A, C, G, T,
# N; every motif named in STRUC is in MOTIFS (TRGT docs/repeat_files.md); TRIDs unique; no two
# loci overlap within Adotto or within STRchive (Adotto/STRchive overlaps are expected, as in PacBio's file); every thresholds TRID present with the thresholds coordinates; the three
# fail-reads loci present in STRchive.

import argparse
import gzip
import hashlib
import json
import platform
import re
import subprocess
import sys

CHROMS = ["chr" + str(i) for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_RANK = dict((c, i) for i, c in enumerate(CHROMS))
FAIL_READS_IDS = ["CANVAS_RFC1", "FRDA_FXN", "SCA27B_FGF14"]
FAIL_READS_TAG = ";INCLUDE_FAIL_READS"
MOTIF_RE = re.compile(r"^[ACGTN]+$")
STRUC_MOTIF_RE = re.compile(r"\(([A-Za-z]+)\)n")


class CatalogError(Exception):
    pass


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_label(label, where):
    fields = {}
    for part in label.split(";"):
        if "=" not in part:
            raise CatalogError("{}: field without '=' in '{}'".format(where, part))
        key, value = part.split("=", 1)
        fields[key] = value
    for key in ("ID", "MOTIFS", "STRUC"):
        if not fields.get(key):
            raise CatalogError("{}: missing {}".format(where, key))
    motifs = fields["MOTIFS"].split(",")
    for motif in motifs:
        if not MOTIF_RE.match(motif):
            raise CatalogError("{}: motif '{}' is not A/C/G/T/N".format(where, motif))
    if fields["STRUC"] != "<TR>":
        named = STRUC_MOTIF_RE.findall(fields["STRUC"])
        if not named:
            raise CatalogError("{}: STRUC '{}' is neither <TR> nor (motif)n".format(where, fields["STRUC"]))
        missing = [m for m in named if m not in motifs]
        if missing:
            raise CatalogError("{}: STRUC motif(s) {} not in MOTIFS".format(where, ",".join(missing)))
    return fields


def read_bed(path, source):
    """List of dicts: chrom, start, end, trid, label (column 4 as read), source."""
    loci = []
    with open_text(path) as handle:
        for n, line in enumerate(handle, 1):
            line = line.rstrip("\n")
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            where = "{} line {}".format(source, n)
            cols = line.split("\t")
            if len(cols) != 4:
                raise CatalogError("{}: {} columns, want 4".format(where, len(cols)))
            chrom, start, end, label = cols
            if chrom not in CHROM_RANK:
                raise CatalogError("{}: chromosome '{}' not in chr1-22, chrX, chrY".format(where, chrom))
            try:
                start = int(start)
                end = int(end)
            except ValueError:
                raise CatalogError("{}: start / end not integers".format(where))
            if start < 0 or end <= start:
                raise CatalogError("{}: start {} end {}".format(where, start, end))
            fields = parse_label(label.replace(FAIL_READS_TAG, ""), where)
            loci.append({"chrom": chrom, "start": start, "end": end, "trid": fields["ID"],
                         "label": label, "source": source})
    return loci


def sort_key(locus):
    return (CHROM_RANK[locus["chrom"]], locus["start"], locus["end"], locus["trid"])


def overlapping_pairs(loci):
    """(a, b) pairs of overlapping loci (half-open BED intervals); loci sorted."""
    pairs = []
    last = None
    for locus in loci:
        if last is not None and last["chrom"] == locus["chrom"] and locus["start"] < last["end"]:
            pairs.append((last, locus))
        if last is None or last["chrom"] != locus["chrom"] or locus["end"] > last["end"]:
            last = locus
    return pairs


def read_thresholds(path):
    rows = []
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            line = line.rstrip("\n")
            if line:
                rows.append(dict(zip(header, line.split("\t"))))
    return rows


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def bgzip_version(bgzip):
    try:
        out = subprocess.run([bgzip, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True, check=False).stdout
        return out.splitlines()[0].strip() if out else ""
    except OSError:
        return ""


def build(args):
    adotto = read_bed(args.adotto, "adotto")
    strchive = read_bed(args.strchive, "strchive")
    thresholds = read_thresholds(args.thresholds)

    # STRchive loci, tagged like PacBio's recipe (exact ID match, not a line regex)
    strchive_ids = set(locus["trid"] for locus in strchive)
    absent = [i for i in FAIL_READS_IDS if i not in strchive_ids]
    if absent:
        raise CatalogError("fail-reads loci missing from STRchive: " + ",".join(absent))
    for locus in strchive:
        if FAIL_READS_TAG in locus["label"]:
            raise CatalogError("STRchive input already carries the tag at " + locus["trid"])
        if locus["trid"] in FAIL_READS_IDS:
            locus["label"] = locus["label"] + FAIL_READS_TAG

    # record Adotto loci overlapping a STRchive locus; keep them, as PacBio does
    by_chrom = {}
    for locus in strchive:
        by_chrom.setdefault(locus["chrom"], []).append(locus)
    replaced = []
    for locus in adotto:
        hits = [s for s in by_chrom.get(locus["chrom"], [])
                if locus["start"] < s["end"] and s["start"] < locus["end"]]
        if hits:
            replaced.append((locus, sorted(h["trid"] for h in hits)))

    merged = sorted(adotto + strchive, key=sort_key)

    # checks on the merged catalog
    seen = {}
    dups = []
    for locus in merged:
        if locus["trid"] in seen:
            dups.append(locus["trid"])
        seen[locus["trid"]] = locus
    if dups:
        raise CatalogError("{} duplicate TRIDs, first: {}".format(len(dups), ",".join(sorted(set(dups))[:5])))
    # overlaps are checked within each source; Adotto/STRchive overlaps are expected (PacBio recipe)
    for source, loci in (("Adotto", adotto), ("STRchive", strchive)):
        overlaps = overlapping_pairs(sorted(loci, key=sort_key))
        if overlaps:
            a, b = overlaps[0]
            raise CatalogError("{} overlapping {} locus pairs, first: {} and {}".format(len(overlaps), source, a["trid"], b["trid"]))
    missing = []
    moved = []
    for row in thresholds:
        locus = seen.get(row["trid"])
        if locus is None:
            missing.append(row["trid"])
        elif (locus["chrom"], str(locus["start"]), str(locus["end"])) != (row["chrom"], row["start_hg38_bed0"], row["end_hg38"]):
            moved.append(row["trid"])
    if missing:
        raise CatalogError("thresholds TRIDs not in the catalog: " + ",".join(missing))
    if moved:
        raise CatalogError("thresholds TRIDs with other coordinates in the catalog: " + ",".join(moved))
    tagged = [l["trid"] for l in merged if l["label"].endswith(FAIL_READS_TAG)]

    # write
    prefix = "{}/{}.hg38".format(args.out_dir, args.name)
    outputs = {}
    for key, suffix, strip in (("bed", "hg38.bed", False), ("nofail_bed", "nofail.hg38.bed", True)):
        plain = "{}/{}.{}".format(args.out_dir, args.name, suffix)
        with open(plain, "w") as out:
            for locus in merged:
                label = locus["label"].replace(FAIL_READS_TAG, "") if strip else locus["label"]
                out.write("\t".join([locus["chrom"], str(locus["start"]), str(locus["end"]), label]) + "\n")
        plain_sha = sha256_file(plain)
        subprocess.run([args.bgzip, "-f", plain], check=True)
        gz = plain + ".gz"
        outputs[key] = {
            "file": gz.split("/")[-1],
            "sha256": sha256_file(gz),
            "uncompressed_sha256": plain_sha,
            "include_fail_reads_tag": not strip,
        }
    with open(prefix + ".overlapping_adotto_loci.tsv", "w") as out:
        out.write("chrom\tstart\tend\tadotto_trid\toverlaps_strchive\n")
        for locus, hits in sorted(replaced, key=lambda r: sort_key(r[0])):
            out.write("\t".join([locus["chrom"], str(locus["start"]), str(locus["end"]), locus["trid"], ",".join(hits)]) + "\n")

    per_chrom = {}
    for locus in merged:
        per_chrom[locus["chrom"]] = per_chrom.get(locus["chrom"], 0) + 1
    replaced_by = sorted(set(t for _, hits in replaced for t in hits))
    info = dict(kv.split("=", 1) for kv in args.input_info)
    manifest = {
        "catalog": args.name,
        "recipe": "PacBio adotto_strchive_20250827 (hifi-wdl-resources-v4.0.0 trgt/README.md) with STRchive v2.29.1; "
                  "plain concatenation as PacBio (overlapping Adotto loci kept)",
        "inputs": {
            "adotto": {"file": args.adotto.split("/")[-1], "sha256": sha256_file(args.adotto),
                       "url": info.get("adotto_url", ""), "version": info.get("adotto_version", "")},
            "strchive": {"file": args.strchive.split("/")[-1], "sha256": sha256_file(args.strchive),
                         "url": info.get("strchive_url", ""), "version": info.get("strchive_version", "")},
            "thresholds": {"file": args.thresholds.split("/")[-1], "sha256": sha256_file(args.thresholds)},
        },
        "tools": {"python": platform.python_version(), "bgzip": bgzip_version(args.bgzip),
                  "builder": info.get("builder", "")},
        "outputs": outputs,
        "counts": {
            "adotto_loci": len(adotto),
            "strchive_loci": len(strchive),
            "adotto_loci_overlapping_strchive": len(replaced),
            "strchive_loci_overlapped_by_adotto": len(replaced_by),
            "catalog_loci": len(merged),
            "include_fail_reads_loci": tagged,
            "thresholds_loci": len(thresholds),
            "thresholds_loci_in_catalog_by_id_same_coordinates": len(thresholds) - len(missing) - len(moved),
            "per_chromosome": dict((c, per_chrom.get(c, 0)) for c in CHROMS),
        },
        "checks": ["4 columns", "start < end", "chr1-22,chrX,chrY only", "ID/MOTIFS/STRUC present",
                   "motifs A/C/G/T/N", "STRUC motifs in MOTIFS", "TRIDs unique", "no overlaps within Adotto or within STRchive",
                   "every thresholds TRID present with the thresholds coordinates"],
    }
    with open(prefix + ".manifest.json", "w") as out:
        json.dump(manifest, out, indent=2, sort_keys=True)
        out.write("\n")
    return manifest


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adotto", required=True)
    parser.add_argument("--strchive", required=True)
    parser.add_argument("--thresholds", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--bgzip", default="bgzip")
    parser.add_argument("--input-info", nargs="*", default=[], help="key=value pairs for the manifest")
    args = parser.parse_args(argv)
    try:
        manifest = build(args)
    except CatalogError as err:
        sys.stderr.write("catalog check failed: {}\n".format(err))
        return 1
    c = manifest["counts"]
    print("ok   {} loci ({} Adotto, {} of them overlapping {} STRchive loci, {} STRchive); fail-reads tag: {}; "
          "{}/{} thresholds loci by ID with the same coordinates".format(
              c["catalog_loci"], c["adotto_loci"], c["adotto_loci_overlapping_strchive"],
              c["strchive_loci_overlapped_by_adotto"], c["strchive_loci"], ",".join(c["include_fail_reads_loci"]),
              c["thresholds_loci_in_catalog_by_id_same_coordinates"], c["thresholds_loci"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
