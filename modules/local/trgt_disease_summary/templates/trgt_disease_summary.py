#!/usr/bin/env python3
#
# Lidya: one row per known repeat-disease locus from a TRGT VCF.
#
# Inputs: TRGT genotype VCF (sorted, bgzipped or plain), the thresholds TSV
# (assets/repeats/disease_loci_thresholds.hg38.tsv), output prefix, sample name, the
# minimum number of supporting reads per allele, the find_trgt_dropouts.py TSV, the
# sample karyotype (XX / XY) and the TRGT catalog the VCF was made with (BED, plain or gz).
#
# Catalog matching. The ID match is the intended path: the shipped 82-locus STRchive catalog
# and the genome-wide adotto_strchive_v2.29.1 catalog (assets/repeats/build_trgt_catalog.sh)
# hold every disease locus under its own TRID with the thresholds coordinates, so steps 2 and
# 3 are never used with them. They stay as the fallback for other catalogs, such as PacBio's
# adotto_strchive_20250827, which embeds STRchive v2.4.4 (5 renamed IDs, 9 loci missing):
#   1. the catalog TRID equals the thresholds TRID,
#   2. else it equals an older STRchive ID of the same locus (PREVIOUS_IDS, flag
#      matched_by_previous_id),
#   3. else the catalog locus on the same chromosome that overlaps the disease locus most,
#      if it covers at least half of it (flag matched_by_coordinates). Such a locus (for
#      example a generic Adotto locus at one of the nine STRchive loci added after v2.4.4)
#      can have other boundaries and other motifs than the disease locus, so its alleles are
#      only scored when both boundaries are within COORD_TOLERANCE_BP of the disease locus;
#      otherwise the status is no_call with the flag coordinate_match_unverified.
# An ID or older-ID match is held to the same boundary rule when a catalog is given: a
# locus with the right ID but other boundaries (an older STRchive definition, for example
# CCD_RUNX2 in STRchive v2.4.4 starts 69 bp later) is no_call with the flag
# catalog_boundaries_differ, because a shorter locus can under-count an expansion.
# A disease locus with no catalog match gets status not_in_catalog: TRGT was never asked
# to genotype it, which is different from a no_call. Without a catalog the VCF records are
# used as the catalog (no not_in_catalog then: a missing locus is not_genotyped).
# Outputs: <prefix>.disease_loci.tsv (status normal, intermediate, premutation,
# full_mutation, no_call or not_in_catalog) and <prefix>.disease_loci.plot_ids.txt (comma-joined
# TRIDs that TRGT genotyped, for plotting).
#
# Repeat counts are copies of the pathogenic motif taken from FORMAT/MC, because the
# STRchive ranges are in repeat units of the pathogenic motif, not in bp. Motifs match when
# one is a rotation of the other, with N as a wildcard. If the catalog locus has no
# pathogenic motif in MOTIFS (a generic Adotto locus, or a STRchive v2.4.4 motif list that
# lacks the v2.29.1 pathogenic motif) the status is no_call with the flag
# pathogenic_motif_not_in_catalog: a count from the total length is not the pathogenic-motif
# count the ranges are written in. The allele length / motif length estimate is still shown
# as repeat_count (flag count_from_length). When the motif is in MOTIFS but an allele has no
# MC value, the same estimate is used and the status is kept, with count_from_length.
#
# The last two columns name the TRGT catalog (file name) and whether it is genome-wide, so a
# reader can tell not_in_catalog rows that come from the catalog choice.
#
# A dropped allele must never look normal (a large expansion that no read spans leaves only
# the normal allele in the VCF). So the locus status is no_call when:
#   - any called allele has fewer than min_support reads (flag low_support),
#   - the genotype is partial, for example 0/. (flag partial_genotype),
#   - find_trgt_dropouts.py reports any dropout at the locus, whatever the genotype
#     (strict rule, owner decision 2026-12-09; heterozygous calls included):
#     FullDropout (flag possible_dropout), HaplotypeDropout (one HiPhase haplotype below
#     the coverage; flags possible_dropout and haplotype_dropout) or PhasingDropout (reads
#     present but not assigned to haplotypes; flags possible_dropout and phasing_dropout).
#   - the dropouts table is missing (the TRGT_DROPOUTS step failed) and the call is not
#     heterozygous at a diploid locus (flag dropout_check_unavailable on every row).
# The dropout type is written to the dropout column in every case.
#
# Haplotypes come from HiPhase (HP tags on the spanning reads). Without phasing every
# covered diploid locus is a PhasingDropout, so every call at such a locus becomes no_call.
#
# The locus status is the worst allele status (allele level). At an AR locus, or an XR locus
# in an XX sample, exactly one allele in the pathogenic range is a carrier state: the status
# stays full_mutation and the flag monoallelic_recessive says so. Read the status together
# with inheritance and genotype.
#
# This file is a Nextflow template: it must contain no dollar signs and no backslashes, so
# TAB and newline are written as chr(9) and chr(10).

import gzip
import sys

TAB = chr(9)
NL = chr(10)

# STRchive IDs renamed after v2.4.4 (the version inside adotto_strchive_20250827):
# current ID -> older IDs of the same locus.
PREVIOUS_IDS = {
    "ALS_NIPA1": ["ALS1_NIPA1"],
    "CHNG3_MIR7-2": ["pre-MIR7-2_CHNG3"],
    "SCA51_THAP11": ["SCA_THAP11"],
    "SPD1_HOXD13": ["SD5_HOXD13"],
    "XLID_SOX3": ["XLMR_SOX3"],
}

# share of the disease locus a catalog locus must cover for a coordinate match
MIN_COORD_OVERLAP = 0.5
# a coordinate match is scored only when both boundaries are this close (bp)
COORD_TOLERANCE_BP = 10

STATUS_RANK = {"no_call": 0, "normal": 1, "intermediate": 2, "premutation": 3, "full_mutation": 4}

OUT_COLUMNS = [
    "sample", "karyotype", "trid", "gene", "disease", "inheritance", "chrom", "start", "end",
    "reference_motif", "pathogenic_motifs", "genotype",
    "allele1_length_bp", "allele1_repeat_count", "allele1_support_reads", "allele1_status",
    "allele2_length_bp", "allele2_repeat_count", "allele2_support_reads", "allele2_status",
    "normal_range", "intermediate_range", "premutation_range", "pathogenic_range",
    "status", "flags", "dropout", "threshold_source", "trgt_catalog", "trgt_catalog_genome_wide",
]

# Every dropout type is no_call whatever the genotype (strict rule); the haplotype-level
# types also keep their own flag.
DROPOUT_FULL = "FullDropout"
DROPOUT_HAPLOTYPE_FLAGS = {"HaplotypeDropout": "haplotype_dropout", "PhasingDropout": "phasing_dropout"}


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
    """True when b is the same repeat unit as a: b equals a rotation of a (the same unit read
    in another phase, e.g. GAA and AAG), or b matches a base for base with N in either motif
    matching any base (e.g. GCN and GCC). Rotation and N are never combined: N stands for one
    codon position, and rotating it lets a different codon match (CNG, a rotation of the
    polyalanine GCN, matched the polyglutamine CAG next to it at RUNX2, and the two tracts
    were added up into a false full mutation)."""
    a = a.upper()
    b = b.upper()
    if not a or len(a) != len(b):
        return False
    for shift in range(len(a)):
        if a[shift:] + a[:shift] == b:
            return True
    return all(x == y or x == "N" or y == "N" for x, y in zip(a, b))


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


def info_trid(info, default):
    """TRID from a VCF INFO string without parsing every key."""
    for item in info.split(";"):
        if item.startswith("TRID="):
            return item[5:]
    return default


def read_catalog(path):
    """TRGT catalog BED (plain or gz): list of (chrom, start, end, trid)."""
    entries = []
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            cols = line.rstrip(NL).split(TAB)
            if len(cols) < 4:
                continue
            start = to_int(cols[1])
            end = to_int(cols[2])
            if start is None or end is None:
                continue
            entries.append((cols[0], start, end, parse_label_id(cols[3])))
    return entries


def boundaries_close(locus, c_start, c_end):
    start = locus["start_hg38_bed0"]
    end = locus["end_hg38"]
    if start is None or end is None:
        return False
    return abs(c_start - start) <= COORD_TOLERANCE_BP and abs(c_end - end) <= COORD_TOLERANCE_BP


def match_catalog(loci, entries, check_id_boundaries=True):
    """Per thresholds TRID: (catalog TRID, how, boundaries_agree) with how in id /
    previous_id / coordinates, or (None, '', False) when the catalog has no such locus.
    boundaries_agree: both catalog boundaries within COORD_TOLERANCE_BP of the locus (always
    True for an ID match when check_id_boundaries is False)."""
    by_id = {}
    for entry in entries:
        by_id.setdefault(entry[3], entry)
    wanted_chroms = set(locus.get("chrom", "") for locus in loci)
    by_chrom = {}
    for entry in entries:
        if entry[0] in wanted_chroms:
            by_chrom.setdefault(entry[0], []).append(entry)
    matches = {}
    for locus in loci:
        trid = locus["trid"]
        if trid in by_id:
            entry = by_id[trid]
            agree = boundaries_close(locus, entry[1], entry[2]) if check_id_boundaries else True
            matches[trid] = (trid, "id", agree)
            continue
        old = [o for o in PREVIOUS_IDS.get(trid, []) if o in by_id]
        if old:
            entry = by_id[old[0]]
            agree = boundaries_close(locus, entry[1], entry[2]) if check_id_boundaries else True
            matches[trid] = (old[0], "previous_id", agree)
            continue
        start = locus["start_hg38_bed0"]
        end = locus["end_hg38"]
        best = None
        best_overlap = 0
        if start is not None and end is not None and end > start:
            for chrom, c_start, c_end, c_trid in by_chrom.get(locus.get("chrom", ""), []):
                overlap = min(end, c_end) - max(start, c_start)
                if overlap > best_overlap:
                    best = (c_trid, c_start, c_end)
                    best_overlap = overlap
            if best is not None and best_overlap >= MIN_COORD_OVERLAP * (end - start):
                matches[trid] = (best[0], "coordinates", boundaries_close(locus, best[1], best[2]))
                continue
        matches[trid] = (None, "", False)
    return matches


def read_vcf(path, sample_name, keep=None):
    """Return list of records: dict(chrom, pos, end, trid, motifs, fmt).
    keep: set of TRIDs to keep (None = all). A genome-wide VCF has about a million records;
    only the disease loci are kept in memory."""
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
            if keep is not None and info_trid(cols[7], cols[2]) not in keep:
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


def parse_label_id(label):
    for part in label.split(";"):
        if part.startswith("ID="):
            return part[3:]
    return label


def read_dropouts(path):
    """find_trgt_dropouts.py output: TRID -> dropout type ('' when only fail reads).
    None when there is no dropouts table (the dropout check is unavailable)."""
    if not path or path in ("-", "NO_FILE", "[]"):
        return None
    dropouts = {}
    with open(path) as handle:
        header = None
        for line in handle:
            line = line.rstrip(NL)
            if not line:
                continue
            cols = line.split(TAB)
            if header is None:
                header = cols
                continue
            row = dict(zip(header, cols))
            trid = parse_label_id(row.get("trid", ""))
            if trid:
                dropouts[trid] = row.get("dropout", "").strip()
    return dropouts


def gt_alleles(gt):
    return [a for a in gt.replace("|", "/").split("/") if a != ""]


def allele_counts(rec, locus):
    """Per allele: (length_bp, repeat_count, support, counted_from_length)."""
    fmt = rec["fmt"]
    gt = fmt.get("GT", ".")
    called = [a for a in gt_alleles(gt) if a != "."]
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


def expected_ploidy(chrom, karyotype):
    """Diploid except chrX and chrY in an XY sample (haploid) and chrY in an XX sample."""
    name = chrom[3:] if chrom.startswith("chr") else chrom
    if name == "Y":
        return 1 if karyotype == "XY" else 0
    if name == "X" and karyotype == "XY":
        return 1
    return 2


def is_recessive_for(inheritance, karyotype):
    modes = set(m.strip() for m in inheritance.split(",") if m.strip())
    if modes == set(["AR"]):
        return True
    return modes == set(["XR"]) and karyotype == "XX"


def locus_fields(locus, sample_name, karyotype, ref_motif):
    """Row fields that come from the thresholds TSV; allele fields empty."""
    row = dict((c, "") for c in OUT_COLUMNS)
    row.update({
        "sample": sample_name,
        "karyotype": karyotype,
        "trid": locus["trid"],
        "gene": locus.get("gene", ""),
        "disease": locus.get("disease", ""),
        "inheritance": locus.get("inheritance", ""),
        "chrom": locus.get("chrom", ""),
        "start": "" if locus["start_hg38_bed0"] is None else str(locus["start_hg38_bed0"]),
        "end": "" if locus["end_hg38"] is None else str(locus["end_hg38"]),
        "reference_motif": ref_motif,
        "pathogenic_motifs": locus.get("pathogenic_motifs", ""),
        "normal_range": fmt_range(locus["benign_min"] if locus["benign_min"] is not None else locus["normal_min"],
                                  max([v for v in (locus["benign_max"], locus["normal_max"]) if v is not None], default=None)),
        "intermediate_range": fmt_range(locus["intermediate_min"], locus["intermediate_max"]),
        "premutation_range": fmt_range(locus["premutation_min"], locus["premutation_max"]),
        "pathogenic_range": fmt_range(locus["pathogenic_min"], locus["pathogenic_max"]),
        "threshold_source": locus.get("threshold_source", ""),
    })
    return row


def not_in_catalog_row(locus, sample_name, karyotype, ref_motif, catalog_info):
    row = locus_fields(locus, sample_name, karyotype, ref_motif)
    row.update(catalog_info)
    row["status"] = "not_in_catalog"
    row["flags"] = "not_in_catalog"
    return row


def summarise(vcf_path, thresholds_path, prefix, sample_name, min_support,
              dropouts_path="", karyotype="", catalog_path="", catalog_name="", genome_wide=""):
    loci = read_thresholds(thresholds_path)
    with_catalog = bool(catalog_path) and catalog_path not in ("-", "NO_FILE", "[]")
    catalog_info = {
        "trgt_catalog": catalog_name or (catalog_path.split("/")[-1] if with_catalog else ""),
        "trgt_catalog_genome_wide": genome_wide,
    }
    if with_catalog:
        matches = match_catalog(loci, read_catalog(catalog_path))
        keep = set(m[0] for m in matches.values() if m[0] is not None)
        records = read_vcf(vcf_path, sample_name, keep)
    else:
        records = read_vcf(vcf_path, sample_name)
        # VCF positions are not the catalog BED coordinates: an ID match is trusted as is
        matches = match_catalog(loci, [(r["chrom"], r["pos"] - 1, r["end"], r["trid"]) for r in records],
                                check_id_boundaries=False)
    dropouts = read_dropouts(dropouts_path)
    dropout_check = dropouts is not None
    if not dropout_check:
        dropouts = {}
    by_trid = {r["trid"]: r for r in records}
    plot_ids = []
    rows = []
    for locus in loci:
        flags = set()
        patho = [m for m in locus.get("pathogenic_motifs", "").split(",") if m]
        ref_motif = locus.get("reference_motif", "")
        if patho and ref_motif and not all(motif_match(ref_motif, p) for p in patho):
            flags.add("motif_dependent_review")
        catalog_trid, how, boundaries_agree = matches.get(locus["trid"], (None, "", False))
        if with_catalog and catalog_trid is None:
            # TRGT was never asked to genotype this locus: not a no_call
            rows.append(not_in_catalog_row(locus, sample_name, karyotype, ref_motif, catalog_info))
            continue
        rec = by_trid.get(catalog_trid) if catalog_trid is not None else None
        genotype = ""
        alleles = []
        # the dropouts TSV uses the catalog TRID, which is the VCF TRID
        dropout = dropouts.get(catalog_trid if catalog_trid is not None else locus["trid"], "")
        if how == "previous_id":
            flags.add("matched_by_previous_id")
        elif how == "coordinates":
            flags.add("matched_by_coordinates")
        # the status needs the pathogenic-motif count (MC) of a locus with the disease
        # locus boundaries; anything else is not scored (see the header)
        unscored = False
        if how == "coordinates" and not boundaries_agree:
            flags.add("coordinate_match_unverified")
            unscored = True
        elif how in ("id", "previous_id") and not boundaries_agree:
            flags.add("catalog_boundaries_differ")
            unscored = True
        if rec is not None and patho and not any(
                motif_match(p, m) for p in patho for m in rec["motifs"]):
            flags.add("pathogenic_motif_not_in_catalog")
            unscored = True
        if rec is None:
            flags.add("not_genotyped")
        else:
            genotype, alleles = allele_counts(rec, locus)
            if not alleles:
                flags.add("no_genotype")
            else:
                plot_ids.append(rec["trid"])
        statuses = []
        for length, count, support, from_length in alleles:
            if from_length:
                flags.add("count_from_length")
            allele_status = "no_call" if unscored else classify(count, locus, flags)
            if support is None or support < min_support:
                # applied per allele: one allele with no reads must not hide behind the other
                flags.add("low_support")
                allele_status = "no_call"
            statuses.append(allele_status)
        tokens = gt_alleles(genotype)
        if alleles and "." in tokens:
            flags.add("partial_genotype")
        called_idx = [a for a in tokens if a != "."]
        heterozygous = len(alleles) >= 2 and len(set(called_idx)) >= 2
        dropout_no_call = False
        if dropout == DROPOUT_FULL:
            dropout_no_call = True
        elif dropout in DROPOUT_HAPLOTYPE_FLAGS:
            flags.add(DROPOUT_HAPLOTYPE_FLAGS[dropout])
            dropout_no_call = True
        elif not dropout_check:
            flags.add("dropout_check_unavailable")
            if alleles and not heterozygous and expected_ploidy(locus.get("chrom", ""), karyotype) == 2:
                dropout_no_call = True
        if dropout_no_call:
            flags.add("possible_dropout")
        if (not alleles or "range_not_defined" in flags or "no_call" in statuses
                or "partial_genotype" in flags or dropout_no_call or unscored):
            status = "no_call"
        else:
            status = max(statuses, key=lambda s: STATUS_RANK[s])
        if (status == "full_mutation" and len(statuses) == 2
                and statuses.count("full_mutation") == 1
                and is_recessive_for(locus.get("inheritance", ""), karyotype)):
            flags.add("monoallelic_recessive")

        def allele_field(i, j):
            if i >= len(alleles):
                return ""
            v = alleles[i][j]
            return "" if v is None else str(v)

        row = locus_fields(locus, sample_name, karyotype, ref_motif)
        row.update(catalog_info)
        row.update({
            "genotype": genotype,
            "allele1_length_bp": allele_field(0, 0),
            "allele1_repeat_count": allele_field(0, 1),
            "allele1_support_reads": allele_field(0, 2),
            "allele1_status": statuses[0] if len(statuses) > 0 else "",
            "allele2_length_bp": allele_field(1, 0),
            "allele2_repeat_count": allele_field(1, 1),
            "allele2_support_reads": allele_field(1, 2),
            "allele2_status": statuses[1] if len(statuses) > 1 else "",
            "status": status,
            "flags": ",".join(sorted(flags)),
            "dropout": dropout,
        })
        rows.append(row)

    with open(prefix + ".disease_loci.tsv", "w") as out:
        out.write(TAB.join(OUT_COLUMNS) + NL)
        for row in rows:
            out.write(TAB.join(row[c] for c in OUT_COLUMNS) + NL)
    with open(prefix + ".disease_loci.plot_ids.txt", "w") as out:
        out.write(",".join(plot_ids) + NL)


def write_versions(process):
    """versions.yml for Nextflow: eval outputs are not allowed with a Python template."""
    import platform
    with open("versions.yml", "w") as out:
        out.write(chr(34) + process + chr(34) + ":" + NL + "    python: " + platform.python_version() + NL)


def main(argv):
    if len(argv) < 4:
        sys.stderr.write("usage: trgt_disease_summary.py <vcf> <thresholds.tsv> <prefix> <sample>"
                         " [min_support] [dropouts.tsv] [karyotype] [catalog.bed]"
                         " [catalog_name] [genome_wide true|false]" + NL)
        return 2
    min_support = int(argv[4]) if len(argv) > 4 and argv[4] else 2
    dropouts_path = argv[5] if len(argv) > 5 else ""
    karyotype = argv[6] if len(argv) > 6 else ""
    catalog_path = argv[7] if len(argv) > 7 else ""
    catalog_name = argv[8] if len(argv) > 8 else ""
    genome_wide = argv[9] if len(argv) > 9 else ""
    summarise(argv[0], argv[1], argv[2], argv[3], min_support, dropouts_path, karyotype,
              catalog_path, catalog_name, genome_wide)
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(main(sys.argv[1:]))
    write_versions("${task.process}")
    sys.exit(main(["${vcf}", "${thresholds}", "${prefix}", "${meta.id}", "${min_support}", "${dropouts}", "${karyotype}", "${catalog}", "${meta2.id}", "${meta2.genome_wide}"]))
