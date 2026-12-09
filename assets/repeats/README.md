# Repeat analysis assets (Lidya)

Files used by the WGS tandem-repeat step (TRGT genotype plus the disease-locus summary).

| File | What | Source | sha256 |
|---|---|---|---|
| `STRchive-disease-loci.v2.29.1.hg38.TRGT.bed` | TRGT repeat catalog, 82 known disease loci, GRCh38 | STRchive v2.29.1 (2026-11-30), `data/catalogs/STRchive-disease-loci.hg38.TRGT.bed`, unchanged | `723b51ae9ec013dc6cc29bdadea6821a49dd1cde02bea1e1ab74becbedef9077` |
| `disease_loci_thresholds.hg38.tsv` | One row per disease locus: gene, disease, inheritance, motifs, normal / intermediate / premutation / pathogenic ranges in repeat units of the pathogenic motif | STRchive v2.29.1 `data/STRchive-loci.json` (sha256 `c86b5bea909120a77cb6314987f9be3dc8dfffaecb20c1731d53e1bf3530eacd`), coordinates from the TRGT BED above so TRIDs match | `9aad982526b90f778026d9d4c6784512f93a6c014fb453857689125c80e4c745` |

## How the thresholds TSV was made

1. `pacbio_build/research/mk_strchive_tsv.py STRchive-loci.json STRchive-disease-loci.hg38.TRGT.bed`
   (one row per STRchive locus, ranges copied as is).
2. Two columns added, `premutation_min` and `premutation_max`, empty except FXS_FMR1.
   STRchive keeps FMR1 45-200 as one intermediate range; its own `details` field and
   GeneReviews NBK1384 split it into intermediate 45-54 and premutation 55-200. The TSV
   uses the split. Every other locus keeps the STRchive values unchanged.
3. `threshold_source` and `curation_note` say where each row came from and what was changed.

Four loci have no size-based pathogenic threshold (HMNR7_VWA1, ADTKD_MUC1, CPEO_POLG,
MODY8_CEL). The summary never computes a status for them: status is `no_call` with the flag
`range_not_defined`.

The ranges are curated literature estimates. STRchive states: "All information should be
verified." Clinical cut-offs shown to users need clinician sign-off.

## Genome-wide catalog

| File | What |
|---|---|
| `build_trgt_catalog.sh` | Builds `adotto_strchive_v2.29.1.nofail.hg38.bed.gz` (937,204 loci) for `--trgt_catalog`: PacBio's `adotto_strchive_20250827` recipe with STRchive v2.29.1 instead of v2.4.4, so all 82 disease loci are in it under their own TRID with the thresholds coordinates. Pinned, sha256-checked downloads (Adotto Zenodo 8329210, STRchive commit `fc170ec`); Adotto loci overlapping a STRchive locus are kept, as PacBio does; the three PacBio `;INCLUDE_FAIL_READS` loci are tagged in the `.hg38.bed.gz` copy and untagged in the `.nofail.` copy TRGT reads; sorted, bgzipped, checked, with a manifest. |
| `build_trgt_catalog.py` | The merge, checks and manifest (called by the script). |
| `tests/test_build_trgt_catalog.sh` | Unit test (no download). |
| `fetch_trgt_catalog.sh` | Downloads PacBio's own `adotto_strchive_20250827` (937,195 loci, STRchive v2.4.4) from the WDL reference bundle and strips the tag; still usable as `--trgt_catalog`. |

PacBio HiFi-human-WGS-WDL v4.1.0 genotypes `adotto_strchive_20250827.hg38.bed.gz` (sha256
`e10bb3ba113749d08467ebfd6f2eb69a93c4b8187652c30121416deaeb37d56e`), only distributed inside
the 3.16 GB reference bundle (Zenodo 10.5281/zenodo.21517827). Its STRchive v2.4.4 part lacks 9
of the 82 v2.29.1 loci, uses older IDs for 5 and older boundaries for 2, which is why pacvar
builds its own. Build, checks, results and how to stage the file on the reference volume:
docs/usage.md, "TRGT repeat catalog". The shipped STRchive catalog above stays the fallback.
The disease summary matches loci by TRID (all 82 with the built and the shipped catalog); older
STRchive IDs and coordinates are only the fallback for other catalogs.

## Licences and attribution

- STRchive data: CC-BY-4.0. Results shown to users must credit STRchive:
  Hiatt L, Weisburd B, Dolzhenko E, et al. STRchive: a dynamic resource detailing population-level
  and locus-specific insights at tandem repeat disease loci. Genome Medicine 2025.
  doi:10.1186/s13073-025-01454-4. https://github.com/dashnowlab/STRchive
- Adotto (only if a genome-wide catalog is used): CC-BY-4.0, Zenodo 8329210.
- TRGT itself is under the PacBio Software License.
