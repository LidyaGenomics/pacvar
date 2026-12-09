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

## Genome-wide catalog (PacBio WDL default)

PacBio HiFi-human-WGS-WDL v4.1.0 genotypes the genome-wide catalog
`adotto_strchive_20250827.hg38.bed.gz` (937,195 loci; STRchive v2.4.4 plus Adotto, sha256
`e10bb3ba113749d08467ebfd6f2eb69a93c4b8187652c30121416deaeb37d56e`). It is only distributed
inside the 3.16 GB reference bundle (Zenodo 10.5281/zenodo.21517827), so it is not shipped
here. `fetch_trgt_catalog.sh <dir>` downloads just that member, checks it, strips the
`;INCLUDE_FAIL_READS` tag as the WDL does, and writes
`<dir>/adotto_strchive_20250827.nofail.hg38.bed.gz` for `--trgt_catalog` (docs/usage.md; the
`k8s` profile already points at a path on the reference volume). The shipped STRchive
catalog above stays the fallback. The disease summary matches loci by TRID, by the older
STRchive v2.4.4 ID for renamed loci, then by coordinates; STRchive v2.29.1 loci the catalog
lacks get status `not_in_catalog`.

## Licences and attribution

- STRchive data: CC-BY-4.0. Results shown to users must credit STRchive:
  Hiatt L, Weisburd B, Dolzhenko E, et al. STRchive: a dynamic resource detailing population-level
  and locus-specific insights at tandem repeat disease loci. Genome Medicine 2025.
  doi:10.1186/s13073-025-01454-4. https://github.com/dashnowlab/STRchive
- Adotto (only if the genome-wide catalog is used): CC-BY-4.0, Zenodo 8329210.
- TRGT itself is under the PacBio Software License.
