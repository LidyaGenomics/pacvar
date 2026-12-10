# DeepVariant PAR regions (Lidya)

`GRCh38_PAR.bed`: the GRCh38 pseudoautosomal regions, passed to DeepVariant 1.10 as
`--par_regions_bed` for XY samples together with `--haploid_contigs=chrX,chrY`. DeepVariant
treats chrX / chrY as haploid (no heterozygous genotypes) and the regions in this BED as
diploid. XX samples get neither flag. pacvar uses this file unless `--deepvariant_par_bed`
names another BED.

- Content: four 0-based, half-open BED intervals with a name column:

  | chrom | start | end | name | 1-based (GRC) |
  | --- | --- | --- | --- | --- |
  | chrX | 10000 | 2781479 | PAR1 | chrX:10,001-2,781,479 |
  | chrX | 155701382 | 156030895 | PAR2 | chrX:155,701,383-156,030,895 |
  | chrY | 10000 | 2781479 | PAR1 | chrY:10,001-2,781,479 |
  | chrY | 56887902 | 57217415 | PAR2 | chrY:56,887,903-57,217,415 |

- Source: the Genome Reference Consortium GRCh38 PAR definitions (GRC "Pseudoautosomal
  regions" page, https://www.ncbi.nlm.nih.gov/grc/human, GRCh38.p14 assembly report
  PAR#1 / PAR#2 rows for chrX and chrY).
- Cross-checks (2026-12-11):
  - The PacBio sawfish expected copy-number BEDs shipped in `assets/sawfish/expected_cn/`
    use the same boundaries (PAR1 ends at 2781479, PAR2 starts at 155701382 on chrX and
    56887902 on chrY).
  - Google's DeepVariant XY case-study BED
    (https://storage.googleapis.com/deepvariant/case-study-testdata/GRCh38_PAR.bed, used in
    `docs/deepvariant-xy-calling-case-study.md` at r1.10) has the same outer PAR1 limits and
    the same chrY PAR2, but splits PAR1 into six pieces around reference N gaps (no reads
    map there, so no call changes) and starts chrX PAR2 at 155701383, one base after the
    GRC start. This file keeps the contiguous GRC intervals so the GRC first base of chrX
    PAR2 stays diploid.
- In `GCA_000001405.15_GRCh38_no_alt_analysis_set` the chrY PARs are hard-masked (N), so PAR
  reads align to chrX and the chrY rows only make the file complete.
- Size 106 bytes, sha256
  `d4b14034bd4fe3cac50cde520c8ecc41c9678902d6ec80809c8bd62a2a5422c4`.
