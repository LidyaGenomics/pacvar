# PGx coverage gate assets

Used by `PGX_COVERAGE_GATE` (modules/local/pgx_coverage_gate), see docs/output.md "PGx coverage gate".

## starphase_genes.hg38.bed

One region per pb-StarPhase 2.3.0 gene (database `pbstarphase_20261030.json.gz`, 35 genes), GRCh38,
UCSC contig names, BED half-open (`chrom start end gene`), no header (mosdepth `--by` reads it as is).

- Source: MANE v1.5 (NCBI / EMBL-EBI), `MANE.GRCh38.v1.5.summary.txt.gz`, the genomic span of the
  MANE Select transcript (`chr_start - 1`, `chr_end`).
- MT-RNR1 has no MANE entry: rCRS NC_012920.1 648..1601 (NCBI Gene 4549), written as `chrM 647 1601`.
- HLA-DRB3 and HLA-DRB4 are not in this file: their MANE Select transcripts are on GRCh38 alternate
  loci only (NT_113891.3, NT_167247.2), which the primary-assembly BAM does not contain. They are
  listed in `starphase_genes_not_gated.tsv` instead.

Regenerate (from a MANE summary file):

```bash
zcat MANE.GRCh38.v1.5.summary.txt.gz | awk -F'\t' -v OFS='\t' -v g=CYP2C19 \
  '$4==g && $10=="MANE Select" {c=$11; sub(/^NC_0+/,"",c); sub(/\..*/,"",c);
   if (c=="23") c="X"; print "chr"c, $12-1, $13, g}'
```

## starphase_genes_not_gated.tsv

StarPhase genes the gate does not measure, with the reason (`#gene reason`). They get
`callable = not_gated` in `<sample>.pgx_coverage.tsv`. Every StarPhase gene must be in exactly one
of the two files: a gene in neither (for example a new gene in a newer StarPhase database) fails
the gate, and with it the pgx branch, instead of passing unmeasured.
