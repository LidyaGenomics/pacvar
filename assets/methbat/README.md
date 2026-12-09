# MethBat regions (Lidya)

`cpgIslandExt.sorted.hg38.tsv`: the GRCh38 CpG islands that PacBio HiFi-human-WGS-WDL v4.1.0
profiles with `methbat profile` (its `methbat_region_tsv`). pacvar uses it unless
`--methbat_regions` names another regions TSV.

- Content: the UCSC hg38 `cpgIslandExt` track reformatted by PacBio as a "blank" MethBat
  profile (columns `chrom`, `start`, `end`, `cpg_label`; 32,038 islands plus the header).
  5mC / CpG only.
- Source: MethBat `data/cpgIslandExt.sorted.hg38.tsv`; the file is identical at MethBat
  v0.15.0 (the copy in the PacBio reference bundle) and v1.2.0 (the version pacvar runs):
  https://raw.githubusercontent.com/PacificBiosciences/MethBat/refs/tags/v1.2.0/data/cpgIslandExt.sorted.hg38.tsv
- Also in the PacBio reference bundle `hifi-wdl-resources-v4.0.0-GRCh38.tar`
  (`GRCh38/methbat/cpgIslandExt.sorted.hg38.tsv`), Zenodo record 21517827,
  doi:10.5281/zenodo.21517827, CC-BY-4.0. The island coordinates are UCSC Genome Browser
  annotation data (Gardiner-Garden and Frommer criteria, UCSC `cpgIslandExt` table), which
  UCSC makes freely available.
- Size 1,066,043 bytes, sha256
  `ae4b085ca4a8de39a459bccee149e3aca9e7a68894b2abf1d08bfb3132b55050`.
