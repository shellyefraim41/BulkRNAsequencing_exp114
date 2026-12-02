# Colunga2019 (+ Cliff2017): hPSC-derived splanchnic mesoderm and mesothelium lineage (human, WA09)

Two papers from the Dalton lab, using the same WA09 hESC line and the same splanchnic mesoderm (SplM) protocol.

| | Colunga et al. 2019 | Cliff et al. 2017 |
|---|---|---|
| Title | Human Pluripotent Stem Cell-Derived Multipotent Vascular Progenitors of the Mesothelium Lineage Have Utility in Tissue Engineering and Repair | MYC controls human pluripotent stem cell fate decisions through regulation of metabolic flux |
| Journal | Cell Rep (2019) | Cell Stem Cell (2017) |
| PMID / PMCID | 30840882 / PMC6585464 | 28965765 / PMC5644510 |
| DOI | 10.1016/j.celrep.2019.02.016 | 10.1016/j.stem.2017.08.018 |
| GEO | GSE113090 | GSE101655 |
| Output file | `expr.tsv` | `expr_GSE101655.tsv` |

`samples.tsv` covers both files. Its column `file` says which expression file each sample is in.

## Raw files (`raw/`)
- GSE113090: `GSE113090_Dalton_HumanCounts.txt.gz` (batch A), plus these 7 single-sample count files (batch B): `..._MesoT_day18_counts_rep1/2`, `..._MesoT_FCS_counts_rep1/2`, `..._MLC_counts_rep1/2`, `..._ESC_der_SMC_counts_rep1`. Also `GSE113090_Dalton_MouseCounts.txt.gz` (not used) and the series matrices `GSE113090-GPL16791/GPL17021/GPL18573_series_matrix.txt.gz`. The ChIP-seq bigWigs were not downloaded.
- GSE101655: `GSE101655_MESO-hESC_FPKM.txt.gz` (used), plus `DE-`, `NPC-` and `NCSC-hESC_FPKM.txt.gz` (downloaded, not used) and `GSE101655_series_matrix.txt.gz`.

## Value types
- **`expr.tsv` (GSE113090): raw read counts** (integers, not normalized). Reads were mapped to hg19 with TopHat/HISAT2 and counted per Ensembl gene with featureCounts or HTSeq. Batch A and batch B were counted separately, against different Ensembl annotations (56,299 vs 63,677 gene IDs).
- **`expr_GSE101655.tsv` (GSE101655): FPKM, Cuffdiff condition-level values** from the MESO-vs-hESC Cuffdiff run (hg19, TopHat 2.0.13). GEO gives **no per-replicate values**. Each column is the Cuffdiff estimate for the condition (2 biological replicates pooled). The columns are named `WA09_hESC` and `SplM_d4`. Only the FPKM columns were kept. The Cuffdiff log2FC and p/q values in the raw file were dropped.

## Gene mapping
- **GSE113090**: kept only Ensembl IDs present in both batches (inner join): 53,243 IDs. Dropped: 3,056 batch-A-only and 10,434 batch-B-only IDs. No clean-list marker was lost. Symbols come from the **Ensembl 114 GTF** (`reference/Homo_sapiens.GRCh38.114.gtf.gz`, the annotation used for our data): 37,444 IDs. For IDs retired since hg19, the fallback was `org.Hs.eg.db` ENSEMBL→SYMBOL (2,912 IDs). 12,887 IDs had no symbol and were dropped; these are mostly retired or unnamed non-coding hg19 genes. `gene_id` lists every Ensembl ID merged into the symbol, separated by `;`.
- **GSE101655**: the source gives Cufflinks gene symbols, with XLOC IDs but no Ensembl IDs, so there is no `gene_id` column.
  - 669 multi-gene loci (for example `"CFC1,CFC1B"` and `"HOXB2,HOXB3,HOXB4"`) were dropped, because their FPKM cannot be assigned to one gene. **Clean-list genes CFC1 and HOXB4 are therefore missing from this file.**
  - 3,059 symbols were not current Ens114 names. 1,625 of them were updated through a unique `org.Hs.eg.db` alias → Ensembl ID → Ens114 name. One was fixed by hand: TDGF1 → CRIPTO, because the alias is ambiguous with CRIPTO3. The other 1,434 were kept as given.
- Symbols follow Ens114, the same names as our data. **TDGF1 appears as `CRIPTO`.**

## Duplicates
- GSE113090: 1,996 rows had a duplicate symbol and were **summed** (counts). Final: 38,360 genes.
- GSE101655: 2,052 rows had a duplicate symbol and were collapsed by taking the **max** (FPKM). Final: 21,743 genes.

## Samples and mapping (see `samples.tsv`)
- **hPSC reference**: `WA09_hESC` (GSE101655).
- **CV (match)**: `SplM_d4`. This is splanchnic mesoderm at day 4 (WNT3a 25 ng/ml + BMP4 100 ng/ml), ISL1+/NKX2-5+/GATA4+ and OCT4/SOX2/NANOG−. It is the closest population to our CV, and arguably to our LPM, because it is a day-4 BMP4/WNT mesoderm without cardiac maturation. It is also the starting population of MesoT.
- **pSp-LPM (match)**: MesoT at day 18 and day 22. MesoT is SplM d4 followed by WNT3a + BMP4 + 4 µM RA for 14–18 more days. It is WT1/TBX18/TCF21+, mesenchymal (post-EMT) mesothelium-lineage. **Stage caveat:** these cells are 2–3 weeks later than our day-4 pSp-LPM.
- **pSp-LPM (other)**: MesoT expanded in 10% FBS (passage 4).
- **other / none**: MLCs (epithelial mesothelium-like cells, also RA-induced, arguably related to pSp-LPM but late) and the SplM-derived smooth muscle sample (n=1).
- **No LBM or Forelimb counterpart** in this dataset.
- **Mouse samples left out**: the 4 E15.5 Wt1-lineage mesothelium samples from heart, lung, liver and gut (GSM3096399–402, `GSE113090_Dalton_MouseCounts.txt.gz`). Their column names say E14.5, but GEO and the paper say E15.5.

## Caveats
- **Possible double-counting.** GEO lists GSM3096389 and GSM3096390 (MesoT day 18 rep1 and rep2) as the source of both `hPSC.MesoT_Rep1/Rep3` (batch A) and `Dalton_MesoT_day18_counts_rep1/2` (batch B). The counts are not identical (log-count r ≈ 0.93), so they are probably the same RNA processed twice. Do not treat `MesoT_d18_rep*_A` and `MesoT_d18_rep*_B` as independent replicates. Batch A and batch B also differ in annotation and processing, so expect a batch effect between them.
- GEO titles batch-A MLCs "MesoT-derived MLC". In the paper's Methods, MLCs are made from SplM, and MesoT can then be made from MLCs. The title is ambiguous.
- Library depth varies about 3-fold. MLC_B, sequenced on NextSeq, has about 66–71 M counted reads. The others have 21–31 M.
- GSE101655 has no per-replicate data. Within-group variance cannot be estimated, and FPKM is not on the same scale as counts.
- The hESC FPKM differs between the four GSE101655 Cuffdiff runs (one per lineage). Only the MESO-vs-hESC run was used, so the hESC and SplM values are internally consistent.

## Markers (`markers.tsv`)
- From Colunga 2019, for MesoT: **TBX18** (with WT1 and TCF21, Fig. 1B,C) and **NT5E** (CD73; a MesoT surface marker absent on SplM, Fig. 4E–G).
- From Cliff 2017: SplM identity is defined only by ISL1, GATA4 and NKX2-5, all of which are already in our clean list, so it adds no marker.

Prepared with `code/prep_Colunga_Mori_Nemec.R` (expression/DE tables; one script for Colunga2019, Mori2019 and Nemec2017) and `code/meta_Colunga_Mori_Nemec.py` (samples/markers). The R script reads two helper files that were kept in the session scratchpad: an Ens114 gene_id/gene_name/biotype table extracted from `reference/Homo_sapiens.GRCh38.114.gtf.gz`, and NCBI `Mus_musculus.gene_info.gz` (https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/).
