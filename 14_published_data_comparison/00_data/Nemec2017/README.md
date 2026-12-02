# Nemec2017: forelimb vs hindlimb bud, and Pitx1-/- hindlimb (MOUSE, edgeR DE tables only)

- **Paper**: Nemec S, et al. *Pitx1 directly modulates the core limb development program to implement hindlimb identity.* Development 2017;144(18):3325-3335.
- **PMID**: 28807899. Not in PMC.
- **DOI**: 10.1242/dev.154864
- **GEO**: GSE100727 (RNA-seq).
- **Raw files** (`raw/`):
  - `GSE100727_FLe105_vs_HLe110_GLMRobustDisp_edgeR.txt.gz`
  - `GSE100727_HLe110Pitx1_WT_vs_KO_GLMRobustDisp_edgeR.txt.gz`
  - `GSE100727_HLe115Pitx1_WT_vs_KO_GLMRobustDisp_edgeR.txt.gz`
  - `GSE100727_series_matrix.txt.gz`

## Value type
**Differential expression only. There is no `expr.tsv`.** Processing: STAR to GRCm38 (Ensembl 87), featureCounts, then edgeR with robust dispersion, a GLM with replicate batch, and a likelihood-ratio test. `de.tsv` holds, for each comparison:
- `log2FC` (edgeR logFC)
- `logCPM`
- `pvalue`
- `FDR`

The values are exactly as provided, in long format with the columns `comparison`, `mouse_gene_id`, `mouse_gene`, `gene`, `log2FC`, `logCPM`, `pvalue`, `FDR`. The LR statistic was not kept.

The raw tables also hold per-replicate CPM columns (3 vs 3 samples per comparison). These were **not** exported, as instructed, but they could be extracted later if per-sample values are needed.

## DIRECTION: read this before using log2FC
| comparison | log2FC = | positive means |
|---|---|---|
| `FLe105_vs_HLe110` | log2(HL E11.0 / FL E10.5) | **higher in HINDLIMB** |
| `HLe110_Pitx1_WT_vs_KO` | log2(Pitx1-KO / WT), E11.0 HL | higher in Pitx1-null HL |
| `HLe115_Pitx1_WT_vs_KO` | log2(Pitx1-KO / WT), E11.5 HL | higher in Pitx1-null HL |

The file names suggest the opposite direction, so the sign was checked against the data in each file:
- **FL vs HL**: Pitx1 is +9.22, Tbx4 +4.42 and Tbx5 −11.48. logFC correlates with log2(mean HL CPM / mean FL CPM) at r = 0.94, and the sign agrees for 100% of genes with |logFC| > 1.
- **KO tables**: Pitx1 is −2.48 at E11.0 and −2.05 at E11.5. Tbx4 is −1.21 at both stages, and the paper says Pitx1-/- hindlimbs are deficient in Tbx4. logFC correlates with log2(KO/WT CPM) at r = 0.98 and 0.97, with 100% sign agreement.

The paper's accessible text does not state the sign convention.

## Gene mapping (mouse → human)
- The mouse gene is taken from the Ensembl ID. In order:
  1. babelgene's Ensembl→symbol table
  2. NCBI `Mus_musculus.gene_info` Ensembl cross-references
  3. the file's symbol, updated through a unique NCBI synonym
- `gene` is the **one-to-one human ortholog** from babelgene 22.9 (support ≥ 3). Human pseudogene partners were removed first, and human symbols use Ensembl 114 names. This is the same procedure as for Mori2019.

| comparison | rows in file | with 1:1 ortholog | dropped (no 1:1) | duplicate human gene removed |
|---|---|---|---|---|
| FLe105_vs_HLe110 | 13,540 | 11,461 | 2,079 | 2 (PALM2AKAP2, NAV1) |
| HLe110_Pitx1_WT_vs_KO | 14,027 | 11,518 | 2,509 | 1 (NAV1) |
| HLe115_Pitx1_WT_vs_KO | 13,478 | 11,747 | 1,731 | 1 (NAV1) |

- **Duplicates**: a DE statistic cannot be summed. When two mouse Ensembl IDs mapped to the same human gene, the row with the **highest logCPM** was kept. Final `de.tsv`: 34,722 rows.
- The tables appear to be pre-filtered for expression, with about 13.5–14 k genes each. Lowly expressed genes are absent.

## Samples and mapping (see `samples.tsv`; one row per side of each comparison)
- FL E10.5 (33–36 somites) maps to **Forelimb**. HL E11.0 (38–42 somites) maps to **LBM**, because our untreated LBM looks hindlimb-like. Both are `match`, 3 replicates each, CD1 mice. The paper chose these stages as morphologically matched: buds fully emerged, before the paddle stage.
- Pitx1-/- and WT hindlimbs at E11.0 and E11.5 (BALB/c, 3 vs 3) are `other`. Their WT side is labelled LBM for reference.
- **No undifferentiated reference** in this dataset.
- Library types differ between comparisons. The E11.0 samples are ribo-depleted and stranded. The E11.5 samples are polyA-selected, and one replicate pair is unstranded.

## Markers (`markers.tsv`)
- **RXFP1**: hindlimb-restricted (log2FC > 3), Results/Fig. 1. In `de.tsv` it is +7.66 toward HL, FDR 3.9e-93.
- The paper's other HL-restricted genes are Pitx1, Tbx4 and Isl1, all in our clean list, plus "several of the 5′ HoxC genes". Those HoxC genes are not named individually in the text that was read, so none was picked; in the data, Hoxc10 is +6.45 and Hoxc11 is +8.64. The paper also names Gm53, which has no human ortholog.
- The only FL-restricted genes it names are Tbx5 (in the clean list) and Gm43050, an antisense RNA with no human ortholog, so there is **no Forelimb marker**.
- **Source caveat**: the paper is not in PMC. The text was read from the publisher's page (journals.biologists.com), and only partly: the Results through Fig. 2 verbatim, not the Methods or the supplementary tables.

Prepared with `code/prep_Colunga_Mori_Nemec.R` (expression/DE tables; one script for Colunga2019, Mori2019 and Nemec2017) and `code/meta_Colunga_Mori_Nemec.py` (samples/markers). The R script reads two helper files that were kept in the session scratchpad: an Ens114 gene_id/gene_name/biotype table extracted from `reference/Homo_sapiens.GRCh38.114.gtf.gz`, and NCBI `Mus_musculus.gene_info.gz` (https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/).
