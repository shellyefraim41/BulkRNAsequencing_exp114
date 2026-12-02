# Yamada2021

## Source
- Yamada D, Nakamura M, Takao T, et al. Induction and expansion of human PRRX1+ limb-bud-like mesenchymal cells from pluripotent stem cells. *Nat Biomed Eng* 2021;5:926-940.
- PMID 34373601, PMCID PMC12680540, DOI [10.1038/s41551-021-00778-x](https://doi.org/10.1038/s41551-021-00778-x)
- GEO GSE165620
- Files in `raw/`:
  - `GSE165620_hiPSC_RNAseq_raw_data.xlsx` (copied from `10_Yamada_comparison/00_GEO_GSE165620/`)
  - `GSE165620_family.soft.gz` (copied from the same folder)
  - `GSE165620_series_matrix.txt.gz` (downloaded from GEO)

## Data
- **Value type:** raw counts (integers). HISAT2 2.1.0 to **hg19**, featureCounts, sense strand.
- **Library:** total RNA (KAPA RNA HyperPrep with RiboErase), HiSeq 2500.
- **Cells:** 414C2 hiPSC carrying a PRRX1-tdTomato reporter.
- **Genes:** 26,364 rows in `expr.tsv`, the same number as in the source.
- **Samples:** 18, two biological replicates for each condition.
  - Sample columns are renamed to the GEO sample titles, e.g. `Day0_rep1`. The original xlsx headers, e.g. `Day 0 (PSC) #1`, are recorded in `samples.tsv` notes or below.
  - The xlsx column order is the same as the GSM order (GSM5047023-32, GSM5068582-89).

## Gene IDs
The source has gene symbols only (hg19-era annotation) and no Ensembl IDs, so there is no `gene_id` column.
- Symbols that are not current were updated when `org.Hs.eg.db` (ALIAS to SYMBOL) gave exactly one current symbol that was not already in the table.
  - "Current" means present in our Ensembl 114 table `05_quantification/gene_counts_H78XMW.tsv` or as an `org.Hs.eg.db` SYMBOL.
  - 1,464 symbols were renamed, e.g. GRASP to TAMALIN and MYLPF to MYL11. All of them are listed in `symbol_changes.tsv`.
- All other symbols were kept as provided.

## Duplicates
- There are no duplicate symbols, before or after renaming. Duplicates would have been summed, because the values are counts.
- Values are unchanged and not normalized.

## Mapping to our groups
| population | n | our_group | role |
|---|---|---|---|
| hiPSC (Day 0) | 2 | hPSC | reference |
| LPM (Day 2) | 2 | LPM | match |
| LBM-like cells (Day 4) | 2 | LBM | match |
| ExpLBM PRRX1-high (PN4/5) | 2 | none | other |
| ExpLBM PRRX1-low (PN9) | 2 | none | other |
| ExpLBM 2D/3D chondrogenic induction (4 conditions) | 8 | none | other |

## Markers (`markers.tsv`)
- **LBM (day 4):** LHX2 and LMX1B, taken from the paper's LBM marker list in Fig. 2h.
  - Other genes on that list that are not in the clean list: LMO2, TSHZ2, DUSP7, PRDM1, GLI3, ZFHX4, FIGF (VEGFD), and the posterior HOXA/C/D9-11 genes.
- **LPM (day 2):** no extra marker. The paper's LPM markers (HAND1, FOXF1, ISL1, TBX20, GATA4) are all already in our clean list.

## Caveats
- The genome build is hg19, not GRCh38. Symbols were harmonised, but gene models differ.
- This is total-RNA (RiboErase) data, while ours is a UMI 3' library. Compare within datasets (fold changes or ranks), not absolute levels.
- **Day4_rep1 and Day4_rep2 are the same libraries as Yamada2022 D4_rep1 and D4_rep2 (identical counts).** Do not treat the two datasets as independent evidence for LBM.
- In GEO, the source_name of samples GSM5068582-89 says "PRRX1 low LBM", but their descriptions and the xlsx headers say "ExpLBM PRRX1 high". The xlsx headers were used.
- Day 4 cells were made without RA. The paper lists PITX1 among LBM markers, which fits our LBM group (hindlimb-like), not Forelimb.
