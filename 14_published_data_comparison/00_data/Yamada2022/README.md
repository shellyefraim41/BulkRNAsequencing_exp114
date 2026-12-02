# Yamada2022

## Source
- Yamada D, Takao T, Nakamura M, et al. Identification of surface antigens that define human pluripotent stem cell-derived PRRX1+ limb-bud-like mesenchymal cells. *Int J Mol Sci* 2022;23(5):2661.
- PMID 35269809, PMCID PMC8910499, DOI [10.3390/ijms23052661](https://doi.org/10.3390/ijms23052661)
- GEO GSE197373
- Files in `raw/`:
  - `GSE197373_processed_data.xlsx`
  - `GSE197373_series_matrix.txt.gz`

## Data
- **Value type:** raw counts (integers), from featureCounts on the sense strand.
  - The paper used RUVSeq and DESeq2 downstream, but the GEO file holds the raw counts.
- **Alignment:** HISAT2 2.1.0 to **hg19 (GRCh37)**.
- **Library:** total RNA (KAPA RiboErase), HiSeq 2500.
- **Cells:** 414C2 PRRX1-tdTomato hiPSC.
- **Genes:** 26,364 rows in `expr.tsv`.
- **Samples:** 4, with the column names as provided.

## Gene IDs
Symbols only. They were handled exactly as for Yamada2021:
- 1,464 outdated symbols were updated through `org.Hs.eg.db` aliases (unique hits only), and are listed in `symbol_changes.tsv`.
- There is no `gene_id` column.

## Duplicates
- There are no duplicate symbols. Duplicates would have been summed, because the values are counts.
- Values are unchanged and not normalized.

## Mapping to our groups
| sample | population | our_group | role |
|---|---|---|---|
| D4_rep1, D4_rep2 | PRRX1+ LBM-like cells (Day 4; hPSC pre-culture 3 days) | LBM | match |
| D4ND1wk_rep1, D4ND1wk_rep2 | PRRX1-low Day 4 cells (hPSC pre-cultured 7 days to high density) | none | other |

There is **no undifferentiated reference sample** in this dataset.

## Markers (`markers.tsv`)
- **CD44** and **PDGFRB** (CD140B) for the PRRX1+ LBM-like cells.
  - Paper: "PRRX1-tdTomato+ LBM-like cells are defined as CD44high CD140Bhigh CD49f-" (Abstract; Fig. 2-4).
- ITGA6 (CD49f) is the paper's marker of the PRRX1-low (failed) population, which is not matched to any of our groups, so it is not listed.

## Caveats
- **D4_rep1 and D4_rep2 are identical, count for count, to Yamada2021 Day4_rep1 and Day4_rep2**, so they are the same libraries re-deposited.
  - The only new data here are the two PRRX1-low samples.
- The PRRX1-low cells were not mapped. The paper only speculates that high density may push LPM towards cardiac mesoderm and shows no cardiac markers.
- The genome build is hg19, and this is a total-RNA library (see the Yamada2021 caveats).
