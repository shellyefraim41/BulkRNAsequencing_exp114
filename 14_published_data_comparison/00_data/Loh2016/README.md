# Loh2016

## Source
- Loh KM, Chen A, Koh PW, et al. Mapping the pairwise choices leading from pluripotency to human bone, heart, and other mesoderm cell types. *Cell* 2016;166(2):451-467.
- PMID 27419872, PMCID PMC5474394, DOI [10.1016/j.cell.2016.06.011](https://doi.org/10.1016/j.cell.2016.06.011)
- GEO GSE85066. The bulk matrix is GSM2257301, "All_samples_bulk_RNA-seq_TPM".
- Files in `raw/`:
  - `GSM2257301_All_samples_bulk_tpm.txt.gz` (copied from the earlier download in the scratchpad, `dl_loh/bulk.txt.gz`)
  - `GSE85066-GPL20301_series_matrix.txt.gz` (RNA-seq) and `GSE85066-GPL18573_series_matrix.txt.gz` (ATAC-seq), used for the population labels
- Only the bulk file is used here. The single-cell TPM file was not used.

## Data
- **Value type:** TPM from RSEM 1.2.21. These are not counts.
- **Alignment:** STAR 2.4 to **hg38** with the ENCODE long-RNA pipeline. The source gene IDs are versioned GENCODE Ensembl IDs.
- **Library:** bulk RNA-seq, Ovation RNA-seq V2 + NEBNext Ultra, NextSeq 500, 2x150 bp.
- **Cells:** H7 hESC.
- **Samples:** 33, with the column names as provided.
- **Genes:** 43,218 rows in `expr.tsv`.

## Gene IDs
- 92 ERCC spike-in rows were removed. All of them were 0 TPM.
- Ensembl versions were stripped. Each ID was then mapped to a symbol in this order:
  1. our Ensembl 114 table (`GeneID` to `gene_name`): 41,309 rows;
  2. `org.Hs.eg.db` (ENSEMBL to SYMBOL): 2,220 rows;
  3. if neither gave a symbol, the symbol in the source file: 1,010 rows.
- 15,944 rows had no symbol from any source and were dropped.
  - These are mostly unnamed lncRNA or clone-based loci (e.g. ENSG00000281181 and ENSG00000280800, which are very high, probably rRNA-repeat-overlapping).
  - Together they held a median of 3% of TPM per sample, and up to 12.6% in one sample.
- The full per-row mapping is in `gene_id_mapping.tsv`.
- The `gene_id` column holds the unversioned Ensembl ID(s) behind each symbol, separated by `;` when several were collapsed.

## Duplicates
- 1,321 rows shared a symbol with another row. They were collapsed by taking the **maximum TPM** per sample.
- TPM was **not** renormalized afterwards, so column sums in `expr.tsv` are 0.87 to 0.99 million.

## Mapping to our groups
| population | samples | day | our_group | role |
|---|---|---|---|---|
| H7 hESC | H7hESC_1-3 | 0 | hPSC | reference |
| day-2 lateral mesoderm (D2LtM) | D2LtM_1-2 | 2 | LPM | match |
| day-3 GARP+ cardiac mesoderm (D3GARPpCrdcM) | D3GARPpCrdcM_1-2 | 3 | CV | match |
| APS, MPS (primitive streak) | 3 + 4 | 1 | none | other |
| paraxial mesoderm (DLL1+ / DLL1-), early somite, somite (Smt), dermomyotome, sclerotome | 18 | 2-6 / NA | none | other |
| H7Trzl (not annotated) | 1 | NA | none | other |

## Markers (`markers.tsv`)
- **CV:** LRRC32 (GARP, "GARP marked day 3 NKX2.5-GFP+ cardiac mesoderm") and FENDRR ("human FENDRR was likewise expressed in hESC-derived cardiac mesoderm").
- **LPM:** no extra marker. The paper defines D2 lateral mesoderm by HAND1 and FOXF1 (with low or absent CDX2), and both are in our clean list.

## Caveats
- The values are TPM, so they cannot go directly into a count-based model such as DESeq2.
- **CV mapping:** their cardiac mesoderm is day 3, GARP+ and NKX2-5+. Our CV is day 4 and contains some endothelial cells.
- The D2LtM protocol (A8301 + BMP4 + C59 after mid primitive streak) is the one Yamada 2021 and our LPM build on.
- Some labels are not resolved by GEO or the paper:
  - `H7Trzl` is not described anywhere. It is probably an H7 sample (TRIzol?), but it is not annotated as undifferentiated, so it was not used as a reference.
  - `DLLpPXM_1` is presumably replicate 1 of `DLL1pPXM`.
  - The days of `Smt`, `Drmmtm` and `Sclrtm` are not stated, so they are NA.
- Table S3 of the paper (the sample list) was not available in the PMC text.
