# Okubo2021: HAND1/HAND2 reporter cardiac differentiation (GSE156394)

## Source
- Okubo C, Narita M, Inagaki A, ... Yoshida Y. *Expression dynamics of HAND1/2 in in vitro human cardiomyocyte differentiation.* Stem Cell Reports 2021;16(8):1906-1922.
- PMID 34297940. PMCID PMC8365100. DOI [10.1016/j.stemcr.2021.06.014](https://doi.org/10.1016/j.stemcr.2021.06.014).
- The paper text was read from PMC.
- GEO: GSE156394 (NextSeq 500).
- Files in `raw/`:
  - `GSE156394_day0_20.DESeq2.normalized.csv.gz` (main table, used)
  - `GSE156394_day20_Ventricular_Atrial_populations.DESeq2.normalized.csv.gz` (used for its 2 atrial columns only)
  - `GSE156394_day20_Ventricular_subpopulations.DESeq2.normalized.csv.gz` (not used: its row names are numeric indices with no gene identifiers)
  - `GSE156394_day20_siRNA.DESeq2.normalized.csv.gz` (not used: day-20 siNC/siHAND1/siHAND2/siLEF1 knockdowns with a separate normalization)
  - `GSE156394_series_matrix.txt.gz`

## Values
- **DESeq2 size-factor-normalized counts**, as provided. They were not changed further.
- Library: TruSeq Stranded Total RNA with Ribo-Zero Gold (full-length, total RNA).
- Pipeline: STAR 2.5.3a on GRCh38; HTSeq counts with the **GENCODE v27** annotation; DESeq2 1.24.

## Gene symbols
- The source row names are GENCODE gene names, with no Ensembl IDs, so there is no `gene_id` column.
- Symbol updates followed the same rule as for Hofbauer2021:
  - 1,132 symbols were renamed through a unique org.Hs.eg.db alias to a current symbol.
  - 12,003 were left as they were (mostly RP11-/AC-style clone names and pseudogenes).
- 3 collisions were **collapsed by summing**. These are normalized counts, so summing is appropriate.
- `TDGF1` is kept as `TDGF1` (called CRIPTO in our Ens114 table).
- **HOXA4 is absent** from the day0_20 table, although it is present in the separate day-20 V/A table.
- **Final: 39,449 genes x 35 samples.**

## Samples and mapping (`samples.tsv`)
The line is iPSC 409B2 carrying three reporters: HAND1-mCherry, HAND2-EGFP and MYH6-iRFP670. Differentiation is EB-based, with the ventricular protocol unless stated otherwise.

| our_group | role | samples |
|---|---|---|
| hPSC | reference | Day0_1-3 (3) |
| CV | match | Day3_1-3: unsorted EBs at the "mesodermal stage", where HAND1 is first detected (3). Day5_mCherry_Positive_1-3: HAND1+ cardiac progenitors (3) |
| none | other | Day1 (3); Day5 HAND1-mCherry− (3, C-KIT+, non-cardiac); Day9 MYH6-iRFP+ and iRFP− (3 + 3); Day20 ventricular CMs in 4 HAND1/HAND2 subpopulations (12); Day20 atrial CMs (2) |

## Caveats
- **The two `Day20_Atrial_*` columns come from a different file** (`day20_Ventricular_Atrial_populations`).
  - They were normalized separately with DESeq2, so they are not on the same scale as the other 33 columns.
  - They are `NA` for the 6,707 genes that are missing from that file.
  - They are kept only for completeness (`role = other`).
- **The atrial (RA) arm exists only at day 20.** That is too late for pSp-LPM, so the dataset has no RA-treated early population.
- **Day 3 is borderline LPM/CV.** It is unsorted EB tissue at the mesodermal stage. It was mapped to CV because it falls in the CV day window and the protocol is cardiac. Day 1 was not mapped, as it is earlier than the LPM window.
- **Day 5 HAND1− cells were not mapped.** The paper shows they are C-KIT+ and do not contribute to CMs.

## Marker file
`markers.tsv` contains PDGFRA and ANPEP (CD13) for CV. The paper names them as cardiac-progenitor markers co-expressed with HAND1-mCherry on day 5 (Fig. 2B, flow cytometry).

## Scripts
See `scripts/` (run log in `scripts/build_expr_log.txt`).
