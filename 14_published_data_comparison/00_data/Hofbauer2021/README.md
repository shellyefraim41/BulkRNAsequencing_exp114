# Hofbauer2021: cardioids (GSE148025)

## Source
- Hofbauer P, Jahnel SM, Papai N, ... Mendjan S. *Cardioids reveal self-organizing principles of human cardiogenesis.* Cell 2021;184(12):3299-3317.e22.
- PMID 34019794. DOI [10.1016/j.cell.2021.04.034](https://doi.org/10.1016/j.cell.2021.04.034).
- The paper is not in PMC. Protocol and marker statements were taken from the bioRxiv preprint (v1, [10.1101/2020.07.06.189431](https://doi.org/10.1101/2020.07.06.189431)) and from the GEO sample annotations. Some wording or figure numbers in the published Cell version may differ.
- GEO: GSE148025 (platform GPL16791, HiSeq 2500).
- Files in `raw/`:
  - `GSE148025_RAW.tar`, extracted to `raw/GSE148025_RAW/` (198 files named `GSM*_counts.tsv.gz`)
  - `GSE148025_series_matrix.txt.gz`
  - `filelist.txt`

## Values
- **Raw read counts** from featureCounts (subread 1.6.2), copied unchanged and not normalized.
- Alignment: STAR 2.6.0c to hg38 (GRCh38), with the **UCSC gene annotation from the iGenomes hg38 bundle**. Genes are identified by UCSC/RefSeq gene symbols. There are no Ensembl IDs, so `expr.tsv` has no `gene_id` column.
- Two library types are mixed in this dataset. The library type of each sample is in the `notes` column of `samples.tsv`.
  - **QuantSeq 3' mRNA-seq FWD** (Lexogen): 172 samples, counted strand-specific (`-s 1`). These are 3' tag counts, so they are not proportional to transcript length.
  - **Smart-seq2**: 26 samples, full-length libraries from about 400 FACS-sorted cells. The groups are:
    - 2D anterior ECs
    - sorted CM / EC / double-negative cells from CM+EC cardioids at d7.5
    - HCMEC
    - WTC hiPSC

  Do not pool the two library types without correcting for library type.

## Gene symbols
- The source files contain 26,485 symbols, with no duplicates.
- Outdated symbols were updated:
  - A symbol was kept if it is a current symbol, meaning it appears in our Ens114 `gene_name` set or in org.Hs.eg.db (3.23.1).
  - Otherwise, if it is an org.Hs.eg.db alias that maps to exactly one current symbol, and that symbol was not already present in the file, it was renamed. This applied to 1,465 symbols. The full list is in `scripts/Hofbauer2021_symbol_updates.tsv`.
  - 1,198 symbols were left as they were (mostly LOC/LINC/MIR entries).
- Five symbols collided after renaming and were **collapsed by summing counts**.
- **`TDGF1` is kept as `TDGF1`.** Its alias is ambiguous (CRIPTO or CRIPTO3). In our Ens114 table this gene is called **CRIPTO** (ENSG00000241186).
- **Final: 26,480 genes x 198 samples.**

## Samples and mapping (`samples.tsv`)
- `day` comes from GEO, or is inferred from the protocol where `notes` says so.
- `condition` holds the CHIR99021 dose for the cardioid time course (WTC line):
  - CHIR 8 µM: high WNT, large cavity, BMP targets HAND1/IRX3 up
  - CHIR 4 µM: low WNT, endothelial genes VEGFA/ETV2/TAL1/LMO2/PECAM1 up
- `replicate` is a running index within each population + condition.

| our_group | role | samples |
|---|---|---|
| hPSC | reference | Time course d-1, 2D WTC (3); time course d0, 3D aggregates before induction (6); H9 hPSC QuantSeq (8); WTC hiPSC Smart-seq2 (3) |
| LPM | match | Time course d1.5 mesoderm induction, CHIR4 (3) and CHIR8 (3); d2.5, CHIR4 (3) and CHIR8 (3); epicardium-protocol mesoderm induction, H9, ~d1.5 inferred (6) |
| CV | match | Time course d3.5, d4.5 and d5.5 cardiac mesoderm, CHIR4 and CHIR8 (3 each, 18 in total) |
| pSp-LPM | match | Epicardium-protocol "cardiac mesoderm" (H9, BMP4/FGF2/IWR-1 + 1 µM RA, ~d3.5 inferred) (5) |
| none | other | d6.5-d27 time course; d7.5/10/27 cardioids with or without Sunitinib; CM+EC cardioids; 2D and assembled CMs d27; epicardium d9, replated and 3D-aggregated; Smart-seq2 sorted CM/EC/neither; 2D anterior ECs; HCMEC (137) |

## Caveats
- **Retinoic acid in the "CV" samples.** From d1.5 to d5.5 the cardioid cardiac-mesoderm medium (BFIIWPRa) contains **0.5 µM retinoic acid** together with IWP2 (GEO growth protocol). The paper describes these cells as **FHF-like** (HAND1+, TBX5+, NKX2-5+, TBX1−), so they were mapped to CV. If RA exposure matters for the comparison, treat this mapping with caution.
- **d2.5 is borderline.** The paper labels d2.5 as "cardiac mesoderm", after about 1 day in the RA-containing medium. It is mapped to LPM following the day-1.5-2.5 rule, and could also be compared with LPM+RA.
- **Epicardium-protocol days are inferred.** The days for the mesoderm-induction and cardiac-mesoderm samples are inferred from the protocol (36-40 h induction, then 2 days). GEO does not state them.
- **The d0 samples** are 3D hPSC aggregates collected before CHIR. Their file names carry the C4/C8 time-course arm.
- **Cell lines differ.** The time course uses the WTC iPSC line. The epicardium samples, the H9 reference and some CM samples use the H9 ESC line.

## Marker file
`markers.tsv` contains IRX3 for CV (CHIR8 cardiac mesoderm). The preprint names it as a human early ventricular chamber marker induced together with HAND1 (Fig. 3C).

The preprint names no other marker outside our clean list for the matched populations:
- FHF signature: HAND1, TBX5, NKX2-5 (all already in our list)
- epicardial markers WT1, TCF21, TBX18: these are claimed for the differentiated epicardium, not for the ~d3.5 cardiac-mesoderm sample

## Scripts
- `scripts/build_expr.R` builds the expression tables.
- `scripts/build_samples.py` builds `samples.tsv`.
- `scripts/sm.py` parses the series matrix.
- `scripts/build_expr_log.txt` is the run log.

These scripts were run from a scratch directory, so their paths point there.
