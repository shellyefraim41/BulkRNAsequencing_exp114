# Schmidt2023: multi-chamber cardioids (GSE209677)

## Source
- Schmidt C, Deyett A, Ilmer T, ... Hofbauer P, Mendjan S. *Multi-chamber cardioids unravel human heart development and cardiac defects.* Cell 2023;186(25):5587-5605.e27.
- PMID 38029745. DOI [10.1016/j.cell.2023.10.030](https://doi.org/10.1016/j.cell.2023.10.030).
- The paper is not in PMC. Protocol and marker statements come from the bioRxiv preprint (v1, [10.1101/2022.07.14.499699](https://doi.org/10.1101/2022.07.14.499699)) and the GEO annotations. The preprint does not give the arm-specific media; it says these will be published separately.
- GEO: GSE209677 (NovaSeq 6000).
- Files in `raw/`:
  - `GSE209677_featurecounts.count.gene.tsv.gz` (used)
  - `GSE209677_series_matrix.txt.gz`

## Values
- **Raw read counts** from featureCounts (subread 1.6.2, `-s 1`), copied unchanged and not normalized.
- Library: **QuantSeq 3' mRNA-seq FWD with UMIs** (UMI added to the read ID with umi2index). These are 3' tag counts.
- Alignment: STAR 2.6.0c to **GRCh38, Ensembl release 94** annotation.

## Gene IDs
- The source has 58,735 Ensembl 94 gene IDs.
- They were mapped to symbols in this order:
  1. our `05_quantification/gene_counts_H78XMW.tsv` (Ensembl 114 `gene_name`): 42,158 IDs
  2. org.Hs.eg.db 3.23.1, unique ENSEMBL→SYMBOL only: 2,324 IDs
- 14,253 IDs without a symbol were **dropped**. They hold 0.77% of all counts.
- Duplicate symbols (1,221 extra rows, mostly multi-copy RNAs) were **collapsed by summing counts**. The `gene_id` column lists all contributing Ensembl IDs, separated by `;`.
- **`TDGF1` appears as `CRIPTO`** (Ens114 name for ENSG00000241186).
- **Final: 43,261 genes x 99 samples.**

## Samples
- Column names in the source are library IDs, such as `176087.1`. They were renamed to the GEO titles, such as `LV_d1.5_R1`, by matching the bracketed ID in each GEO title.
- All 99 replicate suffixes agree with the replicate numbers in the titles. The column map is in `scripts/Schmidt2023_colmap.tsv`.
- The GEO title `4OFT_d5.5_R1` is a typo and was renamed `OFT_d5.5_R1`.

## Mapping (`samples.tsv`)

| our_group | role | samples |
|---|---|---|
| hPSC | reference | pluri_WTC R1-3 (3) |
| LPM | match | d1.5 mesoderm induction: SHF (shared aSHF/atria induction), AVC and LV (3 each, 9 in total) |
| CV | match | LV / FHF arm d3.5, d4.5 and d5.5 (3 each, 9 in total) |
| pSp-LPM | match | Atria arm (pSHF, RA from patterning stage 1) d3.5, d4.5 and d5.5 (3 each, 9 in total) |
| none | other | aSHF d3.5; RV and OFT d4.5-14; AVC d3.5-14; all arms d7.5, 9.5 and 14 (69) |

## Caveats
- **AVC d3.5-5.5 is left unmapped.** These cells are also pSHF-derived (RA + BMP4) and keep the pSHF signature (HOXB1/FOXF1/TBX5) at d3.5. They were left unmapped to stay conservative, but are a possible second pSp-LPM candidate.
- **The LV/FHF arm sees some RA.** It follows the Hofbauer 2021 protocol, whose cardiac-mesoderm medium contains low RA (0.5 µM). The preprint says the a/pSHF arms need a higher RA dose. The atrial arm gets RA from d1.5.
- **Knockouts are not included.** The ISL1, TBX5 and FOXF1 knockouts and their matched wild-type controls (114 GEO samples) exist only as **VST-transformed** tables (`GSE209677_featurecounts.vst.gene*_KO.tsv.gz`). These were not downloaded or included, because VST values are not counts.
- **The day-1.5 SHF sample is shared.** It is the common induction for both the aSHF (RV/OFT) and atrial arms.

## Marker file
`markers.tsv` contains HOXB1 and HOXA1 for pSp-LPM (Atria d3.5). The preprint names them as pSHF markers that are absent from aSHF and FHF progenitors (Fig. 1D-F).

For the LV/CV progenitors, the paper's FHF markers are HAND1 and TBX5, which are already in our clean list, so no CV marker was added.

## Scripts
See `scripts/` (same scripts as for Hofbauer2021; run log in `scripts/build_expr_log.txt`).
