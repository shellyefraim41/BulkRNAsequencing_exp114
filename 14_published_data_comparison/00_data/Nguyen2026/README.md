# Nguyen2026

## Source
- Nguyen L, Motoike S, Zujur D, et al. Embryonic lineage-specific iPSC-derived mesenchymal stem/stromal cells exhibit different morphologies and intrinsic functions. *iScience* 2026;29(1):114482.
- PMID 41550747, PMCID PMC12803943, DOI [10.1016/j.isci.2025.114482](https://doi.org/10.1016/j.isci.2025.114482)
- GEO GSE310465
- Files in `raw/`:
  - `GSE310465_raw_counts.txt.gz`
  - `GSE310465_series_matrix.txt.gz`

## Data
- **Value type:** raw counts (integers).
  - The GEO processing text describes VST-normalized counts filtered to 13,448 genes. The supplementary file, however, holds unfiltered integer counts for 20,812 targets.
- **Platform:** Ion AmpliSeq Transcriptome Human Gene Expression panel (targeted amplicon panel, one amplicon per gene), Ion Torrent S5 XL, 10 ng total RNA.
  - GEO states the assembly as GRCh38/hg38.
  - **This is not whole-transcriptome RNA-seq:** only genes on the panel are measured, and counts are amplicon counts.
- **Cells:** 1231A3 hiPSC.
- **Genes:** 20,808 rows in `expr.tsv`.
- **Samples:** 40.

## Gene IDs
Symbols only, so there is no `gene_id` column.
- 26 symbols had been changed into dates by Excel:
  - 24 unambiguous ones were restored to current symbols, e.g. `9-Sep` to SEPTIN9, `3-Mar` to MARCHF3, `15-Sep` to SELENOF and `1-Dec` to DELEC1.
  - `1-Mar` and `2-Mar` each occur twice (MARCHF1/MTARC1 and MARCHF2/MTARC2) and cannot be told apart, so these 4 rows were dropped.
- Then 1,616 outdated symbols were updated through `org.Hs.eg.db` aliases (unique hits that were not already present).
- All changes are listed in `symbol_changes.tsv`.

## Duplicates
- There are none after the steps above. Duplicates would have been summed, because the values are counts.
- Values are unchanged and not normalized.

## Sample names
- These are the GEO column headers.
- One fix: the source has two columns called `Expanded_somite_cells_1`. The second one (GEO title "Expanded somite cells, 2", GSM9301784) was renamed to `Expanded_somite_cells_2`.
- Column order matches GSM9301767-9301806.

## Mapping to our groups
| population | n | day | our_group | role |
|---|---|---|---|---|
| iPSC | 2 | 0 | hPSC | reference |
| lateral plate mesoderm (KDR+PDGFRA+ sorted) | 2 | 2 | LPM | match |
| limb mesenchyme progenitors (Yamada protocol + RA, PDGFRA+KDR- sorted) | 2 | 6 | **Forelimb** (see caveat) | match |
| cNCC, tNCC, somite progenitors | 2 each | 8-11 | none | other |
| expanded intermediates (cNCC, tNCC, SM, LPM, Limb) | 2 each | PN4 | none | other |
| iMSCs (5 lineages) | 2 each | PN5 | none | other |
| tissue MSCs (BM 3, adipose 3, dental pulp 1, FAP 1) | 8 | NA | none | other |

## Markers (`markers.tsv`)
- **LPM:** KDR ("a specific marker of the LPM", Fig. S5A) and PDGFRA (used with KDR to sort the LPM).
- **Limb:** IRX3 ("other limb mesenchyme markers, including PITX1, IRX3, and TBX5, were significantly upregulated", Fig. S6B).
  - PDGFRA is also the limb sorting marker (PDGFRA+KDR-), but it is already listed for LPM, so it was not repeated.

## Caveats
- **Limb mapping is uncertain.** It was set to Forelimb because the protocol is the Yamada LBM induction plus RA, which is the same as our LBM + RA. Against this:
  - it is day 6, not day 4;
  - the cells are FACS-sorted;
  - the paper does not call it forelimb and reports PITX1 upregulated together with TBX5;
  - the Methods medium list omits RA, while the Results say RA was added (Fig. S5C).
  - LBM is the alternative mapping.
- The LPM here is FACS-sorted (KDR+PDGFRA+). Ours is unsorted.
- AmpliSeq counts are not comparable in scale to full-length or 3' RNA-seq. Use within-dataset contrasts only.
