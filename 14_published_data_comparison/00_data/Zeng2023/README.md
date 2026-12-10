# Zeng et al. 2023: early human embryo (gastrulation to early organogenesis)

Zeng B, et al. *The single-cell and spatial transcriptional landscape of human gastrulation and early brain development.* Cell Stem Cell 30, 851–866 (2023). doi:10.1016/j.stem.2023.04.016. GEO GSE155121.

- **Data:** `raw/GSE155121_human_data_raw.h5ad` (not in git; 10 GB unzipped). Source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155121/suppl/GSE155121_human_data_raw.h5ad.gz
  - 463,304 cells × 32,738 genes; raw UMI counts in `X`.
  - The only cell metadata is the sample (`week_stage`: W3-1 … W12-1). There are **no cell-type labels**, so cells were clustered here.
- **Samples used:**
  - **W3-1 = PCW3 = CS10.** Two whole embryos of different sex, aggregated; the paper states PCW3 = CS10. This is before any limb bud.
  - **W4-1 = PCW4-1.** Whole embryo, female, 10x v3, **CS12** (paper Fig. 1A).
  - `mmc2.xlsx` (Table S1) confirms both mappings by exact cell numbers (12,530 and 43,086 sequenced cells) but gives no Carnegie stages; these come from Figure 1A (whole embryos: PCW3 = CS10, PCW4 = CS12, PCW5 = CS13–14).
  - Caution: the h5ad's W4-2 / W4-3 labels do not follow Table S1's numbering. By cell number, W4-2 = PCW5-4 and W4-3 = PCW4-2. They are not used here.
  - W5-1 was clustered but not used. It has posterior HOX but no head, heart, liver or limb markers, so it looks like a trunk piece.
  - The other samples are heads and brains.
- **Clustering:** `clusters/` (not in git) is made by `scripts/cluster_pseudobulk_Zeng2023.py`, which uses numpy/scipy only. Per sample:
  - QC;
  - normalise and log;
  - 2,000 variable genes;
  - PCA (30 components);
  - k-means with k = 40.

  The output has pseudobulk counts, cells detecting each gene and top markers per cluster. The lateral-plate / mesenchyme clusters of W4-1 (9, 16, 17, 18, 27, 31, 33, 34) were re-clustered with `... sub W4-1 9,16,17,18,27,31,33,34 16 W4LPM`, giving files prefixed `W4LPM_`.
- **Used by:** `scripts/14_published_data_comparison/03_limb_identity_Xu_Zhang.R`, which picks populations by marker rules:
  - CS10 lateral plate;
  - CS10 posterior LPM (PITX1+, HOXA10+);
  - CS12 posterior flank LPM;
  - CS12 hindlimb field (PITX1+, PRRX1+, TBX4+).
- **Python note:** run with `python -E -P` (pandas, scipy and h5py are installed in the user site-packages).
