# Zhang et al. 2023: human embryonic limb atlas

Zhang B, et al. *A human embryonic limb cell atlas resolved in space and time.* Nature 635, 668–678 (2024; online 2023). doi:10.1038/s41586-023-06806-x. ArrayExpress E-MTAB-8813. CELLxGENE collection 4fefa187-5d14-4f1e-915b-c892ed320aab.

- **Data:** `raw/zhang2023_lpm_scRNAseq.h5ad` (not in git) is the CELLxGENE dataset "lpm_scRNAseq": 102,324 limb mesenchyme (lateral-plate-derived) cells, 25,769 genes, with raw counts in `raw/X`. Source: https://datasets.cellxgene.cziscience.com/c0a41d12-2e94-4a0c-a1e6-e42ae636ce98.h5ad
- **Stages:** PCW5.1 (CS15) to PCW9.3.
  - Forelimb is only sampled at PCW5.6 (CS16) and PCW6.1 (CS17), dissected into proximal, middle and distal parts.
  - Hindlimb is sampled at all stages.
- **Chemistry:** PCW5.6 is 10x 5′ v1; all other stages are 10x 3′ v2.
- **Pseudobulk:** `pseudobulk/` (not in git) is made by `scripts/pseudobulk_h5ad.py raw/zhang2023_lpm_scRNAseq.h5ad pseudobulk tissue adj_stage region celltype assay`. It sums UMI counts per limb × stage × region × cell type (446 populations), with the number of cells detecting each gene.
- **Used by:** `scripts/14_published_data_comparison/03_limb_identity_Xu_Zhang.R`. Only the undifferentiated mesenchyme is used (Mes1–4, TransMes, ProxMes, DistalMes, ISL1+Mes, RDH10+DistalMes), up to PCW6.1.
- **Python note:** needs h5py (installed with `pip install --user h5py`). Run with `python -E -P`.
