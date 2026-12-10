# Xu et al. 2023 — human embryo atlas, CS12–16

Xu Y, et al. *A single-cell transcriptome atlas profiles early organogenesis in human embryos.* Nat Cell Biol 25, 604–615 (2023). PMID 36928764, doi:10.1038/s41556-023-01108-w. GEO: GSE157329.

- 7 embryos: emb1 CS12; emb2–4 CS13–14; emb5–7 CS15–16. 10x Chromium 3′, 185,140 cells, 32,351 genes.
- `raw/`: downloaded from GEO (not in git): `GSE157329_raw_counts.mtx.gz` (genes × cells, UMI), `GSE157329_cell_annotate.txt.gz`, `GSE157329_gene_annotate.txt.gz`.
- `pseudobulk/` (not in git): made by `scripts/pseudobulk_Xu2023.py raw pseudobulk`. It sums UMI counts per `final_annotation × stage × embryo` (1,528 populations), and also gives the number of cells detecting each gene and the population metadata.
- The limb "domain" clusters are forelimb, and the "hindlimb-n" clusters are hindlimb. This was checked: domain clusters are TBX5 ~30–160 CPM with PITX1 low; hindlimb clusters are PITX1 ~100–600 CPM, with ISL1 and HOXC10 on.
- In these human hindlimb buds TBX4 is barely detected (3–12 CPM).
- Caveats:
  - Each stage comes from different embryos and dissections, so stage is confounded with embryo. CS12 is a single male embryo, the later stages include female embryos (XIST).
  - Liver and blood RNA leaks into other clusters at CS15–16.
  - The comparison script removes sex-chromosome, ribosomal, haemoglobin and liver / yolk-sac genes.
- Used by `scripts/14_published_data_comparison/02_compare_Xu2023_embryo.R`, which writes to `14_published_data_comparison/07_human_embryo_Xu2023/`.
