# RNA-seq Exp 114 (H78XMW): hESC differentiation time course

40 samples = 10 groups x 4 replicates, single-end, 14-nt UMI in the read name.
Day 0: hPSC | Day 2: LPM, LPM+RA, LPM+RAA | Day 4: LBM, Cardiac, LBM+RA, Cardiac+RA, LBM+RAA, Cardiac+RAA.
Sample annotation: `00_raw_data/metadata/samplesheet.tsv`.

## This repository
GitHub: https://github.com/shellyefraim41/BulkRNAsequencing_exp114
Contains the analysis code (`scripts/`), the hand-curated gene tables and literature (`scripts/**/*.tsv`), the sample
sheet, the gene lists and the gene count table (`05_quantification/gene_counts_H78XMW.tsv`), which is the input of
steps 06-13. Not included: raw FASTQ / BAM files (to be deposited in GEO), the genome reference (Ensembl 114, see below),
the Yamada et al. data (download from GEO GSE165620 into `10_Yamada_comparison/00_GEO_GSE165620/`) and all generated
outputs (figures, Excel, `.rds`, logs), which the scripts recreate. Package versions: `R_session_info.txt`.
Scripts use the absolute project path `D:/Users/Shelly/RNA sequencing Exp 114` (variable `proj` at the top of each);
change it to run elsewhere.

## Folder layout

| Folder | Step | Contents |
|---|---|---|
| `00_raw_data/fastq/` | input | Raw FASTQs from the facility (one `.fastq.gz` per sample). Never modified. |
| `00_raw_data/bam_from_facility/` | input | Facility BAMs (`H78XMW_bam.zip`): STAR 2.7.11b, GRCh38 Ensembl 114 + ERCC, UMI-deduplicated. Used for cross-checking. |
| `00_raw_data/metadata/` | input | Sample sheet (group, lineage, treatment, day, replicate). |
| `01_QC_raw_reads/` | 1. QC | FastQC + MultiQC on raw FASTQs; `bam_inspection/` = summary of the facility BAMs. |
| `02_trimming/` | 2. Trimming | Adapter / poly-A / quality trimming + post-trim FastQC. |
| `03_alignment/` | 3. Alignment | STAR to GRCh38 (Ensembl 114) + ERCC; sorted, indexed BAMs + STAR logs. |
| `04_UMI_dedup/` | 4. UMI dedup | umi_tools dedup on the aligned BAMs. |
| `05_quantification/` | 5. Quantification | Gene-level counts (featureCounts, Ensembl 114 GTF + ERCC). |
| `06_QC_post_alignment/` | 6. Post-alignment QC | Strandedness, gene-body coverage, rRNA/mito fraction, combined MultiQC report. |
| `07_differential_expression/` | 7. DE | DESeq2 model (all 40 samples), top-10 marker heatmaps, +RA/+RAA vs untreated, RA effect per lineage (`03_RA_difference_in_lineage/`). |
| `08_classic_differentiation_heatmap/` | 8. Marker heatmaps | Known lineage marker genes along the differentiation routes + gene table (Excel). |
| `09_Hox_genes/` | 9. HOX genes | All HOX genes by paralog group; differing HOX genes by peak group. |
| `10_Yamada_comparison/` | 10. Published data | hPSC / LPM / LBM compared with Yamada et al. 2021 (GEO GSE165620; raw GEO files in `00_GEO_GSE165620/`). |
| `11_pathway_enrichment/` | 11. Pathways | Wnt, BMP, FGF and RA activity: curated target-gene scores, GSEA (fgsea + MSigDB sets) per differentiation / +RA / +RAA contrast, target and component heatmaps (`Pathway_enrichment.xlsx`). |
| `12_marker_gene_barplots/` | 12. Marker bar plots | Normalized counts of SOX2, HAND1, FOXF1, PRRX1, NKX2-5 (classical route) and the same genes + HOXA5, TBX5 (basic and +RA groups), with per-group values (`Marker_gene_counts.xlsx`). |
| `13_SHH_pathway/` | 13. SHH pathway | SHH (hedgehog) activity: target-gene score (GLI1, PTCH1, PTCH2, HHIP), heatmaps of SHH targets + components (all samples; without +RAA), GSEA of hedgehog gene sets (`SHH_pathway.xlsx`). |
| `new_names_06-13/` | 06-13, new names | Steps 06-13 re-run with the new group names: Cardiac = **CV**, Cardiac + RA (Gut Mesoderm) = **pSp-LPM**, LBM + RA = **Forelimb**, Cardiac + RAA = **CV+RAA** (2026-11-10). Same sub-folders as the originals; `_inputs/` holds the renamed sample sheet, gene lists and the renamed copies of the scripts that were run. |
| `14_published_data_comparison/` | 14. Published data | Comparison with 11 published bulk datasets (new names, without +RAA): `00_data/` = downloaded data in one format (expr / samples / markers / README per paper), `00_overview/` = correlation map, `01_hPSC` ... `06_pSp-LPM` = per group: clean-list + paper markers and expressed HOX genes (expression level; change vs each dataset's own hPSC), matched-question contrasts (Forelimb vs LBM, pSp-LPM vs CV, CV vs LPM, LBM vs LPM). Paper list: `candidate_papers.xlsx`, `final papers to compare.xlsx` |
| `reference/` | - | Genome FASTA, GTF, ERCC files, STAR index. |
| `scripts/` | - | All analysis scripts, numbered to match the steps. |

## Analysis from the facility BAMs (2026-11-01)
Tools: R 4.6.2 (user install, `%LOCALAPPDATA%\Programs\R\R-4.6.2`), Bioconductor 3.23, Rsubread 2.26.0, DESeq2 1.52.0; fgsea + msigdbr added 2026-11-04 for step 11.
Logs of every run are in `logs/`.

| Script | Output | Decision / result |
|---|---|---|
| `scripts/00_setup/make_annotation.py` | `reference/Homo_sapiens.GRCh38.114_ERCC92.gtf` | Ensembl 114 GTF + 92 ERCC genes taken from the BAM header |
| `scripts/05_quantification/01_strandedness_test.R` | `05_quantification/strandedness_test/` | Library is **forward-stranded** (~52% assigned with strandSpecific=1, ~5% with 2) |
| `scripts/05_quantification/02_featurecounts.R` | `05_quantification/gene_counts_H78XMW.tsv` | Unique reads only (multimappers not counted), exon -> gene_id, strandSpecific=1 |
| `scripts/06_QC_post_alignment/01_sample_QC_DESeq2.R` | `06_QC_post_alignment/` | PCA, sample distances, marker genes; every sample's nearest neighbour is in its own group |
| `scripts/06_QC_post_alignment/02_PCA_trajectory.R` | `06_QC_post_alignment/PCA_trajectory/` | Trajectory PCAs: **dropped** (2026-11-02, not used further) |
| `scripts/06_QC_post_alignment/03_PCA_facility_comparison.R` | `06_QC_post_alignment/PCA_facility_comparison/` | Why the facility PCA differs: it matches log2(normalized count + 1) on all genes (no VST, no top-500 selection); same group layout |
| `scripts/06_QC_post_alignment/04_PCA_without_RAA.R` | `new_names_06-13/06_QC_post_alignment/PCA_without_RAA/` (new names only) | PCA without the +RAA groups, VST recomputed on these samples, top 500 variable genes: (1) all 7 groups (28 samples), (2) the 6 mesoderm groups without hPSC (24 samples); PC1/PC2 and PC2/PC3 plots, coordinates and % variance per PC |
| `scripts/07_differential_expression/01_DESeq2_fit.R` | `07_differential_expression/dds_wald_H78XMW.rds`, `lrt_any_group_difference.tsv` | One DESeq2 model, design ~group, all 40 samples; LRT ~group vs ~1 |
| `scripts/07_differential_expression/02_top10_markers_heatmaps.R` | `07_differential_expression/01_top10_markers/` | Top 10 protein-coding genes up in each group vs every other group (padj < 0.05, log2FC > 1 vs each); basic route, and basic + RA groups together. `top10_markers.xlsx` also annotates every top-10 gene (`top10_gene_annotation.tsv`: what it is, known marker of what) and checks each group's lineage identity against classic marker combinations (`lineage_identity_panels.tsv`, `lineage_identity_summary.tsv`, `references.tsv`; gene full names from org.Hs.eg.db) |
| `scripts/07_differential_expression/03_RAA_vs_untreated.R` | `07_differential_expression/02_RAA_vs_untreated/` | +RA and +RAA vs untreated per stage (apeglm); DE counts, volcanoes, RA-vs-RAA fold-change scatter, RA target genes |
| `scripts/07_differential_expression/04_RA_difference_in_lineage.R` | `07_differential_expression/03_RA_difference_in_lineage/` | +RA vs untreated and +RA vs +RAA per lineage (apeglm); DE genes split into RA-response (known RA targets, `ra_response_genes.tsv`, or changed by RA in all 3 lineages) vs not RA-response; volcanoes, summary table, top-50 DE genes per +RA group minus RA-response genes with lineage specificity (`RA_difference_in_lineage.xlsx`) |
| `scripts/07_differential_expression/05_top10_markers_incl_lncRNA.R` | `07_differential_expression/04_top10_markers_incl_lncRNA/` | Same top-10 marker rule as 02 (up vs every other group of the route, untreated and +RA routes) but protein-coding genes and lncRNAs ranked together; each lncRNA described by its overlapping / nearest protein-coding gene (gene coordinates cached in `reference/gene_coordinates_GRCh38.114.tsv`). Excel also lists the top 10 lncRNAs only per group, and (sheet lncRNA_literature) what is known on each of those lncRNAs, from the hand-curated `scripts/07_differential_expression/lncRNA_literature.tsv` (literature search 2026-11-11). |
| `scripts/07_differential_expression/06_volcano_limb_and_cardiac.R` | `07_differential_expression/05_volcano_thesis/` | Thesis volcano plots (apeglm-shrunken log2FC): LBM vs LBM+RA with the top 10 protein-coding DE genes on each side (smallest padj) + forelimb (TBX5, MEIS1) and hindlimb (PITX1, ISL1) genes; Cardiac vs Gut Mesoderm with top 10 + NKX2-5, WT1, HOXA1, HOXA4, HOXC8, HOXA13. PDF (editable) + 300-dpi PNG; labelled genes in `volcano_genes.xlsx` |
| `scripts/08_classic_differentiation_heatmap/01_differentiation_heatmaps.R` | `08_classic_differentiation_heatmap/` | Marker heatmaps (ComplexHeatmap) for hPSC -> LPM -> LBM/Cardiac (HOXA5 left out) and for basic + RA groups together, with the user gene list and with suggested extra genes |
| `scripts/08_classic_differentiation_heatmap/02_gene_annotation_excel.R` | `08_classic_differentiation_heatmap/Differentiation_marker_genes.xlsx` | Every marker gene with lineage group, role, references (from `gene_annotation.tsv`, `references.tsv`) and its observed expression per group |
| `scripts/08_classic_differentiation_heatmap/03_clean_marker_heatmaps.R` | `08_classic_differentiation_heatmap/clean_marker_list/` | Heatmaps for the user's curated list (`clean classic marker genes.xlsx`, 2026-11-09): basic (general LBM genes) and extended (LBM split into general / forelimb-proximal / hindlimb), classical and +RA routes; annotated copy of the list with references (`clean_marker_annotation.tsv`, `clean_marker_references.tsv`) and expression per group. Uses the new names CV (= Cardiac) and pSp-LPM (= Cardiac + RA / Gut Mesoderm) |
| `scripts/09_Hox_genes/01_hox_heatmaps.R` | `09_Hox_genes/` | All 39 HOX genes ordered paralog 1 -> 13, A -> D within each (1b / 2b: same as 1 / 2, groups ordered anterior -> posterior by mean HOX paralog, `group_order_by_HOX_paralog.tsv`); HOX genes differing between groups by peak group; `hox_gene_status.tsv` |
| `scripts/09_Hox_genes/02_hox_literature_excel.R` | `09_Hox_genes/HOX_genes_literature.xlsx` | HOX patterns vs literature (`hox_literature.tsv`, `hox_references.tsv`): RA anteriorisation, forelimb shift and Gut Mesoderm fit; Cardiac trunk-level HOX code and day-2 HOXA10-A13 unexpected |
| `scripts/09_Hox_genes/03_hox_heatmaps_without_RAA.R` | `09_Hox_genes/without_RAA/` | Same HOX heatmaps and gene status as 01, without the three +RAA groups (28 samples, 7 groups): z-scores over these samples only and "differs" from an LRT refitted on them (01 with `no_raa <- TRUE`). HOXC10 and HOXD4 drop to not expressed (< 10 reads in every remaining group) |
| `scripts/10_Yamada_comparison/01_compare_Yamada.R` | `10_Yamada_comparison/` | Yamada et al. 2021 (Nat Biomed Eng, GSE165620) day 0 / 2 / 4 vs Exp 114 hPSC / LPM / LBM: PCA, stage correlation, log2FC agreement, marker + HOX heatmaps, per-stage volcano Exp 114 vs Yamada, `Yamada_comparison.xlsx`. Stages match (r 0.89 / 0.76 / 0.78); found that a few genes get 0 reads in step 5 (inside unnamed readthrough genes, or X/Y PAR) |
| `scripts/11_pathway_enrichment/01_pathway_enrichment.R` | `11_pathway_enrichment/` | Wnt / BMP / FGF / RA: per-sample score = mean z-score (VST) of literature-backed target genes (`pathway_target_genes.tsv`, `pathway_references.tsv`); fgsea (Wald statistic ranking, 29 curated + MSigDB sets, msigdbr 26.1.1) for 9 contrasts; components heatmap (`pathway_components.tsv`). LBM: Wnt targets high, BMP and FGF targets low; LPM / Cardiac: BMP targets high; RA targets up with +RA in all lineages, unchanged with +RAA |
| `scripts/11_pathway_enrichment/02_GSEA_explainer_figures.R` | `11_pathway_enrichment/GSEA_explainer/`, `GSEA_explained.html` | Plain-language explanation of GSEA with figures from our data (ranked list / running score, random-set p-value, up / down / no change, target vs GO sets) and the results; HTML built from `GSEA_explained_template.html` with the figures embedded |
| `scripts/11_pathway_enrichment/03_GO_enrichment_without_RAA.R` | `new_names_06-13/11_pathway_enrichment/GO_enrichment_without_RAA/` (new names only) | GO:BP over-representation (fgsea::fora, MSigDB GO:BP) without the +RAA groups, DESeq2 refitted on 28 samples; idea from Nguyen et al. 2026 iScience Fig. 7. Genes up in each mesoderm group vs the mean of the other mesoderm groups (hPSC vs all mesoderm groups) and in 7 sister / RA pairs (both directions); dot plots of top non-redundant terms, heatmaps of chosen heart / vessel / limb / splanchnic / RA terms, `GO_enrichment.xlsx` |
| `scripts/12_marker_gene_barplots/01_marker_barplots.R` | `12_marker_gene_barplots/` | Bar plots (group mean, SD, replicate points) of DESeq2 normalized counts: `barplot_classical` (hPSC, LPM, LBM, Cardiac) and `barplot_RA` (basic and +RA groups side by side) |
| `scripts/13_SHH_pathway/01_SHH_pathway.R` | `13_SHH_pathway/` | Same approach as step 11 for SHH: per-sample score of core Hh / GLI targets (`shh_target_genes.tsv`, `shh_references.tsv`; FOXF1, FOXL1, GREM1 shown, not scored), component heatmaps (`shh_components.tsv`) for all 40 samples and without +RAA (with ZPA markers HAND2, HOXD13; `zpa_markers.tsv`), ZPA bar plot (SHH, HAND2, HOXD13), fgsea of curated + 10 MSigDB hedgehog sets for the 9 contrasts. Hh ligands barely expressed; targets lowest in Cardiac / Gut Mesoderm and lowered by +RA |
| `scripts/new_names/run_new_names.R` | `new_names_06-13/` | Copies the step 06-13 scripts with the group names (and their input / output paths) translated, then runs them; original scripts and folders unchanged. Trajectory PCA (dropped) not re-run. Re-run after changing an original script: `Rscript run_new_names.R` (or e.g. `run_new_names.R 11 13` for single steps). |
| `scripts/14_published_data_comparison/01_compare_published.R` | `14_published_data_comparison/00_overview`, `01_hPSC` ... `06_pSp-LPM` | Bulk datasets: Yamada 2021/2022, Nguyen 2026, Loh 2016, Hofbauer 2021 (3' samples only), Schmidt 2023, Okubo 2021, Palpant 2017, Cliff 2017 / Colunga 2019, Mori 2019 and Nemec 2017 (mouse, one-to-one orthologs). Values compared only within each dataset (log2 CPM/TPM + 1, change vs own hPSC, same-question fold changes); correlation map over the 2000 genes most variable among our mesoderm groups. Data prepared by scripts in `00_data/_prep_scripts` and `00_data/<paper>/scripts|code` |

All figure colours come from `scripts/common/palette.R` (NPG-style; one hue per lineage, +RA deeper, +RAA pastel).

Group naming: the **Cardiac + RA** samples (29-32) are called **Gut Mesoderm** (`group` column of the sample sheet; file names unchanged).
RAA = retinoic-acid antagonist. Untreated groups (no RA, no RAA) are the controls.

Note: the libraries contain essentially **no ERCC spike-ins** (~110 of 17.8 M alignments in sample 1), so spike-in normalization is not possible.

## Reference (must match the facility's alignment)
GRCh38, Ensembl release 114, Ensembl chromosome names (`1`, `2`, ..., `MT`, no `chr` prefix), plus 92 ERCC spike-ins.
