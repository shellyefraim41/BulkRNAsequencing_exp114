# Step 14b: comparison with the human embryo atlas of Xu et al. 2023 Nat Cell Biol (GSE157329; CS12-16, ~4-6 weeks,
#   10x scRNA-seq). User request 2026-12-02: which embryonic cell type and stage do our groups resemble?
#   New group names, without the +RAA groups. Output: 14_published_data_comparison/07_human_embryo_Xu2023/
# Embryo data: raw UMI counts summed per annotated cell type x stage ("pseudobulk"; 00_data/Xu2023/scripts/pseudobulk_Xu2023.py).
#   Mesoderm + endothelial cell types only; numbered sub-clusters pooled (e.g. "anterior somatic LPM-1..9");
#   "undefined", low-quality ("splanchnic LPM like", marked by ribosomal genes) and liver sinusoidal clusters left out;
#   a cell type x stage is kept with >= 50 cells. Xu's limb "domain" clusters are forelimb (TBX5+, PITX1 low; checked).
# Similarity = Pearson r of RELATIVE profiles: log2(CPM + 1) minus the gene's mean within each dataset (our 6 mesoderm
#   groups; all embryo cell types shown), so lab / platform differences cancel and r asks "is what makes this group special
#   among our groups the same as what makes this cell type special in the embryo?".
#   Genes: the 50 most specific genes of every embryo cell type (log2 CPM minus the median of the other cell types,
#   >= 20 CPM), expressed in our cells (>= 10 CPM in a group); sex-chromosome, ribosomal / mitochondrial, haemoglobin and
#   liver / yolk-sac genes removed (they differ between embryos for reasons unrelated to cell identity).
#   B) same without endothelial cell types and genes: CV and pSp-LPM cultures contain endothelial cells, which otherwise
#   dominate their match.
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(ggplot2); library(openxlsx) })

proj <- "D:/Users/Shelly/RNA sequencing Exp 114"
base <- file.path(proj, "14_published_data_comparison")
xd   <- file.path(base, "00_data/Xu2023/pseudobulk")
od   <- file.path(base, "07_human_embryo_Xu2023"); dir.create(od, showWarnings = FALSE)
nn   <- file.path(proj, "new_names_06-13")
source(file.path(nn, "_inputs/scripts/common/palette.R"))
source(file.path(nn, "_inputs/scripts/common/heatmap_utils.R"))
our_groups <- group_levels[!grepl("\\+RAA$", group_levels)]
meso <- setdiff(our_groups, "hPSC")
lg <- function(x) log2(x + 1)

# ---------------- embryo pseudobulk ----------------
pb <- as.matrix(read.delim(gzfile(file.path(xd, "pseudobulk_counts.tsv.gz")), row.names = 1, check.names = FALSE))
mt <- read.delim(file.path(xd, "pseudobulk_populations.tsv"), check.names = FALSE); mt <- mt[match(colnames(pb), mt$key), ]
gx <- read.delim(file.path(xd, "genes.tsv")); sym <- setNames(gx$gene_short_name, gx$gene_id)

ct_rules <- rbind(   # family, cell type, system (regex), annotation (regex, stage prefix removed)
  c("Limb bud",            "Forelimb bud",              "^limb$",           "^domain"),
  c("Limb bud",            "Hindlimb bud",              "^limb$",           "^hindlimb"),
  c("Somatic LPM",         "Anterior somatic LPM",      "^somatic LPM$",    "^anterior somatic LPM"),
  c("Heart",               "Second heart field",        "^splanchnic LPM$", "^Second heart field"),
  c("Heart",               "Ventricular cardiomyocyte", "^splanchnic LPM$", "^(cardiomyocyte|ventricle cardiomyocyte)"),
  c("Heart",               "Atrial cardiomyocyte",      "^splanchnic LPM$", "^atria cardiomyocyte"),
  c("Heart",               "AV canal",                  "^splanchnic LPM$", "^atrioventricular canal"),
  c("Heart",               "Sinoatrial node",           "^splanchnic LPM$", "^sinoatrial"),
  c("Heart",               "Epicardium",                "^splanchnic LPM$", "^epicardium$"),
  c("Heart",               "Epicardium-derived cells",  "^splanchnic LPM$", "^epicardial derived"),
  c("Other splanchnic LPM", "Hepatic stellate cells",   "^splanchnic LPM$", "^hepatic stellate"),
  c("Other splanchnic LPM", "Pharyngeal mesoderm",      "^splanchnic LPM$", "^pharyngeal mesoderm"),
  c("Other splanchnic LPM", "Respiratory mesoderm",     "^splanchnic LPM$", "^respiratory mesoderm"),
  c("Other splanchnic LPM", "Stomach mesoderm",         "^splanchnic LPM$", "^stomach mesoderm"),
  c("Endothelium",         "Vascular endothelium",      "^endothelium$",    "^vascular endothelium"),
  c("Endothelium",         "Arterial endothelium",      "^endothelium$",    "^arterial endothelium"),
  c("Endothelium",         "Endocardium",               "^endothelium$",    "^endocardium-"),
  c("Endothelium",         "Endocardium-derived cells", "^endothelium$",    "^endocardial derived"),
  c("Paraxial mesoderm",   "Neuromesodermal progenitors", "^somite$",       "^NMP$"),
  c("Paraxial mesoderm",   "Presomitic mesoderm",       "^somite$",         "PSM$"),
  c("Paraxial mesoderm",   "Dermomyotome",              "^somite$",         "^dermomyotome$"),
  c("Paraxial mesoderm",   "Sclerotome",                "^somite$",         "^sclerotome"),
  c("Intermediate mesoderm", "Intermediate mesoderm",   "^IM$",             "^undefined"),
  c("Head mesoderm",       "Cranial mesoderm",          "^head mesoderm$",  "^cranium"))
fam_levels <- unique(ct_rules[, 1]); ct_levels <- ct_rules[, 2]
ann <- sub("^CS[0-9-]+ ", "", mt$annotation)
mt$cell_type <- NA_character_
for (i in seq_len(nrow(ct_rules))) {
  hit <- is.na(mt$cell_type) & grepl(ct_rules[i, 3], mt$system) & grepl(ct_rules[i, 4], ann)
  mt$cell_type[hit] <- ct_rules[i, 2]
}
mt <- mt[!is.na(mt$cell_type), ]; pb <- pb[, mt$key]
stages <- c("CS12", "CS13-14", "CS15-16")
pop <- paste(mt$cell_type, mt$stage, sep = " | ")
ag_cs <- t(rowsum(t(pb), pop)); n_cs <- tapply(mt$n_cells, pop, sum); ag_cs <- ag_cs[, n_cs[colnames(ag_cs)] >= 50]
ag_ct <- t(rowsum(t(pb), mt$cell_type)); n_ct <- tapply(mt$n_cells, mt$cell_type, sum)
ct_levels <- intersect(ct_levels, colnames(ag_ct))

# ---------------- our data ----------------
ss  <- read.delim(file.path(nn, "_inputs/samplesheet.tsv"), check.names = FALSE); ss <- ss[ss$group %in% our_groups, ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
gname <- setNames(cnt$gene_name, cnt$GeneID)
com <- intersect(rownames(m), rownames(pb))
cpm_of <- function(x) t(t(x) / colSums(x)) * 1e6
ours_cpm <- cpm_of(m)[com, ]                    # CPM over all genes, then restricted
ours_lg  <- sapply(our_groups, function(g) rowMeans(lg(ours_cpm[, ss$group == g])))
x_ct <- lg(cpm_of(ag_ct)[com, ]); x_cs <- lg(cpm_of(ag_cs)[com, ])

# ---------------- genes ----------------
sy <- ifelse(is.na(gname[com]), sym[com], gname[com])
noise <- grepl("^(RPL|RPS|MRPL|MRPS|MT-|HB[ABDEGMQZ]|APO[A-H]|SERPINA|FG[ABG]$)", sy) |
  sy %in% c("XIST", "TSIX", "RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY", "PRKY",
            "ALB", "AFP", "TTR", "FABP1", "AHSG", "SPINK1", "RBP4", "AMBP", "TF", "VTN", "MT1G", "MT1H", "MT1X", "MT2A")
specific <- function(x, n = 50) unique(unlist(lapply(colnames(x), function(c) {
  s <- x[, c] - apply(x[, colnames(x) != c, drop = FALSE], 1, median); s[x[, c] < lg(20) | noise] <- -Inf
  head(names(sort(s, decreasing = TRUE)), n) })))
expressed_ours <- com[apply(ours_lg[, meso], 1, max) >= lg(10)]
genes_A <- intersect(specific(x_ct[, ct_levels]), expressed_ours)
endo_ct <- ct_rules[ct_rules[, 1] == "Endothelium", 2]
non_endo <- setdiff(ct_levels, endo_ct)
endo_genes <- unique(unlist(lapply(intersect(endo_ct, colnames(x_ct)), function(c) {
  s <- x_ct[, c] - apply(x_ct[, non_endo], 1, median); head(names(sort(s, decreasing = TRUE)), 150) })))
genes_B <- setdiff(intersect(specific(x_ct[, non_endo]), expressed_ours), endo_genes)
cat("genes: A", length(genes_A), " B (no endothelium)", length(genes_B), "\n")

rel_cor <- function(genes, xmat) {
  o <- ours_lg[genes, meso]; o <- o - rowMeans(o)
  x <- xmat[genes, , drop = FALSE]; x <- x - rowMeans(x)
  cor(o, x)
}
rA  <- rel_cor(genes_A, x_ct[, ct_levels])
rB  <- rel_cor(genes_B, x_ct[, non_endo])
csA <- rel_cor(genes_A, x_cs)
csB <- rel_cor(genes_B, x_cs[, sub(" \\|.*", "", colnames(x_cs)) %in% non_endo])
# per-replicate r (spread across our 4 replicates)
rep_cor <- function(genes, xmat) {
  o <- lg(ours_cpm[genes, ss$group %in% meso]); o <- o - rowMeans(sapply(meso, function(g) rowMeans(o[, ss$group[ss$group %in% meso] == g])))
  x <- xmat[genes, , drop = FALSE]; x <- x - rowMeans(x); cor(o, x)
}
rrA <- rep_cor(genes_A, x_ct[, ct_levels]); rrB <- rep_cor(genes_B, x_ct[, non_endo])

# ---------------- figure 1: correlation heatmaps ----------------
fam_of <- setNames(ct_rules[, 1], ct_rules[, 2])
fam_pal <- setNames(c("#00A087", "#91D1C2", "#E64B35", "#A8341F", "#8491B4", "#B09C85", "#DC9E82", "#7E6148")[seq_along(fam_levels)], fam_levels)
r_col <- colorRamp2(c(-0.4, -0.2, 0, 0.2, 0.4), z_cols)
corr_hm <- function(r, title, file) {
  r <- r[, intersect(ct_levels, colnames(r)), drop = FALSE]
  best <- apply(r, 1, which.max)
  fam <- factor(fam_of[colnames(r)], levels = fam_levels)
  top <- HeatmapAnnotation(Embryo = fam, col = list(Embryo = fam_pal), show_annotation_name = FALSE,
                           annotation_legend_param = list(Embryo = list(title = "Embryo tissue", nrow = 2)))
  rl <- rowAnnotation(Group = factor(rownames(r), levels = meso), col = list(Group = group_pal[meso]),
                      show_annotation_name = FALSE, show_legend = FALSE)
  ht <- Heatmap(r, name = "r", col = r_col, cluster_rows = FALSE, cluster_columns = FALSE,
                row_labels = paste0(rownames(r), " (day ", group_day[rownames(r)], ")"), row_names_side = "right",
                column_split = fam, column_title = NULL, column_gap = unit(1.5, "mm"),   # tissue shown by the colour bar
                column_names_rot = 50, column_names_gp = gpar(fontsize = 9), top_annotation = top, left_annotation = rl,
                width = unit(ncol(r) * 7.5, "mm"), height = unit(nrow(r) * 9, "mm"), border = TRUE,
                rect_gp = gpar(col = "white", lwd = 0.5),
                cell_fun = function(j, i, x, y, w, h, fill) {
                  grid.text(sprintf("%.2f", r[i, j]), x, y, gp = gpar(fontsize = 6.5, col = ifelse(abs(r[i, j]) > 0.3, "white", "grey20")))
                  if (best[i] == j) grid.rect(x, y, w, h, gp = gpar(col = "black", lwd = 1.6, fill = NA))
                },
                heatmap_legend_param = list(direction = "horizontal", title = "similarity (r)", title_position = "topcenter",
                                            legend_width = unit(4, "cm"), at = c(-0.4, -0.2, 0, 0.2, 0.4)))
  save_heatmap(ht, file.path(od, file), title)
}
corr_hm(rA, paste0("Similarity of our groups to cell types of the human embryo (Xu et al. 2023, CS12-16)\n",
                   "relative expression profiles, ", length(genes_A), " embryo cell-type genes; box = best match"),
        "1A_similarity_to_embryo_cell_types")
corr_hm(rB, paste0("As 1A, without endothelial cell types and genes\n",
                   "(CV and pSp-LPM cultures contain endothelial cells); ", length(genes_B), " genes; box = best match"),
        "1B_similarity_to_embryo_cell_types_without_endothelium")

# ---------------- figure 2: stage ----------------
stage_df <- function(r, tag) {
  d <- as.data.frame(as.table(r)); names(d) <- c("group", "pop", "r")
  d$cell_type <- sub(" \\|.*", "", d$pop); d$stage <- factor(sub(".*\\| ", "", d$pop), levels = stages); d$set <- tag; d
}
st <- rbind(stage_df(csA, "A"), stage_df(csB, "B"))
best_ct <- c(sapply(meso, function(g) {   # the two best-matching cell types per group (B set for CV / pSp-LPM)
  r <- if (g %in% c("CV", "pSp-LPM")) rB else rA; names(sort(r[g, ], decreasing = TRUE))[1:2] }))
sel <- do.call(rbind, lapply(meso, function(g) {
  r <- if (g %in% c("CV", "pSp-LPM")) rB else rA; cts <- names(sort(r[g, ], decreasing = TRUE))[1:3]
  s <- st[st$group == g & st$cell_type %in% cts & st$set == ifelse(g %in% c("CV", "pSp-LPM"), "B", "A"), ]
  s$cell_type <- factor(s$cell_type, levels = cts); s }))
sel$group <- factor(sel$group, levels = meso)
p <- ggplot(sel, aes(stage, r, colour = cell_type, group = cell_type)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
  facet_wrap(~ group, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c("#3C5488", "#00A087", "#E5A13B", "#C2402B", "#8491B4", "#7E6148", "#91D1C2", "#DC9E82",
                                 "#B09C85", "#4DBBD5", "#A8341F", "#F39B7F", "#2C8DA6", "#00705F", "#AADDEA", "#E64B35",
                                 "#5B5B5B", "#C9C2B6"), name = "Embryo cell type") +
  labs(x = "Embryo stage (Carnegie stage; CS12 ~ 4 weeks, CS15-16 ~ 5.5 weeks)", y = "similarity (r)",
       title = "Which embryo stage fits best? Similarity to each group's 3 best-matching cell types, per stage",
       subtitle = "CV and pSp-LPM: without endothelial cell types and genes (as 1B). Xu et al. 2023 has no stage earlier than CS12.") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", strip.background = element_rect(fill = "grey95")) +
  guides(colour = guide_legend(nrow = 3))
ggsave(file.path(od, "2_stage_match.pdf"), p, width = 12, height = 7.5)
ggsave(file.path(od, "2_stage_match.png"), p, width = 12, height = 7.5, dpi = 200)

# ---------------- figure 3: genes behind the best matches ----------------
# for each group's best match: the genes contributing most to r (high in the group AND in that embryo cell type)
contrib <- do.call(rbind, lapply(meso, function(g) {
  useB <- g %in% c("CV", "pSp-LPM"); genes <- if (useB) genes_B else genes_A
  xm <- if (useB) x_ct[, non_endo] else x_ct[, ct_levels]; r <- if (useB) rB else rA
  ct <- names(which.max(r[g, ]))
  o <- ours_lg[genes, meso]; o <- o[, g] - rowMeans(o); x <- xm[genes, ]; x <- x[, ct] - rowMeans(x)
  k <- genes[o > 0 & x > 0]; k <- head(k[order(-(o[k] * x[k]))], 8)
  data.frame(group = g, embryo_cell_type = ct, gene_id = k, gene = sy[match(k, com)], ours_rel = o[k], embryo_rel = x[k])
}))
gl <- unique(contrib$gene_id)
zo <- t(scale(t(ours_lg[gl, our_groups])))
ct_show <- unique(contrib$embryo_cell_type)
ze <- t(scale(t(x_ct[gl, ct_levels]))); ze <- ze[, ct_show, drop = FALSE]
rs <- factor(contrib$group[match(gl, contrib$gene_id)], levels = meso)
h1 <- Heatmap(zo, name = "z", col = z_fun, cluster_rows = FALSE, cluster_columns = FALSE,
              column_labels = group_title(our_groups), column_names_rot = 0, column_names_centered = TRUE,
              column_names_gp = gpar(fontsize = 8), column_title = "This study",
              column_title_gp = gpar(fontsize = 9), row_split = rs, row_title_rot = 0, row_title_gp = gpar(fontsize = 8),
              width = unit(length(our_groups) * 9, "mm"), heatmap_legend_param = c(z_legend_param, title = "z-score"))
h2 <- Heatmap(ze, name = "z_embryo", col = z_fun, cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = FALSE,
              column_names_rot = 50, column_names_gp = gpar(fontsize = 8),
              column_title = "Embryo (Xu 2023)", column_title_gp = gpar(fontsize = 9),
              row_labels = sy[match(gl, com)], row_names_side = "right", row_names_gp = gpar(fontsize = 7.5, fontface = "italic"),
              width = unit(length(ct_show) * 9, "mm"))
save_heatmap(h1 + h2, file.path(od, "3_genes_behind_best_matches"),
             paste0("Genes behind each group's best embryo match\n",
                    "(high in the group and in its best-matching embryo cell type; z-score within each dataset)"))

# ---------------- Excel ----------------
mk_tab <- function(r) { d <- as.data.frame(round(r, 3)); cbind(group = rownames(d), d) }
best_tab <- do.call(rbind, lapply(meso, function(g) do.call(rbind, lapply(c("A", "B"), function(s) {
  r <- if (s == "A") rA else rB; rr <- if (s == "A") rrA else rrB; o <- sort(r[g, ], decreasing = TRUE)[1:5]
  reps <- rr[ss$sample_name[ss$group == g], names(o), drop = FALSE]
  data.frame(group = g, gene_set = ifelse(s == "A", "A: all cell types", "B: without endothelium"), rank = 1:5,
             embryo_cell_type = names(o), tissue = fam_of[names(o)], r = round(o, 3),
             r_replicates_min = round(apply(reps, 2, min), 3), r_replicates_max = round(apply(reps, 2, max), 3)) }))))
stage_tab <- st[, c("set", "group", "cell_type", "stage", "r")]; stage_tab$r <- round(stage_tab$r, 3)
stage_tab <- stage_tab[order(stage_tab$set, match(stage_tab$group, meso), stage_tab$cell_type, stage_tab$stage), ]
pops_tab <- data.frame(population = colnames(ag_cs), cells = as.integer(n_cs[colnames(ag_cs)]))
readme <- data.frame(README = c(
  "Comparison with the human embryo atlas of Xu et al. 2023 Nat Cell Biol 25:604 (GSE157329; 7 embryos, CS12-16, 10x scRNA-seq).",
  "Embryo profiles: UMI counts summed per annotated cell type (pooled over stages, or per stage) -> log2(CPM + 1).",
  "Our profiles: mean log2(CPM + 1) of the 4 replicates; 6 mesoderm groups (hPSC has no embryo counterpart in this atlas).",
  "similarity r = Pearson correlation of RELATIVE profiles: each gene minus its mean within the dataset (our 6 groups; the embryo",
  "  cell types shown). r > 0: the genes that set the group apart from our other groups also set the cell type apart in the embryo.",
  "  Values are modest (|r| < 0.5) because cultures and embryos differ in many ways; read the ranking, not the absolute value.",
  "Genes (set A): 50 most specific genes per embryo cell type (vs the median of the other cell types, >= 20 CPM), expressed in our",
  "  cells (>= 10 CPM in a group); sex-chromosome, ribosomal, mitochondrial, haemoglobin and liver / yolk-sac genes removed.",
  "Set B: endothelial cell types and the 150 most endothelium-specific genes removed (CV and pSp-LPM contain endothelial cells).",
  "Stage: Xu et al. has CS12, CS13-14 and CS15-16 only, all later than our day-2 / day-4 cultures in developmental terms.",
  "  Similarity is slightly higher at CS12 for most matches, i.e. our groups are closest to the youngest embryo available.",
  "Sheets: best_matches (top 5 per group, with the range over our 4 replicates), similarity_A / _B (all cell types),",
  "  stage (per cell type x stage), genes_behind_matches, gene_sets, embryo_populations (cells per cell type x stage).",
  "Script: scripts/14_published_data_comparison/02_compare_Xu2023_embryo.R; pseudobulk: 00_data/Xu2023/scripts/pseudobulk_Xu2023.py"))
wb <- createWorkbook()
for (nm in c("README", "best_matches", "similarity_A", "similarity_B", "stage", "genes_behind_matches", "gene_sets", "embryo_populations")) {
  addWorksheet(wb, nm)
  d <- switch(nm, README = readme, best_matches = best_tab, similarity_A = mk_tab(rA), similarity_B = mk_tab(rB),
              stage = stage_tab, genes_behind_matches = contrib,
              gene_sets = data.frame(set = c(rep("A", length(genes_A)), rep("B", length(genes_B))),
                                     gene_id = c(genes_A, genes_B), gene = sy[match(c(genes_A, genes_B), com)]),
              embryo_populations = pops_tab)
  writeData(wb, nm, d, headerStyle = createStyle(textDecoration = "bold")); setColWidths(wb, nm, 1:ncol(d), "auto")
}
saveWorkbook(wb, file.path(od, "embryo_comparison_Xu2023.xlsx"), overwrite = TRUE)
writeLines(readme$README, file.path(od, "README.txt"))
print(best_tab[best_tab$rank <= 3, c("group", "gene_set", "rank", "embryo_cell_type", "r", "r_replicates_min", "r_replicates_max")], row.names = FALSE)
