# Step 10: compare hPSC, LPM and LBM of Exp 114 with the same stages in Yamada et al. 2021
#   (Nat Biomed Eng 5:926-940, GEO GSE165620): hiPSC (414C2 PRRX1-tdTomato) -> day 2 LPM -> day 4 LBM,
#   2 replicates each, total RNA (RiboErase), HiSeq 2500, HISAT2 / hg19, featureCounts raw counts.
# Input: 10_Yamada_comparison/00_GEO_GSE165620/GSE165620_hiPSC_RNAseq_raw_data.xlsx (GEO supplementary file).
# The two datasets differ in cell line, library type, genome build and lab, so absolute levels are not compared
# directly. Every comparison is made WITHIN each dataset first (fold changes between stages, z-scores across
# stages, centering on the mean of the three stages), then the within-dataset patterns are compared.
#   (1) PCA of both datasets together, each gene centred within its dataset
#   (2) correlation of stage profiles: Yamada stages vs every Exp 114 group
#   (3) log2 fold change per gene, Yamada (x) vs Exp 114 (y), for LPM vs hPSC, LBM vs LPM, LBM vs hPSC
#   (4) marker genes, (5) HOX genes: heatmaps of both datasets side by side (z-score within each dataset)
#   (6) volcano per stage: Exp 114 vs Yamada directly, 10 genes most higher in each experiment labelled
#   Excel with all numbers.
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(ggrepel); library(openxlsx); library(org.Hs.eg.db)
})

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "10_Yamada_comparison")
geodir <- file.path(outdir, "00_GEO_GSE165620")
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title, lineage_pal
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, save_heatmap

stages  <- c("hPSC", "LPM", "LBM")
min_expr <- 10                     # mean normalized count, in at least one stage, to call a gene expressed
max_padj <- 0.05; min_lfc <- 1     # DE call, same as step 7
ds_pal <- c("Exp 114" = "grey15", "Yamada 2021" = "grey55")
ds_shape <- c("Exp 114" = 16, "Yamada 2021" = 17)

# ---- Yamada counts: day 0 / 2 / 4 only ----
ya_raw <- read.xlsx(file.path(geodir, "GSE165620_hiPSC_RNAseq_raw_data.xlsx"), check.names = FALSE, sep.names = " ")
ya_cols <- c("Day 0 (PSC) #1", "Day 0 (PSC) #2", "Day 2 (LPM) #1", "Day 2 (LPM) #2", "Day 4 (LBM) #1", "Day 4 (LBM) #2")
stopifnot(ya_cols %in% names(ya_raw))
ya_ss <- data.frame(sample = c("Yamada_D0_1", "Yamada_D0_2", "Yamada_D2_1", "Yamada_D2_2", "Yamada_D4_1", "Yamada_D4_2"),
                    geo_column = ya_cols, GSM = paste0("GSM50470", 23:28),
                    stage = rep(stages, each = 2), day = rep(c(0, 2, 4), each = 2), replicate = rep(1:2, 3))
write.table(ya_ss, file.path(geodir, "Yamada_samplesheet_day0-4.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ya_m <- as.matrix(ya_raw[, ya_cols]); dimnames(ya_m) <- list(ya_raw$Geneid, ya_ss$sample)
ya_m <- rowsum(ya_m, rownames(ya_m))          # a few symbols occur twice in the GEO table: add them up
ya_m <- ya_m[rowSums(ya_m) > 0, ]

# ---- Exp 114 counts: all genes, normalized with the size factors of the 40-sample model ----
ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
ss  <- ss[order(factor(ss$group, levels = group_levels), ss$replicate), ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
sf  <- read.delim(file.path(proj, "06_QC_post_alignment/size_factors.tsv"))
cnt <- cnt[!startsWith(cnt$GeneID, "ERCC-") & !is.na(cnt$gene_name), ]
cnt <- cnt[order(-rowSums(cnt[, ss$sample_name])), ]
cnt <- cnt[!duplicated(cnt$gene_name), ]      # one Ensembl gene per symbol (the one with most reads)
our_nc <- sweep(as.matrix(cnt[, ss$sample_name]), 2, sf$size_factor[match(ss$sample_name, sf$sample)], "/")
rownames(our_nc) <- cnt$gene_name

# ---- gene matching: Yamada symbols (hg19, 2019) -> Ensembl 114 gene names; old symbols via org.Hs.eg.db aliases ----
ya_sym <- rownames(ya_m)
direct <- ya_sym %in% rownames(our_nc)
alias  <- suppressMessages(mapIds(org.Hs.eg.db, ya_sym[!direct], "SYMBOL", "ALIAS", multiVals = "list"))
alias  <- sapply(alias, function(s) { s <- intersect(s, rownames(our_nc)); if (length(s) == 1) s else NA })
map <- data.frame(yamada_symbol = ya_sym, exp114_symbol = ifelse(direct, ya_sym, NA))
map$exp114_symbol[!direct] <- alias[ya_sym[!direct]]
map$how <- ifelse(direct, "same symbol", ifelse(is.na(map$exp114_symbol), "not matched", "renamed (alias)"))
dup <- map$exp114_symbol %in% map$exp114_symbol[duplicated(map$exp114_symbol) & !is.na(map$exp114_symbol)] &
       map$how == "renamed (alias)"           # an alias that hits a gene already matched directly: drop it
map$how[dup] <- "not matched (alias of another gene)"; map$exp114_symbol[dup] <- NA
print(table(map$how))
mm <- map[!is.na(map$exp114_symbol), ]
ya_m <- ya_m[mm$yamada_symbol, ]; rownames(ya_m) <- mm$exp114_symbol

# ---- Yamada normalization and DE (DESeq2, ~stage, 2 replicates) ----
ya_dds <- DESeqDataSetFromMatrix(ya_m, data.frame(row.names = ya_ss$sample, stage = factor(ya_ss$stage, levels = stages)),
                                 ~ stage)
ya_dds <- estimateSizeFactors(ya_dds)
ya_nc  <- counts(ya_dds, normalized = TRUE)

genes <- intersect(rownames(ya_nc), rownames(our_nc))
our_s <- ss$sample_name[ss$group %in% stages]
gm_our <- sapply(group_levels, function(g) rowMeans(our_nc[genes, ss$sample_name[ss$group == g], drop = FALSE]))
gm_ya  <- sapply(stages, function(s) rowMeans(ya_nc[genes, ya_ss$sample[ya_ss$stage == s], drop = FALSE]))
expr_both <- apply(gm_our[, stages], 1, max) >= min_expr & apply(gm_ya, 1, max) >= min_expr
cat(length(genes), "genes in both datasets;", sum(expr_both), "expressed (>=", min_expr, ") in both\n")

# ---- DE in both datasets: apeglm-shrunken log2FC, same three contrasts ----
contrasts <- list("LPM vs hPSC" = c("LPM", "hPSC"), "LBM vs LPM" = c("LBM", "LPM"), "LBM vs hPSC" = c("LBM", "hPSC"))
dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
our_sym <- cnt$gene_name[match(rownames(dds), cnt$GeneID)]
run_de <- function(d, fac, num, ref, sym) {
  d[[fac]] <- relevel(d[[fac]], ref = make.names(ref))
  d <- nbinomWaldTest(d, quiet = TRUE)
  r <- lfcShrink(d, coef = paste0(fac, "_", make.names(num), "_vs_", make.names(ref)), type = "apeglm", quiet = TRUE)
  out <- data.frame(gene = sym, log2FC = r$log2FoldChange, padj = r$padj)
  out <- out[!is.na(out$gene) & !duplicated(out$gene), ]
  out$padj[is.na(out$padj)] <- 1
  out
}
ya_dds <- estimateDispersions(ya_dds, quiet = TRUE)
de <- do.call(rbind, lapply(names(contrasts), function(k) {
  cc <- contrasts[[k]]
  o <- run_de(dds, "group_id", cc[1], cc[2], our_sym)
  y <- run_de(ya_dds, "stage", cc[1], cc[2], rownames(ya_dds))
  x <- merge(y, o, by = "gene", suffixes = c("_Yamada", "_Exp114"))
  x <- x[x$gene %in% genes[expr_both], ]
  call <- function(fc, p) ifelse(p < max_padj & fc > min_lfc, "up", ifelse(p < max_padj & fc < -min_lfc, "down", "ns"))
  x$DE_Yamada <- call(x$log2FC_Yamada, x$padj_Yamada)
  x$DE_Exp114 <- call(x$log2FC_Exp114, x$padj_Exp114)
  x$agreement <- ifelse(x$DE_Yamada == "ns" & x$DE_Exp114 == "ns", "not DE",
                 ifelse(x$DE_Yamada == x$DE_Exp114, "same direction, DE in both",
                 ifelse(x$DE_Yamada != "ns" & x$DE_Exp114 != "ns", "opposite direction",
                 ifelse(x$DE_Yamada != "ns", "DE in Yamada only", "DE in Exp 114 only"))))
  data.frame(contrast = k, x)
}))
de$contrast <- factor(de$contrast, levels = names(contrasts))
de$agreement <- factor(de$agreement, levels = c("not DE", "DE in Yamada only", "DE in Exp 114 only",
                                                "same direction, DE in both", "opposite direction"))

de_stats <- do.call(rbind, lapply(split(de, de$contrast), function(x) {
  either <- x$agreement != "not DE"
  both <- x$DE_Yamada != "ns" & x$DE_Exp114 != "ns"
  data.frame(contrast = x$contrast[1], genes_compared = nrow(x),
             r_all_genes = round(cor(x$log2FC_Yamada, x$log2FC_Exp114), 2),
             r_DE_in_either = round(cor(x$log2FC_Yamada[either], x$log2FC_Exp114[either]), 2),
             DE_Yamada_up = sum(x$DE_Yamada == "up"), DE_Yamada_down = sum(x$DE_Yamada == "down"),
             DE_Exp114_up = sum(x$DE_Exp114 == "up"), DE_Exp114_down = sum(x$DE_Exp114 == "down"),
             DE_in_both_same_direction = sum(x$agreement == "same direction, DE in both"),
             DE_in_both_opposite = sum(x$agreement == "opposite direction"),
             pct_of_Yamada_DE_also_DE_in_Exp114 = round(100 * sum(both & x$DE_Yamada == x$DE_Exp114) / sum(x$DE_Yamada != "ns")),
             pct_same_sign_of_Yamada_DE = round(100 * mean(sign(x$log2FC_Exp114[x$DE_Yamada != "ns"]) ==
                                                         sign(x$log2FC_Yamada[x$DE_Yamada != "ns"]))))
}))
print(de_stats, row.names = FALSE)

# ---- (1) PCA: log2(norm + 1), each gene centred on the mean of its dataset's three stage means ----
l_our <- log2(our_nc[genes[expr_both], ] + 1); l_ya <- log2(ya_nc[genes[expr_both], ] + 1)
ctr_our <- rowMeans(sapply(stages, function(s) rowMeans(l_our[, ss$sample_name[ss$group == s]])))
ctr_ya  <- rowMeans(sapply(stages, function(s) rowMeans(l_ya[, ya_ss$sample[ya_ss$stage == s]])))
c_our <- l_our - ctr_our; c_ya <- l_ya - ctr_ya
sd_our <- apply(sapply(stages, function(s) rowMeans(c_our[, ss$sample_name[ss$group == s]])), 1, sd)
sd_ya  <- apply(sapply(stages, function(s) rowMeans(c_ya[, ya_ss$sample[ya_ss$stage == s]])), 1, sd)
top <- names(sort(rank(-sd_our) + rank(-sd_ya)))[1:1000]   # genes that change most between stages in both datasets
X <- cbind(c_our[top, our_s], c_ya[top, ])
pc <- prcomp(t(X), center = FALSE)
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pcd <- data.frame(pc$x[, 1:3], sample = colnames(X),
                  dataset = rep(c("Exp 114", "Yamada 2021"), c(length(our_s), ncol(c_ya))),
                  stage = c(ss$group[match(our_s, ss$sample_name)], ya_ss$stage))
pcd$stage <- factor(pcd$stage, levels = stages)
pcl <- rbind(data.frame(pcd, panel = sprintf("PC1 (%.1f%%) vs PC2 (%.1f%%)", ve[1], ve[2]), x = pcd$PC1, y = pcd$PC2),
             data.frame(pcd, panel = sprintf("PC1 (%.1f%%) vs PC3 (%.1f%%)", ve[1], ve[3]), x = pcd$PC1, y = pcd$PC3))
p1 <- ggplot(pcl, aes(x, y, colour = stage, shape = dataset)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(size = 3.2, alpha = 0.9) +
  facet_wrap(~ panel, nrow = 1, scales = "free") +
  scale_colour_manual(values = group_pal[stages], labels = paste0(stages, " (day ", c(0, 2, 4), ")"), name = "Stage") +
  scale_shape_manual(values = ds_shape, name = "Dataset") +
  labs(x = NULL, y = NULL, title = "Exp 114 and Yamada et al. 2021 in one PCA",
       subtitle = paste0("log2(normalized count + 1), each gene centred on the mean of its own dataset's three stages; ",
                         "1000 genes that change most between stages in both datasets")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"))
ggsave(file.path(outdir, "1_PCA_Exp114_and_Yamada.png"), p1, width = 12, height = 5.5, dpi = 150)
ggsave(file.path(outdir, "1_PCA_Exp114_and_Yamada.pdf"), p1, width = 12, height = 5.5)

# ---- (2) correlation of stage profiles: Yamada stage (centred) vs every Exp 114 group (centred on hPSC/LPM/LBM) ----
cg_our <- log2(gm_our[top, ] + 1) - ctr_our[top]
cg_ya  <- log2(gm_ya[top, ] + 1) - ctr_ya[top]
cr <- cor(cg_ya, cg_our)
rownames(cr) <- paste0("Yamada ", stages, "\nDay ", c(0, 2, 4))
ht_cor <- Heatmap(cr, name = "Pearson r", col = colorRamp2(c(-1, 0, 1), c("#3C5488", "#F7F7F5", "#C2402B")),
                  cluster_rows = FALSE, cluster_columns = FALSE,
                  column_labels = sub("Gut Mesoderm", "Gut\nMesoderm", group_title(colnames(cr))), column_names_rot = 0, column_names_centered = TRUE,
                  column_names_gp = gpar(fontsize = 8.5), row_names_gp = gpar(fontsize = 9), row_names_side = "left",
                  column_split = factor(ifelse(colnames(cr) %in% stages, "Same stages", "Other Exp 114 groups"),
                                        levels = c("Same stages", "Other Exp 114 groups")),
                  column_title_gp = gpar(fontsize = 9), column_gap = unit(3, "mm"),
                  width = unit(ncol(cr) * 22, "mm"), height = unit(nrow(cr) * 13, "mm"),
                  rect_gp = gpar(col = "white", lwd = 1),
                  cell_fun = function(j, i, x, y, w, h, f) grid.text(sprintf("%.2f", cr[i, j]), x, y,
                    gp = gpar(fontsize = 8.5, col = ifelse(abs(cr[i, j]) > 0.6, "white", "grey15"))),
                  heatmap_legend_param = list(direction = "horizontal", legend_width = unit(35, "mm")))
save_heatmap(ht_cor, file.path(outdir, "2_correlation_Yamada_stages_vs_Exp114_groups"),
             paste0("Which Exp 114 group looks most like each Yamada stage?\n",
                    "Pearson r of stage profiles (group mean log2, centred within each dataset; 1000 genes of the PCA)"))

# ---- (3) log2FC per gene, Yamada vs Exp 114 ----
shown <- c("POU5F1", "NANOG", "SOX2", "HAND1", "FOXF1", "ISL1", "KDR", "BMP4", "GATA6", "PRRX1", "MSX1", "MSX2",
           "HAND2", "PITX1", "TBX5", "TBX4", "LHX2", "LMX1B", "TWIST1", "SHOX2", "MEIS2", "HOXA10", "HOXC10",
           "HOXB9", "HOXA13", "TSHZ2", "LMO2", "PRDM1", "DUSP7", "GLI3")
lab <- de[de$gene %in% shown, ]
pal_ag <- c("DE in Yamada only" = "#8491B4", "DE in Exp 114 only" = "#E5A13B",
            "same direction, DE in both" = "#00A087", "opposite direction" = "#C2402B")
p3 <- ggplot(de, aes(log2FC_Yamada, log2FC_Exp114)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_point(data = de[de$agreement == "not DE", ], colour = "grey85", size = 0.5) +
  geom_point(data = de[de$agreement != "not DE", ], aes(colour = agreement), size = 0.8, alpha = 0.8) +
  geom_point(data = lab, shape = 21, size = 1.8, colour = "black", stroke = 0.4) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.6, fontface = "italic", max.overlaps = 50,
                  min.segment.length = 0, segment.colour = "grey40", segment.size = 0.3) +
  geom_text(data = de_stats, aes(x = -Inf, y = Inf, label = paste0("r = ", r_all_genes, " (all ", genes_compared, " genes)\n",
                                                                   pct_same_sign_of_Yamada_DE, "% of Yamada DE genes change the same way")),
            hjust = -0.03, vjust = 1.2, size = 3, inherit.aes = FALSE) +
  facet_wrap(~ contrast, nrow = 1) +
  scale_colour_manual(values = pal_ag, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  labs(x = "log2 fold change, Yamada et al. 2021", y = "log2 fold change, Exp 114",
       title = "Do the same genes change between stages in both datasets?",
       subtitle = paste0("Each point = one gene expressed in both datasets (apeglm-shrunken log2FC). DE = padj < ", max_padj,
                         ", |log2FC| > ", min_lfc, ". Dashed line = identical change.")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom")
ggsave(file.path(outdir, "3_log2FC_Yamada_vs_Exp114.png"), p3, width = 15, height = 6.5, dpi = 150)
ggsave(file.path(outdir, "3_log2FC_Yamada_vs_Exp114.pdf"), p3, width = 15, height = 6.5)

# ---- (4)/(5) side-by-side heatmaps, z-score within each dataset; grey = not expressed in that dataset ----
# rows: genes; left block = Exp 114 hPSC/LPM/LBM samples, right block = Yamada day 0/2/4 samples
side_by_side <- function(g, row_split, row_cols, title, base) {
  l1 <- log2(our_nc[g, our_s] + 1); l2 <- log2(ya_nc[g, ] + 1)
  zf <- function(l) { z <- t(scale(t(l))); z[!is.finite(z)] <- NA; z }
  z1 <- zf(l1); z2 <- zf(l2)
  z1[apply(gm_our[g, stages], 1, max) < min_expr, ] <- NA
  z2[apply(gm_ya[g, ], 1, max) < min_expr, ] <- NA
  mx <- cbind("Exp 114" = log2(apply(gm_our[g, stages], 1, max) + 1), "Yamada" = log2(apply(gm_ya[g, ], 1, max) + 1))
  left <- if (is.null(row_cols)) NULL else
    rowAnnotation(block = row_split, col = list(block = row_cols), show_legend = FALSE,
                  show_annotation_name = FALSE, simple_anno_size = unit(3, "mm"))
  right <- rowAnnotation(
    gene = anno_text(g, gp = gpar(fontsize = 8.5, fontface = "italic"), location = 0, just = "left"),
    expr = anno_barplot(mx, beside = TRUE, attach = TRUE, width = unit(22, "mm"), border = FALSE, bar_width = 0.8,
                        gp = gpar(fill = c("grey25", "grey65"), col = NA),
                        axis_param = list(gp = gpar(fontsize = 7), at = c(0, 5, 10, 15), side = "bottom")),
    annotation_label = list(gene = "", expr = "highest stage mean\nlog2(norm. count+1)\ndark = Exp 114\nlight = Yamada"),
    annotation_name_gp = gpar(fontsize = 7.5), annotation_name_side = "top", annotation_name_rot = 0,
    gap = unit(1.5, "mm"))
  common <- list(col = z_fun, na_col = "#E4E2DE", cluster_columns = FALSE, cluster_rows = FALSE,
                 show_column_names = FALSE, column_gap = unit(1.2, "mm"), column_title_gp = gpar(fontsize = 8),
                 row_split = row_split, row_gap = unit(1.5, "mm"), show_row_names = FALSE,
                 row_title_rot = 0, row_title_gp = gpar(fontsize = 9, fontface = "bold", col = "grey20"),
                 height = unit(length(g) * 4.2, "mm"), rect_gp = gpar(col = "white", lwd = 0.5))
  h1 <- do.call(Heatmap, c(list(z1, name = "z-score", left_annotation = left,
                                column_split = factor(ss$group[match(our_s, ss$sample_name)], levels = stages),
                                column_title = paste0("Exp 114\n", group_title(stages)),
                                width = unit(ncol(z1) * 5.2, "mm"), heatmap_legend_param = z_legend_param), common))
  h2 <- do.call(Heatmap, c(list(z2, name = "z2", show_heatmap_legend = FALSE, right_annotation = right,
                                column_split = factor(ya_ss$stage, levels = stages),
                                column_title = paste0("Yamada\n", group_title(stages)),
                                width = unit(ncol(z2) * 8, "mm")), common))
  lg <- list(Legend(labels = "not expressed in that dataset\n(< 10 reads in every stage)", title = "",
                    legend_gp = gpar(fill = "#E4E2DE"), labels_gp = gpar(fontsize = 9)))
  save_heatmap(h1 + h2, base, title, extra_legends = lg)
}

# marker genes: step-8 hPSC / LPM / LBM genes + genes Yamada et al. name for each stage
ann <- read.delim(file.path(proj, "scripts/08_classic_differentiation_heatmap/gene_annotation.tsv"), check.names = FALSE)
ann <- ann[ann$group %in% stages, c("gene", "group")]
ya_named <- data.frame(gene = c("UTF1", "GDF3", "DNMT3B", "TDGF1", "PODXL",
                                "TBX20", "GATA4",
                                "LMO2", "TSHZ2", "DUSP7", "PRDM1", "GLI3", "ZFHX4", "LMX1B", "VEGFD", "THY1", "PDGFRB"),
                       group = c(rep("hPSC", 5), rep("LPM", 2), rep("LBM", 10)))
mk <- rbind(data.frame(ann, source = "step 8 list"), data.frame(ya_named, source = "named by Yamada et al."))
mk$gene[mk$gene == "CRIPTO"] <- "TDGF1"
mk <- mk[!duplicated(mk$gene) & mk$gene %in% genes, ]
mk$block <- factor(paste0(mk$group, ifelse(mk$source == "named by Yamada et al.", "\n(Yamada)", "")),
                   levels = as.vector(t(outer(stages, c("", "\n(Yamada)"), paste0))))
mk <- mk[order(mk$block), ]
blk_cols <- setNames(rep(lineage_pal[stages], each = 2), levels(mk$block))
side_by_side(mk$gene, droplevels(mk$block), blk_cols[levels(droplevels(mk$block))],
             paste0("Marker genes, Exp 114 vs Yamada et al. 2021\n",
                    "z-score within each dataset; \"(Yamada)\" = genes the paper names"),
             file.path(outdir, "4_marker_genes_Exp114_vs_Yamada"))

# HOX genes, paralog 1 -> 13, A -> D within each
hox <- data.frame(gene = grep("^HOX[ABCD][0-9]+$", genes, value = TRUE))
hox$paralog <- as.integer(substring(hox$gene, 5)); hox$cluster <- substr(hox$gene, 4, 4)
hox <- hox[order(hox$paralog, hox$cluster), ]
pg <- factor(hox$paralog, levels = sort(unique(hox$paralog)))
side_by_side(hox$gene, pg, NULL,
             "HOX genes, Exp 114 vs Yamada et al. 2021\nparalog 1 → 13; z-score within each dataset",
             file.path(outdir, "5_HOX_genes_Exp114_vs_Yamada"))

# ---- (6) per stage: Exp 114 vs Yamada directly (DESeq2 ~dataset on the raw counts of that stage) ----
# Label: the 10 protein-coding genes most higher in each experiment (padj < 0.05, largest shrunken log2FC).
# Many differences will be technical (cell line, total RNA vs Exp 114 library, hg19 vs GRCh38), not biological.
raw_our <- as.matrix(cnt[match(genes, cnt$gene_name), ss$sample_name]); rownames(raw_our) <- genes
biotype <- setNames(cnt$gene_biotype, cnt$gene_name)
vol <- do.call(rbind, lapply(stages, function(st) {
  s_our <- ss$sample_name[ss$group == st]; s_ya <- ya_ss$sample[ya_ss$stage == st]
  m <- cbind(raw_our[, s_our], ya_m[genes, s_ya])
  cd <- data.frame(row.names = colnames(m),
                   dataset = factor(rep(c("Exp114", "Yamada"), c(length(s_our), length(s_ya))), levels = c("Yamada", "Exp114")))
  d <- DESeqDataSetFromMatrix(m, cd, ~ dataset)
  d <- d[rowSums(counts(d) >= 10) >= 2, ]
  d <- DESeq(d, quiet = TRUE)
  r <- lfcShrink(d, coef = "dataset_Exp114_vs_Yamada", type = "apeglm", quiet = TRUE)
  data.frame(stage = st, gene = rownames(r), biotype = biotype[rownames(r)], baseMean = r$baseMean,
             log2FC = r$log2FoldChange, padj = ifelse(is.na(r$padj), 1, r$padj))
}))
vol$stage <- factor(vol$stage, levels = stages, labels = paste0(stages, " (day ", c(0, 2, 4), ")"))
vol$DE <- ifelse(vol$padj < max_padj & vol$log2FC > min_lfc, "higher in Exp 114",
          ifelse(vol$padj < max_padj & vol$log2FC < -min_lfc, "higher in Yamada", "ns"))
vol$nlp <- pmin(-log10(pmax(vol$padj, 1e-300)), 300)
# genes that differ in the same direction at all three stages = a constant difference between the experiments
# (cell line, library type, annotation); the stage-specific differences are the ones of interest
every <- tapply(vol$DE, vol$gene, function(x) length(x) == 3 && x[1] != "ns" && all(x == x[1]))
# also technical: 0 reads in every sample of one experiment. In Exp 114 these are mostly genes lying inside an unnamed
# Ensembl 114 readthrough gene (reads overlap two genes -> discarded by featureCounts) or X/Y pseudoautosomal genes
# (reads map to both chrX and chrY -> multimappers, not counted)
zero_any <- genes[rowMeans(raw_our) < 0.5 | rowMeans(ya_m[genes, ]) < 0.5]   # ~0 reads in every sample
vol$every_stage <- vol$gene %in% c(names(every)[every], zero_any)
vol$class <- ifelse(vol$DE == "ns", "ns", ifelse(vol$every_stage, "technical (same at every stage, or ~0 reads in one experiment)", vol$DE))
top_vol <- do.call(rbind, lapply(split(vol, vol$stage), function(x) {
  x <- x[x$biotype %in% "protein_coding" & !x$every_stage, ]
  up <- x[x$DE == "higher in Exp 114", ]; dn <- x[x$DE == "higher in Yamada", ]
  rbind(head(up[order(-up$log2FC), ], 10), head(dn[order(dn$log2FC), ], 10))
}))
n_vol <- data.frame(stage = levels(vol$stage),
                    up = sapply(levels(vol$stage), function(s) sum(vol$stage == s & vol$DE == "higher in Exp 114")),
                    dn = sapply(levels(vol$stage), function(s) sum(vol$stage == s & vol$DE == "higher in Yamada")))
n_vol$stage <- factor(n_vol$stage, levels = levels(vol$stage))
p6 <- ggplot(vol, aes(log2FC, nlp)) +
  geom_point(data = vol[vol$DE == "ns", ], colour = "grey82", size = 0.5) +
  geom_point(data = vol[vol$class != "ns", ], aes(colour = class), size = 0.7, alpha = 0.7) +
  geom_point(data = top_vol, shape = 21, size = 1.8, colour = "black", stroke = 0.4) +
  geom_text_repel(data = top_vol, aes(label = gene), size = 2.6, fontface = "italic", max.overlaps = 60,
                  min.segment.length = 0, segment.colour = "grey40", segment.size = 0.3) +
  geom_vline(xintercept = c(-min_lfc, min_lfc), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = -log10(max_padj), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_text(data = n_vol, aes(x = Inf, y = Inf, label = paste(up, "higher in Exp 114")), hjust = 1.05, vjust = 1.5,
            size = 3, colour = "#C2402B", inherit.aes = FALSE) +
  geom_text(data = n_vol, aes(x = -Inf, y = Inf, label = paste(dn, "higher in Yamada")), hjust = -0.05, vjust = 1.5,
            size = 3, colour = "#3C5488", inherit.aes = FALSE) +
  facet_wrap(~ stage, nrow = 1) +
  scale_colour_manual(values = c("higher in Exp 114" = "#C2402B", "higher in Yamada" = "#3C5488",
                                 "technical (same at every stage, or ~0 reads in one experiment)" = "#C9C2B6"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = "log2 fold change, Exp 114 vs Yamada (apeglm-shrunken)", y = "-log10 adjusted p-value",
       title = "Same stage, different experiment: Exp 114 (4 replicates) vs Yamada et al. 2021 (2 replicates)",
       subtitle = paste0("DESeq2 ~dataset per stage; DE = padj < ", max_padj, ", |log2FC| > ", min_lfc,
                         ". Beige = differs the same way at all three stages (constant difference between the experiments),\n",
                         "or ~0 reads in every sample of one experiment (counting artefact). ",
                         "Labelled: the 10 protein-coding genes most higher in each experiment among the stage-specific differences.")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom")
ggsave(file.path(outdir, "6_volcano_Exp114_vs_Yamada_per_stage.png"), p6, width = 15, height = 6.5, dpi = 150)
ggsave(file.path(outdir, "6_volcano_Exp114_vs_Yamada_per_stage.pdf"), p6, width = 15, height = 6.5)
vol_x <- vol[vol$DE != "ns", c("stage", "gene", "biotype", "baseMean", "log2FC", "padj", "DE", "every_stage")]
vol_x$every_stage <- ifelse(vol_x$every_stage, "yes", "")
names(vol_x)[names(vol_x) == "every_stage"] <- "technical"
cat("\nExp 114 vs Yamada per stage, labelled genes:\n"); print(top_vol[, c("stage", "gene", "log2FC", "DE")], row.names = FALSE)
cat("genes DE the same way at every stage:", sum(every), "\n")
vol_x <- vol_x[order(vol_x$stage, -vol_x$log2FC), ]
vol_x$baseMean <- round(vol_x$baseMean, 1); vol_x$log2FC <- round(vol_x$log2FC, 2); vol_x$padj <- signif(vol_x$padj, 3)
vol_x$top10 <- ifelse(paste(vol_x$stage, vol_x$gene) %in% paste(top_vol$stage, top_vol$gene), "labelled", "")

# ---- Excel ----
wide <- function(g) {
  d <- data.frame(gene = g)
  for (k in names(contrasts)) {
    x <- de[de$contrast == k, ][match(g, de$gene[de$contrast == k]), ]
    d[[paste0(k, ": log2FC Yamada")]] <- round(x$log2FC_Yamada, 2)
    d[[paste0(k, ": log2FC Exp 114")]] <- round(x$log2FC_Exp114, 2)
    d[[paste0(k, ": agreement")]] <- as.character(x$agreement)
  }
  data.frame(d, setNames(as.data.frame(round(gm_ya[g, ], 1)), paste("Yamada", stages)),
             setNames(as.data.frame(round(gm_our[g, stages], 1)), paste("Exp 114", stages)), check.names = FALSE)
}
mk_x  <- data.frame(lineage = mk$group, source = mk$source, wide(mk$gene), check.names = FALSE)
hox_x <- wide(hox$gene)
all_x <- wide(genes[expr_both])
cr_x  <- data.frame(Yamada_stage = stages, round(cor(cg_ya, cg_our), 3), check.names = FALSE)

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
ag_fill <- c("same direction, DE in both" = "#CDE8DF", "opposite direction" = "#F4CFC6",
             "DE in Yamada only" = "#DDE2EF", "DE in Exp 114 only" = "#F6E3BF")
add_sheet <- function(name, x, widths = NULL) {
  addWorksheet(wb, name)
  writeData(wb, name, x, headerStyle = hdr)
  freezePane(wb, name, firstRow = TRUE)
  addFilter(wb, name, rows = 1, cols = 1:ncol(x))
  setColWidths(wb, name, cols = 1:ncol(x), widths = if (is.null(widths)) 12 else widths)
  for (j in grep("agreement", names(x))) for (k in names(ag_fill)) {
    r <- which(x[[j]] == k) + 1
    if (length(r)) addStyle(wb, name, createStyle(fgFill = ag_fill[[k]]), rows = r, cols = j)
  }
}
add_sheet("Summary_log2FC", de_stats, 14)
add_sheet("Stage_correlation", cr_x, 13)
add_sheet("Marker_genes", mk_x)
add_sheet("HOX_genes", hox_x)
add_sheet("All_genes", all_x)
add_sheet("Exp114_vs_Yamada_per_stage", vol_x, c(14, 14, 16, 10, 9, 10, 18, 11, 9))
add_sheet("Gene_matching", map, c(20, 20, 30))
add_sheet("Yamada_samples", ya_ss, c(14, 18, 12, 8, 6, 9))
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Exp 114 (hPSC, day 2 LPM, day 4 LBM) compared with Yamada D et al. (2021) Induction and expansion of human PRRX1+",
  "  limb-bud-like mesenchymal cells from pluripotent stem cells. Nat Biomed Eng 5:926-940. doi:10.1038/s41551-021-00778-x",
  "  GEO GSE165620: hiPSC 414C2 PRRX1-tdTomato; day 0 / day 2 LPM / day 4 LBM, 2 replicates each (GSM5047023-28).",
  "  Their LBM step (day 2-4): CDM2 + A-83-01, LDN-193189, CHIR99021, vismodegib. Total RNA (KAPA RiboErase),",
  "  HiSeq 2500, HISAT2 to hg19, featureCounts. Only the GEO raw-count table is used here (their RUVSeq step is not repeated).",
  "Genes matched by symbol (Ensembl 114 gene names); old hg19 symbols renamed through org.Hs.eg.db aliases (Gene_matching).",
  "Each dataset normalized on its own (DESeq2 size factors; Exp 114 = the 40-sample model of step 7).",
  "Absolute levels are not comparable (different cell line, library type, genome build), so patterns are compared within",
  "  each dataset: log2 fold changes between stages (DESeq2, apeglm), z-scores across stages, centring on the stage mean.",
  "Summary_log2FC: per contrast, genes expressed in both (mean normalized count >= 10 in at least one stage of each dataset);",
  "  r = Pearson correlation of log2FC; DE = padj < 0.05 and |log2FC| > 1. Yamada has only 2 replicates, so fewer DE calls.",
  "Stage_correlation: Pearson r between each Yamada stage profile and each Exp 114 group profile (group mean log2,",
  "  centred on the mean of hPSC/LPM/LBM within each dataset; 1000 genes that change most between stages in both).",
  "Marker_genes / HOX_genes / All_genes: log2FC in each dataset, agreement, and mean normalized count per stage",
  "  (counts are on different scales in the two datasets: compare rows within a dataset, not across).",
  "Exp114_vs_Yamada_per_stage: the two experiments compared directly at each stage (DESeq2 ~dataset on raw counts of",
  "  that stage, apeglm log2FC; positive = higher in Exp 114). All DE genes. technical = 'yes': differs the same way at",
  "  all three stages (constant difference: cell line, library type, annotation) or has 0 reads in every sample of one",
  "  experiment. In Exp 114 the latter are genes lying inside an unnamed Ensembl 114 readthrough gene (e.g. EEF1G, TOMM6,",
  "  PTP4A1: reads overlap two genes and featureCounts discards them) and X/Y pseudoautosomal genes (SLC25A6, CD99, ASMTL:",
  "  reads map to chrX and chrY and multimappers are not counted).",
  "  'labelled' = the 10 protein-coding stage-specific genes most higher in each experiment, marked in figure 6.",
  "Caveat: POU5F1 is very low in every Yamada sample (~50 raw reads in hiPSC), probably a mapping artefact (in hg19 the",
  "  gene also sits on alternative chr6 haplotypes, so its reads become multimappers), not a biological difference.",
  "Figures: 1_PCA, 2_correlation, 3_log2FC scatter, 4_marker_genes, 5_HOX_genes, 6_volcano per stage in 10_Yamada_comparison/.")), headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 130)
saveWorkbook(wb, file.path(outdir, "Yamada_comparison.xlsx"), overwrite = TRUE)
write.table(map, file.path(outdir, "gene_matching_Yamada_to_Ens114.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
