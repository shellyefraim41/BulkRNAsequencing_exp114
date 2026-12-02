# Step 9: HOX genes across all 10 groups.
#   (1) all 39 HOX genes, ordered by paralog group 1 -> 13 (anterior/early -> posterior/late), A -> D within each
#   (2) only HOX genes that differ between groups, grouped by the group in which they peak
#       (hPSC, LPM, LPM+RA, LPM+RAA, LBM, ...), ordered by paralog, then cluster, inside each block
# Values: VST expression, z-scored per gene across all 40 samples. Genes that are not expressed
# are drawn grey (their z-scores would only show noise).
# Gene status (hox_gene_status.tsv):
#   not expressed  = < 10 normalized reads on average in every group, or too few reads to be tested
#                    (filtered out of the DESeq2 model: < 10 reads in < 4 samples)
#   differs        = LRT padj < 0.05 (07_differential_expression, ~group vs ~1) and >= 2-fold between
#                    the highest and lowest group mean
#   no difference  = expressed but fails the above; "expressed in all groups" if every group mean >= 10 reads
# no_raa = TRUE (set by 03_hox_heatmaps_without_RAA.R): the three +RAA groups are left out; z-scores over the
#   remaining 28 samples, LRT refitted on those 7 groups only; outputs in 09_Hox_genes/without_RAA/.
suppressPackageStartupMessages({ library(DESeq2) })

if (!exists("no_raa")) no_raa <- FALSE
proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- if (no_raa) file.path(proj, "09_Hox_genes/without_RAA") else file.path(proj, "09_Hox_genes")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, save_heatmap
if (no_raa) group_levels <- group_levels[!grepl("\\+RAA$", group_levels)]
ttl_note <- if (no_raa) " (without +RAA groups)" else ""

ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
ss  <- ss[ss$group %in% group_levels, ]
ss  <- ss[order(factor(ss$group, levels = group_levels), ss$replicate), ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
lrt <- read.delim(file.path(proj, "07_differential_expression/lrt_any_group_difference.tsv"))
sf  <- read.delim(file.path(proj, "06_QC_post_alignment/size_factors.tsv"))

hox <- cnt[grepl("^HOX[ABCD][0-9]+$", cnt$gene_name), c("GeneID", "gene_name")]
hox$cluster <- substr(hox$gene_name, 4, 4)
hox$paralog <- as.integer(substring(hox$gene_name, 5))
hox <- hox[order(hox$paralog, hox$cluster), ]

# expression: VST of all detected genes (so even barely expressed HOX genes get a value)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-") & rowSums(m) > 0, ]
dds <- DESeqDataSetFromMatrix(m, data.frame(row.names = ss$sample_name, g = factor(ss$group)), ~ 1)
sizeFactors(dds) <- sf$size_factor[match(ss$sample_name, sf$sample)]   # same normalization as the rest
vs <- assay(vst(dds, blind = TRUE))
if (no_raa) {   # "differs" must not depend on the +RAA groups: LRT (~group vs ~1) on the remaining samples only
  keep <- rowSums(m >= 10) >= 4                                   # same filter as the 40-sample model
  d2 <- DESeqDataSetFromMatrix(m[keep, ], data.frame(row.names = ss$sample_name, group = factor(make.names(ss$group))), ~ group)
  sizeFactors(d2) <- sizeFactors(dds)
  r2 <- results(DESeq(d2, test = "LRT", reduced = ~ 1, quiet = TRUE))
  lrt <- data.frame(GeneID = rownames(r2), padj = r2$padj)
}

nc <- matrix(0, nrow(hox), nrow(ss), dimnames = list(hox$gene_name, ss$sample_name))
ok <- hox$GeneID %in% rownames(m)
nc[ok, ] <- counts(dds, normalized = TRUE)[hox$GeneID[ok], ]
gmean <- sapply(group_levels, function(g) rowMeans(nc[, ss$group == g, drop = FALSE]))
lg <- log2(gmean + 1)

hox$max_group_mean <- round(apply(gmean, 1, max), 1)
hox$min_group_mean <- round(apply(gmean, 1, min), 1)
hox$log2_range <- round(apply(lg, 1, max) - apply(lg, 1, min), 2)
hox$peak_group <- group_levels[apply(gmean, 1, which.max)]
hox$LRT_padj <- lrt$padj[match(hox$GeneID, lrt$GeneID)]
hox$status <- ifelse(hox$max_group_mean < 10 | is.na(hox$LRT_padj), "not expressed",
              ifelse(!is.na(hox$LRT_padj) & hox$LRT_padj < 0.05 & hox$log2_range >= 1, "differs",
              ifelse(hox$min_group_mean >= 10, "no difference (expressed in all groups)", "no difference")))
write.table(data.frame(hox, round(gmean, 1), check.names = FALSE), file.path(outdir, "hox_gene_status.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(hox[, -1], row.names = FALSE)

col_grp <- factor(ss$group, levels = group_levels)
z_all <- t(scale(t(vs[intersect(hox$GeneID, rownames(vs)), ss$sample_name])))
z <- matrix(NA_real_, nrow(hox), nrow(ss), dimnames = list(hox$gene_name, ss$sample_name))
z[ok, ] <- z_all[hox$GeneID[ok], ]
z[hox$status == "not expressed", ] <- NA

# split_cols: colour of the bar on the left for each row block (NULL = no bar)
# grp_order / col_titles: order and titles of the column (group) blocks
hox_heatmap <- function(rows, row_split, row_title, split_cols, title, base,
                        grp_order = group_levels, col_titles = group_title(grp_order)) {
  zz <- z[rows, , drop = FALSE]
  title <- sub("(\n|$)", paste0(ttl_note, "\\1"), title)   # "(without +RAA groups)" at the end of the first line
  left <- if (is.null(split_cols)) NULL else
    rowAnnotation(block = row_split, col = list(block = split_cols), show_legend = FALSE,
                  show_annotation_name = FALSE, simple_anno_size = unit(3, "mm"))
  bar <- log2(hox$max_group_mean[match(rows, hox$gene_name)] + 1)
  right <- rowAnnotation(
    gene = anno_text(rows, gp = gpar(fontsize = 8.5, fontface = "italic",
                                     col = ifelse(hox$status[match(rows, hox$gene_name)] == "not expressed",
                                                  "grey60", "grey10")),
                     location = 0, just = "left"),
    expr = anno_barplot(bar, width = unit(18, "mm"), border = FALSE, bar_width = 0.75,
                        gp = gpar(fill = "#8491B4", col = NA),
                        axis_param = list(gp = gpar(fontsize = 7), at = c(0, 5, 10), side = "bottom")),
    annotation_label = list(gene = "", expr = "highest group mean\nlog2(norm. count+1)"),
    annotation_name_gp = gpar(fontsize = 7.5), annotation_name_side = "top", annotation_name_rot = 0,
    gap = unit(1.5, "mm"))
  ht <- Heatmap(zz, name = "z-score (VST)", col = z_fun, na_col = "#E4E2DE",
                left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = factor(col_grp, levels = grp_order),
                column_gap = unit(1.2, "mm"),
                column_title = col_titles, column_title_gp = gpar(fontsize = 7.5),
                show_column_names = FALSE,
                cluster_rows = FALSE, row_split = row_split, row_gap = unit(1.5, "mm"),
                row_title = row_title, row_title_rot = 0,
                row_title_gp = gpar(fontsize = 9, fontface = "bold", col = "grey20"),
                show_row_names = FALSE,
                width = unit(ncol(zz) * 5.2, "mm"), height = unit(nrow(zz) * 4.2, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.5),
                heatmap_legend_param = z_legend_param)
  na_lgd <- Legend(labels = "not expressed (too few reads to test)", title = "",
                   legend_gp = gpar(fill = "#E4E2DE"), labels_gp = gpar(fontsize = 9))
  save_heatmap(ht, base, title, extra_legends = if (anyNA(zz)) list(na_lgd) else list())
}

# (1) all HOX genes by paralog group (1 -> 13), A -> D within each
pg <- factor(hox$paralog, levels = sort(unique(hox$paralog)))
hox_heatmap(hox$gene_name, pg, paste("Paralog", levels(pg)), NULL,
            "All HOX genes by paralog group (1 → 13, early → late), HOXA → HOXD within each", file.path(outdir, "1_hox_all_by_paralog"))

# (1b) same, with the groups ordered from anterior (early HOX) to posterior (late HOX) expression, hPSC first.
# HOX position of a group = mean paralog number of the expressed HOX genes, each gene weighted by its
# expression in that group relative to its own highest group (so every gene counts equally).
ex <- hox$status != "not expressed"
rel <- gmean[ex, ] / apply(gmean[ex, ], 1, max)
hox_pos <- colSums(rel * hox$paralog[ex]) / colSums(rel)
ap_order <- c("hPSC", names(sort(hox_pos[names(hox_pos) != "hPSC"])))
write.table(data.frame(group = ap_order, day = group_day[ap_order], mean_HOX_paralog = round(hox_pos[ap_order], 2)),
            file.path(outdir, "group_order_by_HOX_paralog.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\ngroup order by mean HOX paralog:\n"); print(round(hox_pos[ap_order], 2))
hox_heatmap(hox$gene_name, pg, paste("Paralog", levels(pg)), NULL,
            paste0("All HOX genes by paralog group; groups ordered from anterior (early HOX) to posterior (late HOX)\n",
                   "group position = mean paralog of its HOX expression (each gene scaled to its highest group); hPSC (HOX off) first"),
            file.path(outdir, "1b_hox_all_by_paralog_groups_anterior_to_posterior"),
            grp_order = ap_order,
            col_titles = paste0(group_title(ap_order), "\n",
                                ifelse(ap_order == "hPSC", "HOX off", sprintf("paralog %.1f", hox_pos[ap_order]))))

# (2) HOX genes that differ between groups, by peak group
d <- hox[hox$status == "differs", ]
d$peak_group <- factor(d$peak_group, levels = group_levels)
d <- d[order(d$peak_group, d$paralog, d$cluster), ]
pk <- droplevels(d$peak_group)
hox_heatmap(d$gene_name, pk, paste0("high in\n", levels(pk)), group_pal[levels(pk)],
            "HOX genes that differ between groups, grouped by the group where they peak",
            file.path(outdir, "2_hox_differing_by_peak_group"))

# (2b) same, with groups (columns) and peak-group blocks (rows) in the anterior -> posterior order of (1b)
d$peak_group <- factor(as.character(d$peak_group), levels = ap_order)
d <- d[order(d$peak_group, d$paralog, d$cluster), ]
pk <- droplevels(d$peak_group)
hox_heatmap(d$gene_name, pk, paste0("high in\n", levels(pk)), group_pal[levels(pk)],
            paste0("HOX genes that differ between groups, grouped by the group where they peak\n",
                   "groups ordered from anterior (early HOX) to posterior (late HOX), as in 1b; hPSC (HOX off) first"),
            file.path(outdir, "2b_hox_differing_by_peak_group_anterior_to_posterior"),
            grp_order = ap_order,
            col_titles = paste0(group_title(ap_order), "\n",
                                ifelse(ap_order == "hPSC", "HOX off", sprintf("paralog %.1f", hox_pos[ap_order]))))

cat("\nstatus counts:\n"); print(table(hox$status))
cat("\nexpressed but no difference between groups:\n")
print(hox[startsWith(hox$status, "no difference"), c("gene_name", "min_group_mean", "max_group_mean", "log2_range", "LRT_padj")],
      row.names = FALSE)
