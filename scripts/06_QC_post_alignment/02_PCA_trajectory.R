# Step 6b: trajectory PCA. Points = samples (filled by group), arrows = group centroid -> centroid,
# coloured by branch (hPSC -> day 2, untreated, +RA, +RAA).
#   Plot 1: all 40 samples (same PCA as 01_sample_QC_DESeq2.R, top 500 variable genes).
#   Plot 2: classical route only (hPSC -> LPM -> LBM / Cardiac); PCA recomputed on these 16 samples.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(ggrepel) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "06_QC_post_alignment/PCA_trajectory")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
vsd <- readRDS(file.path(proj, "06_QC_post_alignment/vsd_H78XMW.rds"))

source(file.path(proj, "scripts/common/palette.R"))   # group_pal, branch_pal

edges_all <- data.frame(
  from   = c("hPSC", "hPSC", "hPSC", "LPM", "LPM", "LPM+RA", "LPM+RA", "LPM+RAA", "LPM+RAA"),
  to     = c("LPM", "LPM+RA", "LPM+RAA", "LBM", "Cardiac", "LBM+RA", "Gut Mesoderm", "LBM+RAA", "Cardiac+RAA"),
  branch = c(rep("hPSC \u2192 day 2", 3), "Untreated", "Untreated", "+RA", "+RA", "+RAA", "+RAA"))
edges_classic <- edges_all[edges_all$to %in% c("LPM", "LBM", "Cardiac"), ]

trajectory_pca <- function(v, edges, title, file, ntop = 500) {
  pc <- plotPCA(v, intgroup = "group", ntop = ntop, returnData = TRUE)
  pv <- round(100 * attr(pc, "percentVar"))
  pc$group <- factor(as.character(pc$group), levels = intersect(names(group_pal), unique(as.character(pc$group))))
  cen <- aggregate(cbind(PC1, PC2) ~ group, data = pc, FUN = mean)
  e <- merge(merge(edges, setNames(cen, c("from", "x", "y"))), setNames(cen, c("to", "xend", "yend")))
  e$branch <- factor(e$branch, levels = names(branch_pal))
  # stop arrows a little short of the centroids so heads don't sit on top of the points
  shrink <- 0.06
  dx <- e$xend - e$x; dy <- e$yend - e$y
  e$x <- e$x + shrink * dx; e$y <- e$y + shrink * dy
  e$xend <- e$xend - shrink * dx; e$yend <- e$yend - shrink * dy

  p <- ggplot() +
    geom_segment(data = e, aes(x, y, xend = xend, yend = yend, colour = branch),
                 linewidth = 1.1, arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
    geom_point(data = pc, aes(PC1, PC2, fill = group), shape = 21, size = 3.5, colour = "grey20", stroke = 0.4) +
    geom_label_repel(data = cen, aes(PC1, PC2, label = group), size = 3.2, label.size = 0.15,
                     box.padding = 0.8, min.segment.length = 0, seed = 1, fill = alpha("white", 0.85)) +
    scale_fill_manual(values = group_pal, name = "Group") +
    scale_colour_manual(values = branch_pal[levels(droplevels(e$branch))], name = "Trajectory") +
    labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"), title = title,
         subtitle = paste0("VST, top ", ntop, " variable genes; arrows connect group centroids")) +
    theme_bw() + theme(legend.key.width = unit(1, "cm"))
  ggsave(paste0(file, ".pdf"), p, width = 12, height = 5.5, device = cairo_pdf)
  ggsave(paste0(file, ".png"), p, width = 12, height = 5.5, dpi = 150)
  write.table(pc[, c("name", "group", "PC1", "PC2")], paste0(file, "_coordinates.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

trajectory_pca(vsd, edges_all, "Differentiation trajectories: untreated, +RA and +RAA",
               file.path(outdir, "PCA_trajectory_all_groups"))

classic <- c("hPSC", "LPM", "LBM", "Cardiac")
v2 <- vsd[, vsd$group %in% classic]
v2$group <- droplevels(v2$group)
trajectory_pca(v2, edges_classic, "Classical differentiation: hPSC \u2192 LPM \u2192 LBM / Cardiac",
               file.path(outdir, "PCA_trajectory_classical"))
