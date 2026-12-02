# Step 6, PCA without the +RAA samples (user, 2026-12-02): 7 groups x 4 replicates = 28 samples.
# VST is recomputed on these samples only, so the RAA groups do not influence the gene selection or the axes.
#   A) all 7 groups (hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm)
#   B) the 6 mesoderm groups only (hPSC left out, because hPSC vs mesoderm takes most of PC1 in A)
# Run through scripts/new_names/run_new_names.R (new group names, output in new_names_06-13/).
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "06_QC_post_alignment/PCA_without_RAA")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # group_levels, group_pal

ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-"), ]
ss <- ss[!grepl("RAA", ss$group), ]

run_pca <- function(groups, tag, title) {
  s <- ss[ss$group %in% groups, ]
  cd <- data.frame(row.names = s$sample_name, group = factor(s$group, levels = intersect(group_levels, groups)))
  dds <- DESeqDataSetFromMatrix(m[, s$sample_name], cd, design = ~ group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  vsd <- vst(dds, blind = TRUE)
  x   <- assay(vsd); x <- x[head(order(-apply(x, 1, var)), 500), ]
  p   <- prcomp(t(x))
  pv  <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  d   <- data.frame(sample = rownames(p$x), group = cd[rownames(p$x), "group"], p$x[, 1:4])
  write.table(d, file.path(outdir, paste0("PCA_", tag, "_coordinates.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(PC = paste0("PC", 1:10), percent_variance = pv[1:10]),
              file.path(outdir, paste0("PCA_", tag, "_variance.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  for (pcs in list(c(1, 2), c(2, 3))) {
    a <- paste0("PC", pcs[1]); b <- paste0("PC", pcs[2])
    g <- ggplot(d, aes(.data[[a]], .data[[b]], fill = group)) +
      geom_point(shape = 21, size = 4, colour = "grey25", stroke = 0.3) +
      scale_fill_manual(values = group_pal, name = "Group") +
      labs(x = paste0(a, " (", pv[pcs[1]], "%)"), y = paste0(b, " (", pv[pcs[2]], "%)"),
           title = title, subtitle = paste0(nrow(s), " samples, top 500 variable genes (VST)")) +
      theme_bw()
    f <- file.path(outdir, paste0("PCA_", tag, "_", a, "_", b))
    ggsave(paste0(f, ".pdf"), g, width = 12, height = 5.5)
    ggsave(paste0(f, ".png"), g, width = 12, height = 5.5, dpi = 150)
  }
  cat(tag, ": ", nrow(s), " samples, ", nrow(dds), " genes; PC1-4 % = ", paste(pv[1:4], collapse = ", "), "\n", sep = "")
}

grp <- intersect(group_levels, unique(ss$group))
run_pca(grp, "1_all_groups", "PCA without +RAA samples")
run_pca(setdiff(grp, "hPSC"), "2_mesoderm_groups", "PCA without +RAA samples and without hPSC")
