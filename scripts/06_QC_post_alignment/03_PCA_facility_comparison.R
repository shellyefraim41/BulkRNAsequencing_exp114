# Step 6c: why does the sequencing facility's PCA look different from ours?
# Ours (01_sample_QC_DESeq2.R): VST, top 500 most variable genes (DESeq2 plotPCA default).
# Here: the same samples with ALL expressed genes (VST), and with plain log2(normalized count + 1) on all
# genes (no variance stabilisation), to compare % variance and coordinate range with the facility plot
# (PC1 29.4%, PC2 19.8%, PC1 from about -160 to +100). The log2(norm + 1) version reproduces it most closely.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "06_QC_post_alignment/PCA_facility_comparison")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # group_levels, group_pal

vsd <- readRDS(file.path(proj, "06_QC_post_alignment/vsd_H78XMW.rds"))
grp <- factor(as.character(colData(vsd)$group), levels = group_levels)

dds <- readRDS(file.path(proj, "06_QC_post_alignment/dds_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
raw <- as.matrix(cnt[!startsWith(cnt$GeneID, "ERCC-"), colnames(dds)])
lognorm <- log2(t(t(raw) / sizeFactors(dds)) + 1)
lognorm <- lognorm[matrixStats::rowVars(lognorm) > 0, ]

pca_of <- function(v, ntop, label) {
  v <- v[order(-matrixStats::rowVars(v))[seq_len(min(ntop, nrow(v)))], ]
  p <- prcomp(t(v))
  pv <- 100 * p$sdev^2 / sum(p$sdev^2)
  data.frame(PC1 = p$x[, 1], PC2 = p$x[, 2], group = grp, set = label,
             pv1 = round(pv[1], 1), pv2 = round(pv[2], 1), n_genes = nrow(v))
}
d <- rbind(pca_of(assay(vsd), 500, "VST, top 500 variable genes (our QC PCA)"),
           pca_of(assay(vsd), Inf, "VST, all expressed genes"),
           pca_of(lognorm, Inf, "log2(normalized count + 1), all detected genes (closest to the facility plot)"))
summ <- unique(d[, c("set", "n_genes", "pv1", "pv2")])
summ$PC1_range <- tapply(d$PC1, d$set, function(x) paste(round(range(x)), collapse = " to "))[summ$set]
summ$PC2_range <- tapply(d$PC2, d$set, function(x) paste(round(range(x)), collapse = " to "))[summ$set]
print(summ, row.names = FALSE)
write.table(summ, file.path(outdir, "PCA_variance_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

d$set <- factor(paste0(d$set, "\n", d$n_genes, " genes; PC1 ", d$pv1, "%, PC2 ", d$pv2, "%"))
d$set <- factor(d$set, levels = unique(d$set))
p <- ggplot(d, aes(PC1, PC2, fill = group)) +
  geom_point(shape = 21, size = 3.5, colour = "grey25", stroke = 0.3) +
  facet_wrap(~ set, ncol = 1, scales = "free") +
  scale_fill_manual(values = group_pal, name = "Group") +
  labs(title = "Same samples, three ways of preparing the data for PCA") +
  theme_bw() + theme(strip.text = element_text(size = 10), strip.background = element_rect(fill = "#EDEAE4"))
ggsave(file.path(outdir, "PCA_top500_vs_all_genes.png"), p, width = 12, height = 13, dpi = 150)
ggsave(file.path(outdir, "PCA_top500_vs_all_genes.pdf"), p, width = 12, height = 13)

# where each group sits in the log2(norm + 1) PCA (to match against the facility plot)
a <- d[grepl("^log2", d$set), ]
print(round(aggregate(cbind(PC1, PC2) ~ group, a, mean)[, -1], 0) |> cbind(group = levels(droplevels(a$group))))
