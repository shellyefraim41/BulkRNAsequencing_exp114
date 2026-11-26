# Step 6: sample-level QC on the gene counts (DESeq2 VST): PCA, sample distances, marker genes.
# Goal: check that replicates cluster and that sample labels match known lineage markers
# before any differential expression.
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(pheatmap); library(RColorBrewer)
})

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "06_QC_post_alignment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # group_levels, group_pal, seq_cols

ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
genes <- cnt[, 1:4]; rownames(genes) <- genes$GeneID
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- genes$GeneID
m <- m[!startsWith(rownames(m), "ERCC-"), ]  # spike-ins kept out of the endogenous analysis

coldata <- data.frame(row.names = ss$sample_name,
                      group = factor(ss$group, levels = group_levels),
                      day = factor(ss$day), lineage = ss$lineage, treatment = ss$treatment,
                      replicate = factor(ss$replicate))

dds <- DESeqDataSetFromMatrix(m, coldata, design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]   # expressed in at least one group's worth of samples
cat("genes kept:", nrow(dds), "\n")
dds <- estimateSizeFactors(dds)
vsd <- vst(dds, blind = TRUE)
saveRDS(dds, file.path(outdir, "dds_H78XMW.rds")); saveRDS(vsd, file.path(outdir, "vsd_H78XMW.rds"))
write.table(data.frame(sample = colnames(dds), size_factor = round(sizeFactors(dds), 3)),
            file.path(outdir, "size_factors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# PCA
pc <- plotPCA(vsd, intgroup = "group", ntop = 500, returnData = TRUE)
pc$replicate <- coldata[pc$name, "replicate"]
pv <- round(100 * attr(pc, "percentVar"))
p <- ggplot(pc, aes(PC1, PC2, fill = group)) +
  geom_point(shape = 21, size = 4, colour = "grey25", stroke = 0.3) +
  scale_fill_manual(values = group_pal, name = "Group") +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       title = "PCA, top 500 variable genes (VST)") +
  theme_bw()
ggsave(file.path(outdir, "PCA_PC1_PC2.pdf"), p, width = 12, height = 5.5)
ggsave(file.path(outdir, "PCA_PC1_PC2.png"), p, width = 12, height = 5.5, dpi = 150)
write.table(pc, file.path(outdir, "PCA_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Sample-to-sample distances
d <- as.matrix(dist(t(assay(vsd))))
ann <- data.frame(group = coldata$group, row.names = rownames(coldata))
lab <- paste0(coldata$group, " R", coldata$replicate)   # e.g. "Gut Mesoderm R1" instead of H78XMW_29_Cardiac_+_RA_R1
pheatmap(d, clustering_distance_rows = as.dist(d), clustering_distance_cols = as.dist(d),
         annotation_col = ann, annotation_row = ann, annotation_colors = list(group = group_pal),
         labels_row = lab, labels_col = lab,
         col = colorRampPalette(rev(seq_cols))(255), fontsize = 7,
         filename = file.path(outdir, "sample_distance_heatmap.pdf"), width = 11, height = 10)
pheatmap(d, clustering_distance_rows = as.dist(d), clustering_distance_cols = as.dist(d),
         annotation_col = ann, annotation_row = ann, annotation_colors = list(group = group_pal),
         labels_row = lab, labels_col = lab,
         col = colorRampPalette(rev(seq_cols))(255), fontsize = 7,
         filename = file.path(outdir, "sample_distance_heatmap.png"), width = 11, height = 10)

# For each sample: its nearest neighbour and whether that neighbour is in the same group
diag(d) <- Inf
nn <- data.frame(sample = rownames(d), group = coldata$group,
                 nearest = colnames(d)[apply(d, 1, which.min)])
nn$nearest_group <- coldata[nn$nearest, "group"]
nn$same_group <- nn$group == nn$nearest_group
write.table(nn, file.path(outdir, "nearest_neighbour_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("samples whose nearest neighbour is in another group:\n"); print(nn[!nn$same_group, ], row.names = FALSE)

# Marker genes (normalized counts, log2)
markers <- c("POU5F1", "NANOG", "SOX2",                       # pluripotency
             "HAND1", "FOXF1", "BMP4", "KDR",                 # lateral plate mesoderm
             "PRRX1", "TBX5", "TBX4", "PITX1", "MSX1",        # limb bud mesenchyme
             "NKX2-5", "ISL1", "GATA4", "TNNT2", "MYL7",      # cardiac
             "CYP26A1", "RARB", "DHRS3", "HOXA1", "HOXB1")    # retinoic-acid response
nc <- counts(dds, normalized = TRUE)
ids <- genes$GeneID[match(markers, genes$gene_name)]
keep <- !is.na(ids) & ids %in% rownames(nc)
mk <- log2(nc[ids[keep], order(coldata$group)] + 1); rownames(mk) <- markers[keep]
pheatmap(mk, cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = ann,
         annotation_colors = list(group = group_pal), color = colorRampPalette(seq_cols)(100),
         fontsize = 7, gaps_col = cumsum(table(coldata$group)),
         main = "Marker genes, log2(normalized count + 1)",
         filename = file.path(outdir, "marker_genes_heatmap.png"), width = 12, height = 6)
grp_mean <- sapply(split(colnames(mk), coldata[colnames(mk), "group"]), function(i) rowMeans(mk[, i, drop = FALSE]))
write.table(round(grp_mean, 2), file.path(outdir, "marker_genes_group_means_log2.tsv"), sep = "\t", quote = FALSE)
print(round(grp_mean, 1))
cat("markers not found:", markers[!keep], "\n")
