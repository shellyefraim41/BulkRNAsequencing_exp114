# Step 7a: one DESeq2 model for all 40 samples (design ~ group), used by every contrast downstream.
#   - Wald fit (dds_wald_H78XMW.rds): pairwise group comparisons are taken from this object.
#   - LRT (~ group vs ~ 1): "does this gene differ between any of the 10 groups?" (lrt_any_group_difference.tsv)
# Same gene filter as the sample QC: >= 10 reads in >= 4 samples; ERCC spike-ins excluded.
# Group names contain '+' and spaces, so the model uses syntactic ids (make.names: "LPM+RA" -> "LPM.RA").
suppressPackageStartupMessages({ library(DESeq2) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "07_differential_expression")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # group_levels

ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-"), ]

coldata <- data.frame(row.names = ss$sample_name,
                      group = factor(ss$group, levels = group_levels),
                      group_id = factor(make.names(ss$group), levels = make.names(group_levels)))
dds <- DESeqDataSetFromMatrix(m, coldata, design = ~ group_id)
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
cat("genes tested:", nrow(dds), "\n")
dds <- DESeq(dds, quiet = TRUE)
saveRDS(dds, file.path(outdir, "dds_wald_H78XMW.rds"))

lrt <- results(nbinomLRT(dds, reduced = ~ 1, quiet = TRUE))
info <- cnt[match(rownames(lrt), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
write.table(data.frame(info, baseMean = round(lrt$baseMean, 1), LRT_stat = round(lrt$stat, 1),
                       pvalue = signif(lrt$pvalue, 3), padj = signif(lrt$padj, 3)),
            file.path(outdir, "lrt_any_group_difference.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("genes differing between groups (LRT padj < 0.05):", sum(lrt$padj < 0.05, na.rm = TRUE), "\n")
