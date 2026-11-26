# Step 5b: gene-level counts for all 40 facility BAMs (Rsubread featureCounts).
# Settings: single-end, forward-stranded (strandSpecific = 1, see strandedness_test/),
# uniquely mapped reads only (STAR NH == 1), exon features summarised to Ensembl gene_id.
library(Rsubread)

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
bamdir <- file.path(proj, "00_raw_data/bam_from_facility/H78XMW_bam")
gtf    <- file.path(proj, "reference/Homo_sapiens.GRCh38.114_ERCC92.gtf")
outdir <- file.path(proj, "05_quantification")

ss   <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
bams <- file.path(bamdir, ss$facility_bam)
stopifnot(all(file.exists(bams)))

fc <- featureCounts(bams, annot.ext = gtf, isGTFAnnotationFile = TRUE,
                    GTF.featureType = "exon", GTF.attrType = "gene_id",
                    GTF.attrType.extra = c("gene_name", "gene_biotype"),
                    isPairedEnd = FALSE, strandSpecific = 1,
                    countMultiMappingReads = FALSE, nthreads = 32)

colnames(fc$counts) <- ss$sample_name
colnames(fc$stat)   <- c("Status", ss$sample_name)
saveRDS(fc, file.path(outdir, "featureCounts_H78XMW.rds"))

genes <- fc$annotation[, c("GeneID", "gene_name", "gene_biotype", "Length")]
write.table(cbind(genes, fc$counts), file.path(outdir, "gene_counts_H78XMW.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(fc$stat, file.path(outdir, "featureCounts_summary_H78XMW.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Per-sample QC table
st  <- fc$stat; rownames(st) <- st$Status; st <- as.matrix(st[, -1])
cnt <- fc$counts
is_ercc <- startsWith(genes$GeneID, "ERCC-")
is_mt   <- fc$annotation$Chr == "MT" | grepl("^MT;", fc$annotation$Chr)
is_rrna <- genes$gene_biotype %in% c("rRNA", "rRNA_pseudogene", "Mt_rRNA")
assigned <- colSums(cnt)
qc <- data.frame(
  sample_name           = ss$sample_name,
  group                 = ss$group,
  alignments_total      = colSums(st),
  unassigned_multimap   = st["Unassigned_MultiMapping", ],
  unique_alignments     = colSums(st) - st["Unassigned_MultiMapping", ],
  assigned              = assigned,
  pct_unique_assigned   = round(100 * assigned / (colSums(st) - st["Unassigned_MultiMapping", ]), 1),
  pct_no_feature        = round(100 * st["Unassigned_NoFeatures", ] / (colSums(st) - st["Unassigned_MultiMapping", ]), 1),
  pct_ambiguous         = round(100 * st["Unassigned_Ambiguity", ] / (colSums(st) - st["Unassigned_MultiMapping", ]), 1),
  pct_ERCC              = round(100 * colSums(cnt[is_ercc, ]) / assigned, 2),
  pct_mito              = round(100 * colSums(cnt[is_mt & !is_ercc, ]) / assigned, 2),
  pct_rRNA              = round(100 * colSums(cnt[is_rrna, ]) / assigned, 2),
  genes_detected_ge10   = colSums(cnt[!is_ercc, ] >= 10)
)
write.table(qc, file.path(outdir, "quantification_QC_H78XMW.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(qc, row.names = FALSE)
