# Step 5a: determine library strandedness by counting 2 samples three ways
# (0 = unstranded, 1 = forward/sense, 2 = reverse/antisense).
library(Rsubread)

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
bamdir <- file.path(proj, "00_raw_data/bam_from_facility/H78XMW_bam")
gtf    <- file.path(proj, "reference/Homo_sapiens.GRCh38.114_ERCC92.gtf")
outdir <- file.path(proj, "05_quantification/strandedness_test")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

bams <- file.path(bamdir, c("H78XMW_1_hPSC_R1_dedup-mapped-reads.bam",
                            "H78XMW_21_Cardiac_R1_dedup-mapped-reads.bam"))

res <- do.call(rbind, lapply(0:2, function(s) {
  fc <- featureCounts(bams, annot.ext = gtf, isGTFAnnotationFile = TRUE,
                      GTF.featureType = "exon", GTF.attrType = "gene_id",
                      isPairedEnd = FALSE, strandSpecific = s,
                      countMultiMappingReads = FALSE, nthreads = 16, verbose = FALSE)
  st <- fc$stat
  data.frame(strandSpecific = s, sample = basename(bams),
             assigned = unlist(st[st$Status == "Assigned", -1]),
             total = colSums(st[, -1]),
             pct_assigned = round(100 * unlist(st[st$Status == "Assigned", -1]) / colSums(st[, -1]), 2))
}))
print(res, row.names = FALSE)
write.table(res, file.path(outdir, "strandedness_test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
