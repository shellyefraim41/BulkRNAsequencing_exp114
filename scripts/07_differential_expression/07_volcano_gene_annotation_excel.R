# Annotated table of the genes labelled on the thesis RA volcano plots (new names):
#   volcano 1 = LBM vs Forelimb (LBM + RA), volcano 2 = CV vs pSp-LPM (CV + RA).
# For each labelled gene: statistics from the volcano, the group where it is highest, whether step 07 calls it an RA-response
# gene, its general role, how it relates to the lineage (and, for the limb volcano, to forelimb / hindlimb identity),
# a note on what it shows in our data, and references with DOIs.
# Inputs : new_names_06-13/07_differential_expression/05_volcano_thesis/volcano_genes.xlsx (made by 06_volcano_limb_and_cardiac.R)
#          new_names_06-13/07_differential_expression/03_RA_difference_in_lineage/RA_difference_in_lineage.xlsx
#          scripts/07_differential_expression/volcano_gene_annotation.tsv  (hand-curated, 2026-12-08)
#          scripts/07_differential_expression/volcano_gene_references.tsv  (checked on PubMed, 2026-12-08)
# Output : new_names_06-13/07_differential_expression/05_volcano_thesis/volcano_genes_annotated.xlsx   (font Aptos)
suppressPackageStartupMessages({ library(openxlsx); library(DESeq2) })
proj <- "D:/Users/Shelly/RNA sequencing Exp 114"
vdir <- file.path(proj, "new_names_06-13/07_differential_expression/05_volcano_thesis")
sdir <- file.path(proj, "scripts/07_differential_expression")

ann  <- read.delim(file.path(sdir, "volcano_gene_annotation.tsv"), check.names = FALSE)
refs <- read.delim(file.path(sdir, "volcano_gene_references.tsv"), check.names = FALSE, colClasses = "character")

# ---- group means (DESeq2 normalised counts, size factors of the 40-sample model) ----
ss <- read.delim(file.path(proj, "new_names_06-13/_inputs/samplesheet.tsv"))
ct <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m  <- as.matrix(ct[, ss$sample_name]); rownames(m) <- ct$gene_name
sf <- sizeFactors(readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds")))[ss$sample_name]
nc <- t(t(m) / sf)
grp7 <- c("hPSC", "LPM", "LPM+RA", "LBM", "Forelimb", "CV", "pSp-LPM")
gm <- sapply(grp7, function(g) rowMeans(nc[, ss$group == g, drop = FALSE]))
highest <- function(g) { v <- gm[g, ]; o <- order(-v); sprintf("%s (%s); next %s (%s)", grp7[o[1]], format(round(v[o[1]]), big.mark = ","),
                                                               grp7[o[2]], format(round(v[o[2]]), big.mark = ",")) }

# ---- RA response from step 07 (+RA vs untreated in each lineage) ----
raf <- file.path(proj, "new_names_06-13/07_differential_expression/03_RA_difference_in_lineage/RA_difference_in_lineage.xlsx")
rag <- read.xlsx(raf, "RA_response_genes", check.names = FALSE)
ade <- read.xlsx(raf, "All_DE_genes"); ade <- ade[ade$comparison == "+RA vs untreated", ]
lin_short <- c("Day 2 LPM" = "LPM", "Day 4 LBM" = "LBM", "Day 4 CV" = "CV")
ra_text <- function(g) {
  d <- ade[ade$gene == g, ]
  ch <- if (nrow(d)) paste(sprintf("%s %s (log2FC %+.1f)", lin_short[d$lineage], d$DE, d$log2FC), collapse = ", ") else "none"
  if (g %in% rag$gene) { r <- rag[rag$gene == g, ][1, ]
    lab <- if (grepl("known RA target", r$RA_reason)) "Yes: known RA target" else "Yes: shared RA response"
    if (nzchar(r$shared_RA_response %||% "") && !is.na(r$shared_RA_response)) lab <- paste0(lab, ", ", r$shared_RA_response)
    paste0(lab, ". DE with RA in: ", ch)
  } else paste0("No. DE with RA in: ", ch)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- references ----
ref_cite <- function(keys) {
  k <- trimws(strsplit(keys, ";")[[1]])
  out <- sapply(k, function(x) {
    if (startsWith(x, "NCBI:")) return(sprintf("NCBI Gene: %s (no specific developmental study found)", sub("NCBI:", "", x)))
    r <- refs[refs$key == x, ]; if (!nrow(r)) stop("missing reference ", x); r$short })
  paste(out, collapse = "; ")
}
ref_doi <- function(keys) {
  k <- trimws(strsplit(keys, ";")[[1]])
  out <- sapply(k, function(x) {
    if (startsWith(x, "NCBI:")) return(sprintf("https://www.ncbi.nlm.nih.gov/gene/?term=%s%%5Bsym%%5D+AND+human%%5Borgn%%5D", sub("NCBI:", "", x)))
    d <- refs$DOI[refs$key == x]; if (is.na(d) || !nzchar(d)) paste0("PMID ", refs$PMID[refs$key == x]) else paste0("https://doi.org/", d) })
  paste(out, collapse = "; ")
}

# ---- build one sheet per volcano ----
build <- function(sheet, vol, g_low, g_high, lineage_header, with_identity) {
  v <- read.xlsx(file.path(vdir, "volcano_genes.xlsx"), sheet, check.names = FALSE)
  a <- ann[ann$volcano == vol, ]; stopifnot(setequal(a$gene, v$gene))
  a <- a[match(v$gene, a$gene), ]
  side <- ifelse(v$label == "top 10", sub("higher in ", "Top 10 higher in ", v$set), paste0("Selected: ", v$set))
  out <- data.frame(
    "Gene" = v$gene, "Full name" = a$full_name, "Labelled as" = side,
    "log2FC" = v$log2FC, "padj" = ifelse(v$padj == 0, "< 1e-300", format(signif(v$padj, 3))), "DE" = ifelse(v$DE, "yes", "no"),
    "x" = round(gm[v$gene, g_low]), "y" = round(gm[v$gene, g_high]),
    "Highest group (of 7)" = sapply(v$gene, highest),
    "RA response (step 07)" = sapply(v$gene, ra_text),
    "General role" = a$general_role, "z" = a$lineage_relation,
    "Forelimb / hindlimb identity" = a$limb_identity,
    "In our data" = a$our_data_note,
    "Sources" = sapply(a$refs, ref_cite), "DOI / link" = sapply(a$refs, ref_doi),
    check.names = FALSE)
  names(out)[names(out) == "log2FC"] <- sprintf("log2FC (%s vs %s)", g_high, g_low)
  names(out)[names(out) == "x"] <- sprintf("Mean norm. count %s", g_low)
  names(out)[names(out) == "y"] <- sprintf("Mean norm. count %s", g_high)
  names(out)[names(out) == "z"] <- lineage_header
  if (!with_identity) out[["Forelimb / hindlimb identity"]] <- NULL
  out
}
s1 <- build("1_LBM_vs_Forelimb", 1, "LBM", "Forelimb", "Relation to limb / LBM", TRUE)
s2 <- build("2_CV_vs_pSp_LPM",   2, "CV", "pSp-LPM",  "Relation to CV / pSp-LPM", FALSE)

readme <- data.frame(Notes = c(
  "Genes labelled on the thesis RA volcano plots (new_names_06-13/07_differential_expression/05_volcano_thesis):",
  "  Sheet LBM_vs_Forelimb = volcano_1_LBM_vs_Forelimb; sheet CV_vs_pSp-LPM = volcano_2_CV_vs_pSp-LPM.",
  "Statistics as on the plots: DESeq2 Wald test on the 40-sample model (design ~group), apeglm-shrunken log2FC; positive = higher in the +RA group (Forelimb / pSp-LPM).",
  "DE = padj < 0.05 and |log2FC| > 1. 'Top 10' = the 10 protein-coding DE genes with the smallest padj on each side (mean normalised count >= 30 in the higher group).",
  "'Selected' = genes chosen by hand (forelimb / hindlimb genes; cardiac genes NKX2-5, GATA4; pSp-LPM genes WT1, BARX1); labelled whether or not they are DE.",
  "Mean norm. count = mean DESeq2-normalised count of the 4 replicates. Highest group = the highest of hPSC, LPM, LPM+RA, LBM, Forelimb, CV, pSp-LPM, with the runner-up.",
  "RA response (step 07, 03_RA_difference_in_lineage): 'known RA target' = literature RA target; 'shared RA response' = changed by RA in the same direction in LPM, LBM and CV. These genes report RA treatment rather than lineage identity.",
  "  'DE with RA in' lists the lineages where +RA vs untreated is DE (LPM: LPM+RA vs LPM; LBM: Forelimb vs LBM; CV: pSp-LPM vs CV).",
  "General role / relation to the lineage / forelimb-hindlimb identity: hand-curated from the cited papers (2026-12-08). 'None' = no known role in that lineage.",
  "  MEIS1 / MEIS2 / PBX1 / IRX3 mark the proximal limb in both forelimb and hindlimb; they are not forelimb-specific, although the clean list groups MEIS1/2 as forelimb / proximal.",
  "Genes without a developmental study are linked to NCBI Gene for their general function.",
  "Hindlimb genes TBX4 and HOXC10 are not expressed in these samples and are not on the volcano.",
  "References (sheet References) were checked on PubMed; DOIs link to the papers.",
  "Made by scripts/07_differential_expression/07_volcano_gene_annotation_excel.R"))

refs_out <- refs[refs$key %in% unique(trimws(unlist(strsplit(ann$refs, ";")))), c("key", "citation", "PMID", "DOI")]
refs_out <- refs_out[order(refs_out$key), ]
refs_out$link <- ifelse(nzchar(refs_out$DOI), paste0("https://doi.org/", refs_out$DOI), paste0("https://pubmed.ncbi.nlm.nih.gov/", refs_out$PMID))
names(refs_out) <- c("Key", "Citation", "PMID", "DOI", "Link")

# ---- write ----
wb <- createWorkbook(); modifyBaseFont(wb, fontSize = 11, fontName = "Aptos")
hs <- createStyle(textDecoration = "bold", fgFill = "#E8E1F0", wrapText = TRUE, valign = "top", border = "bottom")
ws <- createStyle(wrapText = TRUE, valign = "top")
add <- function(name, df, widths) {
  addWorksheet(wb, name); writeData(wb, name, df, headerStyle = hs)
  addStyle(wb, name, ws, rows = 2:(nrow(df) + 1), cols = seq_along(df), gridExpand = TRUE)
  setColWidths(wb, name, cols = seq_along(df), widths = widths); freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
}
addWorksheet(wb, "README"); writeData(wb, "README", readme, headerStyle = hs); setColWidths(wb, "README", 1, 160)
w1 <- c(10, 26, 22, 11, 10, 6, 11, 11, 24, 34, 40, 44, 22, 44, 50, 40)
add("LBM_vs_Forelimb", s1, w1)
add("CV_vs_pSp-LPM", s2, w1[-13])
add("References", refs_out, c(6, 110, 10, 30, 40))
lk <- refs_out$Link; class(lk) <- "hyperlink"; writeData(wb, "References", lk, startCol = 5, startRow = 2)
# colour rows by side of the volcano
side_fill <- function(sheet, df, low, high) {
  lab <- df[["Labelled as"]]
  addStyle(wb, sheet, createStyle(fgFill = "#F3EDE4"), rows = which(grepl(paste0("higher in ", low, "$"), lab)) + 1, cols = 1, stack = TRUE)
  addStyle(wb, sheet, createStyle(fgFill = "#E3EEF5"), rows = which(grepl(paste0("higher in ", high, "$"), lab)) + 1, cols = 1, stack = TRUE)
  addStyle(wb, sheet, createStyle(fgFill = "#EAF3E6"), rows = which(startsWith(lab, "Selected")) + 1, cols = 1, stack = TRUE)
}
side_fill("LBM_vs_Forelimb", s1, "LBM", "Forelimb"); side_fill("CV_vs_pSp-LPM", s2, "CV", "pSp-LPM")
f <- file.path(vdir, "volcano_genes_annotated.xlsx")
saveWorkbook(wb, f, overwrite = TRUE); cat("Wrote", f, "\n")
