# Step 9b: Excel comparing the HOX patterns of this experiment with the literature.
#   Sheet "HOX_vs_literature": one row per observation (hox_literature.tsv): what we see, what the literature says,
#   whether it fits (Yes / Partly / Unexpected), references (hox_references.tsv).
#   Sheet "HOX_expression": mean normalized counts of every HOX gene per group (from 01_hox_heatmaps.R).
#   Sheet "Group_order": anterior -> posterior group order used in heatmaps 1b / 2b.
suppressPackageStartupMessages({ library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/09_Hox_genes")
outdir <- file.path(proj, "09_Hox_genes")
source(file.path(proj, "scripts/common/palette.R"))   # group_levels

lit  <- read.delim(file.path(here, "hox_literature.tsv"), check.names = FALSE)
refs <- read.delim(file.path(here, "hox_references.tsv"), check.names = FALSE)
keys <- strsplit(lit$references, ";\\s*")
stopifnot(unlist(keys) %in% refs$key)
status <- read.delim(file.path(outdir, "hox_gene_status.tsv"), check.names = FALSE)
gorder <- read.delim(file.path(outdir, "group_order_by_HOX_paralog.tsv"), check.names = FALSE)

lit_x <- data.frame("Observation" = lit$topic, "Groups" = lit$groups,
                    "What we see (mean normalized counts)" = lit$what_we_see,
                    "What the literature says" = lit$literature, "Fits?" = lit$fits,
                    "Reference keys" = lit$references,
                    "References" = sapply(keys, function(k) paste(refs$citation[match(k, refs$key)], collapse = "\n")),
                    check.names = FALSE)
expr <- data.frame(status[, c("gene_name", "cluster", "paralog", "status", "peak_group", "LRT_padj", "log2_range")],
                   status[, group_levels], check.names = FALSE)

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
fit_fill <- c("Yes" = "#CDE8DF", "Partly" = "#F6E3BF", "Unexpected" = "#F4CFC6")

addWorksheet(wb, "HOX_vs_literature")
writeData(wb, "HOX_vs_literature", lit_x, headerStyle = hdr)
freezePane(wb, "HOX_vs_literature", firstRow = TRUE, firstCol = TRUE)
setColWidths(wb, "HOX_vs_literature", cols = 1:7, widths = c(30, 20, 55, 60, 13, 10, 70))
addStyle(wb, "HOX_vs_literature", wrap, rows = 2:(nrow(lit_x) + 1), cols = 1:7, gridExpand = TRUE)
for (k in names(fit_fill)) {
  r <- which(startsWith(lit_x[["Fits?"]], k)) + 1
  if (length(r)) addStyle(wb, "HOX_vs_literature", createStyle(fgFill = fit_fill[[k]], wrapText = TRUE, valign = "top"),
                          rows = r, cols = 5, gridExpand = TRUE)
}

addWorksheet(wb, "HOX_expression")
writeData(wb, "HOX_expression", expr, headerStyle = hdr)
freezePane(wb, "HOX_expression", firstRow = TRUE, firstCol = TRUE)
addFilter(wb, "HOX_expression", rows = 1, cols = 1:ncol(expr))
setColWidths(wb, "HOX_expression", cols = 1:ncol(expr), widths = c(10, 8, 8, 22, 13, 11, 10, rep(10, length(group_levels))))
gcols <- which(names(expr) %in% group_levels)
conditionalFormatting(wb, "HOX_expression", cols = gcols, rows = 2:(nrow(expr) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")

addWorksheet(wb, "Group_order")
writeData(wb, "Group_order", gorder, headerStyle = hdr)
setColWidths(wb, "Group_order", cols = 1:3, widths = c(14, 6, 18))

addWorksheet(wb, "References")
writeData(wb, "References", setNames(refs, c("Key", "Citation")), headerStyle = hdr)
setColWidths(wb, "References", cols = 1:2, widths = c(6, 150))

addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "HOX genes in Exp 114 compared with the literature (09_Hox_genes).",
  "HOX_vs_literature: one row per HOX pattern seen in the heatmaps; numbers are mean DESeq2-normalized counts per group",
  "  (4 replicates; 'A -> B' = group A to group B). Fits? Yes = matches published findings; Partly = matches in part;",
  "  Unexpected = differs from what is known in the embryo (worth discussing / testing).",
  "HOX_expression: every HOX gene, its status (not expressed / differs / no difference, see 01_hox_heatmaps.R),",
  "  the group where it peaks, LRT adjusted p-value, log2 range between groups and the mean normalized count per group.",
  "Group_order: groups ordered from anterior to posterior HOX expression (mean paralog, each gene scaled to its",
  "  highest group); used in heatmaps 1b and 2b.",
  "Literature summary and references compiled by Claude (AI) from abstracts / open-access text; citations were checked",
  "  against PubMed / PMC records, but please verify the content before citing.")), headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 130)

out <- file.path(outdir, "HOX_genes_literature.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)
cat("wrote", out, "\n")
