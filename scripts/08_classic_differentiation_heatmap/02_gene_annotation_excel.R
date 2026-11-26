# Step 8b: Excel table of all differentiation marker genes (user list + suggested):
# lineage group, role, literature references, and how each gene actually behaves in this dataset
# (mean log2 normalized counts per group, peak group, consistency with the expected lineage).
suppressPackageStartupMessages({ library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/08_classic_differentiation_heatmap")
outdir <- file.path(proj, "08_classic_differentiation_heatmap")
source(file.path(proj, "scripts/common/palette.R"))   # group_levels, lineage_pal

ann  <- read.delim(file.path(here, "gene_annotation.tsv"), check.names = FALSE)
refs <- read.delim(file.path(here, "references.tsv"), check.names = FALSE)

# every gene in the two heatmap gene lists must be annotated
list_genes <- function(path) {
  l <- trimws(readLines(path, warn = FALSE))
  l <- l[l != "" & !startsWith(l, "#") & !endsWith(l, ":")]
  gsub(".", "-", toupper(l), fixed = TRUE)
}
in_lists <- c(list_genes(file.path(proj, "Classical differentiation genes.txt")),
              list_genes(file.path(outdir, "Suggested additional differentiation genes.txt")))
stopifnot("genes in the lists but not in gene_annotation.tsv" = all(in_lists %in% ann$gene))
stopifnot(all(unlist(strsplit(ann$references, ";\\s*")) %in% refs$key))

# observed expression: mean log2(normalized count + 1) per group, size factors from DESeq2
ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
sf  <- read.delim(file.path(proj, "06_QC_post_alignment/size_factors.tsv"))
m   <- as.matrix(cnt[, ss$sample_name])
nl  <- log2(sweep(m, 2, sf$size_factor[match(ss$sample_name, sf$sample)], "/") + 1)
row_for <- function(g) {
  i <- which(cnt$gene_name == g)
  if (length(i) == 0) return(rep(NA_real_, ncol(nl)))
  nl[i[which.max(rowMeans(nl[i, , drop = FALSE]))], ]
}
expr <- t(sapply(ann$gene, row_for))
gmean <- sapply(group_levels, function(g) rowMeans(expr[, ss$group == g, drop = FALSE]))
gmean <- round(matrix(gmean, nrow = nrow(ann), dimnames = list(ann$gene, group_levels)), 2)

expected_groups <- list("hPSC" = "hPSC",
                        "LPM" = c("LPM", "LPM+RA", "LPM+RAA"),
                        "Cardiac" = c("Cardiac", "Cardiac+RAA", "Gut Mesoderm"),
                        "Gut Mesoderm" = "Gut Mesoderm",
                        "LBM" = c("LBM", "LBM+RA", "LBM+RAA"),
                        "RA response" = c("LPM+RA", "LBM+RA", "Gut Mesoderm"))
peak <- group_levels[apply(gmean, 1, which.max)]
consistent <- mapply(function(p, g) if (p %in% expected_groups[[g]]) "yes" else "no", peak, ann$group)
low <- apply(gmean, 1, max) < 4   # < ~16 normalized reads even in the highest group
consistent[low] <- paste0(consistent[low], " (low expression)")

full_refs <- sapply(strsplit(ann$references, ";\\s*"), function(k)
  paste(refs$citation[match(k, refs$key)], collapse = "\n"))

genes <- data.frame(
  "Gene" = ann$gene, "Alias" = ann$alias, "Lineage group" = ann$group, "Source" = ann$source_list,
  "Role / why it marks this group" = ann$role, "Reference keys" = ann$references,
  "References" = full_refs,
  "Peak group in this dataset" = peak, "Consistent with lineage group?" = consistent,
  gmean, check.names = FALSE)

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE,
                   valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")

addWorksheet(wb, "Genes")
writeData(wb, "Genes", genes, headerStyle = hdr)
freezePane(wb, "Genes", firstRow = TRUE, firstCol = TRUE)
setColWidths(wb, "Genes", cols = 1:9, widths = c(10, 12, 24, 11, 55, 10, 70, 14, 16))
setColWidths(wb, "Genes", cols = 10:ncol(genes), widths = 10)
addStyle(wb, "Genes", wrap, rows = 2:(nrow(genes) + 1), cols = 1:9, gridExpand = TRUE)
tint <- function(hex, f = 0.7) {   # blend a colour with white (Excel fills have no transparency)
  v <- col2rgb(hex)[, 1]; v <- round(v + (255 - v) * f)
  sprintf("#%02X%02X%02X", v[1], v[2], v[3])
}
for (g in names(lineage_pal)) {   # tint the lineage-group cell with the lineage colour
  r <- which(genes[["Lineage group"]] == g) + 1
  if (length(r)) addStyle(wb, "Genes", createStyle(fgFill = tint(lineage_pal[[g]]), wrapText = TRUE,
                                                   valign = "top"), rows = r, cols = 3, gridExpand = TRUE)
}
r_no <- which(startsWith(genes[["Consistent with lineage group?"]], "no")) + 1
if (length(r_no)) addStyle(wb, "Genes", createStyle(fontColour = "#C2402B", textDecoration = "bold", valign = "top"),
                           rows = r_no, cols = 9, gridExpand = TRUE)
conditionalFormatting(wb, "Genes", cols = 10:ncol(genes), rows = 2:(nrow(genes) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), type = "colourScale")

addWorksheet(wb, "References")
writeData(wb, "References", setNames(refs, c("Key", "Citation")), headerStyle = hdr)
setColWidths(wb, "References", cols = 1:2, widths = c(6, 140))

addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Marker genes used in the differentiation heatmaps (08_classic_differentiation_heatmap).",
  "Source: 'User list' = Classical differentiation genes.txt; 'Suggested' = Suggested additional differentiation genes.txt.",
  "Lineage group = the population the gene is used to mark. Each gene is listed once.",
  "References: foundational papers / reviews supporting the marker assignment, not an exhaustive literature list. Please verify before citing.",
  "Group columns (hPSC ... Cardiac+RAA): mean log2(DESeq2-normalized count + 1) per group in this experiment (4 replicates each).",
  "Peak group = group with the highest mean. 'Consistent' = peak group is one of the groups expected for that lineage",
  "  (LPM: any day-2 group; LBM: any LBM group; Cardiac: Cardiac / Cardiac+RAA / Gut Mesoderm; RA response: any +RA group).",
  "'low expression' = below ~16 normalized reads even in the highest group: treat its pattern with caution.",
  "A 'no' is not necessarily wrong: progenitor (e.g. LPM) markers often stay high in their day-4 descendants, and late",
  "  cardiomyocyte genes (MYL7, MYH6, TNNT2) are not yet on at day 4. Use the column to decide which suggested genes to keep.",
  "Gut Mesoderm = Cardiac protocol + RA (samples 29-32).")), headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 150)

out <- file.path(outdir, "Differentiation_marker_genes.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)
cat("wrote", out, "\n")
print(genes[genes[["Consistent with lineage group?"]] != "yes",
            c("Gene", "Lineage group", "Peak group in this dataset", "Consistent with lineage group?")],
      row.names = FALSE)
