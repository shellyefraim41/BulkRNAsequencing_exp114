# Step 7b: top 10 marker genes of each group, within a differentiation route, as heatmaps.
#   Route "basic": hPSC, LPM, LBM, Cardiac
#   Route "RA":    basic and +RA side by side: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm
#                  (so +RA markers must also be up vs the untreated counterpart, and vice versa)
# A marker of group G = a protein-coding gene (lncRNAs etc. ignored) UP in G versus EVERY other group of the route
#   (DESeq2 Wald test from 01_DESeq2_fit.R: padj < 0.05 and log2FC > 1 in each pairwise comparison),
#   expressed in G (mean normalized count >= 50). Ranked by the smallest of those log2FCs,
#   i.e. by how far G stands above the next-highest group.
# Heatmap values: VST expression z-scored per gene across the route's samples.
# Excel: every top-10 gene annotated (what it is, whether it is a known marker and of what; from
# top10_gene_annotation.tsv), plus a lineage-identity check: for each group, the classic marker
# combination of the claimed lineage (lineage_identity_panels.tsv) and whether this dataset shows it
# (written interpretation in lineage_identity_summary.tsv).
suppressPackageStartupMessages({ library(DESeq2); library(openxlsx); library(org.Hs.eg.db) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/07_differential_expression")
outdir <- file.path(proj, "07_differential_expression/01_top10_markers")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
vsd <- readRDS(file.path(proj, "06_QC_post_alignment/vsd_H78XMW.rds"))
stopifnot(identical(rownames(dds), rownames(vsd)), identical(colnames(dds), colnames(vsd)))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
info$full_name <- suppressMessages(mapIds(org.Hs.eg.db, info$GeneID, "GENENAME", "ENSEMBL"))
by_sym <- suppressMessages(mapIds(org.Hs.eg.db, info$gene_name[is.na(info$full_name) & !is.na(info$gene_name)],
                                  "GENENAME", "SYMBOL"))
info$full_name[is.na(info$full_name) & !is.na(info$gene_name)] <- by_sym
grp_all <- as.character(dds$group)
nc <- counts(dds, normalized = TRUE)

ann  <- read.delim(file.path(here, "top10_gene_annotation.tsv"), check.names = FALSE)
refs <- rbind(read.delim(file.path(proj, "scripts/08_classic_differentiation_heatmap/references.tsv")),
              read.delim(file.path(here, "references.tsv")))
stopifnot(!anyDuplicated(ann$gene), !anyDuplicated(refs$key))
full_refs <- function(keys) sapply(strsplit(keys, ";\\s*"), function(k)
  if (identical(k, "-")) "-" else paste(refs$citation[match(k, refs$key)], collapse = "\n"))

n_top <- 10; min_lfc <- 1; max_padj <- 0.05; min_mean <- 50
routes <- list(basic = c("hPSC", "LPM", "LBM", "Cardiac"),
               RA    = c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm"))
route_titles <- c(basic = "Basic protocol: hPSC \u2192 LPM \u2192 LBM / Cardiac",
                  RA    = "Basic and +RA: hPSC \u2192 LPM (\u00b1RA) \u2192 LBM (\u00b1RA) / Cardiac or Gut Mesoderm")

pair_cache <- list()
pair <- function(a, b) {   # results for a vs b
  k <- paste(a, b, sep = "|")
  if (is.null(pair_cache[[k]]))
    pair_cache[[k]] <<- results(dds, contrast = c("group_id", make.names(a), make.names(b)))
  pair_cache[[k]]
}

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
fit_fill <- c("Yes" = "#CDE8DF", "Partly" = "#F6E3BF", "No" = "#F1F0EC", "Other lineage" = "#F4CFC6")
for (rt in names(routes)) {
  gs <- routes[[rt]]
  tabs <- lapply(gs, function(g) {
    others <- setdiff(gs, g)
    lfc  <- sapply(others, function(o) pair(g, o)$log2FoldChange)
    padj <- sapply(others, function(o) pair(g, o)$padj)
    padj[is.na(padj)] <- 1
    gmean <- sapply(gs, function(x) rowMeans(nc[, grp_all == x, drop = FALSE]))
    ok <- rowSums(padj < max_padj & lfc > min_lfc) == length(others) &
          gmean[, g] >= min_mean & !is.na(info$gene_name) & info$gene_biotype == "protein_coding"
    d <- data.frame(route = rt, group = g, gene = info$gene_name, full_name = info$full_name,
                    gene_id = info$GeneID, biotype = info$gene_biotype,
                    min_log2FC_vs_other_groups = round(apply(lfc, 1, min), 2),
                    max_padj_vs_other_groups = signif(apply(padj, 1, max), 3),
                    setNames(as.data.frame(round(gmean)), paste0("mean_norm_count_", gs)),
                    check.names = FALSE)[ok, ]
    d <- d[order(-d$min_log2FC_vs_other_groups), ]
    d$rank <- seq_len(nrow(d))
    d
  })
  all_markers <- do.call(rbind, tabs)
  top <- do.call(rbind, lapply(tabs, head, n_top))
  cat(rt, "- markers passing filters per group:", paste(gs, sapply(tabs, nrow), sep = " = ", collapse = ", "), "\n")

  # heatmap
  smp <- unlist(lapply(gs, function(g) colnames(dds)[grp_all == g]))
  x <- assay(vsd)[top$gene_id, smp]
  rownames(x) <- top$gene
  z <- row_z(x)
  row_grp <- factor(top$group, levels = gs)
  col_grp <- factor(grp_all[match(smp, colnames(dds))], levels = gs)
  left <- rowAnnotation(Marker = row_grp, col = list(Marker = group_pal[gs]),
                        show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = unit(3.5, "mm"))
  right <- rowAnnotation(gene = anno_text(rownames(z), gp = gpar(fontsize = 8, fontface = "italic"),
                                          location = 0, just = "left"),
                         show_annotation_name = FALSE)
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun,
                left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = col_grp, column_gap = unit(1.5, "mm"),
                column_title = group_title(gs), column_title_gp = gpar(fontsize = 9),
                show_column_names = FALSE,
                cluster_rows = FALSE, row_split = row_grp, row_gap = unit(1.5, "mm"),
                row_title = paste0(gs, "\nmarkers"), row_title_rot = 0,
                row_title_gp = gpar(fontsize = 9, col = group_pal[gs]),
                show_row_names = FALSE,
                width = unit(ncol(z) * 6, "mm"), height = unit(nrow(z) * 3.8, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.6),
                heatmap_legend_param = z_legend_param)
  save_heatmap(ht, file.path(outdir, paste0("top10_markers_", rt)),
               paste0(route_titles[rt], "\nTop ", n_top, " genes up in each group vs every other group"))

  # what each top-10 gene is and whether it is a known marker of the group's lineage
  a <- ann[match(top$gene, ann$gene), ]
  if (anyNA(a$gene)) stop("top-10 genes missing from top10_gene_annotation.tsv: ",
                          paste(top$gene[is.na(a$gene)], collapse = ", "))
  stopifnot(a$group == top$group)
  top_x <- data.frame(top[, c("route", "group", "rank", "gene", "full_name")],
                      "What it is" = a$what_it_is, "Known marker of" = a$known_marker_of,
                      "Fits the claimed group?" = a$fits_group, "Comment" = a$comment,
                      "Reference keys" = a$references, "References" = full_refs(a$references),
                      top[, setdiff(names(top), c("route", "group", "rank", "gene", "full_name"))],
                      check.names = FALSE)
  sh <- paste0("top10_", rt)
  addWorksheet(wb, sh)
  writeData(wb, sh, top_x, headerStyle = hdr)
  freezePane(wb, sh, firstRow = TRUE, firstCol = TRUE)
  setColWidths(wb, sh, cols = 1:12, widths = c(7, 13, 5, 10, 30, 34, 30, 16, 30, 9, 50, 17))
  addStyle(wb, sh, wrap, rows = 2:(nrow(top_x) + 1), cols = 1:11, gridExpand = TRUE)
  fit_col <- which(names(top_x) == "Fits the claimed group?")
  for (k in names(fit_fill)) {
    r <- which(startsWith(top_x[[fit_col]], k)) + 1
    if (length(r)) addStyle(wb, sh, createStyle(fgFill = fit_fill[[k]], wrapText = TRUE, valign = "top"),
                            rows = r, cols = fit_col, gridExpand = TRUE)
  }
  addWorksheet(wb, paste0("all_markers_", rt))
  writeData(wb, paste0("all_markers_", rt),
            all_markers[, c("route", "group", "rank", setdiff(names(all_markers), c("route", "group", "rank")))],
            headerStyle = hdr)
  freezePane(wb, paste0("all_markers_", rt), firstRow = TRUE)
}
# Lineage identity: does each group express the marker combination of the lineage we claim it is?
# Mean normalized counts from the full count table (so genes filtered out of the model, e.g. LHX9, still count).
m_all <- as.matrix(cnt[, colnames(dds)]); rownames(m_all) <- cnt$GeneID
m_all <- m_all[order(-rowSums(m_all)), ]   # duplicated symbols: keep the more highly expressed gene id
sym <- cnt$gene_name[match(rownames(m_all), cnt$GeneID)]
nc_all <- sweep(m_all, 2, sizeFactors(dds), "/")
gm_all <- sapply(group_levels, function(g) rowMeans(nc_all[, grp_all == g, drop = FALSE]))
panels <- read.delim(file.path(here, "lineage_identity_panels.tsv"), check.names = FALSE)
id_sum <- read.delim(file.path(here, "lineage_identity_summary.tsv"), check.names = FALSE)
stopifnot(panels$gene %in% sym, setequal(id_sum$group, group_levels))
id_panel <- c("hPSC" = "hPSC", "LPM" = "LPM", "LPM+RA" = "LPM", "LPM+RAA" = "LPM",
              "LBM" = "LBM", "LBM+RA" = "LBM+RA (forelimb)", "LBM+RAA" = "LBM",
              "Cardiac" = "Cardiac", "Gut Mesoderm" = "Gut Mesoderm", "Cardiac+RAA" = "Cardiac")
ra_groups <- c("LPM+RA", "LBM+RA", "Gut Mesoderm")
on_min <- 50; off_max <- 10   # mean normalized counts: >= 50 = on, < 10 = off, in between = low
call <- function(v, expect) switch(expect,
  "ON"            = if (v >= on_min) "✓ on" else if (v >= off_max) "~ low" else "✗ off",
  "OFF"           = if (v < off_max) "✓ off" else if (v < on_min) "✓ low" else "✗ on",
  "late"          = if (v >= on_min) "on (early)" else "low, as expected at day 4",
  "other lineage" = if (v >= on_min) "present" else if (v >= off_max) "low" else "absent")
id_rows <- do.call(rbind, lapply(group_levels, function(g) {
  p <- panels[panels$panel == id_panel[[g]], ]
  if (g != "hPSC") {
    ra <- panels[panels$panel == "RA response", ]
    ra$expect <- if (g %in% ra_groups) "ON" else "OFF"
    p <- rbind(p, ra)
  }
  v <- gm_all[match(p$gene, sym), , drop = FALSE]
  data.frame("Group" = g, "Checked as" = p$panel, "Expected" = p$expect, "Gene" = p$gene, "Marks" = p$marks,
             "Result" = mapply(call, v[, g], p$expect),
             "Mean norm. count in this group" = round(v[, g]),
             "Highest group" = group_levels[apply(v, 1, which.max)], round(v),
             "Reference keys" = p$references, check.names = FALSE, row.names = NULL)
}))
id_sum$`Expected-ON genes on` <- sapply(id_sum$group, function(g) {
  r <- id_rows[id_rows$Group == g & id_rows$Expected == "ON", ]; paste(sum(startsWith(r$Result, "✓")), "/", nrow(r))
})
id_sum$`Expected-OFF genes off or low` <- sapply(id_sum$group, function(g) {
  r <- id_rows[id_rows$Group == g & id_rows$Expected == "OFF", ]; paste(sum(startsWith(r$Result, "✓")), "/", nrow(r))
})
id_sum <- id_sum[match(group_levels, id_sum$group), ]
names(id_sum)[1:5] <- c("Group", "Defining marker combination (literature)", "What this dataset shows", "Verdict", "Flags")
verdict_fill <- c("Confirmed" = "#CDE8DF", "Partly" = "#F6E3BF")

addWorksheet(wb, "Lineage_identity_summary")
writeData(wb, "Lineage_identity_summary", id_sum, headerStyle = hdr)
freezePane(wb, "Lineage_identity_summary", firstRow = TRUE, firstCol = TRUE)
setColWidths(wb, "Lineage_identity_summary", cols = 1:7, widths = c(13, 55, 60, 50, 50, 12, 12))
addStyle(wb, "Lineage_identity_summary", wrap, rows = 2:(nrow(id_sum) + 1), cols = 1:7, gridExpand = TRUE)
for (k in names(verdict_fill)) {
  r <- which(startsWith(id_sum$Verdict, k)) + 1
  if (length(r)) addStyle(wb, "Lineage_identity_summary", createStyle(fgFill = verdict_fill[[k]], wrapText = TRUE,
                                                                      valign = "top"), rows = r, cols = 4, gridExpand = TRUE)
}

addWorksheet(wb, "Lineage_identity_genes")
writeData(wb, "Lineage_identity_genes", id_rows, headerStyle = hdr)
freezePane(wb, "Lineage_identity_genes", firstRow = TRUE)
addFilter(wb, "Lineage_identity_genes", rows = 1, cols = 1:ncol(id_rows))
setColWidths(wb, "Lineage_identity_genes", cols = 1:ncol(id_rows),
             widths = c(13, 18, 12, 10, 32, 14, 12, 13, rep(9, length(group_levels)), 10))
res_fill <- c("✓" = "#CDE8DF", "~" = "#F6E3BF", "✗" = "#F4CFC6")
for (k in names(res_fill)) {
  r <- which(startsWith(id_rows$Result, k)) + 1
  if (length(r)) addStyle(wb, "Lineage_identity_genes", createStyle(fgFill = res_fill[[k]]), rows = r, cols = 6,
                          gridExpand = TRUE)
}
gcols <- which(names(id_rows) %in% group_levels)
conditionalFormatting(wb, "Lineage_identity_genes", cols = gcols, rows = 2:(nrow(id_rows) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")

used <- unique(unlist(strsplit(c(ann$references, panels$references), ";\\s*")))
addWorksheet(wb, "References")
writeData(wb, "References", setNames(refs[refs$key %in% used, ], c("Key", "Citation")), headerStyle = hdr)
setColWidths(wb, "References", cols = 1:2, widths = c(6, 140))

addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Marker genes per group, within each differentiation route (basic: hPSC, LPM, LBM, Cardiac; RA: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm).",
  paste0("A gene is a marker of group G if it is UP in G versus EVERY other group of the route: DESeq2 Wald test, padj < ",
         max_padj, " and log2 fold change > ", min_lfc, " in each pairwise comparison;"),
  paste0("  the gene is protein-coding (lncRNAs and other non-coding genes ignored) and has a mean normalized count >= ",
         min_mean, " in G."),
  "RA route: basic and +RA groups together, so a +RA marker must also be up vs its untreated counterpart (and vice versa).",
  "min_log2FC_vs_other_groups = the smallest of those fold changes (G vs the next-highest group); genes are ranked by it.",
  "max_padj_vs_other_groups = the largest (least significant) adjusted p-value of those comparisons.",
  "DESeq2 model: all 40 samples, design ~ group (07_differential_expression/dds_wald_H78XMW.rds). Fold changes are not shrunken.",
  "top10_* sheets = genes in the heatmaps; all_markers_* sheets = every gene that passes the filters.",
  "These are the most group-SPECIFIC genes in this dataset, not a list of known markers. Known markers shared by",
  "  two groups (e.g. HAND1 in LPM and Cardiac) cannot be top-10 for either; see the Lineage_identity sheets for them.",
  "",
  "top10_* columns 'What it is' ... 'References': curated annotation of each gene (top10_gene_annotation.tsv).",
  "  'Fits the claimed group?': Yes = established marker of that lineage; Partly = associated but not defining;",
  "  No = not a known marker of it (specific here, but not used in the literature to define it);",
  "  Other lineage = established marker of a different cell type (possible mixed population).",
  "  full_name = official gene name (org.Hs.eg.db).",
  "Lineage_identity_summary: for each group, the marker combination that defines the claimed lineage, what this",
  "  dataset shows, and a verdict (Confirmed / Partly). Columns 'Expected-ON genes on' etc. are counted from the next sheet.",
  paste0("Lineage_identity_genes: every gene of those combinations, per group. Result uses the group's mean normalized count: ",
         ">= ", on_min, " = on, < ", off_max, " = off, in between = low."),
  "  Expected ON / OFF = should be on / off in that lineage; late = cardiomyocyte genes expected still low at day 4;",
  "  other lineage = genes of another cell type that we checked for (endothelium, heart).",
  "  +RA groups are also checked for RA targets ON; untreated / +RAA groups for RA targets OFF.",
  "  The 10 group columns show the mean normalized count of the gene in every group, for comparison.",
  "Annotations and references were compiled from the literature by Claude (AI) and should be checked before citing.")),
  headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 140)
saveWorkbook(wb, file.path(outdir, "top10_markers.xlsx"), overwrite = TRUE)
