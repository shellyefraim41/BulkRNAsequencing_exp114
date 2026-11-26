# Step 8: heatmaps of lineage marker genes along the differentiation route (ComplexHeatmap).
#   Route "classical": hPSC -> LPM -> LBM / Cardiac   (HOXA5 left out, advisor's request)
#   Route "RA":        basic and +RA side by side: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac,
#                      Gut Mesoderm (Cardiac + RA)
# Gene sets: (1) "Classical differentiation genes.txt" (user list)
#            (2) user list + "Suggested additional differentiation genes.txt"
# Values: VST expression, z-scored per gene across the samples shown.
# Layout: columns in differentiation order, split by group and titled "<group> / Day <n>";
#   genes grouped by lineage in the order of lineage_pal (hPSC, LPM, Cardiac, Gut Mesoderm, LBM,
#   RA response), clustered (Pearson) within each group.
#   Left  = gene dendrogram + lineage colour bar
#   Right = gene names, each followed by its lineage group name
#   Legends at the bottom.
suppressPackageStartupMessages({ library(DESeq2) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "08_classic_differentiation_heatmap")
source(file.path(proj, "scripts/common/palette.R"))         # group_title, lineage_pal, z_cols
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, save_heatmap

read_gene_list <- function(path) {
  cat_now <- NA; out <- list()
  for (l in trimws(readLines(path, warn = FALSE))) {
    if (l == "" || startsWith(l, "#")) next
    if (endsWith(l, ":")) { cat_now <- sub(":$", "", l); next }
    out[[length(out) + 1]] <- data.frame(input = l, category = cat_now)
  }
  gl <- do.call(rbind, out)
  gl$category[startsWith(gl$category, "Gut Mesoderm")] <- "Gut Mesoderm"   # "Gut Mesoderm/cardiac + RA" in the user list
  gl$symbol <- gsub(".", "-", toupper(gl$input), fixed = TRUE)   # Sox2 -> SOX2, NKX2.5 -> NKX2-5
  gl
}
user <- read_gene_list(file.path(proj, "Classical differentiation genes.txt"))
sugg <- read_gene_list(file.path(outdir, "Suggested additional differentiation genes.txt"))
sugg <- sugg[!sugg$symbol %in% user$symbol, ]
gene_sets <- list(user_list = user, user_plus_suggested = rbind(user, sugg))
gene_set_titles <- c(user_list = "Classical differentiation genes",
                     user_plus_suggested = "Classical + suggested genes")

# VST on all genes with >= 10 reads in total, so low-expressed markers (e.g. TBX4) are not lost
ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-") & rowSums(m) >= 10, ]
coldata <- data.frame(row.names = ss$sample_name, group = ss$group)
dds <- DESeqDataSetFromMatrix(m, coldata, design = ~ group)
vs  <- assay(vst(dds, blind = TRUE))
sym <- cnt$gene_name[match(rownames(vs), cnt$GeneID)]

# one row per symbol (if a symbol maps to several Ensembl IDs, keep the most expressed)
symbol_matrix <- function(symbols) {
  rows <- lapply(symbols, function(s) {
    i <- which(sym == s)
    if (length(i) == 0) return(NULL)
    vs[i[which.max(rowMeans(vs[i, , drop = FALSE]))], ]
  })
  found <- !vapply(rows, is.null, logical(1))
  mat <- do.call(rbind, rows[found]); rownames(mat) <- symbols[found]
  list(mat = mat, missing = symbols[!found])
}

routes <- list(classical = c("hPSC", "LPM", "LBM", "Cardiac"),
               RA        = c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm"))
route_titles <- c(classical = "hPSC \u2192 LPM \u2192 LBM / Cardiac",
                  RA        = "Basic and +RA: hPSC \u2192 LPM (\u00b1RA) \u2192 LBM (\u00b1RA) / Cardiac or Gut Mesoderm")
route_drop <- list(classical = "HOXA5", RA = character(0))   # genes not shown on a route

missing_log <- c()
for (gs in names(gene_sets)) {
  sm <- symbol_matrix(gene_sets[[gs]]$symbol)
  missing_log <- c(missing_log, paste0(gs, ": not found in annotation / not expressed: ",
                                       if (length(sm$missing)) paste(sm$missing, collapse = ", ") else "none"))
  for (rt in names(routes)) {
    gl <- gene_sets[[gs]][!gene_sets[[gs]]$symbol %in% route_drop[[rt]], ]
    smp <- unlist(lapply(routes[[rt]], function(g) ss$sample_name[ss$group == g]))
    x <- sm$mat[intersect(gl$symbol, rownames(sm$mat)), smp, drop = FALSE]
    z <- row_z(x)
    grp <- factor(ss$group[match(smp, ss$sample_name)], levels = routes[[rt]])
    lin <- gl$category[match(rownames(z), gl$symbol)]
    lin_cols <- lineage_pal[intersect(names(lineage_pal), unique(lin))]
    lin_f <- factor(lin, levels = names(lin_cols))
    row_h <- if (nrow(z) > 30) 3.6 else 5   # mm per gene
    fs <- if (nrow(z) > 30) 7.5 else 9

    left <- rowAnnotation(
      Lineage = lin_f, col = list(Lineage = lin_cols), show_annotation_name = FALSE,
      simple_anno_size = unit(3.5, "mm"),
      annotation_legend_param = list(Lineage = list(nrow = 1)))
    # gene names, then their lineage group name, as two text columns on the right
    right <- rowAnnotation(
      gene = anno_text(rownames(z), gp = gpar(fontsize = fs, fontface = "italic"),
                       location = 0, just = "left"),
      spacer = anno_empty(border = FALSE, width = unit(2, "mm")),
      group_name = anno_text(lin, gp = gpar(fontsize = fs, col = lineage_pal[lin]),
                             location = 0, just = "left"),
      show_annotation_name = FALSE, gap = unit(1, "mm"))

    ht <- Heatmap(z, name = "z-score (VST)", col = z_fun,
                  left_annotation = left, right_annotation = right,
                  cluster_columns = FALSE, column_split = grp, column_gap = unit(1.5, "mm"),
                  column_title = group_title(routes[[rt]]), column_title_gp = gpar(fontsize = 9),
                  show_column_names = FALSE,
                  row_split = lin_f, cluster_row_slices = FALSE, row_title = NULL,
                  row_gap = unit(1.5, "mm"),
                  cluster_rows = nrow(z) > 2, clustering_distance_rows = "pearson",
                  clustering_method_rows = "average", row_dend_side = "left",
                  row_dend_width = unit(12, "mm"),
                  show_row_names = FALSE,
                  width = unit(ncol(z) * 6, "mm"), height = unit(nrow(z) * row_h, "mm"),
                  rect_gp = gpar(col = "white", lwd = 0.6),
                  heatmap_legend_param = z_legend_param)
    base <- file.path(outdir, paste0("heatmap_", rt, "_", gs))
    save_heatmap(ht, base, paste0(route_titles[rt], "\n", gene_set_titles[gs]))

    # group means of the VST values (not z-scored), for reference
    gm <- sapply(routes[[rt]], function(g) rowMeans(x[, ss$sample_name[ss$group == g], drop = FALSE]))
    write.table(data.frame(gene = rownames(gm), lineage = gl$category[match(rownames(gm), gl$symbol)],
                           round(gm, 2), check.names = FALSE),
                paste0(base, "_group_mean_VST.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
writeLines(c(missing_log,
             "user-list name mapping:", paste0("  ", user$input, " -> ", user$symbol),
             paste0("left out of the classical-route heatmaps: ", paste(route_drop$classical, collapse = ", "))),
           file.path(outdir, "gene_mapping_notes.txt"))
cat(missing_log, sep = "\n")
