# Step 7d: what does RA change in each lineage, beyond the general RA response?
# Three lineages (untreated / +RA / +RAA):
#   Day 2 LPM:     LPM     / LPM+RA       / LPM+RAA
#   Day 4 LBM:     LBM     / LBM+RA       / LBM+RAA
#   Day 4 Cardiac: Cardiac / Gut Mesoderm / Cardiac+RAA
# Comparisons (DESeq2 Wald, apeglm-shrunken log2FC; positive = higher with +RA):
#   +RA vs untreated, and +RA vs +RAA. DE = padj < 0.05 and |log2FC| > 1.
# RA-response gene = (a) known RA target from the literature (ra_response_genes.tsv, references.tsv), or
#                    (b) shared RA response: DE with +RA vs untreated in the same direction in all three lineages.
# Every other DE gene = "not RA-response" (lineage-dependent effect of RA).
# Outputs (07_differential_expression/03_RA_difference_in_lineage/):
#   1_volcano_RA_vs_untreated_and_RA_vs_RAA   RA-response vs other DE genes coloured
#   2_number_of_DE_genes                      DE genes split into RA-response / not RA-response
#   3_top50_non_RA_<lineage>                  of the top 50 DE genes (+RA vs untreated), the non-RA-response ones,
#                                             across all 40 samples (z-score VST), with where else RA changes them
#   RA_difference_in_lineage.xlsx             summary table, top-50 tables, all DE genes, RA gene list, README
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(ggrepel); library(openxlsx); library(org.Hs.eg.db) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/07_differential_expression")
outdir <- file.path(proj, "07_differential_expression/03_RA_difference_in_lineage")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title, lineage_pal
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
sym <- ifelse(is.na(info$gene_name), info$GeneID, info$gene_name)
ra_known <- read.delim(file.path(here, "ra_response_genes.tsv"), check.names = FALSE)
refs <- read.delim(file.path(here, "references.tsv"), check.names = FALSE)
stopifnot(unlist(strsplit(ra_known$references, ";\\s*")) %in% refs$key)

lineages <- list("Day 2 LPM"     = c(ctrl = "LPM",     RA = "LPM+RA",       RAA = "LPM+RAA"),
                 "Day 4 LBM"     = c(ctrl = "LBM",     RA = "LBM+RA",       RAA = "LBM+RAA"),
                 "Day 4 Cardiac" = c(ctrl = "Cardiac", RA = "Gut Mesoderm", RAA = "Cardiac+RAA"))
max_padj <- 0.05; min_lfc <- 1; n_top <- 50
min_top_expr <- 30   # top-50 genes: mean normalized count >= 30 in the untreated or the +RA group
cmp_levels <- c("+RA vs untreated", "+RA vs +RAA")

# ---- DE: +RA vs untreated and +RA vs +RAA in each lineage ----
res <- list()
for (ln in names(lineages)) {
  s <- lineages[[ln]]
  for (ref in c("ctrl", "RAA")) {
    d <- dds
    d$group_id <- relevel(d$group_id, ref = make.names(s[[ref]]))
    d <- nbinomWaldTest(d, quiet = TRUE)
    r <- lfcShrink(d, coef = paste0("group_id_", make.names(s[["RA"]]), "_vs_", make.names(s[[ref]])), type = "apeglm", quiet = TRUE)
    res[[paste(ln, ref)]] <- data.frame(lineage = ln, comparison = if (ref == "ctrl") cmp_levels[1] else cmp_levels[2],
                                        contrast = paste(s[["RA"]], "vs", s[[ref]]),
                                        gene = sym, gene_id = info$GeneID, biotype = info$gene_biotype,
                                        baseMean = r$baseMean, log2FC = r$log2FoldChange, padj = r$padj)
  }
}
de <- do.call(rbind, res); rownames(de) <- NULL
de$padj[is.na(de$padj)] <- 1
de$DE <- with(de, ifelse(padj < max_padj & log2FC > min_lfc, "up", ifelse(padj < max_padj & log2FC < -min_lfc, "down", "ns")))
de$lineage <- factor(de$lineage, levels = names(lineages))
de$comparison <- factor(de$comparison, levels = cmp_levels)

# ---- RA-response genes: known targets + shared RA response (same direction in all three lineages) ----
ra_ctrl <- de[de$comparison == cmp_levels[1], ]
dir_by_lin <- tapply(ra_ctrl$DE, list(ra_ctrl$gene_id, ra_ctrl$lineage), identity)
shared_up   <- rownames(dir_by_lin)[apply(dir_by_lin == "up", 1, all)]
shared_down <- rownames(dir_by_lin)[apply(dir_by_lin == "down", 1, all)]
gene_class <- data.frame(gene_id = info$GeneID, gene = sym, biotype = info$gene_biotype)
gene_class$known_RA_target <- gene_class$gene %in% ra_known$gene
gene_class$shared_RA_response <- ifelse(gene_class$gene_id %in% shared_up, "up in all 3 lineages",
                                 ifelse(gene_class$gene_id %in% shared_down, "down in all 3 lineages", ""))
gene_class$RA_response <- gene_class$known_RA_target | gene_class$shared_RA_response != ""
gene_class$RA_reason <- ifelse(gene_class$known_RA_target & gene_class$shared_RA_response != "", "known RA target + shared",
                        ifelse(gene_class$known_RA_target, "known RA target",
                        ifelse(gene_class$shared_RA_response != "", "shared RA response (all 3 lineages)", "")))
cat("shared RA response: up", length(shared_up), "down", length(shared_down), "\n")
de <- merge(de, gene_class[, c("gene_id", "known_RA_target", "shared_RA_response", "RA_response", "RA_reason")], by = "gene_id")
de$class <- ifelse(de$DE == "ns", "not DE", ifelse(de$RA_response, "RA-response gene", "not RA-response"))

# ---- summary table ----
summ <- do.call(rbind, lapply(split(de, list(de$lineage, de$comparison)), function(x) {
  n <- function(cl, dr) sum(x$class == cl & x$DE == dr)
  data.frame(lineage = as.character(x$lineage[1]), comparison = as.character(x$comparison[1]), contrast = x$contrast[1],
             DE_up = sum(x$DE == "up"), DE_down = sum(x$DE == "down"),
             RA_response_up = n("RA-response gene", "up"), RA_response_down = n("RA-response gene", "down"),
             known_RA_targets_DE = paste(sort(x$gene[x$DE != "ns" & x$known_RA_target]), collapse = ", "),
             not_RA_response_up = n("not RA-response", "up"), not_RA_response_down = n("not RA-response", "down"),
             not_RA_response_protein_coding = sum(x$class == "not RA-response" & x$biotype == "protein_coding"))
}))
summ <- summ[order(factor(summ$comparison, levels = cmp_levels), factor(summ$lineage, levels = names(lineages))), ]
print(summ[, -8], row.names = FALSE)
write.table(summ, file.path(outdir, "summary_DE_RA_response_vs_other.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- (1) volcano plots ----
v <- de[de$baseMean > 0, ]
v$nlp <- pmin(-log10(pmax(v$padj, 1e-300)), 300)
lab <- do.call(rbind, lapply(split(v, list(v$lineage, v$comparison)), function(x) {
  x <- x[x$DE != "ns" & x$biotype == "protein_coding", ]
  rbind(x[x$known_RA_target, ],                                            # every known RA target that changes
        head(x[x$class == "not RA-response" & x$log2FC > 0, ][order(-x$log2FC[x$class == "not RA-response" & x$log2FC > 0]), ], 6),
        head(x[x$class == "not RA-response" & x$log2FC < 0, ][order(x$log2FC[x$class == "not RA-response" & x$log2FC < 0]), ], 6))
}))
nv <- do.call(rbind, lapply(split(summ, seq_len(nrow(summ))), function(r)
  data.frame(lineage = r$lineage, comparison = r$comparison,
             txt = paste0("RA-response: ", r$RA_response_up, " up / ", r$RA_response_down, " down\n",
                          "not RA-response: ", r$not_RA_response_up, " up / ", r$not_RA_response_down, " down"))))
nv$lineage <- factor(nv$lineage, levels = names(lineages)); nv$comparison <- factor(nv$comparison, levels = cmp_levels)
strip_lab <- c(setNames(paste0(names(lineages), "\n",
                               sapply(lineages, function(s) paste0(s[["RA"]], " vs ", s[["ctrl"]], " / ", s[["RAA"]]))), names(lineages)),
               setNames(cmp_levels, cmp_levels))
cls_pal <- c("RA-response gene" = "#E5A13B", "not RA-response" = "#3C5488")
p1 <- ggplot(v, aes(log2FC, nlp)) +
  geom_point(data = v[v$class == "not DE", ], colour = "grey82", size = 0.5) +
  geom_point(data = v[v$class == "not RA-response", ], aes(colour = class), size = 0.8, alpha = 0.75) +
  geom_point(data = v[v$class == "RA-response gene", ], aes(colour = class), size = 1.1) +
  geom_point(data = lab, shape = 21, size = 1.8, colour = "black", stroke = 0.4) +
  geom_text_repel(data = lab, aes(label = gene, colour = class), size = 2.6, fontface = "italic", max.overlaps = 60,
                  min.segment.length = 0, segment.colour = "grey45", segment.size = 0.3, show.legend = FALSE) +
  geom_vline(xintercept = c(-min_lfc, min_lfc), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = -log10(max_padj), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_text(data = nv, aes(x = -Inf, y = Inf, label = txt), hjust = -0.04, vjust = 1.2, size = 2.8, inherit.aes = FALSE,
            lineheight = 0.9) +
  facet_grid(comparison ~ lineage, labeller = as_labeller(strip_lab)) +
  scale_colour_manual(values = cls_pal, name = NULL,
                      labels = c("RA-response gene" = "RA-response gene (known RA target, or changed by RA in all 3 lineages)",
                                 "not RA-response" = "not RA-response (lineage-dependent)")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = "log2 fold change (apeglm-shrunken); positive = higher with +RA", y = "-log10 adjusted p-value",
       title = "What RA changes in each lineage: +RA vs untreated (top) and +RA vs +RAA (bottom)",
       subtitle = paste0("DE = padj < ", max_padj, ", |log2FC| > ", min_lfc,
                         ". Labelled: every known RA target that changes, and the 6 strongest up / down not-RA-response protein-coding genes.")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom")
ggsave(file.path(outdir, "1_volcano_RA_vs_untreated_and_RA_vs_RAA.png"), p1, width = 15, height = 10, dpi = 150)
ggsave(file.path(outdir, "1_volcano_RA_vs_untreated_and_RA_vs_RAA.pdf"), p1, width = 15, height = 10)

# ---- (2) number of DE genes, RA-response vs not ----
nd <- do.call(rbind, lapply(split(summ, seq_len(nrow(summ))), function(r) data.frame(
  lineage = r$lineage, comparison = r$comparison,
  class = rep(c("RA-response gene", "not RA-response"), each = 2), DE = rep(c("up", "down"), 2),
  n = c(r$RA_response_up, r$RA_response_down, r$not_RA_response_up, r$not_RA_response_down))))
nd$signed <- ifelse(nd$DE == "up", nd$n, -nd$n)
nd$lineage <- factor(nd$lineage, levels = names(lineages)); nd$comparison <- factor(nd$comparison, levels = cmp_levels)
nd$class <- factor(nd$class, levels = c("not RA-response", "RA-response gene"))
p2 <- ggplot(nd, aes(lineage, signed, fill = class)) +
  geom_col(width = 0.65, colour = "grey30", linewidth = 0.2) +
  geom_hline(yintercept = 0, colour = "grey30") +
  facet_wrap(~ comparison, nrow = 1) +
  scale_fill_manual(values = cls_pal, name = NULL) +
  scale_y_continuous(labels = abs, expand = expansion(mult = 0.08)) +
  labs(x = NULL, y = "DE genes (up with +RA above 0, down below)",
       title = "How many of the genes RA changes are RA-response genes, and how many depend on the lineage") +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom")
ggsave(file.path(outdir, "2_number_of_DE_genes_RA_response_vs_other.png"), p2, width = 10, height = 5.5, dpi = 150)
ggsave(file.path(outdir, "2_number_of_DE_genes_RA_response_vs_other.pdf"), p2, width = 10, height = 5.5)

# ---- (3) top 50 DE genes per +RA group (vs untreated), remove RA-response genes, describe the rest ----
nc <- counts(dds, normalized = TRUE)
gm <- sapply(group_levels, function(g) rowMeans(nc[, dds$group == g, drop = FALSE]))
full_name <- suppressMessages(mapIds(org.Hs.eg.db, info$GeneID, "GENENAME", "ENSEMBL"))
fn2 <- suppressMessages(mapIds(org.Hs.eg.db, sym, "GENENAME", "SYMBOL"))
full_name[is.na(full_name)] <- fn2[is.na(full_name)]
ann8 <- read.delim(file.path(proj, "scripts/08_classic_differentiation_heatmap/gene_annotation.tsv"), check.names = FALSE)
ann7 <- read.delim(file.path(here, "top10_gene_annotation.tsv"), check.names = FALSE)
known_marker <- function(g) {
  a <- ifelse(g %in% ann8$gene, paste0(ann8$group[match(g, ann8$gene)], " marker: ", ann8$role[match(g, ann8$gene)]), "")
  b <- ifelse(g %in% ann7$gene, ann7$known_marker_of[match(g, ann7$gene)], "")
  ifelse(a != "", a, b)
}
fmt <- function(x) ifelse(x >= 100, sprintf("%.0f", x), sprintf("%.1f", x))
change_type <- function(ctrl, ra) ifelse(ctrl < 10 & ra >= 30, "switched on", ifelse(ra < 10 & ctrl >= 30, "switched off",
                                  ifelse(ra > ctrl, "up", "down")))
lin_short <- c("Day 2 LPM" = "LPM", "Day 4 LBM" = "LBM", "Day 4 Cardiac" = "Cardiac")

top_tabs <- list(); ra_removed <- list()
vs <- assay(vst(dds, blind = TRUE))
for (ln in names(lineages)) {
  s <- lineages[[ln]]
  x <- de[de$lineage == ln & de$comparison == cmp_levels[1] & de$DE != "ns" & de$biotype == "protein_coding", ]
  x <- x[pmax(gm[x$gene_id, s[["ctrl"]]], gm[x$gene_id, s[["RA"]]]) >= min_top_expr, ]   # really expressed in one of the two
  x <- head(x[order(-abs(x$log2FC)), ], n_top)
  x$rank <- seq_len(nrow(x))
  ra_removed[[ln]] <- x[x$RA_response, c("rank", "gene", "log2FC", "RA_reason")]
  x <- x[!x$RA_response, ]
  id <- x$gene_id
  others <- setdiff(names(lineages), ln)
  oth <- sapply(others, function(o) {
    y <- ra_ctrl[ra_ctrl$lineage == o, ][match(id, ra_ctrl$gene_id[ra_ctrl$lineage == o]), ]
    ifelse(y$DE == "ns", "", paste0(lin_short[o], " ", y$DE, " (", sprintf("%+.1f", y$log2FC), ")"))
  })
  oth <- matrix(oth, nrow = length(id))
  dir_self <- ifelse(x$log2FC > 0, "up", "down")
  spec <- sapply(seq_along(id), function(i) {
    o <- oth[i, ]; o <- o[o != ""]
    if (!length(o)) return(paste("only in", lin_short[ln]))
    sm <- o[grepl(paste0(" ", dir_self[i], " "), o)]; op <- setdiff(o, sm)
    paste(c(if (length(sm)) paste("also", paste(sub(" .*", "", sm), collapse = " + "), "(same direction)"),
            if (length(op)) paste("opposite in", paste(sub(" .*", "", op), collapse = " + "))), collapse = "; ")
  })
  ctrl_m <- gm[id, s[["ctrl"]]]; ra_m <- gm[id, s[["RA"]]]; raa_m <- gm[id, s[["RAA"]]]
  peak <- group_levels[apply(gm[id, , drop = FALSE], 1, which.max)]
  untreated <- c("hPSC", "LPM", "LBM", "Cardiac")
  in_untr <- apply(gm[id, untreated, drop = FALSE], 1, function(r) paste(untreated[r >= 50], collapse = ", "))
  raa <- de[de$lineage == ln & de$comparison == cmp_levels[2], ][match(id, de$gene_id[de$lineage == ln & de$comparison == cmp_levels[2]]), ]
  ct <- change_type(ctrl_m, ra_m)
  tab <- data.frame(
    rank_in_top50 = x$rank, gene = x$gene, full_name = unname(full_name[id]),
    "change with RA" = ct, "log2FC +RA vs untreated" = round(x$log2FC, 2), padj = signif(x$padj, 3),
    untreated = round(ctrl_m, 1), "+RA" = round(ra_m, 1), "+RAA" = round(raa_m, 1),
    "log2FC +RA vs +RAA" = round(raa$log2FC, 2), "DE +RA vs +RAA" = raa$DE,
    "RA effect in the other lineages" = sapply(seq_along(id), function(i) { o <- oth[i, ]; o <- o[o != ""]
                                                 if (length(o)) paste(o, collapse = "; ") else "none" }),
    "lineage specificity" = spec,
    "highest in (of 10 groups)" = peak,
    "untreated groups with >= 50 reads" = ifelse(in_untr == "", "none", in_untr),
    "known marker (steps 7/8 annotation)" = known_marker(x$gene),
    check.names = FALSE)
  tab$summary <- paste0(ifelse(ct == "switched on", paste0("switched on by RA (", fmt(ctrl_m), " -> ", fmt(ra_m), ")"),
                        ifelse(ct == "switched off", paste0("switched off by RA (", fmt(ctrl_m), " -> ", fmt(ra_m), ")"),
                               paste0(ct, " ", sprintf("%.1f", 2^abs(x$log2FC)), "x with RA (", fmt(ctrl_m), " -> ", fmt(ra_m), ")"))),
                        "; ", spec, "; highest in ", peak,
                        ifelse(raa$DE == "ns", "; +RAA similar to +RA", ""))
  names(tab)[names(tab) == "untreated"] <- paste0("mean ", s[["ctrl"]], " (untreated)")
  names(tab)[names(tab) == "+RA"] <- paste0("mean ", s[["RA"]], " (+RA)")
  names(tab)[names(tab) == "+RAA"] <- paste0("mean ", s[["RAA"]], " (+RAA)")
  top_tabs[[ln]] <- tab
  cat("\n", ln, ": top", n_top, "->", nrow(ra_removed[[ln]]), "RA-response removed,", nrow(tab), "left\n")
  print(table(tab[["change with RA"]], tab[["lineage specificity"]]))

  # heatmap of the remaining genes over all 40 samples (z-score of VST), split up / down with RA
  z <- t(scale(t(vs[id, ])))
  rs <- factor(ifelse(x$log2FC > 0, "up with RA", "down with RA"), levels = c("up with RA", "down with RA"))
  o <- order(rs, -abs(x$log2FC)); z <- z[o, , drop = FALSE]; rs <- rs[o]
  spec_o <- spec[o]
  spec_col <- ifelse(startsWith(spec_o, "only"), "grey10", "#8F8677")
  right <- rowAnnotation(
    gene = anno_text(x$gene[o], gp = gpar(fontsize = 8.5, fontface = "italic"), location = 0, just = "left"),
    spec = anno_text(spec_o, gp = gpar(fontsize = 7.5, col = spec_col), location = 0, just = "left"),
    annotation_label = list(gene = "", spec = "RA effect in the other lineages"),
    annotation_name_gp = gpar(fontsize = 7.5), annotation_name_side = "top", annotation_name_rot = 0,
    gap = unit(1.5, "mm"))
  col_grp <- factor(dds$group, levels = group_levels)
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun, right_annotation = right,
                cluster_columns = FALSE, column_split = col_grp, column_gap = unit(1.2, "mm"),
                column_title = sub("Gut Mesoderm", "Gut\nMesoderm", group_title(group_levels)), column_title_gp = gpar(fontsize = 7.5,
                  fontface = ifelse(group_levels %in% s, "bold", "plain"), col = ifelse(group_levels %in% s, "grey5", "grey45")),
                show_column_names = FALSE, cluster_rows = FALSE, row_split = rs, row_gap = unit(2, "mm"),
                row_title_gp = gpar(fontsize = 9, fontface = "bold", col = "grey20"),
                show_row_names = FALSE, width = unit(ncol(z) * 4.8, "mm"), height = unit(nrow(z) * 4.2, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.4), heatmap_legend_param = z_legend_param)
  save_heatmap(ht, file.path(outdir, paste0("3_top50_non_RA_genes_", lin_short[ln])),
               paste0(s[["RA"]], " vs ", s[["ctrl"]], ": the top ", n_top, " DE genes without the ", nrow(ra_removed[[ln]]),
                      " RA-response genes (", nrow(tab), " left)\nall 40 samples; bold = this lineage's groups"))
}

# ---- summary: top 20 not-RA-response genes per comparison (protein-coding, same expression filter as the top 50) ----
n_sum <- 20
summ[[paste0("top_", n_sum, "_not_RA_response_genes (log2FC)")]] <- sapply(seq_len(nrow(summ)), function(i) {
  s <- lineages[[summ$lineage[i]]]
  grp2 <- if (summ$comparison[i] == cmp_levels[1]) s[["ctrl"]] else s[["RAA"]]
  x <- de[de$lineage == summ$lineage[i] & de$comparison == summ$comparison[i] & de$class == "not RA-response" &
          de$biotype == "protein_coding", ]
  x <- x[pmax(gm[x$gene_id, grp2], gm[x$gene_id, s[["RA"]]]) >= min_top_expr, ]
  x <- head(x[order(-abs(x$log2FC)), ], n_sum)
  paste0(x$gene, " (", sprintf("%+.1f", x$log2FC), ")", collapse = ", ")
})
write.table(summ, file.path(outdir, "summary_DE_RA_response_vs_other.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Excel ----
wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
ct_fill <- c("switched on" = "#F4CFC6", "up" = "#FBE6DF", "down" = "#DDE2EF", "switched off" = "#B9C3DE")
add_sheet <- function(name, x, widths) {
  addWorksheet(wb, name)
  writeData(wb, name, x, headerStyle = hdr)
  freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
  addFilter(wb, name, rows = 1, cols = 1:ncol(x))
  setColWidths(wb, name, cols = 1:ncol(x), widths = widths)
}
add_sheet("Summary", summ, c(13, 16, 26, 8, 9, 10, 11, 45, 11, 12, 13, 70))
addStyle(wb, "Summary", wrap, rows = 2:(nrow(summ) + 1), cols = c(8, 12), gridExpand = TRUE)
for (ln in names(lineages)) {
  nm <- paste0("Top50_non_RA_", lin_short[ln])
  t <- top_tabs[[ln]]
  add_sheet(nm, t, c(7, 10, 28, 11, 9, 9, 11, 11, 11, 9, 8, 30, 24, 13, 18, 30, 60))
  addStyle(wb, nm, wrap, rows = 2:(nrow(t) + 1), cols = c(3, 12, 13, 16, 17), gridExpand = TRUE, stack = TRUE)
  for (k in names(ct_fill)) {
    r <- which(t[["change with RA"]] == k) + 1
    if (length(r)) addStyle(wb, nm, createStyle(fgFill = ct_fill[[k]]), rows = r, cols = 4, stack = TRUE)
  }
}
rr <- do.call(rbind, lapply(names(ra_removed), function(ln) data.frame(lineage = ln, ra_removed[[ln]])))
rr$log2FC <- round(rr$log2FC, 2)
add_sheet("Top50_RA_genes_removed", rr, c(14, 7, 12, 9, 34))
all_de <- de[de$DE != "ns", c("lineage", "comparison", "contrast", "gene", "gene_id", "biotype", "baseMean", "log2FC", "padj",
                             "DE", "class", "RA_reason")]
all_de <- all_de[order(all_de$comparison, all_de$lineage, all_de$class, -abs(all_de$log2FC)), ]
all_de$baseMean <- round(all_de$baseMean, 1); all_de$log2FC <- round(all_de$log2FC, 2); all_de$padj <- signif(all_de$padj, 3)
add_sheet("All_DE_genes", all_de, c(13, 16, 26, 12, 17, 15, 9, 8, 9, 6, 16, 30))
sh <- gene_class[gene_class$RA_response, c("gene", "gene_id", "biotype", "RA_reason", "shared_RA_response")]
sh <- merge(sh, ra_known, by = "gene", all.x = TRUE)
sh$references <- ifelse(is.na(sh$references), "", sh$references); sh$role <- ifelse(is.na(sh$role), "", sh$role)
sh <- data.frame(sh, setNames(lapply(names(lineages), function(ln) {
  y <- ra_ctrl[ra_ctrl$lineage == ln, ]; round(y$log2FC[match(sh$gene_id, y$gene_id)], 2) }),
  paste("log2FC +RA vs untreated,", lin_short)), check.names = FALSE)
sh <- sh[order(sh$RA_reason, sh$gene), ]
add_sheet("RA_response_genes", sh, c(12, 17, 15, 30, 22, 55, 10, 11, 11, 11))
used <- unique(unlist(strsplit(ra_known$references, ";\\s*")))
add_sheet("References", setNames(refs[refs$key %in% used, ], c("Key", "Citation")), c(6, 150))
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "What RA changes in each lineage (07_differential_expression/03_RA_difference_in_lineage).",
  "Lineages: Day 2 LPM (LPM / LPM+RA / LPM+RAA), Day 4 LBM (LBM / LBM+RA / LBM+RAA), Day 4 Cardiac (Cardiac / Gut Mesoderm / Cardiac+RAA).",
  "Comparisons: +RA vs untreated and +RA vs +RAA (DESeq2 Wald on the 40-sample model, apeglm-shrunken log2FC; positive = higher",
  "  with +RA). DE = padj < 0.05 and |log2FC| > 1.",
  "RA-response gene = known RA target from the literature (RA_response_genes sheet, with references) OR changed by +RA vs",
  "  untreated in the same direction in all three lineages (shared RA response). Every other DE gene = not RA-response,",
  "  i.e. an effect of RA that depends on the lineage.",
  "Summary: number of DE genes per comparison, split into RA-response and not RA-response; known RA targets that change;",
  "  the top 20 not-RA-response genes of each comparison (protein-coding, largest |log2FC|, mean normalized count >= 30 in",
  "  one of the two groups compared; positive log2FC = higher with +RA).",
  "Top50_non_RA_<lineage>: the 50 protein-coding DE genes with the largest |log2FC| for +RA vs untreated in that lineage",
  "  (only genes with mean normalized count >= 30 in the untreated or the +RA group, so barely expressed genes do not fill the list), after",
  "  removing the RA-response genes (removed genes: Top50_RA_genes_removed). For each gene: how it changes with RA",
  "  (switched on = untreated < 10 and +RA >= 30 mean normalized reads; switched off = the reverse), mean normalized",
  "  counts, whether +RAA differs from +RA, whether RA also changes it in the other lineages (lineage specificity), the",
  "  group where it is highest, untreated groups expressing it (>= 50 reads), and known marker annotation from steps 7/8.",
  "All_DE_genes: every DE gene in every comparison, with its class.",
  "Figures: 1 volcano plots, 2 numbers of DE genes, 3 heatmaps of the remaining top-50 genes over all 40 samples.",
  "Literature list compiled by Claude (AI); citations checked against PubMed records, please verify before citing.")),
  headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 130)
saveWorkbook(wb, file.path(outdir, "RA_difference_in_lineage.xlsx"), overwrite = TRUE)
cat("done\n")
