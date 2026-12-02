# Step 11c: GO biological-process enrichment per group, without the +RAA groups (user, 2026-12-01; idea from
#   Nguyen et al. 2026 iScience, Fig. 7C-D: GO terms enriched among the genes high in each cell type).
#   Run with the new names only (scripts/new_names/run_new_names.R 11 -> new_names_06-13/11_pathway_enrichment/).
# Groups: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm (28 samples); DESeq2 refitted on these samples only.
#   (1) genes UP in each group vs the mean of the other mesoderm groups (hPSC: vs the 6 mesoderm groups)
#       (padj < 0.05, log2FC > 1, protein-coding,
#       mean normalized count >= 20 in the group)
#   (2) genes UP in one group of a pair (sister branches / RA effect), both directions
#   Over-representation test (fgsea::fora, hypergeometric, BH) against MSigDB GO:BP (msigdbr), gene sets of
#   10-500 genes; universe = protein-coding genes in the model. Redundant terms (Jaccard > 0.5 of the overlapping
#   genes with a better-ranked term) are hidden in the dot plots, not in the tables.
#   (3) panel of chosen terms (heart, vessels, limb, splanchnic organs, RA / patterning) across all groups and pairs.
# Outputs (11_pathway_enrichment/GO_enrichment_without_RAA/): 1_GO_top_terms_per_group, 2_GO_dotplot_<group>,
#   3_GO_selected_terms_per_group, 4_GO_selected_terms_pairwise (.pdf/.png), GO_enrichment.xlsx
suppressPackageStartupMessages({ library(DESeq2); library(fgsea); library(msigdbr); library(ggplot2); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "11_pathway_enrichment/GO_enrichment_without_RAA")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title, seq_cols
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # save_heatmap
groups <- group_levels[!grepl("\\+RAA$", group_levels)]

max_padj <- 0.05; min_lfc <- 1; min_expr <- 20; n_top_cmp <- 5; n_top_grp <- 10
pairs <- list(c("LPM", "hPSC"), c("LPM+RA", "LPM"), c("LBM", "LPM"), c("Cardiac", "LPM"), c("Cardiac", "LBM"),
              c("LBM+RA", "LBM"), c("Gut Mesoderm", "Cardiac"))

# ---- DESeq2 on the 28 samples ----
ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
ss  <- ss[ss$group %in% groups, ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-") & rowSums(m >= 10) >= 4, ]
ss$g <- factor(make.names(ss$group), levels = make.names(groups))
dds <- DESeq(DESeqDataSetFromMatrix(m, ss, ~ 0 + g), quiet = TRUE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
nc <- counts(dds, normalized = TRUE)
gmean <- sapply(groups, function(x) rowMeans(nc[, ss$group == x, drop = FALSE]))
universe <- rownames(dds)[info$gene_biotype %in% "protein_coding" & !is.na(info$gene_name)]
cn <- resultsNames(dds)                                   # gX for every group
up_genes <- function(v, grp) {                            # v = numeric contrast over the group coefficients
  r <- results(dds, contrast = v)
  ok <- !is.na(r$padj) & r$padj < max_padj & r$log2FoldChange > min_lfc & gmean[, grp] >= min_expr
  intersect(rownames(r)[ok], universe)
}
sets_up <- list()
for (g in groups) {   # reference = mean of the other mesoderm groups (hPSC left out, else every mesoderm group looks
                      # "up" in generic mesoderm genes); hPSC itself vs the mean of all 6 mesoderm groups
  ref <- setdiff(if (g == "hPSC") groups else setdiff(groups, "hPSC"), g)
  v <- (cn == paste0("g", make.names(g))) - (cn %in% paste0("g", make.names(ref))) / length(ref)
  sets_up[[g]] <- up_genes(v, g)
}
ref_txt <- "mesoderm groups: vs the mean of the other 5 mesoderm groups (hPSC not in the reference); hPSC: vs the mean of the 6 mesoderm groups"
for (p in pairs) for (k in 1:2) {
  a <- p[k]; b <- p[3 - k]
  v <- (cn == paste0("g", make.names(a))) - (cn == paste0("g", make.names(b)))
  sets_up[[paste0(a, " > ", b)]] <- up_genes(v, a)
}
cat("up genes per set:\n"); print(sapply(sets_up, length))

# ---- GO:BP over-representation ----
go <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
go <- go[go$ensembl_gene %in% universe, ]
pw <- lapply(split(go$ensembl_gene, go$gs_name), unique)
pretty <- function(s) { s <- tolower(gsub("_", " ", sub("^GOBP_", "", s))); paste0(toupper(substr(s, 1, 1)), substring(s, 2)) }
sym <- setNames(info$gene_name, info$GeneID)
ora <- lapply(names(sets_up), function(s) {
  f <- fora(pw, sets_up[[s]], universe = universe, minSize = 10, maxSize = 500)
  f <- f[order(f$pval), ]
  data.frame(set = s, term = f$pathway, GO_term = pretty(f$pathway), padj = f$padj, pval = f$pval,
             overlap = f$overlap, set_size = f$size, n_up = length(sets_up[[s]]),
             gene_ratio = f$overlap / length(sets_up[[s]]),
             fold_enrichment = (f$overlap / length(sets_up[[s]])) / (f$size / length(universe)),
             genes = sapply(f$overlapGenes, function(x) paste(sort(sym[x]), collapse = ", ")),
             gene_ids = I(f$overlapGenes))
})
names(ora) <- names(sets_up)
nonredundant <- function(x, n) {                          # best-ranked terms, skipping near-duplicates
  x <- x[x$padj < max_padj, ]; keep <- integer(0)
  for (i in seq_len(nrow(x))) {
    gi <- x$gene_ids[[i]]
    if (!any(sapply(keep, function(j) { gj <- x$gene_ids[[j]]; length(intersect(gi, gj)) / length(union(gi, gj)) > 0.5 }))) keep <- c(keep, i)
    if (length(keep) == n) break
  }
  x[keep, ]
}

# ---- (1) top terms per group, compared across groups (clusterProfiler compareCluster style) ----
top <- do.call(rbind, lapply(groups, function(g) { x <- nonredundant(ora[[g]], n_top_cmp); if (nrow(x)) x$from <- g; x }))
terms <- unique(top$term)
d1 <- do.call(rbind, lapply(groups, function(g) { x <- ora[[g]][ora[[g]]$term %in% terms & ora[[g]]$padj < max_padj, ]; x$group <- g; x }))
d1$group <- factor(d1$group, levels = groups)
d1$GO_term <- factor(d1$GO_term, levels = rev(pretty(terms)))
d1$nlp <- pmin(-log10(d1$padj), 20)
xlab_n <- setNames(paste0(sub("\nDay", "\nday", group_title(groups)), "\n(", sapply(sets_up[groups], length), " genes)"), groups)
p1 <- ggplot(d1, aes(group, GO_term)) +
  geom_point(aes(size = gene_ratio, colour = nlp)) +
  scale_colour_gradientn(colours = seq_cols[-1], name = expression(-log[10]~"adj. p"), limits = c(-log10(max_padj), 20)) +
  scale_size_continuous(range = c(1.5, 6), name = "Gene ratio") +
  scale_x_discrete(labels = xlab_n, drop = FALSE) +
  labs(x = NULL, y = NULL, title = "GO biological processes enriched in the genes up in each group",
       subtitle = paste0("Up = vs the mean of the other mesoderm groups (hPSC: vs all 6 mesoderm groups; padj < ", max_padj, ", log2FC > ", min_lfc,
                         ", protein-coding). Top ", n_top_cmp, " non-redundant terms per group; dots only where padj < ", max_padj, ".")) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(colour = group_pal[groups], face = "bold"), panel.grid.major = element_line(colour = "grey92"),
        plot.title.position = "plot", plot.subtitle = element_text(size = 8, colour = "grey30"))
h1 <- 2 + 0.2 * length(terms)
ggsave(file.path(outdir, "1_GO_top_terms_per_group.pdf"), p1, width = 10, height = h1)
ggsave(file.path(outdir, "1_GO_top_terms_per_group.png"), p1, width = 10, height = h1, dpi = 300)

# ---- (2) one dot plot per group (like the paper's panels) ----
for (i in seq_along(groups)) {
  g <- groups[i]; x <- nonredundant(ora[[g]], n_top_grp)
  if (!nrow(x)) next
  x$GO_term <- factor(x$GO_term, levels = rev(x$GO_term))
  p <- ggplot(x, aes(gene_ratio, GO_term)) +
    geom_segment(aes(x = 0, xend = gene_ratio, yend = GO_term), colour = "grey85") +
    geom_point(aes(size = overlap, colour = pmin(-log10(padj), 20))) +
    scale_colour_gradientn(colours = seq_cols[-1], name = expression(-log[10]~"adj. p"), limits = c(-log10(max_padj), 20)) +
    scale_size_continuous(range = c(2, 6), name = "Genes") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1)), limits = c(0, NA)) +
    labs(x = "Gene ratio (genes in term / up genes)", y = NULL, title = paste("Up in", g),
         subtitle = paste0(length(sets_up[[g]]), " genes up vs the other mesoderm groups; top ", n_top_grp, " non-redundant GO:BP terms")) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(colour = group_pal[[g]], face = "bold"), plot.title.position = "plot",
          plot.subtitle = element_text(size = 8, colour = "grey30"))
  base <- file.path(outdir, paste0("2_GO_dotplot_", i, "_", gsub("[^A-Za-z0-9+-]+", "_", g)))
  ggsave(paste0(base, ".pdf"), p, width = 7.5, height = 4.2); ggsave(paste0(base, ".png"), p, width = 7.5, height = 4.2, dpi = 300)
}

# ---- (3) selected terms: is the expected biology enriched where we expect it? ----
sel <- rbind(
  data.frame(theme = "Early / mesoderm", term = c("GASTRULATION", "MESODERM_DEVELOPMENT", "LATERAL_MESODERM_DEVELOPMENT",
                                                  "SOMATIC_STEM_CELL_POPULATION_MAINTENANCE")),
  data.frame(theme = "Heart", term = c("HEART_DEVELOPMENT", "HEART_FIELD_SPECIFICATION", "SECONDARY_HEART_FIELD_SPECIFICATION",
                                       "EMBRYONIC_HEART_TUBE_DEVELOPMENT", "CARDIAC_CHAMBER_DEVELOPMENT", "CARDIAC_SEPTUM_DEVELOPMENT",
                                       "CARDIOCYTE_DIFFERENTIATION", "CARDIAC_MUSCLE_TISSUE_DEVELOPMENT")),
  data.frame(theme = "Vessels / blood", term = c("VASCULATURE_DEVELOPMENT", "BLOOD_VESSEL_MORPHOGENESIS", "ENDOTHELIUM_DEVELOPMENT",
                                                 "VASCULOGENESIS", "HEMOPOIESIS")),
  data.frame(theme = "Limb / skeleton", term = c("APPENDAGE_DEVELOPMENT", "EMBRYONIC_APPENDAGE_MORPHOGENESIS", "FORELIMB_MORPHOGENESIS",
                                                 "HINDLIMB_MORPHOGENESIS", "LIMB_BUD_FORMATION", "PROXIMAL_DISTAL_PATTERN_FORMATION",
                                                 "SKELETAL_SYSTEM_DEVELOPMENT", "CARTILAGE_DEVELOPMENT", "MESENCHYME_DEVELOPMENT")),
  data.frame(theme = "Splanchnic organs", term = c("DIGESTIVE_SYSTEM_DEVELOPMENT", "EMBRYONIC_DIGESTIVE_TRACT_DEVELOPMENT",
                                                   "RESPIRATORY_SYSTEM_DEVELOPMENT", "LUNG_MORPHOGENESIS", "SMOOTH_MUSCLE_TISSUE_DEVELOPMENT",
                                                   "DIAPHRAGM_DEVELOPMENT", "SPLEEN_DEVELOPMENT", "RENAL_SYSTEM_DEVELOPMENT")),
  data.frame(theme = "RA / patterning", term = c("RESPONSE_TO_RETINOIC_ACID", "RETINOIC_ACID_METABOLIC_PROCESS",
                                                 "ANTERIOR_POSTERIOR_PATTERN_SPECIFICATION")))
sel$term <- paste0("GOBP_", sel$term)
miss <- setdiff(sel$term, names(pw)); if (length(miss)) cat("selected terms not in GO:BP (10-500 genes):", miss, "\n")
sel <- sel[sel$term %in% unique(unlist(lapply(ora, `[[`, "term"))), ]
sel_mat <- function(cols, what) sapply(cols, function(s) { x <- ora[[s]]; x[[what]][match(sel$term, x$term)] })
sel_heatmap <- function(cols, col_lab, base, title, col_col, gap = unit(rep(1, length(cols) - 1), "mm")) {
  pj <- sel_mat(cols, "padj"); ov <- sel_mat(cols, "overlap"); pj[is.na(pj)] <- 1; ov[is.na(ov)] <- 0
  z <- pmin(-log10(pj), 10); dimnames(z) <- list(pretty(sel$term), col_lab)
  ht <- Heatmap(z, name = "-log10 adj. p", col = circlize::colorRamp2(c(0, -log10(max_padj), 4, 10), c("#F7F7F5", "#E6EAF2", "#8491B4", "#1F2D4F")),
                cluster_rows = FALSE, cluster_columns = FALSE, row_split = factor(sel$theme, levels = unique(sel$theme)),
                row_title_rot = 0, row_title_gp = gpar(fontsize = 9, fontface = "bold"), row_gap = unit(1.5, "mm"),
                row_names_side = "right", row_names_gp = gpar(fontsize = 8.5), show_column_names = FALSE,
                column_split = factor(seq_along(cols)), column_title = col_lab, column_gap = gap,
                column_title_gp = gpar(fontsize = 8, col = col_col, fontface = "bold"),
                rect_gp = gpar(col = "white", lwd = 1), width = unit(ncol(z) * 15, "mm"), height = unit(nrow(z) * 5, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (pj[i, j] < max_padj)
                  grid.text(ov[i, j], x, y, gp = gpar(fontsize = 7, col = if (z[i, j] > 4) "white" else "grey15")),
                heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter", legend_width = unit(4, "cm")))
  save_heatmap(ht, base, title)
}
sel_heatmap(groups, sub("\nDay", "\nday", group_title(groups)), file.path(outdir, "3_GO_selected_terms_per_group"),
            paste0("Selected GO terms in the genes up in each group\n",
                   "(vs the other mesoderm groups; hPSC vs all mesoderm groups)\n",
                   "colour = -log10 adjusted p (capped at 10); number = up genes in the term (padj < ", max_padj, ")"),
            group_pal[groups])
pcols <- unlist(lapply(pairs, function(p) c(paste0(p[1], " > ", p[2]), paste0(p[2], " > ", p[1]))))
sel_heatmap(pcols, gsub(" > ", "\n>\n", pcols), file.path(outdir, "4_GO_selected_terms_pairwise"),
            paste0("Selected GO terms in the genes up in one group of each pair (A > B = higher in A)\n",
                   "colour = -log10 adjusted p (capped at 10); number = up genes in the term, shown where padj < ", max_padj),
            group_pal[sub(" > .*", "", pcols)], gap = unit(rep(c(0.6, 3), length.out = length(pcols) - 1), "mm"))

# ---- Excel ----
wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
tab <- function(x) x[x$padj < max_padj, c("set", "GO_term", "term", "padj", "fold_enrichment", "overlap", "set_size", "n_up", "genes")]
fmt <- function(x) { x$padj <- signif(x$padj, 3); x$fold_enrichment <- round(x$fold_enrichment, 2); x }
add <- function(sh, x, w) { addWorksheet(wb, sh); writeData(wb, sh, x, headerStyle = hdr); freezePane(wb, sh, firstRow = TRUE)
  addFilter(wb, sh, rows = 1, cols = seq_along(x)); setColWidths(wb, sh, cols = seq_along(x), widths = w) }
w <- c(16, 50, 45, 10, 9, 8, 8, 7, 120)
add("per_group", fmt(do.call(rbind, lapply(ora[groups], tab))), w)
add("pairwise", fmt(do.call(rbind, lapply(ora[pcols], tab))), w)
pj <- sel_mat(c(groups, pcols), "padj")
add("selected_terms", data.frame(theme = sel$theme, GO_term = pretty(sel$term), signif(pj, 3), check.names = FALSE),
    c(18, 45, rep(11, ncol(pj))))
ug <- lapply(sets_up, function(x) sort(sym[x]))
add("up_genes", as.data.frame(lapply(ug, function(x) c(x, rep("", max(lengths(ug)) - length(x)))), check.names = FALSE),
    rep(14, length(ug)))
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "GO biological-process enrichment without the +RAA groups (11_pathway_enrichment/GO_enrichment_without_RAA); idea from",
  "  Nguyen et al. 2026 iScience (doi:10.1016/j.isci.2025.114482), Fig. 7C-D.",
  paste0("Samples: ", paste(groups, collapse = ", "), " (4 replicates each). DESeq2 refitted on these 28 samples (design ~0 + group)."),
  paste0("per_group: genes up in the group; ", ref_txt, "."),
  "pairwise: genes up in A vs B ('A > B').",
  paste0("  Up = padj < ", max_padj, ", log2FC > ", min_lfc, ", protein-coding, mean normalized count >= ", min_expr, " in the group."),
  "Test: over-representation (fgsea::fora, hypergeometric) against MSigDB GO:BP (msigdbr 2026.1), sets of 10-500 genes;",
  "  universe = protein-coding genes in the model; padj = Benjamini-Hochberg over all tested terms. Only terms with padj < 0.05 listed.",
  "  fold_enrichment = (overlap / n_up) / (set_size / universe size); genes = up genes in the term.",
  "selected_terms: adjusted p of chosen terms (heart, vessels, limb, splanchnic organs, RA) for every group and pair (1 = not enriched).",
  "Figures: 1 top 5 non-redundant terms per group compared across groups; 2 top 10 per group; 3 / 4 selected terms per group / pair.",
  "  Non-redundant = a term is hidden if > 50% of its up genes (Jaccard) overlap a better-ranked term (tables keep all terms).")),
  headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 130)
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1))
saveWorkbook(wb, file.path(outdir, "GO_enrichment.xlsx"), overwrite = TRUE)
cat("done\n")
