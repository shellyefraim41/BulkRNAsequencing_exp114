# Step 11: Wnt, BMP, FGF and RA pathway activity across the 10 groups.
# Two readouts:
#   (a) target-gene score per sample: mean z-score (VST, across all 40 samples) of curated, literature-backed
#       transcriptional targets of each pathway (pathway_target_genes.tsv, pathway_references.tsv); a target set is
#       the best readout of how active a pathway is, because most targets are feedback genes induced by the pathway.
#   (b) GSEA (fgsea, ranked by the DESeq2 Wald statistic) of the curated target sets and published Wnt / BMP / FGF / RA
#       gene sets (MSigDB: Hallmark, GO biological process, Reactome, KEGG, PID, Willert 2002 Wnt3a response)
#       for the differentiation steps and the +RA / +RAA contrasts.
# Pathway components (ligands, receptors, inhibitors; pathway_components.tsv) are shown as a heatmap for context.
# Outputs (11_pathway_enrichment/):
#   1_target_gene_scores           score per sample, one panel per pathway
#   2_target_genes_heatmap         curated target genes, all 40 samples (z-score VST)
#   3_pathway_components_heatmap   expressed ligands / receptors / inhibitors, all 40 samples
#   4_GSEA_Wnt_BMP_FGF_RA           normalized enrichment score per gene set and contrast
#   5_target_genes_log2FC          log2FC of every target gene in every contrast (* = DE)
#   Pathway_enrichment.xlsx        summary per contrast, GSEA tables, scores, gene lists, references, README
suppressPackageStartupMessages({ library(DESeq2); library(fgsea); library(msigdbr); library(ggplot2); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/11_pathway_enrichment")
outdir <- file.path(proj, "11_pathway_enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, z_legend_param, save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
sym <- ifelse(is.na(info$gene_name) | info$gene_name == "", info$GeneID, info$gene_name)
tg   <- read.delim(file.path(here, "pathway_target_genes.tsv"), check.names = FALSE)
refs <- read.delim(file.path(here, "pathway_references.tsv"), check.names = FALSE)
comp <- read.delim(file.path(here, "pathway_components.tsv"), check.names = FALSE)
comp <- do.call(rbind, lapply(seq_len(nrow(comp)), function(i)
  data.frame(gene = strsplit(comp$genes[i], " ")[[1]], pathway = comp$pathway[i], role = comp$role[i])))
stopifnot(unlist(strsplit(tg$references, ";\\s*")) %in% refs$key)

pathways <- c("Wnt", "BMP", "FGF", "RA")
pathway_pal <- c("Wnt" = "#3C5488", "BMP" = "#91A66B", "FGF" = "#B5739D", "RA" = "#E5A13B")
min_expr <- 20                     # a gene counts as expressed if its highest group mean normalized count >= 20
max_padj <- 0.05; min_lfc <- 1     # DE definition used in step 7
title_of <- function(g) sub("Gut Mesoderm", "Gut\nMesoderm", group_title(g))

t0 <- Sys.time(); tick <- function(msg) cat(sprintf("[%5.0f s] %s
", as.numeric(difftime(Sys.time(), t0, units = "secs")), msg))
nc  <- counts(dds, normalized = TRUE)
grp <- factor(dds$group, levels = group_levels)
gm  <- sapply(group_levels, function(g) rowMeans(nc[, grp == g, drop = FALSE]))
vs  <- assay(vst(dds, blind = TRUE))
zs  <- t(scale(t(vs)))
id_of <- function(g) rownames(dds)[match(g, sym)]
max_mean <- function(ids) { m <- rep(0, length(ids)); ok <- !is.na(ids); m[ok] <- apply(gm[ids[ok], , drop = FALSE], 1, max); m }
gm_rows <- function(ids) { m <- matrix(NA_real_, length(ids), ncol(gm), dimnames = list(NULL, colnames(gm))); ok <- !is.na(ids); m[ok, ] <- gm[ids[ok], ]; m }

# ---- (1) target-gene score per sample ----
tg$gene_id <- id_of(tg$gene)
tg$max_group_mean <- max_mean(tg$gene_id)
tg$expressed <- !is.na(tg$gene_id) & tg$max_group_mean >= min_expr
tg$used_in_score <- tg$in_score & tg$expressed
cat("target genes not expressed / not in the model:", paste(tg$gene[!tg$expressed], collapse = ", "), "\n")
score <- sapply(pathways, function(p) colMeans(zs[tg$gene_id[tg$used_in_score & tg$pathway == p], , drop = FALSE]))
sc_long <- data.frame(sample = rownames(score), group = factor(dds$group, levels = group_levels),
                      pathway = factor(rep(pathways, each = nrow(score)), levels = pathways), score = as.vector(score))
sc_mean <- aggregate(score ~ group + pathway, sc_long, mean)
n_used <- table(factor(tg$pathway[tg$used_in_score], levels = pathways))
strip_lab <- setNames(paste0(pathways, " target genes (", n_used, ": ",
                             sapply(pathways, function(p) paste(tg$gene[tg$used_in_score & tg$pathway == p], collapse = ", ")), ")"),
                      pathways)

p <- ggplot(sc_long, aes(group, score)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_col(data = sc_mean, aes(fill = group), width = 0.7, alpha = 0.45) +
  geom_point(aes(fill = group), shape = 21, size = 2.2, colour = "grey20", stroke = 0.3,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  facet_wrap(~pathway, ncol = 1, labeller = labeller(pathway = strip_lab)) +
  scale_fill_manual(values = group_pal, guide = "none") +
  scale_x_discrete(labels = title_of) +
  labs(x = NULL, y = "target-gene score\n(mean z-score of VST, across all 40 samples)",
       title = "Pathway activity read out by curated target genes",
       subtitle = "points = samples, bars = group mean; 0 = average of all 40 samples") +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), strip.text = element_text(hjust = 0),
                     panel.grid.major.x = element_blank())
ggsave(file.path(outdir, "1_target_gene_scores.png"), p, width = 12, height = 11.5, dpi = 200)
ggsave(file.path(outdir, "1_target_gene_scores.pdf"), p, width = 12, height = 11.5, device = cairo_pdf)

tick("scores done")
# ---- (2) DE contrasts (Wald statistic for GSEA, log2FC for the target heatmap) ----
contrasts <- data.frame(
  num  = c("LPM", "LBM", "Cardiac", "LPM+RA", "LBM+RA", "Gut Mesoderm", "LPM+RAA", "LBM+RAA", "Cardiac+RAA"),
  den  = c("hPSC", "LPM", "LPM", "LPM", "LBM", "Cardiac", "LPM", "LBM", "Cardiac"),
  type = rep(c("Differentiation", "+RA vs untreated", "+RAA vs untreated"), each = 3))
contrasts$name <- paste(contrasts$num, "vs", contrasts$den)
cmp_levels <- contrasts$name
res <- lapply(seq_len(nrow(contrasts)), function(i) {
  r <- results(dds, contrast = c("group_id", make.names(contrasts$num[i]), make.names(contrasts$den[i])))
  data.frame(gene_id = rownames(r), gene = sym, log2FC = r$log2FoldChange, stat = r$stat, padj = r$padj)
})
names(res) <- cmp_levels

tick("DE contrasts done")
# ---- (3) gene sets ----
msig <- rbind(msigdbr(species = "Homo sapiens", collection = "H"),
              msigdbr(species = "Homo sapiens", collection = "C2"),
              msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"))
sets <- data.frame(rbind(
  c("Wnt", "curated_Wnt_targets",                                  "Wnt targets (curated)"),
  c("Wnt", "WILLERT_WNT_SIGNALING",                                "Wnt3a response, human EC cells (Willert 2002)"),
  c("Wnt", "HALLMARK_WNT_BETA_CATENIN_SIGNALING",                  "Hallmark: Wnt / beta-catenin signaling"),
  c("Wnt", "GOBP_CANONICAL_WNT_SIGNALING_PATHWAY",                 "GO: canonical Wnt signaling"),
  c("Wnt", "GOBP_NEGATIVE_REGULATION_OF_CANONICAL_WNT_SIGNALING_PATHWAY", "GO: negative regulation of canonical Wnt"),
  c("Wnt", "GOBP_NON_CANONICAL_WNT_SIGNALING_PATHWAY",             "GO: non-canonical Wnt signaling"),
  c("Wnt", "REACTOME_TCF_DEPENDENT_SIGNALING_IN_RESPONSE_TO_WNT",  "Reactome: TCF-dependent signaling"),
  c("Wnt", "REACTOME_BETA_CATENIN_INDEPENDENT_WNT_SIGNALING",      "Reactome: beta-catenin-independent Wnt"),
  c("Wnt", "KEGG_WNT_SIGNALING_PATHWAY",                           "KEGG: Wnt signaling pathway"),
  c("BMP", "curated_BMP_targets",                                  "BMP targets (curated)"),
  c("BMP", "GOBP_RESPONSE_TO_BMP",                                 "GO: response to BMP"),
  c("BMP", "GOBP_POSITIVE_REGULATION_OF_BMP_SIGNALING_PATHWAY",    "GO: positive regulation of BMP signaling"),
  c("BMP", "GOBP_NEGATIVE_REGULATION_OF_BMP_SIGNALING_PATHWAY",    "GO: negative regulation of BMP signaling"),
  c("BMP", "REACTOME_SIGNALING_BY_BMP",                            "Reactome: signaling by BMP"),
  c("BMP", "PID_BMP_PATHWAY",                                      "PID: BMP pathway"),
  c("FGF", "curated_FGF_targets",                                  "FGF / ERK targets (curated)"),
  c("FGF", "GOBP_RESPONSE_TO_FIBROBLAST_GROWTH_FACTOR",            "GO: response to FGF"),
  c("FGF", "GOBP_FIBROBLAST_GROWTH_FACTOR_RECEPTOR_SIGNALING_PATHWAY", "GO: FGF receptor signaling"),
  c("FGF", "GOBP_NEGATIVE_REGULATION_OF_FIBROBLAST_GROWTH_FACTOR_RECEPTOR_SIGNALING_PATHWAY", "GO: negative regulation of FGFR signaling"),
  c("FGF", "REACTOME_SIGNALING_BY_FGFR",                           "Reactome: signaling by FGFR"),
  c("FGF", "REACTOME_SPRY_REGULATION_OF_FGF_SIGNALING",            "Reactome: SPRY regulation of FGF signaling"),
  c("FGF", "PID_FGF_PATHWAY",                                      "PID: FGF pathway"),
  c("RA",  "curated_RA_targets",                                   "RA targets (curated)"),
  c("RA",  "GOBP_RESPONSE_TO_RETINOIC_ACID",                       "GO: response to retinoic acid"),
  c("RA",  "GOBP_CELLULAR_RESPONSE_TO_RETINOIC_ACID",              "GO: cellular response to retinoic acid"),
  c("RA",  "GOBP_RETINOIC_ACID_RECEPTOR_SIGNALING_PATHWAY",        "GO: RA receptor signaling pathway"),
  c("RA",  "GOBP_RETINOIC_ACID_METABOLIC_PROCESS",                 "GO: RA metabolic process"),
  c("RA",  "REACTOME_SIGNALING_BY_RETINOIC_ACID",                  "Reactome: signaling by retinoic acid"),
  c("RA",  "PID_RETINOIC_ACID_PATHWAY",                            "PID: retinoic acid pathway")))
names(sets) <- c("pathway", "set", "label")
stopifnot(sets$set[!startsWith(sets$set, "curated")] %in% msig$gs_name)
gene_sets <- lapply(sets$set, function(s) {
  if (startsWith(s, "curated")) {
    p <- sub("curated_(.*)_targets", "\\1", s)
    return(tg$gene_id[tg$in_score & tg$pathway == p & !is.na(tg$gene_id)])
  }
  unique(msig$ensembl_gene[msig$gs_name == s])
})
names(gene_sets) <- sets$set
sets$size_in_MSigDB <- sapply(sets$set, function(s) if (startsWith(s, "curated")) NA else length(unique(msig$gene_symbol[msig$gs_name == s])))
sets$genes_in_this_data <- sapply(gene_sets, function(g) sum(g %in% rownames(dds)))
sets$source <- ifelse(startsWith(sets$set, "curated"), "this study (pathway_target_genes.tsv)",
                      msig$gs_collection_name[match(sets$set, msig$gs_name)])
sets$description <- ifelse(startsWith(sets$set, "curated"), "literature-backed direct / feedback targets (see Target_genes sheet)",
                           msig$gs_description[match(sets$set, msig$gs_name)])
sets$url <- ifelse(startsWith(sets$set, "curated"), "", msig$gs_url[match(sets$set, msig$gs_name)])
sets$url[sets$url == "" & !startsWith(sets$set, "curated")] <-
  paste0("https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/", sets$set[sets$url == "" & !startsWith(sets$set, "curated")], ".html")

tick("gene sets loaded")
# ---- (4) GSEA per contrast ----
gsea <- do.call(rbind, lapply(cmp_levels, function(cn) {
  r <- res[[cn]][!is.na(res[[cn]]$stat), ]
  st <- setNames(r$stat, r$gene_id)
  set.seed(1)
  f <- fgsea(gene_sets, st, minSize = 5, maxSize = 1000, nproc = 1)   # nproc = 1: worker start-up on Windows is slower than the test; default eps: p-values below ~1e-10 are reported as 1e-10
  data.frame(contrast = cn, type = contrasts$type[match(cn, contrasts$name)], set = f$pathway,
             NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
             leading_edge = sapply(f$leadingEdge, function(le) paste(sym[match(le, rownames(dds))], collapse = ", ")))
}))
gsea <- merge(sets[, c("pathway", "set", "label")], gsea, by = "set")
gsea$direction <- ifelse(gsea$padj < max_padj, ifelse(gsea$NES > 0, "up", "down"), "no clear change")

gp <- gsea
gp$pathway  <- factor(gp$pathway, levels = pathways)
gp$label    <- factor(gp$label, levels = rev(sets$label))
gp$contrast <- factor(gp$contrast, levels = cmp_levels)
gp$type     <- factor(gp$type, levels = unique(contrasts$type))
gp$sig      <- factor(ifelse(gp$padj < max_padj, "padj < 0.05", "not significant"), levels = c("padj < 0.05", "not significant"))
gp$mlog10   <- pmin(-log10(gp$padj), 6)
p <- ggplot(gp, aes(contrast, label)) +
  geom_point(aes(size = mlog10, fill = NES, alpha = sig, colour = sig), shape = 21, stroke = 0.5) +
  facet_grid(pathway ~ type, scales = "free", space = "free") +
  scale_fill_gradientn(colours = z_cols, limits = c(-3, 3), oob = scales::squish, name = "NES\n(+ = higher in the first group)") +
  scale_size_continuous(range = c(1.2, 7), limits = c(0, 6), breaks = c(1.3, 3, 6), labels = c("1.3", "3", ">= 6"),
                        name = "-log10 padj") +
  scale_alpha_manual(values = c("padj < 0.05" = 1, "not significant" = 0.35), name = NULL) +
  scale_colour_manual(values = c("padj < 0.05" = "grey10", "not significant" = "grey75"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 5, fill = "#A5B4D6"))) +
  labs(x = NULL, y = NULL, title = "GSEA of Wnt, BMP, FGF and RA gene sets",
       subtitle = paste0("genes ranked by the DESeq2 Wald statistic; padj = Benjamini-Hochberg over these ", nrow(sets), " sets per contrast")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom",
                     axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_line(colour = "grey93"))
ggsave(file.path(outdir, "4_GSEA_Wnt_BMP_FGF_RA.png"), p, width = 12, height = 11.5, dpi = 200)
ggsave(file.path(outdir, "4_GSEA_Wnt_BMP_FGF_RA.pdf"), p, width = 12, height = 11.5, device = cairo_pdf)

tick("GSEA done")
# ---- (5) heatmaps: target genes and pathway components over all 40 samples ----
expr_bar <- function(ids) anno_barplot(log2(apply(gm[ids, , drop = FALSE], 1, max) + 1), width = unit(18, "mm"), border = FALSE,
                                       bar_width = 0.75, gp = gpar(fill = "grey55", col = NA),
                                       axis_param = list(gp = gpar(fontsize = 7), at = c(0, 5, 10, 15), side = "bottom"))
sample_heatmap <- function(ids, labels, row_split, block_cols, note, title, base, row_h = 4.2) {
  z <- zs[ids, , drop = FALSE]
  left <- rowAnnotation(block = row_split, col = list(block = block_cols), show_legend = FALSE,
                        show_annotation_name = FALSE, simple_anno_size = unit(3, "mm"))
  right <- rowAnnotation(
    gene = anno_text(labels, gp = gpar(fontsize = 8.5, fontface = "italic"), location = 0, just = "left"),
    note = anno_text(note, gp = gpar(fontsize = 7.5, col = "grey40"), location = 0, just = "left"),
    expr = expr_bar(ids),
    annotation_label = list(gene = "", note = "", expr = "highest group mean\nlog2(norm. count+1)"),
    annotation_name_gp = gpar(fontsize = 7.5), annotation_name_side = "top", annotation_name_rot = 0,
    gap = unit(1.5, "mm"))
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun, left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = grp, column_gap = unit(1.2, "mm"),
                column_title = title_of(group_levels), column_title_gp = gpar(fontsize = 7.5),
                show_column_names = FALSE, row_split = row_split, cluster_row_slices = FALSE,
                cluster_rows = length(ids) > 2, clustering_distance_rows = "pearson", clustering_method_rows = "average",
                show_row_dend = FALSE, row_gap = unit(2, "mm"), row_title_rot = 0,
                row_title_gp = gpar(fontsize = 8.5, fontface = "bold", col = "grey20"), show_row_names = FALSE,
                width = unit(ncol(z) * 4.8, "mm"), height = unit(length(ids) * row_h, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.4), heatmap_legend_param = z_legend_param)
  save_heatmap(ht, base, title)
}

tx <- tg[tg$expressed, ]
tx_split <- factor(paste(tx$pathway, "targets"), levels = paste(pathways, "targets"))
sample_heatmap(tx$gene_id, tx$gene, tx_split, setNames(pathway_pal, paste(pathways, "targets")),
               ifelse(tx$in_score, "", paste0("not in score (", tx$not_in_score_because, ")")),
               paste0("Curated Wnt / BMP / FGF / RA target genes (", nrow(tx), " expressed of ", nrow(tg), "), all 40 samples",
                      if (any(!tg$expressed)) paste0("\nnot expressed: ", paste(tg$gene[!tg$expressed], collapse = ", "))),
               file.path(outdir, "2_target_genes_heatmap"))

comp$gene_id <- id_of(comp$gene)
comp$max_group_mean <- max_mean(comp$gene_id)
comp$expressed <- !is.na(comp$gene_id) & comp$max_group_mean >= min_expr
show_anyway <- "FGF8"   # below the expression cut-off, shown on request (limb AER ligand)
cx <- comp[comp$expressed | (comp$gene %in% show_anyway & !is.na(comp$gene_id)), ]
blk_levels <- unique(paste0(comp$pathway, "\n", comp$role))
blk_levels <- blk_levels[blk_levels %in% paste0(cx$pathway, "\n", cx$role)]
cx_split <- factor(paste0(cx$pathway, "\n", cx$role), levels = blk_levels)
sample_heatmap(cx$gene_id, cx$gene, cx_split, setNames(pathway_pal[sub("\n.*", "", blk_levels)], blk_levels),
               ifelse(cx$expressed, "", sprintf("low (highest group mean %.0f, below cut-off)", cx$max_group_mean)),
               paste0("Wnt / BMP / FGF / RA pathway components expressed in Exp 114 (", sum(cx$expressed), " of ", nrow(comp),
                      " genes; highest group mean >= ", min_expr, "; plus ", paste(cx$gene[!cx$expressed], collapse = ", "),
                      " shown although low), all 40 samples"),
               file.path(outdir, "3_pathway_components_heatmap"), row_h = 3.8)

# ---- (6) log2FC of the target genes in every contrast ----
lfc  <- sapply(cmp_levels, function(cn) res[[cn]]$log2FC[match(tx$gene_id, res[[cn]]$gene_id)])
padj <- sapply(cmp_levels, function(cn) res[[cn]]$padj[match(tx$gene_id, res[[cn]]$gene_id)])
padj[is.na(padj)] <- 1
is_de <- padj < max_padj & abs(lfc) > min_lfc
rownames(lfc) <- tx$gene
lfc_fun <- colorRamp2(c(-4, -2, 0, 2, 4), z_cols)
ht <- Heatmap(lfc, name = "log2FC", col = lfc_fun,
              left_annotation = rowAnnotation(block = tx_split, col = list(block = setNames(pathway_pal, paste(pathways, "targets"))),
                                              show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3, "mm")),
              cell_fun = function(j, i, x, y, w, h, fill) if (is_de[i, j]) grid.text("*", x, y - unit(0.6, "mm"), gp = gpar(fontsize = 11, col = "grey10")),
              cluster_columns = FALSE, cluster_rows = FALSE,
              column_split = factor(contrasts$type, levels = unique(contrasts$type)), column_gap = unit(2.5, "mm"),
              column_title = sub(" vs ", " vs\n", unique(contrasts$type)),
              column_title_gp = gpar(fontsize = 9, fontface = "bold"), column_names_rot = 40, column_names_gp = gpar(fontsize = 8.5),
              row_split = tx_split, row_gap = unit(2, "mm"), row_title_rot = 0,
              row_title_gp = gpar(fontsize = 8.5, fontface = "bold", col = "grey20"),
              row_names_side = "right", row_names_gp = gpar(fontsize = 8.5, fontface = "italic"),
              width = unit(ncol(lfc) * 12, "mm"), height = unit(nrow(lfc) * 4.2, "mm"),
              rect_gp = gpar(col = "white", lwd = 0.5),
              heatmap_legend_param = list(direction = "horizontal", at = -4:4, legend_width = unit(40, "mm")))
save_heatmap(ht, file.path(outdir, "5_target_genes_log2FC"),
             paste0("Target genes: log2 fold change per contrast\n(first group vs second; * = DE, padj < ", max_padj,
                    ", |log2FC| > ", min_lfc, ")"))

tick("heatmaps done")
# ---- (7) Excel ----
fmt_set <- function(cn, s) { x <- gsea[gsea$contrast == cn & gsea$set == s, ]
  sprintf("%s (NES %.2f, padj %s)", x$direction, x$NES, formatC(x$padj, format = "g", digits = 2)) }
summ <- do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
  cn <- contrasts$name[i]
  out <- data.frame(contrast = cn, type = contrasts$type[i], check.names = FALSE)
  for (pw in pathways) {
    sm <- sc_mean[sc_mean$pathway == pw, ]
    a <- sm$score[sm$group == contrasts$num[i]]; b <- sm$score[sm$group == contrasts$den[i]]
    x <- gsea[gsea$contrast == cn & gsea$pathway == pw, ]
    out[[paste0(pw, ": target score (second -> first group)")]] <- sprintf("%.2f -> %.2f (%+.2f)", b, a, a - b)
    out[[paste0(pw, ": curated targets GSEA")]] <- fmt_set(cn, paste0("curated_", pw, "_targets"))
    out[[paste0(pw, ": other gene sets (padj < 0.05)")]] <- sprintf("%d up, %d down of %d", sum(x$direction == "up" & !startsWith(x$set, "curated")),
                                                                    sum(x$direction == "down" & !startsWith(x$set, "curated")),
                                                                    sum(!startsWith(x$set, "curated")))
  }
  out
}))

tg_x <- data.frame(tg[, c("gene", "pathway", "role", "references")], used_in_score = tg$used_in_score,
                   expressed = tg$expressed, round(gm_rows(tg$gene_id), 1), check.names = FALSE)
tg_x$references <- sapply(strsplit(tg$references, ";\\s*"), function(k) paste(refs$citation[match(k, refs$key)], collapse = "\n"))
tg_x <- data.frame(tg_x[, 1:3], "reference keys" = tg$references, tg_x[, -(1:3)], check.names = FALSE)
fc_x <- data.frame(gene = tx$gene, pathway = tx$pathway, check.names = FALSE)
for (cn in cmp_levels) {
  fc_x[[paste("log2FC", cn)]] <- round(lfc[, cn], 2)
  fc_x[[paste("padj", cn)]] <- signif(padj[, cn], 3)
}
comp_x <- data.frame(comp[, c("gene", "pathway", "role", "expressed")], round(gm_rows(comp$gene_id), 1),
                     check.names = FALSE)
sc_x <- data.frame(sample = rownames(score), group = dds$group, round(score, 3), check.names = FALSE)
sc_g <- reshape(sc_mean, idvar = "group", timevar = "pathway", direction = "wide")
names(sc_g) <- sub("score\\.", "", names(sc_g)); sc_g[pathways] <- round(sc_g[pathways], 3)
gsea_x <- gsea[order(match(gsea$contrast, cmp_levels), match(gsea$set, sets$set)),
               c("contrast", "type", "pathway", "label", "set", "size", "NES", "pval", "padj", "direction", "leading_edge")]
gsea_x$NES <- round(gsea_x$NES, 3); gsea_x$pval <- signif(gsea_x$pval, 3); gsea_x$padj <- signif(gsea_x$padj, 3)
names(gsea_x)[names(gsea_x) == "leading_edge"] <- "leading-edge genes (drive the enrichment)"

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
dir_fill <- c("up" = "#F4CFC6", "down" = "#C9D3E8")
add_sheet <- function(name, x, widths, wrap_cols = NULL) {
  addWorksheet(wb, name)
  writeData(wb, name, x, headerStyle = hdr)
  freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
  setColWidths(wb, name, cols = seq_along(widths), widths = widths)
  if (!is.null(wrap_cols)) addStyle(wb, name, wrap, rows = 2:(nrow(x) + 1), cols = wrap_cols, gridExpand = TRUE)
}
colour_dir <- function(name, x, cols) for (j in cols) for (k in names(dir_fill)) {
  r <- which(startsWith(as.character(x[[j]]), k)) + 1
  if (length(r)) addStyle(wb, name, createStyle(fgFill = dir_fill[[k]], wrapText = TRUE, valign = "top"), rows = r, cols = j, gridExpand = TRUE)
}
add_sheet("Summary", summ, c(24, 18, rep(c(22, 30, 20), length(pathways))), wrap_cols = 1:ncol(summ))
colour_dir("Summary", summ, grep("curated targets GSEA", names(summ)))
add_sheet("GSEA", gsea_x, c(22, 18, 8, 40, 45, 6, 7, 9, 9, 14, 80), wrap_cols = 11)
addFilter(wb, "GSEA", rows = 1, cols = 1:ncol(gsea_x))
colour_dir("GSEA", gsea_x, which(names(gsea_x) == "direction"))
add_sheet("Target_score_group_mean", sc_g, c(16, 10, 10, 10))
add_sheet("Target_score_per_sample", sc_x, c(30, 16, 10, 10, 10))
add_sheet("Target_genes", tg_x, c(9, 8, 50, 12, 70, 8, 9, rep(9, length(group_levels))), wrap_cols = c(3, 5))
conditionalFormatting(wb, "Target_genes", cols = which(names(tg_x) %in% group_levels), rows = 2:(nrow(tg_x) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")
add_sheet("Target_genes_log2FC", fc_x, c(9, 8, rep(c(10, 9), length(cmp_levels))))
conditionalFormatting(wb, "Target_genes_log2FC", cols = grep("^log2FC", names(fc_x)), rows = 2:(nrow(fc_x) + 1),
                      style = c("#3C5488", "#F7F7F5", "#C2402B"), rule = c(-3, 0, 3), type = "colourScale")
add_sheet("Pathway_components", comp_x, c(9, 8, 26, 9, rep(9, length(group_levels))))
addFilter(wb, "Pathway_components", rows = 1, cols = 1:ncol(comp_x))
conditionalFormatting(wb, "Pathway_components", cols = which(names(comp_x) %in% group_levels), rows = 2:(nrow(comp_x) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")
add_sheet("Gene_sets", sets, c(8, 45, 40, 10, 10, 30, 70, 60), wrap_cols = 7)
add_sheet("References", setNames(refs, c("Key", "Citation")), c(6, 150))
add_sheet("README", data.frame(Notes = c(
  "Wnt, BMP, FGF and RA pathway activity in Exp 114 (11_pathway_enrichment, script scripts/11_pathway_enrichment/01_pathway_enrichment.R).",
  "Target-gene score: for each pathway, the mean z-score (VST, z across all 40 samples) of its curated target genes",
  "  (Target_genes sheet; only genes expressed with a highest group mean >= 20 normalized counts). Targets that also mark a",
  "  lineage or body position are shown but left out of the score (column not_in_score_because): MSX1 / MSX2 (BMP; LBM markers),",
  "  HOXA1 / HOXB1 / HOXB4 / HOXD4 / CDX1 (RA; axial identity genes), MEIS1 / MEIS2 (RA; limb markers), CYP26C1 (RA induction less",
  "  established). Most of the scored targets are feedback genes that the pathway itself induces (AXIN2, NKD1, NOTUM, SP5;",
  "  ID1-4, SMAD6/7; SPRY, DUSP6, ETV4/5; CYP26A1/B1, DHRS3, RARB), so they report signalling activity rather than the presence",
  "  of pathway components. 0 = average of all samples; +1 = targets ~1 SD above average.",
  "RA targets are the literature list from step 7 (ra_response_genes.tsv) only, not the 'shared RA response' genes defined from",
  "  this dataset, so the RA score is not circular. The +RA groups are a positive control: their RA score should be high.",
  "GSEA: fgsea on genes ranked by the DESeq2 Wald statistic (design ~group, all 40 samples). NES > 0 = gene set higher in the first",
  paste0("  group of the contrast. padj = Benjamini-Hochberg over the ", nrow(sets), " gene sets tested per contrast (a hypothesis-driven test, not a"),
  "  genome-wide screen). direction: up / down if padj < 0.05.",
  "Gene sets: the curated target sets plus published sets from MSigDB (msigdbr 26.1.1). GO 'response to' / 'signaling pathway' and",
  "  KEGG / Reactome / PID sets list pathway components and regulators, not only targets: a change in them can mean the cells make",
  "  more of the pathway machinery, not that signalling is higher. The curated target sets and the Willert 2002 Wnt3a response",
  "  set are the best readouts of signalling activity.",
  "FGF / ERK targets also respond to other receptor tyrosine kinases (EGF, PDGF, IGF), so the FGF score reads RTK-ERK activity.",
  "Pathway_components: ligands, receptors and secreted inhibitors with mean normalized counts per group (expressed = >= 20).",
  "Target gene selection and literature summary compiled by Claude (AI); every citation was checked against its PubMed record,",
  "  but please verify the content before citing.")), 140)
out <- file.path(outdir, "Pathway_enrichment.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)

write.table(gsea_x, file.path(outdir, "GSEA_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nTarget-gene score, group means:\n"); print(sc_g, row.names = FALSE)
cat("\nCurated target sets, GSEA:\n")
print(gsea_x[startsWith(gsea_x$set, "curated"), c("contrast", "pathway", "NES", "padj", "leading-edge genes (drive the enrichment)")], row.names = FALSE)
cat("\nwrote", out, "\n")
