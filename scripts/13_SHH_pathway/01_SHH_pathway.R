# Step 13: Sonic hedgehog (SHH) pathway activity, read out the same way as Wnt / BMP / FGF / RA in step 11.
#   (1) per-sample target-gene score = mean z-score (VST, across all 40 samples) of the core Hh / GLI
#       targets GLI1, PTCH1, PTCH2, HHIP (shh_target_genes.tsv, shh_references.tsv). FOXF1, FOXL1, GREM1 are
#       context-specific Hh targets that are also lineage markers: shown, not scored.
#   (2) heatmaps of the SHH target and component genes (shh_components.tsv): all 40 samples, and without the
#       +RAA samples (basic and +RA groups side by side). z-score per gene across the samples shown.
#       ZPA markers HAND2 and HOXD13 (zpa_markers.tsv; the ZPA = SHH-expressing posterior limb bud mesenchyme)
#       are shown next to the SHH ligand row.
#   (3) fgsea: genes ranked by the DESeq2 Wald statistic, curated targets + MSigDB hedgehog sets, same 9 contrasts
#       as step 11.
#   (4) bar plots of SHH, HAND2, HOXD13 (normalized counts) to see whether any group co-expresses them (ZPA).
suppressPackageStartupMessages({ library(DESeq2); library(fgsea); library(msigdbr); library(ggplot2); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/13_SHH_pathway")
outdir <- file.path(proj, "13_SHH_pathway")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title, z_cols
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, z_legend_param, save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name")]
sym <- ifelse(is.na(info$gene_name) | info$gene_name == "", info$GeneID, info$gene_name)
tg   <- read.delim(file.path(here, "shh_target_genes.tsv"), check.names = FALSE)
refs <- read.delim(file.path(here, "shh_references.tsv"), check.names = FALSE)
comp <- read.delim(file.path(here, "shh_components.tsv"), check.names = FALSE)
comp <- do.call(rbind, lapply(seq_len(nrow(comp)), function(i)
  data.frame(gene = strsplit(comp$genes[i], " ")[[1]], role = comp$role[i])))
zpa  <- read.delim(file.path(here, "zpa_markers.tsv"), check.names = FALSE)
stopifnot(unlist(strsplit(c(tg$references, zpa$references), ";\\s*")) %in% refs$key)

shh_col  <- "#8E7CB8"                # SHH targets
comp_col <- "#C9C2B6"                # pathway components
zpa_col  <- lineage_pal[["LBM"]]     # ZPA markers (limb)
zpa_block <- "ZPA markers\n(posterior limb bud)"
min_expr <- 20                       # expressed = highest group mean normalized count >= 20 (as in step 11)
max_padj <- 0.05; min_lfc <- 1       # DE definition used in step 7
no_raa   <- c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm")
title_of <- function(g) sub("Gut Mesoderm", "Gut\nMesoderm", group_title(g))

nc  <- counts(dds, normalized = TRUE)
grp <- factor(dds$group, levels = group_levels)
gm  <- sapply(group_levels, function(g) rowMeans(nc[, grp == g, drop = FALSE]))
vs  <- assay(vst(dds, blind = TRUE))
zs  <- t(scale(t(vs)))
id_of <- function(g) rownames(dds)[match(g, sym)]
gm_rows <- function(ids) { m <- matrix(NA_real_, length(ids), ncol(gm), dimnames = list(NULL, colnames(gm))); ok <- !is.na(ids); m[ok, ] <- gm[ids[ok], ]; m }

# ---- (1) target-gene score ----
tg$gene_id <- id_of(tg$gene)
tg$max_group_mean <- apply(gm_rows(tg$gene_id), 1, function(x) if (all(is.na(x))) 0 else max(x))
tg$expressed <- !is.na(tg$gene_id) & tg$max_group_mean >= min_expr
tg$used_in_score <- tg$in_score & tg$expressed
cat("target genes not expressed / not in the model:", paste(tg$gene[!tg$expressed], collapse = ", "), "\n")
score <- colMeans(zs[tg$gene_id[tg$used_in_score], , drop = FALSE])
sc <- data.frame(sample = names(score), group = grp, score = score)
sc_mean <- aggregate(score ~ group, sc, mean)
used <- tg$gene[tg$used_in_score]

p <- ggplot(sc, aes(group, score)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_col(data = sc_mean, aes(fill = group), width = 0.7, alpha = 0.45) +
  geom_point(aes(fill = group), shape = 21, size = 2.2, colour = "grey20", stroke = 0.3,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  scale_fill_manual(values = group_pal, guide = "none") +
  scale_x_discrete(labels = title_of) +
  labs(x = NULL, y = "SHH target-gene score\n(mean z-score of VST, across all 40 samples)",
       title = paste0("SHH pathway activity read out by core Hh / GLI target genes (", paste(used, collapse = ", "), ")"),
       subtitle = "points = samples, bars = group mean; 0 = average of all 40 samples") +
  theme_bw() + theme(panel.grid.major.x = element_blank())
ggsave(file.path(outdir, "1_SHH_target_score.png"), p, width = 12, height = 4.8, dpi = 200)
ggsave(file.path(outdir, "1_SHH_target_score.pdf"), p, width = 12, height = 4.8, device = cairo_pdf)

# ---- (2) heatmaps: SHH targets + components ----
comp$gene_id <- id_of(comp$gene)
comp$max_group_mean <- apply(gm_rows(comp$gene_id), 1, function(x) if (all(is.na(x))) 0 else max(x))
comp$expressed <- !is.na(comp$gene_id) & comp$max_group_mean >= min_expr
zpa$gene_id <- id_of(zpa$gene)
zpa$max_group_mean <- apply(gm_rows(zpa$gene_id), 1, function(x) if (all(is.na(x))) 0 else max(x))
zpa$expressed <- !is.na(zpa$gene_id) & zpa$max_group_mean >= min_expr
comp_rows <- data.frame(gene = comp$gene, gene_id = comp$gene_id, expressed = comp$expressed, block = comp$role, note = "")
hg <- rbind(data.frame(gene = tg$gene, gene_id = tg$gene_id, expressed = tg$expressed,
                       block = ifelse(tg$in_score, "SHH targets\n(in score)", "SHH targets\n(not in score)"),
                       note = ifelse(tg$in_score, "", paste0("not in score (", tg$not_in_score_because, ")"))),
            comp_rows[comp_rows$block == "ligand", ],
            data.frame(gene = zpa$gene, gene_id = zpa$gene_id, expressed = zpa$expressed, block = zpa_block, note = ""),
            comp_rows[comp_rows$block != "ligand", ])
blk_levels <- unique(hg$block)
not_expr <- hg$gene[!hg$expressed]
hg <- hg[hg$expressed, ]
blk_levels <- blk_levels[blk_levels %in% hg$block]
blk_cols <- setNames(ifelse(startsWith(blk_levels, "SHH targets"), shh_col,
                            ifelse(blk_levels == zpa_block, zpa_col, comp_col)), blk_levels)

shh_heatmap <- function(groups, base, title) {
  smp <- unlist(lapply(groups, function(g) colnames(dds)[dds$group == g]))
  x <- vs[hg$gene_id, smp, drop = FALSE]
  keep <- apply(x, 1, sd) > 0
  h <- hg[keep, ]; z <- row_z(x)
  split <- factor(h$block, levels = blk_levels)
  gmax <- apply(gm[h$gene_id, groups, drop = FALSE], 1, max)
  left <- rowAnnotation(block = split, col = list(block = blk_cols), show_legend = FALSE,
                        show_annotation_name = FALSE, simple_anno_size = unit(3, "mm"))
  right <- rowAnnotation(
    gene = anno_text(h$gene, gp = gpar(fontsize = 8.5, fontface = "italic"), location = 0, just = "left"),
    note = anno_text(h$note, gp = gpar(fontsize = 7.5, col = "grey40"), location = 0, just = "left"),
    expr = anno_barplot(log2(gmax + 1), width = unit(18, "mm"), border = FALSE, bar_width = 0.75,
                        gp = gpar(fill = "grey55", col = NA),
                        axis_param = list(gp = gpar(fontsize = 7), at = c(0, 5, 10, 15), side = "bottom")),
    annotation_label = list(gene = "", note = "", expr = "highest group mean\nlog2(norm. count+1)"),
    annotation_name_gp = gpar(fontsize = 7.5), annotation_name_side = "top", annotation_name_rot = 0,
    gap = unit(1.5, "mm"))
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun, left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = factor(dds$group[match(smp, colnames(dds))], levels = groups),
                column_gap = unit(1.2, "mm"), column_title = title_of(groups), column_title_gp = gpar(fontsize = 7.5),
                show_column_names = FALSE, row_split = split, cluster_row_slices = FALSE,
                cluster_rows = TRUE, clustering_distance_rows = "pearson", clustering_method_rows = "average",
                show_row_dend = FALSE, row_gap = unit(2, "mm"), row_title_rot = 0,
                row_title_gp = gpar(fontsize = 8.5, fontface = "bold", col = "grey20"), show_row_names = FALSE,
                width = unit(ncol(z) * 4.8, "mm"), height = unit(nrow(z) * 4.4, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.4), heatmap_legend_param = z_legend_param)
  save_heatmap(ht, base, paste0(title, if (length(not_expr)) paste0("\nnot expressed (highest group mean < ", min_expr, "): ",
                                                                    paste(not_expr, collapse = ", "))))
}
shh_heatmap(group_levels, file.path(outdir, "2_SHH_genes_heatmap_all_samples"),
            "SHH pathway genes, all 40 samples (z-score per gene across all samples)")
shh_heatmap(no_raa, file.path(outdir, "3_SHH_genes_heatmap_without_RAA"),
            "SHH pathway genes, basic and +RA groups (no +RAA; z-score per gene across these 28 samples)")

# ---- (3) DE contrasts and GSEA ----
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

msig <- rbind(msigdbr(species = "Homo sapiens", collection = "H"),
              msigdbr(species = "Homo sapiens", collection = "C2"),
              msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"))
sets <- data.frame(rbind(
  c("curated_SHH_targets",                         "SHH targets (curated: GLI1, PTCH1, PTCH2, HHIP)"),
  c("REACTOME_GLI_PROTEINS_BIND_PROMOTERS_OF_HH_RESPONSIVE_GENES_TO_PROMOTE_TRANSCRIPTION", "Reactome: GLI targets (Hh-responsive genes)"),
  c("HALLMARK_HEDGEHOG_SIGNALING",                 "Hallmark: hedgehog signaling"),
  c("KEGG_HEDGEHOG_SIGNALING_PATHWAY",             "KEGG: hedgehog signaling pathway"),
  c("PID_HEDGEHOG_GLI_PATHWAY",                    "PID: hedgehog / GLI pathway"),
  c("REACTOME_SIGNALING_BY_HEDGEHOG",              "Reactome: signaling by hedgehog"),
  c("REACTOME_HEDGEHOG_ON_STATE",                  "Reactome: hedgehog 'on' state"),
  c("REACTOME_HEDGEHOG_OFF_STATE",                 "Reactome: hedgehog 'off' state"),
  c("GOBP_SMOOTHENED_SIGNALING_PATHWAY",           "GO: smoothened signaling pathway"),
  c("GOBP_POSITIVE_REGULATION_OF_SMOOTHENED_SIGNALING_PATHWAY", "GO: positive regulation of smoothened signaling"),
  c("GOBP_NEGATIVE_REGULATION_OF_SMOOTHENED_SIGNALING_PATHWAY", "GO: negative regulation of smoothened signaling")))
names(sets) <- c("set", "label")
stopifnot(sets$set[-1] %in% msig$gs_name)
gene_sets <- lapply(sets$set, function(s)
  if (s == "curated_SHH_targets") tg$gene_id[tg$in_score & !is.na(tg$gene_id)] else unique(msig$ensembl_gene[msig$gs_name == s]))
names(gene_sets) <- sets$set
sets$size_in_MSigDB <- sapply(sets$set, function(s) if (s == "curated_SHH_targets") NA else length(unique(msig$gene_symbol[msig$gs_name == s])))
sets$genes_in_this_data <- sapply(gene_sets, function(g) sum(g %in% rownames(dds)))
sets$source <- ifelse(sets$set == "curated_SHH_targets", "this study (shh_target_genes.tsv)", msig$gs_collection_name[match(sets$set, msig$gs_name)])
sets$description <- ifelse(sets$set == "curated_SHH_targets", "core Hh / GLI feedback targets (see Genes sheet)",
                           msig$gs_description[match(sets$set, msig$gs_name)])
sets$url <- ifelse(sets$set == "curated_SHH_targets", "",
                   paste0("https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/", sets$set, ".html"))

gsea <- do.call(rbind, lapply(cmp_levels, function(cn) {
  r <- res[[cn]][!is.na(res[[cn]]$stat), ]
  st <- setNames(r$stat, r$gene_id)
  set.seed(1)
  f <- fgsea(gene_sets, st, minSize = 4, maxSize = 1000, nproc = 1)   # minSize 4 so the 4-gene curated set is tested; nproc = 1 (see step 11)
  data.frame(contrast = cn, type = contrasts$type[match(cn, contrasts$name)], set = f$pathway,
             NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
             leading_edge = sapply(f$leadingEdge, function(le) paste(sym[match(le, rownames(dds))], collapse = ", ")))
}))
gsea <- merge(sets[, c("set", "label")], gsea, by = "set")
gsea$direction <- ifelse(gsea$padj < max_padj, ifelse(gsea$NES > 0, "up", "down"), "no clear change")

gp <- gsea
gp$label    <- factor(gp$label, levels = rev(sets$label))
gp$contrast <- factor(gp$contrast, levels = cmp_levels)
gp$type     <- factor(gp$type, levels = unique(contrasts$type))
gp$sig      <- factor(ifelse(gp$padj < max_padj, "padj < 0.05", "not significant"), levels = c("padj < 0.05", "not significant"))
gp$mlog10   <- pmin(-log10(gp$padj), 6)
p <- ggplot(gp, aes(contrast, label)) +
  geom_point(aes(size = mlog10, fill = NES, alpha = sig, colour = sig), shape = 21, stroke = 0.5) +
  facet_grid(. ~ type, scales = "free", space = "free") +
  scale_fill_gradientn(colours = z_cols, limits = c(-3, 3), oob = scales::squish, name = "NES\n(+ = higher in the first group)") +
  scale_size_continuous(range = c(1.2, 7), limits = c(0, 6), breaks = c(1.3, 3, 6), labels = c("1.3", "3", ">= 6"),
                        name = "-log10 padj") +
  scale_alpha_manual(values = c("padj < 0.05" = 1, "not significant" = 0.35), name = NULL) +
  scale_colour_manual(values = c("padj < 0.05" = "grey10", "not significant" = "grey75"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 5, fill = "#A5B4D6")),
         fill = guide_colourbar(title.position = "top", barwidth = unit(40, "mm"))) +
  labs(x = NULL, y = NULL, title = "GSEA of SHH / hedgehog gene sets",
       subtitle = paste0("genes ranked by the DESeq2 Wald statistic; padj = Benjamini-Hochberg over these ", nrow(sets), " sets per contrast")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom",
                     axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_line(colour = "grey93"))
ggsave(file.path(outdir, "4_GSEA_SHH.png"), p, width = 12, height = 6.2, dpi = 200)
ggsave(file.path(outdir, "4_GSEA_SHH.pdf"), p, width = 12, height = 6.2, device = cairo_pdf)

# ---- (4) ZPA check: SHH, HAND2, HOXD13 per group ----
zg <- c("SHH", zpa$gene)
zd <- data.frame(gene = factor(rep(zg, each = ncol(dds)), levels = zg), group = rep(grp, length(zg)),
                 norm_count = as.vector(t(nc[id_of(zg), ])))
zs_mean <- aggregate(norm_count ~ gene + group, zd, mean)
zs_sd   <- aggregate(norm_count ~ gene + group, zd, sd)
zs_mean$sd <- zs_sd$norm_count
p <- ggplot(zd, aes(group, norm_count)) +
  geom_col(data = zs_mean, aes(fill = group), width = 0.72, alpha = 0.55) +
  geom_errorbar(data = zs_mean, aes(ymin = pmax(norm_count - sd, 0), ymax = norm_count + sd),
                width = 0.25, linewidth = 0.35, colour = "grey30") +
  geom_point(aes(fill = group), shape = 21, size = 1.9, colour = "grey20", stroke = 0.3,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  facet_wrap(~gene, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = group_pal, guide = "none") +
  scale_x_discrete(labels = title_of) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08)), labels = scales::label_comma()) +
  labs(x = NULL, y = "normalized counts (DESeq2)",
       title = "ZPA check: SHH and its limb activators HAND2 and HOXD13",
       subtitle = "a ZPA would co-express all three; bars = group mean, error bars = SD, points = replicates (n = 4)") +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), strip.text = element_text(face = "italic", size = 11),
                     panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(outdir, "5_ZPA_markers.png"), p, width = 12, height = 8, dpi = 200)
ggsave(file.path(outdir, "5_ZPA_markers.pdf"), p, width = 12, height = 8, device = cairo_pdf)

# ---- (5) Excel ----
fmt <- function(cn, s) { x <- gsea[gsea$contrast == cn & gsea$set == s, ]
  sprintf("%s (NES %.2f, padj %s)", x$direction, x$NES, formatC(x$padj, format = "g", digits = 2)) }
summ <- do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
  cn <- contrasts$name[i]; x <- gsea[gsea$contrast == cn & gsea$set != "curated_SHH_targets", ]
  a <- sc_mean$score[sc_mean$group == contrasts$num[i]]; b <- sc_mean$score[sc_mean$group == contrasts$den[i]]
  data.frame(contrast = cn, type = contrasts$type[i],
             "target score (second -> first group)" = sprintf("%.2f -> %.2f (%+.2f)", b, a, a - b),
             "curated targets GSEA" = fmt(cn, "curated_SHH_targets"),
             "other hedgehog sets (padj < 0.05)" = sprintf("%d up, %d down of %d", sum(x$direction == "up"), sum(x$direction == "down"), nrow(x)),
             check.names = FALSE)
}))
genes_x <- rbind(data.frame(gene = tg$gene, category = ifelse(tg$in_score, "target (in score)", "target (not in score)"),
                            role = ifelse(tg$in_score, tg$role, paste0(tg$role, " [not in score: ", tg$not_in_score_because, "]")),
                            "reference keys" = tg$references,
                            references = sapply(strsplit(tg$references, ";\\s*"), function(k) paste(refs$citation[match(k, refs$key)], collapse = "\n")),
                            expressed = tg$expressed, check.names = FALSE),
                 data.frame(gene = comp$gene, category = "component", role = comp$role, "reference keys" = "S11",
                            references = refs$citation[refs$key == "S11"], expressed = comp$expressed, check.names = FALSE),
                 data.frame(gene = zpa$gene, category = "ZPA marker", role = zpa$role, "reference keys" = zpa$references,
                            references = sapply(strsplit(zpa$references, ";\\s*"), function(k) paste(refs$citation[match(k, refs$key)], collapse = "\n")),
                            expressed = zpa$expressed, check.names = FALSE))
genes_x <- data.frame(genes_x, round(gm_rows(c(tg$gene_id, comp$gene_id, zpa$gene_id)), 1), check.names = FALSE)
tx <- tg[tg$expressed, ]
fc_x <- data.frame(gene = tx$gene, in_score = tx$in_score)
for (cn in cmp_levels) {
  r <- res[[cn]][match(tx$gene_id, res[[cn]]$gene_id), ]
  fc_x[[paste("log2FC", cn)]] <- round(r$log2FC, 2)
  fc_x[[paste("padj", cn)]] <- signif(r$padj, 3)
}
sc_x <- data.frame(sample = sc$sample, group = sc$group, score = round(sc$score, 3))
sc_g <- data.frame(group = sc_mean$group, mean_score = round(sc_mean$score, 3))
gsea_x <- gsea[order(match(gsea$contrast, cmp_levels), match(gsea$set, sets$set)),
               c("contrast", "type", "label", "set", "size", "NES", "pval", "padj", "direction", "leading_edge")]
gsea_x$NES <- round(gsea_x$NES, 3); gsea_x$pval <- signif(gsea_x$pval, 3); gsea_x$padj <- signif(gsea_x$padj, 3)
names(gsea_x)[names(gsea_x) == "leading_edge"] <- "leading-edge genes (drive the enrichment)"
readme <- data.frame(item = c("What", "Target score", "Not in score", "Heatmaps", "ZPA markers", "GSEA", "Contrasts", "Expressed", "Files"),
  description = c(
    "SHH (hedgehog) pathway activity in Exp 114, read out the same way as Wnt / BMP / FGF / RA in step 11 (11_pathway_enrichment/).",
    paste0("Per sample: mean z-score (VST, blind; z across all 40 samples) of the core Hh / GLI feedback targets that are expressed: ",
           paste(used, collapse = ", "), ". These are switched on by GLI activators in every Hh-responding tissue (refs S1-S7)."),
    "FOXF1, FOXL1 (Hh targets in gut / splanchnic mesoderm) and GREM1 (SHH relay in the limb bud, also a BMP inhibitor) are context-specific and are themselves lineage markers here, so they are shown but not scored.",
    "2 = all 40 samples, 3 = without the +RAA samples (hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm). VST, z-score per gene across the samples shown, so colours in the two heatmaps are not directly comparable. Components: ligands, processing / release, co-receptors, SMO, GLI2/3, negative regulators (review S11).",
    "The ZPA (zone of polarizing activity) is the posterior limb bud mesenchyme that makes SHH (S12). HAND2 (S13, S14) and 5' Hoxd genes such as HOXD13 (S15, S16) switch SHH on there, so a ZPA-like population would co-express SHH, HAND2 and HOXD13. Shown in the heatmaps (block next to the SHH ligand) and in 5_ZPA_markers.",
    paste0("fgsea, genes ranked by the DESeq2 Wald statistic; curated targets + ", nrow(sets) - 1,
           " MSigDB hedgehog sets; padj = BH over the ", nrow(sets), " sets per contrast. minSize = 4 so the 4-gene curated set is tested (small sets give less power). Component-type sets (Reactome on / off state, GO smoothened) mostly contain pathway machinery, not targets."),
    "Same 9 contrasts as step 11: differentiation (LPM vs hPSC, LBM vs LPM, Cardiac vs LPM), +RA vs untreated, +RAA vs untreated.",
    paste0("A gene counts as expressed if its highest group mean normalized count >= ", min_expr, "."),
    "1_SHH_target_score, 2_SHH_genes_heatmap_all_samples, 3_SHH_genes_heatmap_without_RAA, 4_GSEA_SHH, 5_ZPA_markers (.png / .pdf); GSEA_results.tsv; script scripts/13_SHH_pathway/01_SHH_pathway.R"))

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
colour_dir <- function(name, x, col) for (k in names(dir_fill)) {
  r <- which(startsWith(as.character(x[[col]]), k)) + 1
  if (length(r)) addStyle(wb, name, createStyle(fgFill = dir_fill[[k]], wrapText = TRUE, valign = "top"), rows = r, cols = col, gridExpand = TRUE)
}
add_sheet("Summary", summ, c(24, 18, 26, 32, 24), wrap_cols = 1:ncol(summ))
colour_dir("Summary", summ, 4)
add_sheet("GSEA", gsea_x, c(22, 18, 45, 50, 6, 7, 9, 9, 14, 80), wrap_cols = 10)
addFilter(wb, "GSEA", rows = 1, cols = 1:ncol(gsea_x))
colour_dir("GSEA", gsea_x, which(names(gsea_x) == "direction"))
add_sheet("Target_score_group_mean", sc_g, c(16, 12))
add_sheet("Target_score_per_sample", sc_x, c(30, 16, 10))
add_sheet("Genes", genes_x, c(9, 20, 50, 10, 70, 9, rep(9, length(group_levels))), wrap_cols = c(3, 5))
conditionalFormatting(wb, "Genes", cols = which(names(genes_x) %in% group_levels), rows = 2:(nrow(genes_x) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")
add_sheet("Target_genes_log2FC", fc_x, c(9, 8, rep(c(10, 9), length(cmp_levels))))
conditionalFormatting(wb, "Target_genes_log2FC", cols = grep("^log2FC", names(fc_x)), rows = 2:(nrow(fc_x) + 1),
                      style = c("#3C5488", "#F7F7F5", "#C2402B"), rule = c(-3, 0, 3), type = "colourScale")
add_sheet("Gene_sets", sets, c(50, 45, 10, 10, 30, 70, 60), wrap_cols = c(2, 6))
add_sheet("References", refs, c(6, 150), wrap_cols = 2)
add_sheet("README", readme, c(14, 150), wrap_cols = 2)
saveWorkbook(wb, file.path(outdir, "SHH_pathway.xlsx"), overwrite = TRUE)
write.table(gsea_x, file.path(outdir, "GSEA_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nTarget score per group:\n"); print(sc_g, row.names = FALSE)
cat("\nGene group means (expressed):\n")
print(cbind(gene = hg$gene, round(gm[hg$gene_id, ], 0)), quote = FALSE)
cat("\nGSEA:\n")
print(gsea_x[, c("contrast", "label", "NES", "padj")], row.names = FALSE, digits = 3)
