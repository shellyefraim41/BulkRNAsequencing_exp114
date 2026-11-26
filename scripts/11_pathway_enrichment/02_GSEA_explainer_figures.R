# Step 11b: figures for the GSEA explainer (11_pathway_enrichment/GSEA_explained.html), drawn from the real data.
#   E1  how GSEA works: ranked gene list, where the BMP targets sit, running enrichment score (LBM vs LPM)
#   E2  what "up", "down" and "no change" look like (three real gene set / contrast pairs)
#   E3  where the p-value comes from: enrichment scores of 10,000 random 7-gene sets vs the BMP targets
#   E4  target genes vs a large GO set: Wnt targets up but GO canonical Wnt signaling down in LBM vs LPM
# Running score as in fgsea (gseaParam = 1): each set gene adds |stat| / sum(|stat| of set genes), every other gene
# subtracts 1 / (N - set size); the enrichment score (ES) is the largest deviation from 0.
suppressPackageStartupMessages({ library(DESeq2); library(fgsea); library(msigdbr); library(ggplot2); library(ggrepel); library(cowplot) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/11_pathway_enrichment")
outdir <- file.path(proj, "11_pathway_enrichment/GSEA_explainer")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # z_cols

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
sym <- cnt$gene_name[match(rownames(dds), cnt$GeneID)]
sym <- ifelse(is.na(sym) | sym == "", rownames(dds), sym)
tg  <- read.delim(file.path(here, "pathway_target_genes.tsv"), check.names = FALSE)
gsea <- read.delim(file.path(proj, "11_pathway_enrichment/GSEA_results.tsv"), check.names = FALSE)
up_col <- z_cols[5]; down_col <- z_cols[1]; grey_col <- "grey45"

ranked <- function(num, den) {
  r <- results(dds, contrast = c("group_id", make.names(num), make.names(den)))
  st <- setNames(r$stat, sym); st <- st[!is.na(st)]
  st[!duplicated(names(st))] |> sort(decreasing = TRUE)
}
running <- function(st, genes) {
  hit <- names(st) %in% genes
  step <- ifelse(hit, abs(st) / sum(abs(st[hit])), -1 / (length(st) - sum(hit)))
  res <- cumsum(step)
  data.frame(rank = seq_along(st), gene = names(st), stat = unname(st), hit = hit, res = res)
}
nes_of <- function(cn, label) gsea[gsea$contrast == cn & gsea$label == label, ]
targets <- function(p) tg$gene[tg$pathway == p & tg$in_score]

# one classic GSEA plot: running score / barcode of set genes / ranked statistic
gsea_plot <- function(st, genes, title, cn, label, col, label_genes = TRUE, show_rank_panel = TRUE) {
  d <- running(st, genes)
  es_i <- which.max(abs(d$res)); es <- d$res[es_i]
  g <- nes_of(cn, label)
  sub <- sprintf("ES = %.2f   NES = %.2f   padj = %s", es, g$NES, formatC(g$padj, format = "g", digits = 2))
  p1 <- ggplot(d, aes(rank, res)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_line(colour = col, linewidth = 0.8) +
    geom_point(data = d[es_i, ], colour = col, size = 2.5) +
    annotate("text", x = es_i, y = es, label = sprintf(" ES = %.2f", es), hjust = ifelse(es_i > nrow(d) / 2, 1.1, -0.05),
             vjust = ifelse(es > 0, -0.6, 1.6), size = 3.3, colour = col) +
    scale_y_continuous(expand = expansion(mult = 0.18)) +
    labs(x = NULL, y = "running\nenrichment score", title = title, subtitle = sub) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                                     panel.grid.minor = element_blank(), plot.margin = margin(5, 10, 0, 5))
  h <- d[d$hit, ]
  p2 <- ggplot(h, aes(x = rank)) +
    geom_segment(aes(xend = rank, y = 0, yend = 1), colour = col, linewidth = 0.5) +
    scale_x_continuous(limits = c(1, nrow(d)), expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, if (label_genes) 2.4 else 1)) +
    labs(x = NULL, y = "set\ngenes") +
    theme_bw(base_size = 10) + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
                                     plot.margin = margin(0, 10, 0, 5))
  if (label_genes) p2 <- p2 + geom_text_repel(aes(y = 1.1, label = gene), angle = 90, hjust = 0, size = 2.6, fontface = "italic",
                                              direction = "x", nudge_y = 0.25, min.segment.length = 0, segment.colour = "grey60",
                                              segment.size = 0.25, box.padding = 0.08, force = 2, max.overlaps = Inf, seed = 1)
  p1 <- p1 + scale_x_continuous(limits = c(1, nrow(d)), expand = expansion(mult = 0.01))
  if (!show_rank_panel) return(plot_grid(p1, p2, ncol = 1, align = "v", axis = "lr", rel_heights = c(3, if (label_genes) 1.6 else 0.7)))
  sd <- d[seq(1, nrow(d), by = 10), ]
  p3 <- ggplot(sd, aes(rank, stat)) +
    geom_area(fill = "grey70") + geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    annotate("text", x = nrow(d) * 0.02, y = max(sd$stat) * 0.6, label = paste("higher in", sub(" vs .*", "", cn)),
             hjust = 0, size = 3.2, colour = up_col) +
    annotate("text", x = nrow(d) * 0.98, y = min(sd$stat) * 0.6, label = paste("higher in", sub(".* vs ", "", cn)),
             hjust = 1, size = 3.2, colour = down_col) +
    scale_x_continuous(limits = c(1, nrow(d)), expand = expansion(mult = 0.01), labels = scales::comma) +
    labs(x = paste0("rank of the gene (", scales::comma(nrow(d)), " genes, sorted from most up to most down)"),
         y = "DESeq2\nstatistic") +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.margin = margin(0, 10, 5, 5))
  plot_grid(p1, p2, p3, ncol = 1, align = "v", axis = "lr", rel_heights = c(3, if (label_genes) 1.6 else 0.7, 1.6))
}
save2 <- function(p, name, w, h) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = 170, bg = "white")
}

st_lbm <- ranked("LBM", "LPM")

# E1: the BMP targets in LBM vs LPM, step by step
p <- gsea_plot(st_lbm, targets("BMP"), "BMP target genes, LBM vs LPM", "LBM vs LPM", "BMP targets (curated)", down_col)
save2(p, "E1_how_GSEA_works_BMP_targets_LBM_vs_LPM", 9, 6.2)
d <- running(st_lbm, targets("BMP"))
cat("E1 ranks of BMP targets (of", nrow(d), "):", paste(d$gene[d$hit], d$rank[d$hit], collapse = "; "), "\n")

# E2: up / down / no change
st_gm <- ranked("Gut Mesoderm", "Cardiac")
p <- plot_grid(
  gsea_plot(st_lbm, targets("Wnt"), "A. Wnt targets, LBM vs LPM\n(UP in LBM)", "LBM vs LPM", "Wnt targets (curated)", up_col, show_rank_panel = FALSE),
  gsea_plot(st_lbm, targets("BMP"), "B. BMP targets, LBM vs LPM\n(DOWN in LBM)", "LBM vs LPM", "BMP targets (curated)", down_col, show_rank_panel = FALSE),
  gsea_plot(st_gm, targets("Wnt"), "C. Wnt targets, Gut Mesoderm vs Cardiac\n(NO CLEAR CHANGE)", "Gut Mesoderm vs Cardiac", "Wnt targets (curated)", grey_col, show_rank_panel = FALSE),
  nrow = 1)
save2(p, "E2_up_down_no_change", 15, 4.6)
d <- running(st_gm, targets("Wnt"))
cat("E2C ranks of Wnt targets, Gut Mesoderm vs Cardiac (of", nrow(d), "):", paste(d$gene[d$hit], d$rank[d$hit], collapse = "; "), "\n")

# E3: null distribution from random 7-gene sets
set.seed(1)
idx <- which(names(st_lbm) %in% targets("BMP"))
es_obs <- calcGseaStat(st_lbm, idx, gseaParam = 1)
es_rand <- replicate(10000, calcGseaStat(st_lbm, sort(sample(length(st_lbm), length(idx))), gseaParam = 1))
n_beyond <- sum(es_rand <= es_obs)
nes_obs <- es_obs / mean(abs(es_rand[es_rand < 0]))
mean_neg <- mean(es_rand[es_rand < 0])
cat("E3 observed ES", round(es_obs, 3), "; random sets with ES <= observed:", n_beyond, "of 10000; mean negative random ES",
    round(mean_neg, 3), "; NES ~", round(nes_obs, 2), "\n")
p <- ggplot(data.frame(es = es_rand), aes(es)) +
  geom_histogram(bins = 80, fill = "grey75", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = mean_neg, colour = "grey35", linetype = "dashed") +
  annotate("text", x = mean_neg, y = Inf, vjust = 1.4, hjust = 0.5, colour = "grey25", size = 3.3,
           label = sprintf("average negative\nrandom ES = %.2f", mean_neg)) +
  geom_vline(xintercept = es_obs, colour = down_col, linewidth = 1) +
  annotate("text", x = es_obs + 0.02, y = Inf, vjust = 1.5, hjust = 0, colour = down_col, size = 3.6,
           label = sprintf("real BMP targets\nES = %.2f\n%d of 10,000 random\nsets reach this far", es_obs, n_beyond)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(x = "enrichment score (ES)", y = "number of random sets",
       title = "Where the p-value comes from: 10,000 random sets of 7 genes, LBM vs LPM",
       subtitle = paste0("Random sets still swing a little up or down by chance (two humps, around -0.5 and +0.5);\n",
                         "the real BMP target set lies beyond all 10,000.  NES = ES / average random ES of the same sign")) +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
save2(p, "E3_random_sets_p_value", 9, 4.6)

# E4: targets vs a large GO set
go <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
go_wnt <- unique(go$gene_symbol[go$gs_name == "GOBP_CANONICAL_WNT_SIGNALING_PATHWAY"])
p <- plot_grid(
  gsea_plot(st_lbm, targets("Wnt"), "A. Wnt target genes (11 genes the pathway switches on)", "LBM vs LPM", "Wnt targets (curated)", up_col, show_rank_panel = FALSE),
  gsea_plot(st_lbm, go_wnt, "B. GO: canonical Wnt signaling (291 genes: ligands, receptors,\ninhibitors, regulators)", "LBM vs LPM",
            "GO: canonical Wnt signaling", down_col, label_genes = FALSE, show_rank_panel = FALSE),
  nrow = 1)
save2(p, "E4_targets_vs_GO_set_Wnt_LBM_vs_LPM", 12, 4.4)
cat("wrote figures to", outdir, "\n")
