# Step 7c: is +RAA (retinoic-acid antagonist) different from untreated, and does it act opposite to +RA?
# Three matched triplets (untreated / +RA / +RAA):
#   Day 2 LPM:     LPM     / LPM+RA       / LPM+RAA
#   Day 4 LBM:     LBM     / LBM+RA       / LBM+RAA
#   Day 4 Cardiac: Cardiac / Gut Mesoderm / Cardiac+RAA
# For each: +RA vs untreated and +RAA vs untreated (DESeq2 Wald, apeglm-shrunken log2FC).
# DE = padj < 0.05 and |log2FC| > 1.
# Figures: (1) number of DE genes, (2) volcano plots, (3) log2FC(RA) vs log2FC(RAA) per gene
#   (an RA antagonist should push RA-induced genes DOWN: points in the lower-right quadrant),
#   (4) RA target genes, log2FC vs untreated.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(ggrepel); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "07_differential_expression/02_RAA_vs_untreated")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_pal, z_cols
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
sym <- ifelse(is.na(info$gene_name), info$GeneID, info$gene_name)

stages <- list("Day 2 LPM"     = c(ctrl = "LPM",     RA = "LPM+RA",       RAA = "LPM+RAA"),
               "Day 4 LBM"     = c(ctrl = "LBM",     RA = "LBM+RA",       RAA = "LBM+RAA"),
               "Day 4 Cardiac" = c(ctrl = "Cardiac", RA = "Gut Mesoderm", RAA = "Cardiac+RAA"))
max_padj <- 0.05; min_lfc <- 1
ra_targets <- c("CYP26A1", "CYP26B1", "DHRS3", "RARB", "STRA6", "CRABP2", "RBP1", "NRIP1", "HOXA1", "HOXB1")

res <- list()
for (st in names(stages)) {
  s <- stages[[st]]
  d <- dds
  d$group_id <- relevel(d$group_id, ref = make.names(s[["ctrl"]]))
  d <- nbinomWaldTest(d, quiet = TRUE)
  for (trt in c("RA", "RAA")) {
    coef <- paste0("group_id_", make.names(s[[trt]]), "_vs_", make.names(s[["ctrl"]]))
    r <- lfcShrink(d, coef = coef, type = "apeglm", quiet = TRUE)
    res[[paste(st, trt)]] <- data.frame(stage = st, treatment = paste0("+", trt),
                                        comparison = paste(s[[trt]], "vs", s[["ctrl"]]),
                                        gene = sym, gene_id = info$GeneID, biotype = info$gene_biotype,
                                        baseMean = r$baseMean, log2FC = r$log2FoldChange,
                                        pvalue = r$pvalue, padj = r$padj)
  }
}
all_res <- do.call(rbind, res)
all_res$padj[is.na(all_res$padj)] <- 1
all_res$DE <- with(all_res, ifelse(padj < max_padj & log2FC > min_lfc, "up",
                            ifelse(padj < max_padj & log2FC < -min_lfc, "down", "ns")))
all_res$stage <- factor(all_res$stage, levels = names(stages))
all_res$treatment <- factor(all_res$treatment, levels = c("+RA", "+RAA"))
trt_pal <- c("+RA" = "#E5A13B", "+RAA" = "#8491B4")

# (1) number of DE genes
n_de <- aggregate(gene ~ stage + treatment + DE, all_res[all_res$DE != "ns", ], length)
names(n_de)[4] <- "n_genes"
n_de <- merge(expand.grid(stage = levels(all_res$stage), treatment = levels(all_res$treatment),
                          DE = c("up", "down")), n_de, all.x = TRUE)
n_de$n_genes[is.na(n_de$n_genes)] <- 0
n_de$signed <- ifelse(n_de$DE == "up", n_de$n_genes, -n_de$n_genes)
p1 <- ggplot(n_de, aes(treatment, signed, fill = treatment, alpha = DE)) +
  geom_col(width = 0.7, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = n_genes, vjust = ifelse(signed >= 0, -0.4, 1.3)), alpha = 1, size = 3.3) +
  geom_hline(yintercept = 0, colour = "grey30") +
  facet_wrap(~ stage, nrow = 1) +
  scale_fill_manual(values = trt_pal, guide = "none") +
  scale_alpha_manual(values = c(up = 1, down = 0.55), name = NULL, labels = c(up = "up", down = "down")) +
  scale_y_continuous(expand = expansion(mult = 0.15), labels = abs) +
  labs(x = NULL, y = "DE genes vs untreated (up above 0, down below)",
       title = "How many genes change with +RA and with +RAA, compared with the untreated group of the same stage",
       subtitle = paste0("DESeq2, padj < ", max_padj, ", |log2FC| > ", min_lfc, " (apeglm-shrunken)")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"))
ggsave(file.path(outdir, "1_number_of_DE_genes.png"), p1, width = 10, height = 5, dpi = 150)
ggsave(file.path(outdir, "1_number_of_DE_genes.pdf"), p1, width = 10, height = 5)

# (2) volcano plots, same axes for +RA and +RAA
v <- all_res[all_res$baseMean > 0, ]
v$nlp <- pmin(-log10(pmax(v$padj, 1e-300)), 300)
lab <- do.call(rbind, lapply(split(v, list(v$stage, v$treatment)), function(x) {
  x <- x[x$DE != "ns" & x$biotype == "protein_coding", ]   # label protein-coding genes only
  head(x[order(x$padj, -abs(x$log2FC)), ], 8)
}))
p2 <- ggplot(v, aes(log2FC, nlp)) +
  geom_point(data = v[v$DE == "ns", ], colour = "grey80", size = 0.5) +
  geom_point(data = v[v$DE != "ns", ], aes(colour = DE), size = 0.9) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.6, fontface = "italic", max.overlaps = 30,
                  min.segment.length = 0, segment.colour = "grey50") +
  geom_vline(xintercept = c(-min_lfc, min_lfc), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = -log10(max_padj), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  facet_grid(treatment ~ stage) +
  scale_colour_manual(values = c(up = "#C2402B", down = "#3C5488"), name = "vs untreated") +
  labs(x = "log2 fold change vs untreated (shrunken)", y = "-log10 adjusted p-value",
       title = "+RA (top) and +RAA (bottom) compared with the untreated group of the same stage") +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"))
ggsave(file.path(outdir, "2_volcano_RA_and_RAA_vs_untreated.png"), p2, width = 12, height = 7.5, dpi = 150)
ggsave(file.path(outdir, "2_volcano_RA_and_RAA_vs_untreated.pdf"), p2, width = 12, height = 7.5)

# (3) per gene: log2FC with RA (x) vs log2FC with RAA (y)
w <- merge(all_res[all_res$treatment == "+RA", c("stage", "gene", "gene_id", "baseMean", "log2FC", "padj", "DE")],
           all_res[all_res$treatment == "+RAA", c("stage", "gene_id", "log2FC", "padj", "DE")],
           by = c("stage", "gene_id"), suffixes = c("_RA", "_RAA"))
w <- w[w$baseMean >= 20, ]
w$class <- ifelse(w$DE_RA != "ns" & w$DE_RAA != "ns", "DE with both",
           ifelse(w$DE_RA != "ns", "DE with +RA only", ifelse(w$DE_RAA != "ns", "DE with +RAA only", "not DE")))
w$class <- factor(w$class, levels = c("not DE", "DE with +RA only", "DE with +RAA only", "DE with both"))
stats <- do.call(rbind, lapply(split(w, w$stage), function(x) {
  ra_up <- x[x$DE_RA == "up", ]; ra_dn <- x[x$DE_RA == "down", ]
  sig <- x[x$DE_RA != "ns", ]
  data.frame(stage = x$stage[1],
             n_DE_RA = nrow(sig), n_DE_RAA = sum(x$DE_RAA != "ns"),
             r_log2FC_on_RA_DE_genes = round(cor(sig$log2FC_RA, sig$log2FC_RAA), 2),
             RA_up_genes_lower_with_RAA_pct = round(100 * mean(ra_up$log2FC_RAA < 0), 0),
             RA_up_genes_DE_down_with_RAA = sum(ra_up$DE_RAA == "down"),
             RA_down_genes_higher_with_RAA_pct = round(100 * mean(ra_dn$log2FC_RAA > 0), 0),
             RA_down_genes_DE_up_with_RAA = sum(ra_dn$DE_RAA == "up"))
}))
print(stats, row.names = FALSE)
coding <- info$GeneID[info$gene_biotype == "protein_coding"]
lab3 <- w[w$gene_id %in% coding & (w$gene %in% ra_targets | w$class %in% c("DE with +RAA only", "DE with both")), ]
lab3 <- do.call(rbind, lapply(split(lab3, lab3$stage), function(x)
  x[x$gene %in% ra_targets | rank(-abs(x$log2FC_RAA)) <= 8, ]))
p3 <- ggplot(w, aes(log2FC_RA, log2FC_RAA)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_point(data = w[w$class == "not DE", ], colour = "grey85", size = 0.5) +
  geom_point(data = w[w$class != "not DE", ], aes(colour = class), size = 1) +
  geom_text_repel(data = lab3, aes(label = gene), size = 2.6, fontface = "italic", max.overlaps = 40,
                  min.segment.length = 0, segment.colour = "grey50") +
  geom_text(data = stats, aes(x = -Inf, y = Inf, label = paste0("r = ", r_log2FC_on_RA_DE_genes,
                                                               " (genes DE with +RA)")),
            hjust = -0.05, vjust = 1.5, size = 3.2, inherit.aes = FALSE) +
  facet_wrap(~ stage, nrow = 1) +
  scale_colour_manual(values = c("DE with +RA only" = "#E5A13B", "DE with +RAA only" = "#3C5488",
                                 "DE with both" = "#C2402B"), name = NULL) +
  labs(x = "log2 fold change, +RA vs untreated", y = "log2 fold change, +RAA vs untreated",
       title = "Does +RAA move genes opposite to +RA?",
       subtitle = paste("Each point = one gene (mean normalized count >= 20). Dashed line = exact opposite of RA.",
                        "Points on the x-axis = genes changed by RA but not by RAA.")) +
  theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"), legend.position = "bottom")
ggsave(file.path(outdir, "3_log2FC_RA_vs_RAA.png"), p3, width = 14, height = 6.5, dpi = 150)
ggsave(file.path(outdir, "3_log2FC_RA_vs_RAA.pdf"), p3, width = 14, height = 6.5)

# (4) RA target genes: log2FC vs untreated, * = padj < 0.05
tg <- all_res[all_res$gene %in% ra_targets, ]
tg$col <- paste0(tg$stage, "\n", tg$treatment)
fc  <- tapply(tg$log2FC, list(tg$gene, tg$col), identity)
pj  <- tapply(tg$padj, list(tg$gene, tg$col), identity)
ord <- as.vector(t(outer(names(stages), c("+RA", "+RAA"), paste, sep = "\n")))
fc <- fc[intersect(ra_targets, rownames(fc)), ord]; pj <- pj[rownames(fc), ord]
lim <- 6   # colour saturates beyond +-6 (the numbers in the cells give the exact value)
ht <- Heatmap(fc, name = "log2FC vs untreated", col = colorRamp2(c(-lim, -lim / 2, 0, lim / 2, lim), z_cols),
              cluster_rows = FALSE, cluster_columns = FALSE,
              column_split = factor(rep(names(stages), each = 2), levels = names(stages)),
              column_labels = rep(c("+RA", "+RAA"), 3), column_names_rot = 0, column_names_centered = TRUE,
              column_names_gp = gpar(fontsize = 9), column_title_gp = gpar(fontsize = 10),
              row_names_gp = gpar(fontsize = 9, fontface = "italic"),
              width = unit(6 * 12, "mm"), height = unit(nrow(fc) * 6, "mm"),
              rect_gp = gpar(col = "white", lwd = 1),
              cell_fun = function(j, i, x, y, w, h, f) {
                grid.text(sprintf("%.1f%s", fc[i, j], if (pj[i, j] < max_padj) "*" else ""), x, y,
                          gp = gpar(fontsize = 7.5, col = if (abs(fc[i, j]) > lim * 0.6) "white" else "grey15"))
              },
              heatmap_legend_param = list(direction = "horizontal", legend_width = unit(35, "mm")))
save_heatmap(ht, file.path(outdir, "4_RA_target_genes_log2FC"),
             "Known RA target genes: change vs untreated\n(* = padj < 0.05)")

# tables
wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom")
addWorksheet(wb, "summary"); writeData(wb, "summary", stats, headerStyle = hdr)
writeData(wb, "summary", n_de[order(n_de$stage, n_de$treatment, n_de$DE), c("stage", "treatment", "DE", "n_genes")],
          startRow = nrow(stats) + 4, headerStyle = hdr)
for (k in names(res)) {
  x <- all_res[paste(all_res$stage, sub("^\\+", "", all_res$treatment)) == k & all_res$DE != "ns", ]
  x <- x[order(x$padj), c("comparison", "gene", "gene_id", "biotype", "baseMean", "log2FC", "pvalue", "padj", "DE")]
  x$baseMean <- round(x$baseMean, 1); x$log2FC <- round(x$log2FC, 2)
  sh <- gsub("Day |\\s", "", sub(" (RAA|RA)$", "_\\1", k))
  addWorksheet(wb, sh); writeData(wb, sh, x, headerStyle = hdr); freezePane(wb, sh, firstRow = TRUE)
}
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "+RA and +RAA vs the untreated group of the same stage (DESeq2 Wald, apeglm-shrunken log2FC, all 40 samples in the model).",
  paste0("Sheets per comparison list DE genes only: padj < ", max_padj, " and |log2FC| > ", min_lfc, "."),
  "summary: r = Pearson correlation of log2FC(+RA) and log2FC(+RAA) over the genes DE with +RA (genes with mean normalized count >= 20).",
  "  Negative r / RA-up genes lower with RAA = RAA acts opposite to RA. r near 0 and few RAA DE genes = RAA has little effect.")),
  headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 140)
saveWorkbook(wb, file.path(outdir, "RA_RAA_vs_untreated_DE.xlsx"), overwrite = TRUE)
print(n_de[order(n_de$stage, n_de$treatment), c("stage", "treatment", "DE", "n_genes")], row.names = FALSE)
