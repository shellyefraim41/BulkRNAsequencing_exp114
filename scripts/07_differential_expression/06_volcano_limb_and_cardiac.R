# Step 7f: thesis volcano plots (user, 2026-11-30)
#   (1) LBM vs LBM+RA:        top 10 DE genes on each side + forelimb (TBX5, MEIS1) and hindlimb (PITX1, ISL1) genes
#   (2) Cardiac vs Gut Mesoderm: top 10 DE genes on each side + cardiac genes (NKX2-5, GATA4) and pSp-LPM genes
#       (WT1, BARX1) (user, 2026-12-09; replaced NKX2-5 / WT1 + HOXA1, HOXA4, HOXC8, HOXA13)
#   Font: Aptos in the PDFs (scripts/common/aptos_font.R; PNGs fall back to Arial), larger text (user, 2026-12-09).
#   DESeq2 Wald test on the 40-sample model, apeglm-shrunken log2FC; positive = higher in the second group
#   (the +RA group). DE = padj < 0.05 and |log2FC| > 1.
#   Top 10 = protein-coding DE genes with the smallest padj (ties: larger |log2FC|), mean normalized count >= 30
#   in the higher group. TBX4 and HOXC10 (hindlimb) are not expressed in these samples, so not shown.
# Outputs (07_differential_expression/05_volcano_thesis/): volcano_<n>_<comparison>.pdf / .png, volcano_genes.xlsx
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(ggrepel); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
source(file.path(proj, "scripts/common/aptos_font.R"))
outdir <- file.path(proj, "07_differential_expression/05_volcano_thesis")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
nc <- counts(dds, normalized = TRUE)
grp_all <- as.character(dds$group)

max_padj <- 0.05; min_lfc <- 1; n_top <- 10; min_expr <- 30
side_pal <- c(left = "#3C5488", right = "#C2402B")
comparisons <- list(
  list(left = "LBM", right = "LBM+RA",
       genes = list("Forelimb genes" = c("TBX5", "MEIS1"), "Hindlimb genes" = c("PITX1", "ISL1"))),
  list(left = "Cardiac", right = "Gut Mesoderm",
       genes = list("Cardiac genes" = c("NKX2-5", "GATA4"),   # keep-old-names (user's label)
                    "Gut Mesoderm genes" = c("WT1", "BARX1"))))
sel_pal <- c("#E5A13B", "#8E6BB0")   # first / second set of selected genes

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
for (i in seq_along(comparisons)) {
  cmp <- comparisons[[i]]
  a <- cmp$left; b <- cmp$right
  cmp$file <- paste0(i, "_", gsub(" ", "_", a), "_vs_", gsub(" ", "_", b))   # e.g. 1_LBM_vs_LBM+RA
  d <- dds
  d$group_id <- relevel(d$group_id, ref = make.names(a))
  d <- nbinomWaldTest(d, quiet = TRUE)
  r <- lfcShrink(d, coef = paste0("group_id_", make.names(b), "_vs_", make.names(a)), type = "apeglm", quiet = TRUE)
  v <- data.frame(gene = ifelse(is.na(info$gene_name), info$GeneID, info$gene_name), gene_id = info$GeneID,
                  biotype = info$gene_biotype, baseMean = r$baseMean, log2FC = r$log2FoldChange, padj = r$padj,
                  mean_a = rowMeans(nc[, grp_all == a]), mean_b = rowMeans(nc[, grp_all == b]))
  v <- v[v$baseMean > 0, ]
  v$padj[is.na(v$padj)] <- 1
  v$DE <- ifelse(v$padj < max_padj & v$log2FC > min_lfc, "right", ifelse(v$padj < max_padj & v$log2FC < -min_lfc, "left", "ns"))
  v$nlp <- pmin(-log10(pmax(v$padj, 1e-300)), 300)

  sel <- do.call(rbind, lapply(names(cmp$genes), function(s) data.frame(gene = cmp$genes[[s]], set = s)))
  stopifnot(sel$gene %in% v$gene)
  cand <- v[v$DE != "ns" & v$biotype == "protein_coding" & !grepl("^ENSG", v$gene) & pmax(v$mean_a, v$mean_b) >= min_expr &
            !v$gene %in% sel$gene, ]
  top <- do.call(rbind, lapply(c("left", "right"), function(s) {
    x <- cand[cand$DE == s, ]; head(x[order(x$padj, -abs(x$log2FC)), ], n_top) }))
  lab_sel <- merge(v, sel, by = "gene")
  lab_sel <- lab_sel[match(sel$gene, lab_sel$gene), ]   # keep the order of the gene sets
  lab_sel$set <- factor(lab_sel$set, levels = names(cmp$genes))
  n_de <- table(factor(v$DE, levels = c("left", "right")))

  p <- ggplot(v, aes(log2FC, nlp)) +
    geom_point(data = v[v$DE == "ns", ], colour = "grey82", size = 0.6) +
    geom_point(data = v[v$DE != "ns", ], aes(colour = DE), size = 0.8, alpha = 0.6) +
    geom_vline(xintercept = c(-min_lfc, min_lfc), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_hline(yintercept = -log10(max_padj), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_point(data = top, aes(colour = DE), size = 1.6) +
    geom_point(data = lab_sel, aes(fill = set), shape = 21, size = 2.6, colour = "black", stroke = 0.5) +
    geom_text_repel(data = top, aes(label = gene, colour = DE), size = 3.8, fontface = "italic", max.overlaps = Inf,
                    min.segment.length = 0, segment.colour = "grey55", segment.size = 0.3, box.padding = 0.35,
                    seed = 1, show.legend = FALSE) +
    geom_label_repel(data = lab_sel, aes(label = gene, fill = set), size = 4.1, fontface = "bold.italic", colour = "black",
                     alpha = 0.9, label.size = 0.2, label.padding = 0.15, max.overlaps = Inf, min.segment.length = 0,
                     segment.colour = "black", segment.size = 0.4, box.padding = 0.6, seed = 2, show.legend = FALSE) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, size = 4.3, colour = side_pal[["left"]],
             label = paste0(n_de[["left"]], " higher in ", a)) +
    annotate("text", x = Inf, y = Inf, hjust = 1.08, vjust = 1.4, size = 4.3, colour = side_pal[["right"]],
             label = paste0(n_de[["right"]], " higher in ", b)) +
    scale_colour_manual(values = side_pal, guide = "none") +
    scale_fill_manual(values = setNames(sel_pal, names(cmp$genes)), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
    labs(x = paste0("log2 fold change (", b, " / ", a, ")"), y = expression(-log[10]~"adjusted p-value"),
         title = paste(a, "vs", b),
         caption = paste0("DESeq2 (apeglm-shrunken log2FC). Coloured: padj < ", max_padj, ", |log2FC| > ", min_lfc,
                          " (-log10 padj capped at 300).\nLabelled: top ", n_top,
                          " protein-coding DE genes on each side (smallest padj) and selected genes (boxes).")) +
    theme_classic(base_size = 14) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5),
          legend.text = element_text(size = 13),
          plot.caption = element_text(size = 9.5, colour = "grey35", hjust = 0))
  ggsave(file.path(outdir, paste0("volcano_", cmp$file, ".pdf")), p, width = 8, height = 7.5, device = pdf, family = "Aptos")
  ggsave(file.path(outdir, paste0("volcano_", cmp$file, ".png")), p, width = 8, height = 7.5, dpi = 300)

  out <- rbind(data.frame(label = "top 10", set = paste("higher in", ifelse(top$DE == "left", a, b)), top),
               data.frame(label = "selected", set = as.character(lab_sel$set), lab_sel[, names(top)]))
  out <- data.frame(label = out$label, set = out$set, gene = out$gene, gene_id = out$gene_id,
                    log2FC = round(out$log2FC, 2), padj = signif(out$padj, 3), DE = out$DE != "ns",
                    setNames(data.frame(round(out$mean_a), round(out$mean_b)),
                             paste0("mean_norm_count_", c(a, b))), check.names = FALSE)
  sh <- substr(gsub("[^A-Za-z0-9+]+", "_", cmp$file), 1, 31)
  addWorksheet(wb, sh); writeData(wb, sh, out, headerStyle = hdr)
  setColWidths(wb, sh, cols = 1:ncol(out), widths = c(9, 26, 11, 17, 8, 10, 6, 14, 14)); freezePane(wb, sh, firstRow = TRUE)
  cat(a, "vs", b, ": DE", n_de[["left"]], "higher in", a, "/", n_de[["right"]], "higher in", b, "\n")
  print(out[, c("label", "gene", "log2FC", "padj")], row.names = FALSE)
}
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Genes labelled on the volcano plots (07_differential_expression/05_volcano_thesis).",
  "DESeq2 Wald test on the 40-sample model (design ~group), log2FC shrunken with apeglm; positive = higher in the second group.",
  paste0("DE = padj < ", max_padj, " and |log2FC| > ", min_lfc, ". 'top 10' = protein-coding DE genes with the smallest padj on each side,"),
  paste0("  mean normalized count >= ", min_expr, " in the higher group. 'selected' = genes chosen by hand (forelimb / hindlimb, cardiac, pSp-LPM);"),
  "  they are labelled whether or not they are DE (DE column).",
  "Hindlimb genes TBX4 and HOXC10 are not expressed in these samples and are not shown.")), headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 130)
saveWorkbook(wb, file.path(outdir, "volcano_genes.xlsx"), overwrite = TRUE)
cat("done\n")
