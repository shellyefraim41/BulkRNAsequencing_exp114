# Step 12: bar plots of selected lineage marker genes (DESeq2 normalized counts).
#   (1) classical route: hPSC -> LPM -> LBM / Cardiac;  SOX2, HAND1, FOXF1, PRRX1, NKX2-5
#   (2) basic and +RA side by side: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm;
#       the same genes plus HOXA5 and TBX5
# Bars = group mean, error bars = SD, points = the 4 replicates. One panel per gene, own y-axis.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "12_marker_gene_barplots")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))   # group_pal, group_title

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
sym <- cnt$gene_name[match(rownames(dds), cnt$GeneID)]
nc  <- counts(dds, normalized = TRUE)

classic_genes <- c("SOX2", "HAND1", "FOXF1", "PRRX1", "NKX2-5")
plots <- list(
  classical = list(groups = c("hPSC", "LPM", "LBM", "Cardiac"), genes = classic_genes,
                   title = "Marker genes along the classical route: hPSC \u2192 LPM \u2192 LBM / Cardiac",
                   ncol = 5, width = 14, height = 4.6),
  RA        = list(groups = c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm"),
                   genes = c(classic_genes, "HOXA5", "TBX5"),
                   title = "Marker genes, basic and +RA groups side by side",
                   ncol = 4, width = 15, height = 9.5))

long_of <- function(genes, groups) {
  ids <- sapply(genes, function(g) { i <- which(sym == g); stopifnot(length(i) == 1); rownames(dds)[i] })
  keep <- dds$group %in% groups
  data.frame(gene = factor(rep(genes, each = sum(keep)), levels = genes),
             gene_id = rep(ids, each = sum(keep)),
             sample = rep(colnames(dds)[keep], length(genes)),
             group = factor(rep(dds$group[keep], length(genes)), levels = groups),
             norm_count = as.vector(t(nc[ids, keep, drop = FALSE])))
}

tables <- list()
for (nm in names(plots)) {
  pl <- plots[[nm]]
  d  <- long_of(pl$genes, pl$groups)
  s  <- do.call(rbind, lapply(split(d, list(d$gene, d$group), drop = TRUE), function(x)
    data.frame(gene = x$gene[1], gene_id = x$gene_id[1], group = x$group[1],
               mean = mean(x$norm_count), sd = sd(x$norm_count))))
  s <- s[order(s$gene, s$group), ]
  tables[[nm]] <- s

  p <- ggplot(d, aes(group, norm_count)) +
    geom_col(data = s, aes(y = mean, fill = group), width = 0.72, alpha = 0.55) +
    geom_errorbar(data = s, aes(y = mean, ymin = pmax(mean - sd, 0), ymax = mean + sd),
                  width = 0.25, linewidth = 0.35, colour = "grey30") +
    geom_point(aes(fill = group), shape = 21, size = 1.9, colour = "grey20", stroke = 0.3,
               position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~gene, ncol = pl$ncol, scales = "free_y", axes = "all_x") +
    scale_fill_manual(values = group_pal, guide = "none") +
    scale_x_discrete(labels = function(g) sub("Gut Mesoderm", "Gut\nMesoderm", group_title(g))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08)), labels = scales::label_comma()) +
    labs(x = NULL, y = "normalized counts (DESeq2)", title = pl$title,
         subtitle = "bars = group mean, error bars = SD, points = replicates (n = 4)") +
    theme_bw() + theme(strip.background = element_rect(fill = "#EDEAE4"),
                       strip.text = element_text(face = "italic", size = 11),
                       panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
                       axis.text.x = element_text(size = if (length(pl$groups) > 4) 7.5 else 9))
  ggsave(file.path(outdir, paste0("barplot_", nm, ".png")), p, width = pl$width, height = pl$height, dpi = 200)
  ggsave(file.path(outdir, paste0("barplot_", nm, ".pdf")), p, width = pl$width, height = pl$height, device = cairo_pdf)
}

# group means / SD per gene (one sheet per figure) + per-sample values
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4")
for (nm in names(tables)) {
  addWorksheet(wb, nm)
  t <- tables[[nm]]; t$mean <- round(t$mean, 1); t$sd <- round(t$sd, 1)
  writeData(wb, nm, t, headerStyle = hs); setColWidths(wb, nm, 1:5, c(10, 18, 14, 10, 10))
}
all_genes <- plots$RA$genes; all_groups <- plots$RA$groups
ps <- long_of(all_genes, all_groups)
ps <- reshape(ps[, c("gene", "sample", "group", "norm_count")], idvar = c("sample", "group"),
              timevar = "gene", direction = "wide")
names(ps) <- sub("norm_count.", "", names(ps), fixed = TRUE)
ps[, all_genes] <- round(ps[, all_genes], 1)
addWorksheet(wb, "per_sample"); writeData(wb, "per_sample", ps, headerStyle = hs)
setColWidths(wb, "per_sample", 1:ncol(ps), c(26, 14, rep(9, length(all_genes))))
saveWorkbook(wb, file.path(outdir, "Marker_gene_counts.xlsx"), overwrite = TRUE)

print(tables$RA[, c("gene", "group", "mean", "sd")], row.names = FALSE, digits = 4)
