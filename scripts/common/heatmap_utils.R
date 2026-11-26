# Shared helpers for the ComplexHeatmap figures. Source after palette.R.
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })

z_fun <- colorRamp2(c(-2, -1, 0, 1, 2), z_cols)

# z-score each gene (row) across the samples (columns) shown
row_z <- function(x) {
  x <- x[apply(x, 1, sd) > 0, , drop = FALSE]
  t(scale(t(x)))
}

z_legend_param <- list(direction = "horizontal", at = -2:2, legend_width = unit(35, "mm"))

# draw a heatmap (list) with the device sized to its content; writes <base>.png and <base>.pdf
# extra_legends: additional Legend() objects shown with the others at the bottom
save_heatmap <- function(ht, base, title, res = 200, extra_legends = list()) {
  draw_it <- function() draw(ht, column_title = title, column_title_gp = gpar(fontsize = 12, fontface = "bold"),
                             heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
                             annotation_legend_list = extra_legends,
                             merge_legend = TRUE, padding = unit(c(4, 4, 4, 8), "mm"))
  pdf(NULL); d <- draw_it()
  w <- convertWidth(ComplexHeatmap:::width(d), "inch", valueOnly = TRUE)
  h <- convertHeight(ComplexHeatmap:::height(d), "inch", valueOnly = TRUE)
  dev.off()
  png(paste0(base, ".png"), width = w, height = h, units = "in", res = res, type = "cairo"); draw_it(); dev.off()
  cairo_pdf(paste0(base, ".pdf"), width = w, height = h); draw_it(); dev.off()
}
