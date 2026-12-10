# Step 14d: limb identity panel, version 2 (user + advisor, 2026-12-06). V1 (03_limb_identity_Xu_Zhang.R ->
#   08_limb_identity/) is kept unchanged; this script writes to 08_limb_identity_V2/.
# Changes from V1:
#   1. LPM added: our LPM (day 2), Yamada et al. 2021 day-2 LPM and Loh et al. 2016 day-2 lateral mesoderm (D2LtM).
#   2. Protein-coding genes only (no TBX5-AS1, EPIST, HOTAIR or other lncRNAs).
#   3. Larger forelimb block: genes higher in forelimb than hindlimb in every stage-matched embryo pair (rule below);
#      TBX5 / SHOX2 / MEIS1 / MEIS2 from the user's clean marker list ("Forelimb / proximal limb") shown as a
#      "Proximal" block because MEIS1/2 and SHOX2 are not forelimb-biased in the embryo atlases.
#   4. Extra figures with LBM+RAA (files named extra_*), not part of the main panel.
#   5. Anterior (ALX4, IRX3) and Posterior (HAND2, SHH) blocks removed; a small Lateral plate block (HAND1, FOXF1)
#      added so the new LPM columns can be read.
#   6. New figure: forelimb-hindlimb (FL-HL) score against Carnegie stage for all embryo populations, with our and the
#      published hPSC-derived samples in a side panel at their score (they have no Carnegie stage).
# Identity genes (V2 rule): protein-coding; higher in one limb than the other by > 1.3-fold in all five stage-matched
#   forelimb / hindlimb pairs (Zhang PCW5.6, PCW6.1; Xu CS12, CS13-14, CS15-16), by >= 1.75-fold on average
#   (mean log2FC >= 0.8), and >= 20 CPM in that limb.
# FL-HL score = mean log2(CPM + 1) of the hindlimb identity genes minus the mean of the forelimb identity genes.
#   0 = neither programme (or both equally); > 0 hindlimb-like; < 0 forelimb-like. A PCA axis was not used for
#   projection because a sample that lacks most genes (early LPM, hPSC-derived cells) then lands wherever the embryo
#   mean puts it, not at 0; PC1 of the same genes in the embryo limb buds is reported in the README for comparison.
# Output: 14_published_data_comparison/08_limb_identity_V2/
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(ggplot2); library(openxlsx); library(cowplot) })

proj <- "D:/Users/Shelly/RNA sequencing Exp 114"
base <- file.path(proj, "14_published_data_comparison")
od   <- file.path(base, "08_limb_identity_V2"); dir.create(od, showWarnings = FALSE)
nn   <- file.path(proj, "new_names_06-13")
source(file.path(nn, "_inputs/scripts/common/palette.R"))
source(file.path(nn, "_inputs/scripts/common/heatmap_utils.R"))
# Aptos in PDFs (user, 2026-12-06): registers an unembedded "Aptos" font family (see scripts/common/aptos_font.R);
#   PNGs are drawn in Arial because Aptos is not installed on this machine. Larger text throughout (user, 2026-12-06).
source(file.path(proj, "scripts/common/aptos_font.R"))
pdf_aptos <- function(filename, ...) grDevices::pdf(filename, ..., family = "Aptos")
save_heatmap_aptos <- function(ht, base, title, res = 200) {
  draw_it <- function() draw(ht, column_title = title, column_title_gp = gpar(fontsize = 15, fontface = "bold"),
                             heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
                             merge_legend = TRUE, padding = unit(c(4, 4, 4, 8), "mm"))
  pdf(NULL); d <- draw_it()
  w <- convertWidth(ComplexHeatmap:::width(d), "inch", valueOnly = TRUE)
  h <- convertHeight(ComplexHeatmap:::height(d), "inch", valueOnly = TRUE)
  dev.off()
  png(paste0(base, ".png"), width = w, height = h, units = "in", res = res, type = "cairo", family = "Arial"); draw_it(); dev.off()
  pdf_aptos(paste0(base, ".pdf"), width = w, height = h); draw_it(); dev.off()
}
lg <- function(x) log2(x + 1); cpm_of <- function(x) t(t(x) / colSums(x)) * 1e6
ours_show <- c("LPM", "Forelimb", "LBM")   # LPM first (day 2); Forelimb left of LBM, like the embryo datasets
limb_pal <- c("Embryo LPM" = "#B5C99A", "Hindlimb field" = "#F3CF94", "Forelimb bud" = "#3C5488", "Hindlimb bud" = "#E5A13B")
# Yamada et al. 2021 Nat Biomed Eng (GSE165620; total RNA, raw counts, gene symbols): day-2 LPM, day-4 LBM-like cells
#   and expanded ExpLBM PRRX1-high cells (passage 4-5)
yam_groups <- c("Yamada LPM" = "Day2_rep", "Yamada LBM" = "Day4_rep", "Yamada ExpLBM" = "ExpLBM_PRRX1_high_rep")
pub_pal <- c("Loh LPM" = "#C5B4D9", "Yamada LPM" = "#9FC5D9", "Yamada LBM" = "#E0C3A3", "Yamada ExpLBM" = "#B09C85")

rd <- function(id) {
  d <- file.path(base, "00_data", id, "pseudobulk")
  p <- as.matrix(read.delim(gzfile(file.path(d, "pseudobulk_counts.tsv.gz")), row.names = 1, check.names = FALSE))
  q <- as.matrix(read.delim(gzfile(file.path(d, "pseudobulk_cells_detected.tsv.gz")), row.names = 1, check.names = FALSE))
  m <- read.delim(file.path(d, "pseudobulk_populations.tsv"), check.names = FALSE)
  list(p = p, det = q, m = m[match(colnames(p), m$key), ], g = read.delim(file.path(d, "genes.tsv")))
}
# ---- Xu: limb clusters per limb x stage ----
X <- rd("Xu2023")
xl <- X$m$system == "limb"
X$m$limb <- ifelse(grepl("hindlimb", X$m$annotation), "Hindlimb bud", "Forelimb bud")
x_key <- paste0("Xu | ", X$m$limb, " | ", X$m$stage)
# ---- Zhang: undifferentiated mesenchyme per limb x stage (x region) ----
Z <- rd("Zhang2023")
mes <- c("Mes1", "Mes2", "Mes3", "Mes4", "TransMes", "DistalMes", "ProxMes", "ISL1+Mes", "RDH10+DistalMes")
cs_of <- c(Pcw5.1 = "CS15", Pcw5.4 = "CS16", Pcw5.6 = "CS16", Pcw6.1 = "CS17")
zl <- Z$m$celltype %in% mes & Z$m$adj_stage %in% names(cs_of)
Z$m$limb <- ifelse(Z$m$tissue == "hindlimb", "Hindlimb bud", "Forelimb bud")
z_key <- paste0("Zhang | ", Z$m$limb, " | ", sub("Pcw", "PCW", Z$m$adj_stage), " (", cs_of[Z$m$adj_stage], ")")

pool <- function(D, keep, key) list(cnt = t(rowsum(t(D$p[, keep]), key[keep])), det = t(rowsum(t(D$det[, keep]), key[keep])),
                                    n = tapply(D$m$n_cells[keep], key[keep], sum))
xp <- pool(X, xl, x_key); zp <- pool(Z, zl, z_key)
com <- Reduce(intersect, list(rownames(xp$cnt), rownames(zp$cnt)))

# ---- ours (all groups, incl. +RAA for the extra figures) ----
ss_all <- read.delim(file.path(nn, "_inputs/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss_all$sample_name]); rownames(m) <- cnt$GeneID
ours_cpm <- cpm_of(m)
ours_grp <- sapply(group_levels, function(g) rowMeans(ours_cpm[, ss_all$group == g, drop = FALSE]))
com <- intersect(com, rownames(m))
sym <- setNames(cnt$gene_name, cnt$GeneID)[com]
alt <- setNames(Z$g$gene_short_name, Z$g$gene_id)[com]; sym[is.na(sym) | sym == ""] <- alt[is.na(sym) | sym == ""]
bt  <- setNames(cnt$gene_biotype, cnt$GeneID)[com]
id_of <- function(s) { i <- com[match(s, sym)]; if (any(is.na(i))) i[is.na(i)] <- com[match(s[is.na(i)], alt)]; setNames(i, s) }

# ---- Yamada (symbols) ----
ye <- read.delim(file.path(base, "00_data/Yamada2021/expr.tsv"), check.names = FALSE)
ym <- as.matrix(ye[, -1]); rownames(ym) <- ye$gene
yam_cpm <- cpm_of(ym)
yam_rep <- yam_cpm[, unlist(lapply(yam_groups, function(p) grep(paste0("^", p), colnames(yam_cpm))))]
yam_lab <- names(yam_groups)[sapply(colnames(yam_rep), function(s) which(startsWith(s, yam_groups)))]
yam_grp <- sapply(names(yam_groups), function(g) rowMeans(yam_rep[, yam_lab == g, drop = FALSE]))
# ---- Loh et al. 2016 Cell (GSE85066): day-2 lateral mesoderm, bulk TPM (rescaled to 1e6 per sample) ----
le <- read.delim(file.path(base, "00_data/Loh2016/expr.tsv"), check.names = FALSE)
lm_ <- as.matrix(le[, c("D2LtM_1", "D2LtM_2")]); rownames(lm_) <- le$gene
loh_rep <- cpm_of(lm_); loh_lab <- rep("Loh LPM", 2)
loh_grp <- cbind("Loh LPM" = rowMeans(loh_rep))
by_sym <- function(s, x) { v <- x[match(s, rownames(x)), , drop = FALSE]; rownames(v) <- s; v }

# ---- Zeng et al. 2023 Cell Stem Cell (GSE155121): early embryo LPM, CS10 and CS12 (as in V1) ----
zd <- file.path(base, "00_data/Zeng2023/clusters")
zg <- read.delim(file.path(zd, "genes.tsv"))
zc <- cbind(as.matrix(read.delim(gzfile(file.path(zd, "pseudobulk_counts.tsv.gz")), row.names = 1, check.names = FALSE)),
            as.matrix(read.delim(gzfile(file.path(zd, "W4LPM_pseudobulk_counts.tsv.gz")), row.names = 1, check.names = FALSE)))
zdet <- cbind(as.matrix(read.delim(gzfile(file.path(zd, "pseudobulk_cells_detected.tsv.gz")), row.names = 1, check.names = FALSE)),
              as.matrix(read.delim(gzfile(file.path(zd, "W4LPM_pseudobulk_cells_detected.tsv.gz")), row.names = 1, check.names = FALSE)))
zpop <- rbind(read.delim(file.path(zd, "pseudobulk_populations.tsv")), read.delim(file.path(zd, "W4LPM_pseudobulk_populations.tsv")))
zn <- setNames(zpop$n_cells, zpop$key)
zcpm_cl <- cpm_of(zc); zs <- function(g) zcpm_cl[match(g, zg$gene_short_name), ]
is3 <- startsWith(colnames(zc), "W3-1|"); is4 <- startsWith(colnames(zc), "W4LPM_")
z_post10 <- is3 & zs("HAND1") >= 50 & zs("PITX1") >= 100 & zs("HOXA10") >= 30
zeng_def <- list(
  "Zeng | Lateral plate | CS10" = colnames(zc)[is3 & zs("HAND1") >= 50 & zs("TNNT2") < 300 & zs("EPCAM") < 300 & zs("TBX6") < 100 & !z_post10],
  "Zeng | Posterior LPM | CS10" = colnames(zc)[z_post10],
  "Zeng | Posterior LPM (flank) | CS12" = colnames(zc)[is4 & zs("HAND1") >= 500 & zs("PITX1") >= 300],
  "Zeng | Hindlimb field | CS12" = colnames(zc)[is4 & zs("PITX1") >= 300 & zs("PRRX1") >= 150 & zs("TBX4") >= 10 & zs("HAND1") < 500])
zeng_cnt <- sapply(zeng_def, function(k) rowSums(zc[, k, drop = FALSE]))
zeng_det <- sapply(zeng_def, function(k) rowSums(zdet[, k, drop = FALSE]))
zeng_n <- sapply(zeng_def, function(k) sum(zn[k]))
zrow <- match(com, zg$gene_id); zrow[is.na(zrow)] <- match(sym[is.na(zrow)], zg$gene_short_name)
zeng_cpm <- cpm_of(zeng_cnt)[zrow, , drop = FALSE]; rownames(zeng_cpm) <- com
zeng_pct <- (100 * t(t(zeng_det) / zeng_n))[zrow, , drop = FALSE]; rownames(zeng_pct) <- com

emb_cpm <- cbind(zeng_cpm, cpm_of(xp$cnt)[com, ], cpm_of(zp$cnt)[com, ])
emb_pct <- cbind(zeng_pct, 100 * t(t(xp$det[com, ]) / as.numeric(xp$n[colnames(xp$det)])),
                 100 * t(t(zp$det[com, ]) / as.numeric(zp$n[colnames(zp$det)])))
emb_n <- c(zeng_n, xp$n, zp$n)
src_rank <- c(Zeng = 1, Xu = 2, Zhang = 3)
st_order <- function(k) { s <- sub(".*\\| ", "", k)
  order(src_rank[sub(" \\|.*", "", k)], ifelse(grepl("^Zeng", k), seq_along(k), 0), !grepl("Forelimb", k), s) }
emb_cols <- colnames(emb_cpm)[st_order(colnames(emb_cpm))]
emb_cols <- emb_cols[emb_n[emb_cols] >= 200]

# ---- identity genes (V2 rule, protein-coding) ----
ec <- lg(emb_cpm[com, ])
st_pairs <- c(Zhang = "PCW5.6 (CS16)", Zhang = "PCW6.1 (CS17)", Xu = "CS12", Xu = "CS13-14", Xu = "CS15-16")
fc <- sapply(seq_along(st_pairs), function(k) { p <- paste0(names(st_pairs)[k], " | ", c("Hindlimb", "Forelimb"), " bud | ", st_pairs[k])
  ec[, p[1]] - ec[, p[2]] })
colnames(fc) <- paste(names(st_pairs), st_pairs)
fl_max <- apply(ec[, grep("Forelimb bud", colnames(ec))], 1, max); hl_max <- apply(ec[, grep("Hindlimb bud", colnames(ec))], 1, max)
pc_ok <- !is.na(bt) & bt == "protein_coding"
hind_c <- com[pc_ok & apply(fc, 1, min) > log2(1.3) & rowMeans(fc) >= 0.8 & hl_max > lg(20)]
fore_c <- com[pc_ok & apply(fc, 1, max) < -log2(1.3) & rowMeans(fc) <= -0.8 & fl_max > lg(20)]
hind_c <- hind_c[order(-rowMeans(fc[hind_c, , drop = FALSE]))]; fore_c <- fore_c[order(rowMeans(fc[fore_c, , drop = FALSE]))]
# user, 2026-12-06: drop the data-driven-only forelimb genes (no known forelimb role; may reflect the forelimb being
#   ahead in development at the same stage); keep TBX5, EMX2 and the HOX4/5-8 genes. Also removed from the FL-HL score.
fore_weak <- c("TFAP2A", "NR3C1", "SERPINF1", "NFIB", "EGFL6")
fore_c <- fore_c[!sym[fore_c] %in% fore_weak]
# same for the hindlimb side (user, 2026-12-06): TMEM88 (a general lateral-plate / cardiac gene, 100-360 CPM in every LPM)
#   and FZD10 have no known hindlimb role; keeping them pushed every LPM toward "hindlimb"
hind_weak <- c("TMEM88", "FZD10")
hind_c <- hind_c[!sym[hind_c] %in% hind_weak]
cat("hindlimb identity:", sym[hind_c], "\nforelimb identity:", sym[fore_c], "\n")

# ---- gene blocks ----
hox_all <- paste0("HOX", rep(c("A", "B", "C", "D"), each = 13), rep(1:13, 4))
hox_all <- hox_all[hox_all %in% sym]
hox_all <- hox_all[order(as.integer(sub("HOX.", "", hox_all)), substr(hox_all, 4, 4))]   # paralog 1 -> 13, A -> D
hox_sort <- function(g) { h <- g[g %in% hox_all]; c(g[!g %in% hox_all], h[order(match(h, hox_all))]) }
blocks <- list(
  "Lateral\nplate" = c("HAND1", "FOXF1"),
  "Limb\nmesenchyme" = c("PRRX1", "PRRX2", "TWIST1"),
  "Forelimb\nidentity" = hox_sort(sym[fore_c]),
  "Hindlimb\nidentity" = hox_sort(sym[hind_c]))
# 5' HOXA / HOXD genes expressed in every limb bud (fore and hind); shown although low in our cells
blocks[["Limb-bud HOX\n(all limb buds)"]] <- c("HOXA9", "HOXA10", "HOXA11", "HOXD9", "HOXD10", "HOXD11")
hox_ours <- hox_all[apply(ours_grp[id_of(hox_all), ours_show], 1, max) >= 10]
blocks[["Other HOX\n(expressed\nin our cells)"]] <- setdiff(hox_ours, unlist(blocks))
blocks[["Proximal\n(clean list:\nforelimb /\nproximal)"]] <- setdiff(c("MEIS1", "MEIS2", "SHOX2"), unlist(blocks))
blocks[["Distal"]] <- setdiff(c("MSX1", "LHX2", "LHX9", "HOXA13", "HOXD13"), unlist(blocks))
genes <- unlist(blocks, use.names = FALSE); ids <- id_of(genes)
stopifnot(!anyNA(ids), all(bt[ids] == "protein_coding"))
block_f <- factor(rep(names(blocks), lengths(blocks)), levels = names(blocks))

# ---- figure 1: heatmap (ours_cols = our groups shown) ----
emb_part <- sub("^[^|]+\\| ([^|]+) \\|.*", "\\1", emb_cols)
emb_limb <- ifelse(grepl("^Zeng", emb_cols), ifelse(emb_part == "Hindlimb field", "Hindlimb field", "Embryo LPM"), emb_part)
emb_stage <- sub("^.*\\| ", "", emb_cols)
pub_cols <- c(colnames(loh_grp), names(yam_groups))
ann_col_of <- function(ours_cols) c(group_pal[ours_cols], pub_pal, limb_pal)
expr_col <- colorRamp2(c(0, 2, 4, 6, 8, 10), c("#F7F7F5", "#E3E7F1", "#C9D3E8", "#8491B4", "#3C5488", "#1F2D4F"))
heat_vals <- function(ours_cols) {
  v <- cbind(ours_grp[ids, ours_cols, drop = FALSE], by_sym(genes, loh_grp), by_sym(genes, yam_grp), emb_cpm[ids, emb_cols])
  rownames(v) <- genes; v
}
make_heatmap <- function(ours_cols, file, title) {
  vals <- heat_vals(ours_cols)
  na_mask <- is.na(vals); vals[na_mask] <- 0          # gene absent from a dataset's annotation (grey, "n/a")
  ds <- factor(c(rep("This study", length(ours_cols)), "Loh", rep("Yamada", ncol(yam_grp)), sub(" \\|.*", "", emb_cols)),
               levels = c("This study", "Loh", "Yamada", "Zeng", "Xu", "Zhang"))
  levels(ds) <- c("This study", "Loh et al.\n2016 (hPSC)", "Yamada et al.\n2021 (hPSC)", "Zeng et al. 2023\nearly embryo",
                  "Xu et al. 2023\nwhole limb buds", "Zhang et al. 2023\nlimb mesenchyme")
  limb <- c(ours_cols, pub_cols, emb_limb)
  col_lab <- c(paste0(ours_cols, " (day ", group_day[ours_cols], ")"), "LPM (day 2)", "LPM (day 2)", "LBM (day 4)",
               "ExpLBM PRRX1-high", paste0(sub(" bud$", "", emb_part), " ", emb_stage))
  top <- HeatmapAnnotation(
    Sample = factor(limb, levels = c(ours_cols, pub_cols, names(limb_pal))), col = list(Sample = ann_col_of(ours_cols)),
    show_annotation_name = FALSE, simple_anno_size = unit(6, "mm"),
    annotation_legend_param = list(Sample = list(title = NULL, nrow = 2, labels_gp = gpar(fontsize = 12),
                                                 grid_height = unit(6, "mm"), grid_width = unit(6, "mm"))))
  lv <- lg(vals); lv[na_mask] <- NA
  ht <- Heatmap(lv, name = "log2(CPM + 1)", col = expr_col, cluster_rows = FALSE, cluster_columns = FALSE,
                column_split = ds, column_gap = unit(c(3, 1.5, 3, 2, 2), "mm"), na_col = "grey80",
                column_title_gp = gpar(fontsize = 13, fontface = "bold"),
                row_split = block_f, row_title_rot = 0, row_title_gp = gpar(fontsize = 12.5), row_gap = unit(1.6, "mm"),
                row_names_side = "right", row_names_gp = gpar(fontsize = 12.5, fontface = "italic"),
                column_labels = col_lab, column_names_rot = 50,
                column_names_gp = gpar(fontsize = 12.5), column_names_max_height = unit(7, "cm"),
                top_annotation = top, border = TRUE, rect_gp = gpar(col = "white", lwd = 0.4),
                width = unit(ncol(lv) * 16, "mm"), height = unit(nrow(lv) * 6.4, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) {
                  v <- vals[i, j]; grid.text(if (na_mask[i, j]) "n/a" else if (v < 0.5) "" else sprintf("%.0f", v), x, y,
                                             gp = gpar(fontsize = 9, col = if (!na_mask[i, j] && lv[i, j] > 6) "white" else "grey25"))
                },
                heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter",
                                            legend_width = unit(6, "cm"), at = c(0, 2, 4, 6, 8, 10),
                                            title_gp = gpar(fontsize = 13, fontface = "bold"), labels_gp = gpar(fontsize = 12),
                                            grid_height = unit(6, "mm")))
  save_heatmap_aptos(ht, file.path(od, file), title)
  vals
}
ttl <- paste0("Limb identity: our LPM, Forelimb and LBM vs hPSC-derived LPM / LBM (Loh 2016, Yamada 2021), early human embryo LPM (CS10-12) and limb buds (CS12-17)\n",
              "numbers = CPM (Loh: TPM); colour = log2(CPM + 1); forelimb / hindlimb identity genes = higher in that limb in all 5 stage-matched embryo pairs; protein-coding only")
vals <- make_heatmap(ours_show, "1_limb_identity_heatmap", ttl)
vals_raa <- make_heatmap(c("LPM", "Forelimb", "LBM", "LBM+RAA"), "extra_1_limb_identity_heatmap_with_LBM+RAA",
                         sub("our LPM, Forelimb and LBM", "our LPM, Forelimb, LBM and LBM+RAA (extra)", ttl))

# ---- FL-HL score ----
fl_sym <- sym[fore_c]; hl_sym <- sym[hind_c]
score_log <- function(L) colMeans(L[hl_sym, , drop = FALSE], na.rm = TRUE) - colMeans(L[fl_sym, , drop = FALSE], na.rm = TRUE)
axis_ids <- id_of(c(fl_sym, hl_sym))
lg_sym <- function(M) { L <- lg(M); L }
emb_L <- lg(emb_cpm[axis_ids, emb_cols]); rownames(emb_L) <- c(fl_sym, hl_sym)
ours_L <- lg(ours_cpm[axis_ids, ]); rownames(ours_L) <- c(fl_sym, hl_sym)
yam_L <- lg(by_sym(c(fl_sym, hl_sym), yam_rep)); loh_L <- lg(by_sym(c(fl_sym, hl_sym), loh_rep))
# PC1 of the same genes in the embryo limb buds (for the README: how close the score is to a PCA axis)
bud <- grepl("bud", emb_cols)
pca <- prcomp(t(emb_L[, bud]), center = TRUE, scale. = FALSE)
pc1 <- pca$x[, 1]; if (cor(pc1, score_log(emb_L[, bud])) < 0) pc1 <- -pc1
pc1_var <- round(100 * pca$sdev[1]^2 / sum(pca$sdev^2), 1); pc1_r <- round(cor(pc1, score_log(emb_L[, bud])), 3)
cat("PC1 of identity genes in embryo limb buds:", pc1_var, "% variance; r with FL-HL score =", pc1_r, "\n")

cs_num <- function(k) {
  s <- sub("^.*\\| ", "", k); src <- sub(" \\|.*", "", k)
  x <- ifelse(grepl("CS13-14", s), 13.5, ifelse(grepl("CS15-16", s), 15.5, as.numeric(sub(".*CS(\\d+).*", "\\1", s))))
  x[grepl("PCW5.4", s)] <- 15.8; x[grepl("PCW5.6", s)] <- 16.2          # two Zhang samples are both CS16
  x
}
emb_df <- data.frame(id = emb_cols, source = c(Zeng = "Zeng et al. 2023", Xu = "Xu et al. 2023", Zhang = "Zhang et al. 2023")[sub(" \\|.*", "", emb_cols)],
                     population = emb_limb, stage = emb_stage, CS = cs_num(emb_cols), score = score_log(emb_L))
emb_df$traj <- paste(emb_df$source, emb_df$population)
vit_df <- function(ours_groups) {
  o <- ss_all$group %in% ours_groups
  rbind(data.frame(id = ss_all$sample_name[o], source = "This study", population = ss_all$group[o], score = score_log(ours_L[, ss_all$sample_name[o], drop = FALSE])),
        data.frame(id = colnames(loh_rep), source = "Loh et al. 2016", population = loh_lab, score = score_log(loh_L)),
        data.frame(id = colnames(yam_rep), source = "Yamada et al. 2021", population = yam_lab, score = score_log(yam_L)))
}
vit_x <- c("Loh LPM" = "Loh 2016\nLPM d2", "Yamada LPM" = "Yamada 2021\nLPM d2", "LPM" = "This study\nLPM d2",
           "Yamada LBM" = "Yamada 2021\nLBM d4", "LBM" = "This study\nLBM d4", "LBM+RAA" = "This study\nLBM+RAA d4",
           "Forelimb" = "This study\nForelimb d4", "Yamada ExpLBM" = "Yamada 2021\nExpLBM")

pos_plot <- function(ours_groups, file) {
  vd <- vit_df(ours_groups)
  vd$x <- factor(vit_x[vd$population], levels = vit_x[names(vit_x) %in% vd$population])
  mean_ours <- tapply(vd$score[vd$source == "This study"], vd$population[vd$source == "This study"], mean)
  yl <- range(c(emb_df$score, vd$score)) + c(-0.4, 0.4)
  pal <- c(limb_pal, group_pal[ours_groups], pub_pal)
  hl_df <- data.frame(population = names(mean_ours), score = as.numeric(mean_ours))
  hl_df <- hl_df[order(-hl_df$score), ]
  hl_df$vj <- -0.4; for (k in seq_len(nrow(hl_df))[-1]) if (hl_df$score[k - 1] - hl_df$score[k] < 0.3) hl_df$vj[k] <- 1.4   # label below when lines are close
  p1 <- ggplot(emb_df, aes(CS, score)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf, fill = "#E5A13B", alpha = 0.06) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#3C5488", alpha = 0.06) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_hline(data = hl_df, aes(yintercept = score, colour = population), linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
    geom_text(data = hl_df, aes(x = 17.45, y = score, label = population, colour = population, vjust = vj), hjust = 0,
              size = 4, show.legend = FALSE) +
    geom_line(data = emb_df[emb_df$source != "Zeng et al. 2023", ], aes(group = traj), colour = "grey70", linewidth = 0.4) +
    geom_point(aes(fill = population, shape = source), size = 4, colour = "grey25", stroke = 0.4) +
    ggrepel::geom_label_repel(data = emb_df[emb_df$source == "Zeng et al. 2023", ], fill = "white", label.size = 0, label.padding = unit(0.12, "lines"),
                             aes(label = c("Lateral plate" = "lateral plate", "Posterior LPM" = "posterior LPM",
                                           "Posterior LPM (flank)" = "flank LPM", "Hindlimb field" = "hindlimb field")[
                                             sub("^Zeng \\| ([^|]+) \\|.*", "\\1", id)]),
                             size = 3.7, colour = "grey30", nudge_x = 0.45, direction = "y", hjust = 0, min.segment.length = 0.2, seed = 1) +
    annotate("text", x = 9.6, y = yl[2], label = "hindlimb-like", hjust = 0, vjust = 1, size = 4.2, colour = "#B5781F", fontface = "italic") +
    annotate("text", x = 9.6, y = yl[1], label = "forelimb-like", hjust = 0, vjust = 0, size = 4.2, colour = "#3C5488", fontface = "italic") +
    scale_fill_manual(values = limb_pal, name = NULL) + scale_colour_manual(values = pal, guide = "none") +
    scale_shape_manual(values = c("Zeng et al. 2023" = 25, "Xu et al. 2023" = 24, "Zhang et al. 2023" = 22), name = NULL) +
    scale_x_continuous(breaks = 10:17, labels = paste0("CS", 10:17), limits = c(9.5, 18.3)) +
    coord_cartesian(ylim = yl) +
    labs(x = "Carnegie stage", y = "FL-HL score\n(mean hindlimb genes - mean forelimb genes, log2 CPM)",
         title = "Human embryo (single-cell pseudobulk)") +
    theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.box = "vertical", panel.grid.minor = element_blank(),
                                     plot.title = element_text(size = 13, face = "bold")) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.5), order = 1), shape = guide_legend(order = 2))
  p2 <- ggplot(vd, aes(x, score)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf, fill = "#E5A13B", alpha = 0.06) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#3C5488", alpha = 0.06) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.55, linewidth = 0.3, colour = "grey35") +
    geom_point(aes(fill = population), shape = 21, size = 2.8, colour = "grey25", stroke = 0.35,
               position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_fill_manual(values = pal, guide = "none") + coord_cartesian(ylim = yl) +
    labs(x = NULL, y = NULL, title = "hPSC-derived (no Carnegie stage)") +
    theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 11), panel.grid.minor = element_blank(),
                                     panel.grid.major.x = element_blank(), plot.title = element_text(size = 13, face = "bold"),
                                     plot.margin = margin(5.5, 5.5, 5.5, 2))
  leg <- get_legend(p1); p1 <- p1 + theme(legend.position = "none")
  body <- plot_grid(p1, p2, nrow = 1, align = "h", axis = "tb", rel_widths = c(2.3, 1.25))
  ttl_g <- ggdraw() + draw_label(paste0("Forelimb-hindlimb position against developmental stage: score from ", length(hl_sym), " hindlimb and ",
                                        length(fl_sym), " forelimb identity genes (protein-coding)"), fontface = "bold", size = 14, x = 0.01, hjust = 0)
  sub_g <- ggdraw() + draw_label(paste0("0 = neither programme on (or both equal). Dashed lines = mean of our replicates.\n",
                                        "Hindlimb genes: ", paste(hl_sym, collapse = ", "), ".  Forelimb genes: ", paste(fl_sym, collapse = ", "), "."),
                                 size = 11, x = 0.01, hjust = 0, colour = "grey30", lineheight = 1.1)
  fig <- plot_grid(ttl_g, sub_g, body, leg, ncol = 1, rel_heights = c(0.06, 0.09, 1, 0.17))
  ggsave(file.path(od, paste0(file, ".pdf")), fig, width = 14, height = 7.8, device = pdf_aptos)
  ggsave(file.path(od, paste0(file, ".png")), fig, width = 14, height = 7.8, dpi = 200, bg = "white")
  vd
}
vd_main <- pos_plot(ours_show, "3_FL_HL_score_vs_stage")
vd_raa <- pos_plot(c(ours_show, "LBM+RAA"), "extra_3_FL_HL_score_vs_stage_with_LBM+RAA")

# ---- figure 2: scatter PITX1 vs TBX5 / HOXC10 / TBX4 ----
pt <- function(g) {
  i <- id_of(g); o <- ss_all$group %in% ours_show
  yv <- yam_rep[match(g, rownames(yam_rep)), ]; yv[is.na(yv)] <- 0
  lv_ <- loh_rep[match(g, rownames(loh_rep)), ]; lv_[is.na(lv_)] <- 0
  rbind(data.frame(source = "This study", label = ss_all$group[o], value = lg(ours_cpm[i, o]), id = ss_all$sample_name[o]),
        data.frame(source = "hPSC-derived (Loh 2016, Yamada 2021)", label = c(loh_lab, yam_lab), value = lg(c(lv_, yv)),
                   id = c(colnames(loh_rep), colnames(yam_rep))),
        data.frame(source = c(Zeng = "Zeng et al. 2023", Xu = "Xu et al. 2023", Zhang = "Zhang et al. 2023")[sub(" \\|.*", "", emb_cols)],
                   label = emb_limb, value = lg(emb_cpm[i, emb_cols]), id = emb_cols))
}
zr <- Z$m$celltype %in% mes & Z$m$adj_stage %in% c("Pcw5.6", "Pcw6.1")
zr_key <- paste(Z$m$limb, Z$m$adj_stage, Z$m$region)
za <- lg(cpm_of(t(rowsum(t(Z$p[, zr]), zr_key[zr]))))[com, ]
zreg <- function(g) data.frame(source = "Zhang et al. 2023", label = sub(" Pcw.*", "", colnames(za)),
                               value = za[id_of(g), ], id = paste("Zhang |", colnames(za)))
sc_df <- do.call(rbind, lapply(c("TBX5", "HOXC10", "TBX4"), function(g) {
  a <- rbind(pt("PITX1"), zreg("PITX1")); b <- rbind(pt(g), zreg(g))
  data.frame(a[, c("source", "label", "id")], x = a$value, y = b$value[match(a$id, b$id)], gene = g) }))
sc_df <- sc_df[!duplicated(sc_df[, c("id", "gene")]), ]
sc_df$gene <- factor(sc_df$gene, levels = c("TBX5", "HOXC10", "TBX4"), labels = c("TBX5 (forelimb)", "HOXC10 (hindlimb)", "TBX4 (hindlimb)"))
sc_df$label <- factor(sc_df$label, levels = c(ours_show, pub_cols, names(limb_pal)))
sc_df <- sc_df[!is.na(sc_df$x) & !is.na(sc_df$y), ]
sc_df$source <- factor(sc_df$source, levels = c("This study", "hPSC-derived (Loh 2016, Yamada 2021)", "Zeng et al. 2023", "Xu et al. 2023", "Zhang et al. 2023"))
p <- ggplot(sc_df, aes(x, y, fill = label, shape = source)) +
  geom_point(size = 2.6, colour = "grey25", stroke = 0.3, alpha = 0.9) +
  facet_wrap(~ gene, nrow = 1) +
  scale_fill_manual(values = ann_col_of(ours_show), name = NULL) + scale_shape_manual(values = c(21, 23, 25, 24, 22), name = NULL) +
  labs(x = "PITX1, log2(CPM + 1)", y = "log2(CPM + 1)",
       title = "PITX1 against forelimb and hindlimb genes: our replicates among hPSC-derived LPM / LBM, early embryo LPM and limb buds",
       subtitle = "circles = ours; diamonds = Loh / Yamada; down-triangles = Zeng CS10-12 LPM; triangles = Xu limb buds; squares = Zhang limb mesenchyme (stage, region)") +
  theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.box = "vertical", strip.background = element_rect(fill = "grey95"),
                                   strip.text = element_text(face = "italic")) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.5), nrow = 2))
ggsave(file.path(od, "2_PITX1_vs_TBX5_HOXC10_TBX4.pdf"), p, width = 13, height = 6.4, device = pdf_aptos)
ggsave(file.path(od, "2_PITX1_vs_TBX5_HOXC10_TBX4.png"), p, width = 13, height = 6.4, dpi = 200, bg = "white")

# ---- Excel ----
blk <- gsub("\n", " ", as.character(block_f))
heat_names <- function(v, ours_cols) { colnames(v) <- c(ours_cols, "Loh LPM (TPM)", names(yam_groups), emb_cols); v }
pct <- emb_pct[ids, emb_cols]; rownames(pct) <- genes
tab_cpm <- data.frame(block = blk, gene = genes, round(heat_names(vals, ours_show), 1), check.names = FALSE)
tab_raa <- data.frame(block = blk, gene = genes, round(ours_grp[ids, c("LPM", "Forelimb", "LBM", "LBM+RAA")], 1),
                      "log2FC LBM+RAA vs LBM" = round(lg(ours_grp[ids, "LBM+RAA"]) - lg(ours_grp[ids, "LBM"]), 2), check.names = FALSE)
tab_pct <- data.frame(block = blk, gene = genes, round(pct, 1), check.names = FALSE)
idg <- c(hind_c, fore_c)
cons <- data.frame(identity = c(rep("hindlimb", length(hind_c)), rep("forelimb", length(fore_c))), gene = sym[idg], gene_id = idg,
                   round(fc[idg, , drop = FALSE], 2), "mean log2FC hind-fore" = round(rowMeans(fc[idg, , drop = FALSE]), 2), check.names = FALSE)
names(cons)[4:(3 + ncol(fc))] <- paste0("log2FC hind-fore ", colnames(fc))
cons <- cbind(cons, round(ours_grp[idg, c("hPSC", "LPM", "LPM+RA", "LBM", "Forelimb", "LBM+RAA", "CV", "pSp-LPM")], 1))
sc_tab <- rbind(data.frame(dataset = emb_df$source, population = emb_df$population, sample = emb_df$id, stage = emb_df$stage,
                           CS_plotted = emb_df$CS, FL_HL_score = round(emb_df$score, 3)),
                data.frame(dataset = vd_raa$source, population = vd_raa$population, sample = vd_raa$id, stage = "in vitro",
                           CS_plotted = NA, FL_HL_score = round(vd_raa$score, 3)))
pops <- data.frame(population = emb_cols, cells = as.integer(emb_n[emb_cols]),
                   zeng_clusters = sapply(emb_cols, function(k) if (k %in% names(zeng_def)) paste(zeng_def[[k]], collapse = ", ") else ""))
readme <- data.frame(README = c(
  "Limb identity panel, version 2 (script scripts/14_published_data_comparison/04_limb_identity_V2.R; V1 is in ../08_limb_identity/).",
  "Changes from V1: LPM columns added (ours day 2, Loh 2016 D2LtM, Yamada 2021 day 2); protein-coding genes only (TBX5-AS1, EPIST, HOTAIR",
  "  removed); larger forelimb block; Anterior / Posterior blocks removed; Lateral plate block (HAND1, FOXF1) added; FL-HL score figure added;",
  "  LBM+RAA shown only in the extra_* files and in sheets LBM+RAA_extra / FL_HL_score.",
  "Identity genes: protein-coding, higher in one limb than the other by > 1.3-fold in all 5 stage-matched embryo pairs (Zhang PCW5.6, PCW6.1;",
  "  Xu CS12, CS13-14, CS15-16), >= 1.75-fold on average (mean log2FC >= 0.8) and >= 20 CPM in that limb (sheet identity_genes).",
  "  Several forelimb genes are anterior (HOX4/5-paralog) genes, which in the mouse are expressed in the forelimb-field lateral plate and",
  "  start Tbx5 there, while caudal HOXC9 represses it (Minguillon et al. 2012 Development 139:3180, doi:10.1242/dev.084814; Nishimoto et al.",
  "  2014 PLoS Genet 10:e1004245, doi:10.1371/journal.pgen.1004245). EMX2 is needed for the scapula and ilium (Pellegrini et al. 2001",
  "  Dev Biol 232:149, doi:10.1006/dbio.2001.0159). Five other genes passing the rule (NR3C1, SERPINF1, NFIB, EGFL6, TFAP2A)",
  "  have no known forelimb role and were removed (user, 2026-12-06); they may reflect the forelimb being ahead in development.",
  "  Likewise TMEM88 and FZD10 were removed from the hindlimb side (TMEM88 is a general lateral-plate / cardiac gene, 100-360 CPM in every",
  "  LPM, and pushed all LPMs toward 'hindlimb'). Remaining: hindlimb PITX1, ISL1, TBX4, HOXC8-11; forelimb TBX5, EMX2, HOXB4/B5/C5/A7/D8.",
  "Proximal block = the clean-list 'Forelimb / proximal limb' genes other than TBX5 (MEIS1, MEIS2, SHOX2); in the embryo atlases MEIS1/2",
  "  are slightly higher in the hindlimb and SHOX2 is similar in both, so they mark proximal limb, not forelimb.",
  "FL-HL score: mean log2(CPM + 1) of the hindlimb identity genes minus mean of the forelimb identity genes (per sample / population).",
  "  0 = neither programme (or both equally); > 0 hindlimb-like; < 0 forelimb-like. Embryo populations are plotted at their Carnegie stage",
  "  (Xu CS13-14 at 13.5, CS15-16 at 15.5; Zhang PCW5.4 and 5.6 are both CS16 and are drawn at 15.8 and 16.2). hPSC-derived samples have",
  paste0("  no Carnegie stage and are in a side panel. For comparison, PC1 of the same genes in the 12 embryo limb-bud pseudobulks explains ", pc1_var,
         "% of variance and correlates with the score at r = ", pc1_r, ";"),
  "  a PCA axis was not used to place the other samples because a sample lacking most genes then lands wherever the embryo mean puts it.",
  "Datasets: Xu et al. 2023 Nat Cell Biol (GSE157329; whole limb buds CS12-16); Zhang et al. 2023 Nature (E-MTAB-8813; limb mesenchyme",
  "  PCW5.1-6.1 = CS15-17); Zeng et al. 2023 Cell Stem Cell (GSE155121; whole embryos CS10 and CS12, clustered here, see V1 README);",
  "  Yamada et al. 2021 Nat Biomed Eng (GSE165620; total-RNA counts, CPM; day-2 LPM, day-4 LBM, ExpLBM PRRX1-high);",
  "  Loh et al. 2016 Cell (GSE85066; day-2 lateral mesoderm D2LtM, bulk TPM rescaled to 1e6). Loh and Yamada are full-length libraries,",
  "  so their levels compare more roughly with the 3' UMI data (ours, Zeng, Xu, Zhang).",
  "Embryo values: UMI counts summed per population, CPM (and % of cells with >= 1 UMI). Ours: mean CPM of 4 replicates.",
  "Sheets: CPM (main heatmap), pct_cells, identity_genes, FL_HL_score (all samples incl. LBM+RAA), LBM+RAA_extra, embryo_populations."))
wb <- createWorkbook()
sheets <- list(README = readme, CPM = tab_cpm, pct_cells = tab_pct, identity_genes = cons, FL_HL_score = sc_tab,
               "LBM+RAA_extra" = tab_raa, embryo_populations = pops)
for (nm in names(sheets)) {
  addWorksheet(wb, nm); d <- sheets[[nm]]
  writeData(wb, nm, d, headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE)); setColWidths(wb, nm, 1:ncol(d), "auto")
}
saveWorkbook(wb, file.path(od, "limb_identity_V2.xlsx"), overwrite = TRUE)
writeLines(readme$README, file.path(od, "README.txt"))
print(aggregate(score ~ source + population, vd_raa, mean))
print(emb_df[, c("id", "score")])
print(tab_raa[, -1])
cat("done\n")
