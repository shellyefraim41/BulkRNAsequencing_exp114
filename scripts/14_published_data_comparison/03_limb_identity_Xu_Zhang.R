# Step 14c: limb identity of LBM and Forelimb against human embryo limb atlases, plus Zeng 2023 early-embryo LPM CS10-12 (user, 2026-12-02: figure panel;
#   "maybe we will call the LBM hindlimb").
#   Xu et al. 2023 Nat Cell Biol (GSE157329): whole embryos CS12-16, limb clusters ("domain" = forelimb, "hindlimb-n").
#   Zhang et al. 2023 Nature (CELLxGENE "lpm_scRNAseq", E-MTAB-8813): limb mesenchyme, forelimb PCW5.6-6.1, hindlimb
#   PCW5.1-9.3; only undifferentiated mesenchyme used (Mes1-4, TransMes, Prox/DistalMes, ISL1+Mes, RDH10+DistalMes),
#   stages up to PCW6.1 (CS17) so forelimb and hindlimb are stage-matched.
#   Embryo values = pseudobulk (UMI counts summed per population) -> CPM; ours = mean CPM of 4 replicates. All three
#   are 3' UMI counts, so CPM levels are roughly comparable (on / off and order of magnitude, not exact values).
#   Consensus forelimb / hindlimb genes: higher in one limb than the other in every stage- and region-matched pair of
#   Zhang (> 2-fold) and in Xu CS13-14 and CS15-16 (> 1.5-fold).
# Output: 14_published_data_comparison/08_limb_identity/
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(ggplot2); library(openxlsx) })

proj <- "D:/Users/Shelly/RNA sequencing Exp 114"
base <- file.path(proj, "14_published_data_comparison")
od   <- file.path(base, "08_limb_identity"); dir.create(od, showWarnings = FALSE)
nn   <- file.path(proj, "new_names_06-13")
source(file.path(nn, "_inputs/scripts/common/palette.R"))
source(file.path(nn, "_inputs/scripts/common/heatmap_utils.R"))
lg <- function(x) log2(x + 1); cpm_of <- function(x) t(t(x) / colSums(x)) * 1e6
ours_show <- c("Forelimb", "LBM")   # Forelimb left, like the embryo datasets (user, 2026-12-02)
limb_pal <- c("Embryo LPM" = "#B5C99A", "Hindlimb field" = "#F3CF94", "Forelimb bud" = "#3C5488", "Hindlimb bud" = "#E5A13B")
# Yamada et al. 2021 Nat Biomed Eng (GSE165620; total RNA, raw counts, gene symbols): day-4 LBM-like cells and the
#   expanded ExpLBM PRRX1-high cells (passage 4-5); shown right of our data (user, 2026-12-02)
yam_groups <- c("Yamada LBM" = "Day4_rep", "Yamada ExpLBM" = "ExpLBM_PRRX1_high_rep")
yam_pal <- c("Yamada LBM" = "#91D1C2", "Yamada ExpLBM" = "#B09C85")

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

# ---- ours ----
ss  <- read.delim(file.path(nn, "_inputs/samplesheet.tsv"), check.names = FALSE)
ss  <- ss[ss$group %in% group_levels[!grepl("\\+RAA$", group_levels)], ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
ours_cpm <- cpm_of(m)
ours_grp <- sapply(unique(ss$group), function(g) rowMeans(ours_cpm[, ss$group == g, drop = FALSE]))
com <- intersect(com, rownames(m))
sym <- setNames(cnt$gene_name, cnt$GeneID)[com]
alt <- setNames(Z$g$gene_short_name, Z$g$gene_id)[com]; sym[is.na(sym) | sym == ""] <- alt[is.na(sym) | sym == ""]
id_of <- function(s) { i <- com[match(s, sym)]; if (any(is.na(i))) i[is.na(i)] <- com[match(s[is.na(i)], alt)]; setNames(i, s) }

# ---- Yamada (symbols) ----
ye <- read.delim(file.path(base, "00_data/Yamada2021/expr.tsv"), check.names = FALSE)
ym <- as.matrix(ye[, -1]); rownames(ym) <- ye$gene
yam_cpm <- cpm_of(ym)
yam_rep <- yam_cpm[, unlist(lapply(yam_groups, function(p) grep(paste0("^", p), colnames(yam_cpm))))]
yam_lab <- names(yam_groups)[sapply(colnames(yam_rep), function(s) which(startsWith(s, yam_groups)))]
yam_grp <- sapply(names(yam_groups), function(g) rowMeans(yam_rep[, yam_lab == g, drop = FALSE]))
yam_of <- function(s, x = yam_grp) { v <- x[match(s, rownames(x)), , drop = FALSE]; rownames(v) <- s; v }

# ---- Zeng et al. 2023 Cell Stem Cell (GSE155121): earlier stages (user, 2026-12-02) ----
#   GEO h5ad has no cell annotation, so the whole-embryo samples were clustered here (00_data/Zeng2023/scripts/
#   cluster_pseudobulk_Zeng2023.py; k-means on PCA). W3-1 = PCW3 = CS10 (two embryos; before any limb bud);
#   W4-1 = PCW4 (= CS12 per Fig. 1A), its lateral-plate / mesenchyme clusters re-clustered (prefix W4LPM_).
#   Populations, chosen by marker rules on cluster CPM:
#     CS10 lateral plate   = W3-1 clusters with HAND1 >= 50, TNNT2 < 300, EPCAM < 300, TBX6 < 100, not posterior
#     CS10 posterior LPM   = W3-1 clusters with HAND1 >= 50, PITX1 >= 100 and HOXA10 >= 30 (the PITX1+ caudal LPM)
#     CS12 posterior LPM (flank) = W4LPM clusters with HAND1 >= 500 and PITX1 >= 300 (PITX1+, PRRX1-low somatopleure)
#     CS12 hindlimb field = W4LPM clusters with PITX1 >= 300, PRRX1 >= 150, TBX4 >= 10, HAND1 < 500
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
print(zeng_def)
zeng_cnt <- sapply(zeng_def, function(k) rowSums(zc[, k, drop = FALSE]))
zeng_det <- sapply(zeng_def, function(k) rowSums(zdet[, k, drop = FALSE]))
zeng_n <- sapply(zeng_def, function(k) sum(zn[k]))
# map to our gene IDs (Zeng = older Ensembl annotation): by gene ID, else by symbol; genes absent stay NA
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

# ---- consensus forelimb / hindlimb genes ----
zr <- Z$m$celltype %in% mes & Z$m$adj_stage %in% c("Pcw5.6", "Pcw6.1")
zr_key <- paste(Z$m$limb, Z$m$adj_stage, Z$m$region)
za <- lg(cpm_of(t(rowsum(t(Z$p[, zr]), zr_key[zr]))))[com, ]
pairs <- c("Pcw5.6 Distal", "Pcw5.6 Middle", "Pcw5.6 Proximal", "Pcw6.1 Distal", "Pcw6.1 Proximal")
zfc <- sapply(pairs, function(p) za[, paste("Hindlimb bud", p)] - za[, paste("Forelimb bud", p)])
xa <- lg(cpm_of(xp$cnt)[com, ])
xfc <- sapply(c("CS13-14", "CS15-16"), function(s) xa[, paste0("Xu | Hindlimb bud | ", s)] - xa[, paste0("Xu | Forelimb bud | ", s)])
consistent <- function(fc, thr) apply(fc, 1, function(v) if (all(v > thr)) 1 else if (all(v < -thr)) -1 else 0)
cz <- consistent(zfc, 1); cx <- consistent(xfc, log2(1.5))
hind_c <- com[cz == 1 & cx == 1 & apply(za[, grep("Hindlimb", colnames(za))], 1, max) > lg(20)]
fore_c <- com[cz == -1 & cx == -1 & apply(za[, grep("Forelimb", colnames(za))], 1, max) > lg(20)]
hind_c <- hind_c[order(-rowMeans(zfc[hind_c, , drop = FALSE]))]; fore_c <- fore_c[order(rowMeans(zfc[fore_c, , drop = FALSE]))]
cat("consensus hindlimb:", sym[hind_c], "\nconsensus forelimb:", sym[fore_c], "\n")

# ---- gene blocks ----
hox_all <- paste0("HOX", rep(c("A", "B", "C", "D"), each = 13), rep(1:13, 4))
hox_all <- hox_all[hox_all %in% sym]
hox_all <- hox_all[order(as.integer(sub("HOX.", "", hox_all)), substr(hox_all, 4, 4))]   # paralog 1 -> 13, A -> D
blocks <- list(
  "Limb\nmesenchyme" = c("PRRX1", "PRRX2", "TWIST1"),
  "Forelimb\nidentity" = sym[fore_c],
  "Hindlimb\nidentity" = sym[hind_c])
# 5' HOXA / HOXD genes expressed in every limb bud (fore and hind); shown although low in our cells, because their
#   absence is informative (user, 2026-12-02)
blocks[["Limb-bud HOX\n(all limb buds)"]] <- c("HOXA9", "HOXA10", "HOXA11", "HOXD9", "HOXD10", "HOXD11")
hox_ours <- hox_all[apply(ours_grp[id_of(hox_all), ours_show], 1, max) >= 10]
blocks[["Other HOX\n(expressed\nin our cells)"]] <- setdiff(hox_ours, unlist(blocks))
blocks[["Proximal"]]  <- c("MEIS1", "MEIS2", "SHOX2")
blocks[["Distal"]]    <- setdiff(c("MSX1", "LHX2", "LHX9", "HOXA13", "HOXD13"), unlist(blocks))
blocks[["Anterior"]]  <- c("ALX4", "IRX3")
blocks[["Posterior"]] <- c("HAND2", "SHH")
genes <- unlist(blocks, use.names = FALSE); ids <- id_of(genes)
block_f <- factor(rep(names(blocks), lengths(blocks)), levels = names(blocks))

# ---- figure 1: heatmap ----
vals <- cbind(ours_grp[ids, ours_show], yam_of(genes), emb_cpm[ids, emb_cols]); rownames(vals) <- genes
na_mask <- is.na(vals)                     # gene absent from a dataset's annotation (shown grey, "n/a")
vals[na_mask] <- 0
ds <- factor(c(rep("This study", length(ours_show)), rep("Yamada", ncol(yam_grp)), sub(" \\|.*", "", emb_cols)),
             levels = c("This study", "Yamada", "Zeng", "Xu", "Zhang"))
levels(ds) <- c("This study", "Yamada et al.\n2021 (hPSC)", "Zeng et al. 2023\nearly embryo", "Xu et al. 2023\nwhole limb buds",
                "Zhang et al. 2023\nlimb mesenchyme")
emb_part <- sub("^[^|]+\\| ([^|]+) \\|.*", "\\1", emb_cols)
emb_limb <- ifelse(grepl("^Zeng", emb_cols), ifelse(emb_part == "Hindlimb field", "Hindlimb field", "Embryo LPM"), emb_part)
limb <- c(ours_show, names(yam_groups), emb_limb)
emb_stage <- sub("^.*\\| ", "", emb_cols)
col_lab <- c(paste0(ours_show, " (day ", group_day[ours_show], ")"), "LBM (day 4)", "ExpLBM PRRX1-high",
             paste0(sub(" bud$", "", emb_part), " ", emb_stage))
ann_col <- c(group_pal[ours_show], yam_pal, limb_pal)
top <- HeatmapAnnotation(
  Sample = factor(limb, levels = c(ours_show, names(yam_groups), names(limb_pal))), col = list(Sample = ann_col),
  show_annotation_name = FALSE, annotation_legend_param = list(Sample = list(title = NULL, nrow = 2)))
expr_col <- colorRamp2(c(0, 2, 4, 6, 8, 10), c("#F7F7F5", "#E3E7F1", "#C9D3E8", "#8491B4", "#3C5488", "#1F2D4F"))
lv <- lg(vals); lv[na_mask] <- NA
ht <- Heatmap(lv, name = "log2(CPM + 1)", col = expr_col, cluster_rows = FALSE, cluster_columns = FALSE,
              column_split = ds, column_gap = unit(c(3, 3, 2, 2), "mm"), na_col = "grey80", column_title_gp = gpar(fontsize = 9, fontface = "bold"),
              row_split = block_f, row_title_rot = 0, row_title_gp = gpar(fontsize = 8.5), row_gap = unit(1.2, "mm"),
              row_names_side = "right", row_names_gp = gpar(fontsize = 8.5, fontface = "italic"),
              column_labels = col_lab, column_names_rot = 50,
              column_names_gp = gpar(fontsize = 8.5), column_names_max_height = unit(4, "cm"),
              top_annotation = top, border = TRUE, rect_gp = gpar(col = "white", lwd = 0.4),
              width = unit(ncol(lv) * 12, "mm"), height = unit(nrow(lv) * 4.6, "mm"),
              cell_fun = function(j, i, x, y, w, h, fill) {
                v <- vals[i, j]; grid.text(if (na_mask[i, j]) "n/a" else if (v < 0.5) "" else sprintf("%.0f", v), x, y,
                                           gp = gpar(fontsize = 5.8, col = if (!na_mask[i, j] && lv[i, j] > 6) "white" else "grey25"))
              },
              heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter",
                                          legend_width = unit(4, "cm"), at = c(0, 2, 4, 6, 8, 10)))
save_heatmap(ht, file.path(od, "1_limb_identity_heatmap"),
             paste0("Limb identity: our Forelimb and LBM vs Yamada et al. LBM-like cells, early human embryo LPM (CS10-12) and limb buds (CS12-17)\n",
                    "numbers = CPM; colour = log2(CPM + 1); forelimb / hindlimb identity genes = consensus of both atlases"))

# ---- figure 2: scatter PITX1 vs TBX5 / HOXC10 / TBX4 ----
pt <- function(g) {
  i <- id_of(g)
  yv <- yam_rep[match(g, rownames(yam_rep)), ]; yv[is.na(yv)] <- 0
  rbind(data.frame(source = "This study", label = ss$group, value = lg(ours_cpm[i, ]), id = ss$sample_name)[ss$group %in% ours_show, ],
        data.frame(source = "Yamada et al. 2021", label = yam_lab, value = lg(yv), id = colnames(yam_rep)),
        data.frame(source = c(Zeng = "Zeng et al. 2023", Xu = "Xu et al. 2023", Zhang = "Zhang et al. 2023")[sub(" \\|.*", "", emb_cols)],
                   label = emb_limb, value = lg(emb_cpm[i, emb_cols]), id = emb_cols))
}
# Zhang by region too (more points, same stages)
zreg_cols <- colnames(za)
zreg <- function(g) data.frame(source = "Zhang et al. 2023", label = sub(" Pcw.*", "", zreg_cols),
                               value = za[id_of(g), zreg_cols], id = paste("Zhang |", zreg_cols))
sc_df <- do.call(rbind, lapply(c("TBX5", "HOXC10", "TBX4"), function(g) {
  a <- rbind(pt("PITX1"), zreg("PITX1")); b <- rbind(pt(g), zreg(g))
  data.frame(a[, c("source", "label", "id")], x = a$value, y = b$value[match(a$id, b$id)], gene = g) }))
sc_df <- sc_df[!duplicated(sc_df[, c("id", "gene")]), ]
sc_df$gene <- factor(sc_df$gene, levels = c("TBX5", "HOXC10", "TBX4"),
                     labels = c("TBX5 (forelimb)", "HOXC10 (hindlimb)", "TBX4 (hindlimb)"))
sc_df$label <- factor(sc_df$label, levels = c(ours_show, names(yam_groups), names(limb_pal)))
sc_df <- sc_df[!is.na(sc_df$x) & !is.na(sc_df$y), ]
sc_df$source <- factor(sc_df$source, levels = c("This study", "Yamada et al. 2021", "Zeng et al. 2023", "Xu et al. 2023", "Zhang et al. 2023"))
p <- ggplot(sc_df, aes(x, y, fill = label, shape = source)) +
  geom_point(size = 2.6, colour = "grey25", stroke = 0.3, alpha = 0.9) +
  facet_wrap(~ gene, nrow = 1) +
  scale_fill_manual(values = ann_col, name = NULL) + scale_shape_manual(values = c(21, 23, 25, 24, 22), name = NULL) +
  labs(x = "PITX1, log2(CPM + 1)", y = "log2(CPM + 1)",
       title = "PITX1 against forelimb and hindlimb genes: our replicates among Yamada LBM-like cells, early embryo LPM and limb buds",
       subtitle = paste0("circles = ours; diamonds = Yamada 2021; down-triangles = Zeng CS10-12 LPM;",
                         " triangles = Xu limb buds;",
                         " squares = Zhang limb mesenchyme (stage, region)")) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", strip.background = element_rect(fill = "grey95"),
                                   strip.text = element_text(face = "italic")) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.5)))
ggsave(file.path(od, "2_PITX1_vs_TBX5_HOXC10_TBX4.pdf"), p, width = 12, height = 5)
ggsave(file.path(od, "2_PITX1_vs_TBX5_HOXC10_TBX4.png"), p, width = 12, height = 5, dpi = 200)

# ---- Excel ----
pct <- emb_pct[ids, emb_cols]; rownames(pct) <- genes
tab_cpm <- data.frame(block = gsub("\n", " ", as.character(block_f)), gene = genes, round(vals, 1), check.names = FALSE)
tab_pct <- data.frame(block = gsub("\n", " ", as.character(block_f)), gene = genes, round(pct, 1), check.names = FALSE)
cons <- data.frame(identity = c(rep("hindlimb", length(hind_c)), rep("forelimb", length(fore_c))), gene = sym[c(hind_c, fore_c)],
                   gene_id = c(hind_c, fore_c), round(zfc[c(hind_c, fore_c), , drop = FALSE], 2),
                   round(xfc[c(hind_c, fore_c), , drop = FALSE], 2), check.names = FALSE)
names(cons)[4:ncol(cons)] <- c(paste0("Zhang log2FC hind-fore ", pairs), paste0("Xu log2FC hind-fore ", colnames(xfc)))
cons <- cbind(cons, round(ours_grp[c(hind_c, fore_c), c("hPSC", "LPM", "LPM+RA", "LBM", "Forelimb", "CV", "pSp-LPM")], 1))
pops <- data.frame(population = emb_cols, cells = as.integer(emb_n[emb_cols]),
                   zeng_clusters = sapply(emb_cols, function(k) if (k %in% names(zeng_def)) paste(zeng_def[[k]], collapse = ", ") else ""))
readme <- data.frame(README = c(
  "Limb identity of our groups against two human embryo limb atlases (script scripts/14_published_data_comparison/03_limb_identity_Xu_Zhang.R).",
  "Xu et al. 2023 Nat Cell Biol (GSE157329): limb clusters of whole embryos, CS12-16; 'domain' clusters = forelimb, 'hindlimb-n' = hindlimb.",
  "Zhang et al. 2023 Nature (CELLxGENE lpm_scRNAseq / E-MTAB-8813): undifferentiated limb mesenchyme, PCW5.1-6.1 (CS15-17);",
  "  forelimb only sampled at PCW5.6 and 6.1, so forelimb vs hindlimb is compared at matched stage and region (proximal / middle / distal).",
  "Zeng et al. 2023 Cell Stem Cell (GSE155121): whole embryos PCW3 (= CS10, two embryos, before any limb bud) and PCW4 (= CS12, Fig. 1A;",
  "  per-sample CS read from the paper's Fig. 1A; Table S1 has PCW only). GEO has no cell annotation, so cells were clustered here",
  "  (00_data/Zeng2023/scripts/cluster_pseudobulk_Zeng2023.py) and populations picked by marker rules: CS10 lateral plate (HAND1+),",
  "  CS10 posterior LPM (HAND1+ PITX1+ HOXA10+), CS12 posterior flank LPM (HAND1-high, PITX1+, PRRX1-low) and CS12 hindlimb field",
  "  (PITX1+ PRRX1+ TBX4+). Genes missing from Zeng's older gene annotation are NA ('n/a').",
  "Yamada et al. 2021 Nat Biomed Eng (GSE165620): hPSC-derived day-4 LBM-like cells and expanded ExpLBM PRRX1-high cells (PN4-5),",
  "  mean CPM of 2 replicates; total-RNA library (not 3'), so levels compare more roughly than between the other datasets.",
  "Embryo values: UMI counts summed per population, CPM (and % of cells with >= 1 UMI). Ours: mean CPM of 4 replicates.",
  "  All are 3' UMI data, so CPM values are roughly comparable across datasets (on / off, order of magnitude).",
  "Consensus identity genes: higher in hindlimb (or forelimb) in all 5 matched Zhang pairs (> 2-fold) and in Xu CS13-14 and CS15-16 (> 1.5-fold),",
  "  >= 20 CPM in that limb.",
  "Sheets: CPM (heatmap values), pct_cells (embryo % of cells detecting the gene), consensus_genes, embryo_populations."))
wb <- createWorkbook()
for (nm in c("README", "CPM", "pct_cells", "consensus_genes", "embryo_populations")) {
  addWorksheet(wb, nm)
  d <- switch(nm, README = readme, CPM = tab_cpm, pct_cells = tab_pct, consensus_genes = cons, embryo_populations = pops)
  writeData(wb, nm, d, headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE)); setColWidths(wb, nm, 1:ncol(d), "auto")
}
saveWorkbook(wb, file.path(od, "limb_identity.xlsx"), overwrite = TRUE)
writeLines(readme$README, file.path(od, "README.txt"))
cat("done\n")
