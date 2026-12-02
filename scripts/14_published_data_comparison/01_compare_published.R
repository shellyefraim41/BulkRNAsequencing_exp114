# Step 14: comparison with published bulk RNA-seq datasets (user, 2026-12-01; papers chosen in
#   14_published_data_comparison/final papers to compare.xlsx; data prepared in 14_published_data_comparison/00_data/).
#   New group names only, without the +RAA groups. One folder per group:
#   01_hPSC, 02_LPM (with LPM+RA), 03_LBM, 04_Forelimb, 05_CV, 06_pSp-LPM; 00_overview = correlation map.
# Values are only compared WITHIN each dataset (labs, cell lines, library types and genome builds differ):
#   expression = log2(CPM + 1) (counts -> CPM; TPM / FPKM / CPM as provided; DESeq2-normalized -> CPM)
#   change     = mean log2(CPM + 1) of a population - mean of that dataset's own hPSC / day-0 samples
#   contrast   = the same question in both datasets (e.g. Forelimb vs LBM against forelimb vs hindlimb buds)
#   correlation map = Pearson r between the change-vs-hPSC profiles of our groups and of every published population,
#     over our 2000 most variable expressed genes (present in both datasets)
# Genes: our clean marker list (clean classic marker genes.xlsx) per group, up to 2 markers per paper that the paper
#   claims and the clean list lacks (00_data/<paper>/markers.tsv), and the HOX genes expressed in our cells
#   (09_Hox_genes/without_RAA/hox_gene_status.tsv). Mouse data (Mori, Nemec): one-to-one human orthologs.
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(ggplot2); library(ggrepel); library(openxlsx) })

proj <- "D:/Users/Shelly/RNA sequencing Exp 114"
base <- file.path(proj, "14_published_data_comparison")
din  <- file.path(base, "00_data")
nn   <- file.path(proj, "new_names_06-13")
source(file.path(nn, "_inputs/scripts/common/palette.R"))        # new names: group_levels, group_pal, z_cols, seq_cols
source(file.path(nn, "_inputs/scripts/common/heatmap_utils.R"))  # save_heatmap
our_groups <- group_levels[!grepl("\\+RAA$", group_levels)]
fix_sym <- function(g) { g[g == "TDGF1"] <- "CRIPTO"; g }        # Ensembl 114 calls TDGF1 "CRIPTO"
lg <- function(x) log2(x + 1)

# ---------------- our data ----------------
ss  <- read.delim(file.path(nn, "_inputs/samplesheet.tsv"), check.names = FALSE)
ss  <- ss[ss$group %in% our_groups, ]
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
cnt <- cnt[!startsWith(cnt$GeneID, "ERCC-") & !is.na(cnt$gene_name), ]
m <- rowsum(as.matrix(cnt[, ss$sample_name]), fix_sym(cnt$gene_name))
ours_cpm <- t(t(m) / colSums(m)) * 1e6
ours_lg  <- sapply(our_groups, function(g) rowMeans(lg(ours_cpm[, ss$group == g, drop = FALSE])))
ours_chg <- ours_lg - ours_lg[, "hPSC"]

# ---------------- published data ----------------
ds_info <- list(   # id, folder, expression file, value type, label
  list(id = "Yamada2021",   dir = "Yamada2021",   file = "expr.tsv",           type = "counts", label = "Yamada 2021"),
  list(id = "Yamada2022",   dir = "Yamada2022",   file = "expr.tsv",           type = "counts", label = "Yamada 2022"),
  list(id = "Nguyen2026",   dir = "Nguyen2026",   file = "expr.tsv",           type = "counts", label = "Nguyen 2026"),
  list(id = "Loh2016",      dir = "Loh2016",      file = "expr.tsv",           type = "TPM",    label = "Loh 2016"),
  list(id = "Hofbauer2021", dir = "Hofbauer2021", file = "expr.tsv",           type = "counts", label = "Hofbauer 2021"),
  list(id = "Schmidt2023",  dir = "Schmidt2023",  file = "expr.tsv",           type = "counts", label = "Schmidt 2023"),
  list(id = "Okubo2021",    dir = "Okubo2021",    file = "expr.tsv",           type = "norm",   label = "Okubo 2021"),
  list(id = "Palpant2017",  dir = "Palpant2017",  file = "expr.tsv",           type = "TPM",    label = "Palpant 2017"),
  list(id = "Cliff2017",    dir = "Colunga2019",  file = "expr_GSE101655.tsv", type = "FPKM",   label = "Cliff 2017"),
  list(id = "Colunga2019",  dir = "Colunga2019",  file = "expr.tsv",           type = "counts", label = "Colunga 2019"),
  list(id = "Mori2019",     dir = "Mori2019",     file = "expr.tsv",           type = "CPM",    label = "Mori 2019 (mouse)"))
ds_label <- setNames(sapply(ds_info, `[[`, "label"), sapply(ds_info, `[[`, "id"))
day_txt <- function(d) ifelse(is.na(d) | d == "" | d == "NA", "", ifelse(grepl("^(d|E|day)", d), d, paste0("d", d)))

pops <- list()   # one row per published population: dataset, label, our_group, role, mean log2 expression
expr_pop <- list()
for (di in ds_info) {
  s <- read.delim(file.path(din, di$dir, "samples.tsv"), check.names = FALSE, quote = "", colClasses = "character")
  if ("file" %in% names(s)) s <- s[s$file == di$file, ]
  drop <- grepl("smart-seq|outlier|exclude", s$notes, ignore.case = TRUE)    # Hofbauer Smart-seq2; Mori outlier
  if (any(drop)) cat(di$id, ": dropped", sum(drop), "samples (", paste(unique(s$population[drop]), collapse = "; "), ")\n")
  s <- s[!drop, ]
  e <- read.delim(file.path(din, di$dir, di$file), check.names = FALSE, quote = "")
  x <- as.matrix(e[, s$sample, drop = FALSE]); mode(x) <- "numeric"
  ok <- colMeans(is.na(x)) < 0.2                                              # Okubo d20 atrial: separate file, NA-rich
  s <- s[ok, ]; x <- x[, ok, drop = FALSE]
  x <- rowsum(replace(x, is.na(x), 0), fix_sym(e$gene))
  if (di$type %in% c("counts", "norm")) x <- t(t(x) / colSums(x)) * 1e6
  s$label <- trimws(ifelse(grepl("(^| )d?-?[0-9.]+|E[0-9]|day", s$population) | day_txt(s$day) == "", s$population,
                           paste0(s$population, ", ", day_txt(s$day))))
  s$key <- paste(di$id, s$label, sep = " | ")
  for (k in unique(s$key)) {
    j <- s$key == k
    expr_pop[[k]] <- rowMeans(lg(x[, j, drop = FALSE]))
    pops[[k]] <- data.frame(key = k, dataset = di$id, paper = di$label, label = s$label[j][1], our_group = s$our_group[j][1],
                            role = s$role[j][1], n = sum(j), type = di$type, stringsAsFactors = FALSE)
  }
}
pops <- do.call(rbind, pops)
pops$has_ref <- pops$dataset %in% pops$dataset[pops$role == "reference"]
ref_of <- sapply(unique(pops$dataset[pops$has_ref]), function(d) {                   # mean of all reference populations
  k <- pops$key[pops$dataset == d & pops$role == "reference"]
  g <- Reduce(intersect, lapply(expr_pop[k], names)); rowMeans(sapply(expr_pop[k], function(v) v[g]))
}, simplify = FALSE)
change_of <- function(k) { d <- pops$dataset[pops$key == k]; v <- expr_pop[[k]]; r <- ref_of[[d]]; g <- intersect(names(v), names(r)); v[g] - r[g] }
nemec <- read.delim(file.path(din, "Nemec2017/de.tsv"), check.names = FALSE, quote = "")
nemec <- nemec[grepl("^FL", nemec$comparison) & !is.na(nemec$gene), ]
nemec_fc <- setNames(-nemec$log2FC, fix_sym(nemec$gene))                           # file: positive = hindlimb; flipped

# ---------------- genes ----------------
cl <- read.xlsx(file.path(proj, "clean classic marker genes.xlsx"), 1)
cl$sym <- ifelse(toupper(cl$Gene) %in% rownames(ours_lg), toupper(cl$Gene), toupper(cl$Alias))
cl$sym <- fix_sym(cl$sym)
cl$Lineage.group[is.na(cl$Lineage.group)] <- "LBM"                                  # ALX4 has no group in the list: limb gene
stopifnot(cl$sym %in% rownames(ours_lg))
pm <- do.call(rbind, lapply(ds_info, function(di) {
  f <- file.path(din, di$dir, "markers.tsv"); if (!file.exists(f) || di$id == "Cliff2017") return(NULL)
  x <- read.delim(f, check.names = FALSE, quote = ""); if (!nrow(x)) return(NULL)
  x <- x[order(duplicated(x$our_group)), ]                                          # different groups first, then
  x <- head(x, 2)                                                                   # at most 2 per paper
  data.frame(gene = fix_sym(x$gene), our_group = x$our_group, paper = di$label, evidence = x$evidence)
}))
nemec_m <- read.delim(file.path(din, "Nemec2017/markers.tsv"), quote = "")
pm <- rbind(pm, data.frame(gene = nemec_m$gene, our_group = "Forelimb", paper = "Nemec 2017 (mouse)", evidence = nemec_m$evidence))
pm <- pm[!pm$gene %in% cl$sym, ]
hox <- read.delim(file.path(nn, "09_Hox_genes/without_RAA/hox_gene_status.tsv"))
hox <- hox$gene_name[hox$status != "not expressed"]

markers_for <- function(g) {
  lin <- c(hPSC = "hPSC", LPM = "LPM", LBM = "LBM", Forelimb = "LBM", CV = "CV", `pSp-LPM` = "pSp-LPM")[[g]]
  a <- data.frame(gene = cl$sym[cl$Lineage.group == lin], block = "Clean list", label = cl$sym[cl$Lineage.group == lin])
  p <- pm[sapply(strsplit(pm$our_group, ";"), function(z) g %in% z | (g == "Forelimb" & "LBM" %in% z)), ]
  if (nrow(p)) {
    p <- aggregate(paper ~ gene, p, function(z) paste(unique(z), collapse = ", "))
    a <- rbind(a, data.frame(gene = p$gene, block = "Paper markers", label = paste0(p$gene, " (", p$paper, ")")))
  }
  a[!duplicated(a$gene), ]
}

# ---------------- plotting helpers ----------------
chg_col <- colorRamp2(c(-6, -3, 0, 3, 6), z_cols)
lvl_col <- colorRamp2(c(0, 2, 5, 8, 12), seq_cols)
short_lab <- function(x) {
  x <- sub("^Cardioid time course ", "Cardioid ", x); x <- sub(" \\((Cardiac Mesoderm|Mesoderm Induction)\\)", "", x)
  x <- sub("^day-3 GARP\\+ cardiac mesoderm.*", "d3 GARP+ cardiac mesoderm", x)
  x <- sub("^mESC-derived (fore|hind)limb-type bud mesenchyme.*", "ES \\1limb-type bud (sorted)", x)
  x <- sub(" \\(paper: .*\\)", "", x); x <- gsub(" \\([^)]{18,}\\)", "", x)
  ifelse(nchar(x) > 45, paste0(substr(x, 1, 43), ".."), x)
}
col_meta <- function(keys) {                                   # column labels / splits for population columns
  ours <- startsWith(keys, "Ours | ")
  data.frame(key = keys, paper = ifelse(ours, "This study", pops$paper[match(keys, pops$key)]),
             label = ifelse(ours, sub("^Ours \\| ", "", keys), short_lab(pops$label[match(keys, pops$key)])))
}
draw_hm <- function(mat, rows, cols, col_fun, legend, title, file, cell_digits = 1, at = NULL) {
  cm <- col_meta(cols)
  rownames(mat) <- rows$label
  ht <- Heatmap(mat, name = legend, col = col_fun, na_col = "#E4E2DE",
                cluster_rows = FALSE, cluster_columns = FALSE,
                row_split = factor(rows$block, levels = unique(rows$block)), row_title_rot = 0,
                row_title_gp = gpar(fontsize = 8.5, fontface = "bold"), row_gap = unit(1.5, "mm"),
                row_names_side = "right", row_names_gp = gpar(fontsize = 8, fontface = "italic"),
                column_split = factor(cm$paper, levels = unique(cm$paper)), column_title_rot = 90,
                column_title_gp = gpar(fontsize = 8, fontface = "bold"), column_title_side = "top", column_gap = unit(2, "mm"),
                column_labels = cm$label, column_names_rot = 60, column_names_gp = gpar(fontsize = 7),
                column_names_max_height = unit(60, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.6), width = unit(ncol(mat) * 7, "mm"), height = unit(nrow(mat) * 4.3, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (!is.na(mat[i, j]))
                  grid.text(formatC(mat[i, j], format = "f", digits = cell_digits), x, y, gp = gpar(fontsize = 5.5, col = "grey15")),
                heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter", legend_width = unit(4, "cm"), at = at))
  save_heatmap(ht, file, title)
}
get_vals <- function(genes, keys, what) {                     # what = "change" or "level"
  sapply(keys, function(k) {
    if (startsWith(k, "Ours | ")) { g <- sub("^Ours \\| ", "", k); v <- if (what == "change") ours_chg[, g] else ours_lg[, g] }
    else v <- if (what == "change") change_of(k) else expr_pop[[k]]
    unname(v[genes])
  })
}

# ---------------- matched-question contrasts ----------------
pk <- function(d, pattern, grp = NULL) { x <- pops[pops$dataset == d & grepl(pattern, pops$label), ]
  if (!is.null(grp)) x <- x[x$our_group %in% grp, ]; x$key }
contrasts <- list(
  LBM = list(title = "LBM vs LPM", ours = c("LBM", "LPM"), pub = list(
    list(name = "Yamada 2021: day-4 LBM vs day-2 LPM", a = pk("Yamada2021", "LBM-like"), b = pk("Yamada2021", "LPM")),
    list(name = "Nguyen 2026: limb + RA (d6) vs LPM (d2)", a = pk("Nguyen2026", "limb mesenchyme"), b = pk("Nguyen2026", "lateral plate")))),
  Forelimb = list(title = "Forelimb vs LBM (forelimb vs hindlimb)", ours = c("Forelimb", "LBM"), pub = list(
    list(name = "Mori 2019: ES forelimb-type vs hindlimb-type", a = pk("Mori2019", "ES-FLB"), b = pk("Mori2019", "ES-HLB")),
    list(name = "Mori 2019: E10.5 forelimb vs hindlimb bud", a = pk("Mori2019", "^Forelimb bud \\(embryo\\)"), b = pk("Mori2019", "^Hindlimb bud \\(embryo\\)")),
    list(name = "Mori 2019: early forelimb vs hindlimb bud", a = pk("Mori2019", "Forelimb bud \\(embryo, early"), b = pk("Mori2019", "Hindlimb bud \\(embryo, early")),
    list(name = "Nemec 2017: E10.5 forelimb vs E11.0 hindlimb", nemec = TRUE))),
  CV = list(title = "CV vs LPM", ours = c("CV", "LPM"), pub = list(
    list(name = "Loh 2016: d3 cardiac mesoderm vs d2 lateral mesoderm", a = pk("Loh2016", "GARP"), b = pk("Loh2016", "D2LtM")),
    list(name = "Hofbauer 2021: d3.5-5.5 cardiac mesoderm vs d1.5", a = pk("Hofbauer2021", "Cardioid", "CV"), b = pk("Hofbauer2021", "Cardioid time course d1.5")),
    list(name = "Schmidt 2023: LV/FHF d3.5-5.5 vs LV d1.5", a = pk("Schmidt2023", "LV / FHF", "CV"), b = pk("Schmidt2023", "LV / FHF", "LPM")))),
  `pSp-LPM` = list(title = "pSp-LPM vs CV (+RA vs no RA)", ours = c("pSp-LPM", "CV"), pub = list(
    list(name = "Schmidt 2023: Atria (pSHF, RA) vs LV (FHF), d3.5-5.5", a = pk("Schmidt2023", "Atria", "pSp-LPM"), b = pk("Schmidt2023", "LV / FHF", "CV")),
    list(name = "Hofbauer 2021: epicardium cardiac mesoderm (BMP4 + RA) vs cardioid d3.5", a = pk("Hofbauer2021", "Epicardium protocol: cardiac"),
         b = pk("Hofbauer2021", "Cardioid time course d3.5")))))
contrast_fc <- function(p) {
  if (isTRUE(p$nemec)) return(nemec_fc)
  va <- rowMeans(sapply(expr_pop[p$a], identity)); vb <- rowMeans(sapply(expr_pop[p$b], identity)); va - vb
}

# ---------------- per-group folders ----------------
folders <- c(hPSC = "01_hPSC", LPM = "02_LPM", LBM = "03_LBM", Forelimb = "04_Forelimb", CV = "05_CV", `pSp-LPM` = "06_pSp-LPM")
hdr <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
for (g in names(folders)) {
  od <- file.path(base, folders[[g]]); dir.create(od, showWarnings = FALSE)
  ours_cols <- paste0("Ours | ", if (g == "LPM") c("LPM", "LPM+RA") else g)
  pub <- pops$key[pops$our_group == g & pops$role == (if (g == "hPSC") "reference" else "match")]
  if (g %in% c("LBM", "Forelimb")) pub <- union(pub, pops$key[pops$dataset == "Nguyen2026" & grepl("limb mesenchyme", pops$label)])
  pub <- pub[order(match(pops$dataset[match(pub, pops$key)], names(ds_label)))]
  pub_chg <- pub[pops$has_ref[match(pub, pops$key)]]
  mk <- markers_for(g)
  rows_m <- mk; rows_h <- data.frame(gene = hox, block = "HOX (expressed in our cells)", label = hox)
  wb <- createWorkbook(); sheets <- list()
  for (set in c("markers", "HOX")) {
    rows <- if (set == "markers") rows_m else rows_h
    lvl <- get_vals(rows$gene, c(ours_cols, pub), "level"); rownames(lvl) <- rows$label
    draw_hm(lvl, rows, c(ours_cols, pub), lvl_col, "log2(CPM or TPM + 1)",
            paste0(g, ": ", set, " - expression level in each dataset\n",
                   "log2(CPM or TPM + 1); grey = gene not in that dataset\n",
                   "levels compare only roughly between datasets (different library types): use for on / off"),
            file.path(od, paste0(set, "_expression_level")), at = c(0, 4, 8, 12))
    sheets[[paste0(set, "_level")]] <- data.frame(gene = rows$label, round(lvl, 2), check.names = FALSE)
    if (g != "hPSC") {
      chg <- get_vals(rows$gene, c(ours_cols, pub_chg), "change"); rownames(chg) <- rows$label
      draw_hm(chg, rows, c(ours_cols, pub_chg), chg_col, "log2 change vs own hPSC",
              paste0(g, ": ", set, " - change vs each dataset's own hPSC / day 0\n",
                     "log2; colour capped at +/-6, numbers = actual values\n",
                     "datasets without undifferentiated samples are only in the expression-level figure"),
              file.path(od, paste0(set, "_change_vs_hPSC")), at = c(-6, -3, 0, 3, 6))
      sheets[[paste0(set, "_change_vs_hPSC")]] <- data.frame(gene = rows$label, round(chg, 2), check.names = FALSE)
    }
  }
  # matched-question contrast
  if (!is.null(contrasts[[g]])) {
    ct <- contrasts[[g]]; oc <- ours_lg[, ct$ours[1]] - ours_lg[, ct$ours[2]]
    fcs <- lapply(ct$pub, contrast_fc); names(fcs) <- sapply(ct$pub, `[[`, "name")
    rows <- rbind(rows_m, rows_h)
    cm <- cbind(oc[rows$gene], sapply(fcs, function(f) f[rows$gene])); colnames(cm) <- c(paste("This study:", ct$ours[1], "vs", ct$ours[2]), names(fcs))
    rownames(cm) <- rows$label
    ht <- Heatmap(cm, name = "log2 fold change", col = chg_col, na_col = "#E4E2DE",
                  cluster_rows = FALSE, cluster_columns = FALSE, row_split = factor(rows$block, levels = unique(rows$block)),
                  row_title_rot = 0, row_title_gp = gpar(fontsize = 8.5, fontface = "bold"), row_gap = unit(1.5, "mm"),
                  row_names_side = "right", row_names_gp = gpar(fontsize = 8, fontface = "italic"),
                  column_split = factor(c("This study", rep("Published", length(fcs))), levels = c("This study", "Published")),
                  column_title = NULL, column_gap = unit(2, "mm"),
                  column_names_rot = 60, column_names_gp = gpar(fontsize = 7), column_names_max_height = unit(70, "mm"),
                  rect_gp = gpar(col = "white", lwd = 0.6), width = unit(ncol(cm) * 9, "mm"), height = unit(nrow(cm) * 4.3, "mm"),
                  cell_fun = function(j, i, x, y, w, h, fill) if (!is.na(cm[i, j]))
                    grid.text(formatC(cm[i, j], format = "f", digits = 1), x, y, gp = gpar(fontsize = 5.5, col = "grey15")),
                  heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter", legend_width = unit(4, "cm"),
                                              at = c(-6, -3, 0, 3, 6)))
    save_heatmap(ht, file.path(od, "contrast_markers_and_HOX"),
                 paste0(ct$title, ":\nthe same question in each dataset\n(log2 fold change; colour capped at +/-6)"))
    sheets[["contrast"]] <- data.frame(gene = rows$label, round(cm, 2), check.names = FALSE)
    # genome-wide agreement: our fold change vs theirs, genes expressed in both datasets
    sc <- do.call(rbind, lapply(names(fcs), function(n) {
      f <- fcs[[n]]; gset <- intersect(names(f), names(oc))
      gset <- gset[pmax(ours_lg[gset, ct$ours[1]], ours_lg[gset, ct$ours[2]]) >= log2(6)]   # >= 5 CPM in one of our groups
      gset <- gset[!is.na(f[gset])]
      de <- gset[abs(oc[gset]) > 1]; tde <- gset[abs(f[gset]) > 1]
      data.frame(comparison = n, gene = gset, ours = oc[gset], theirs = f[gset],
                 r_all = cor(oc[gset], f[gset]), r_de = cor(oc[de], f[de]), n_de = length(de),
                 agree_de = mean(sign(oc[de]) == sign(f[de])),
                 r_their_de = cor(oc[tde], f[tde]), n_their_de = length(tde), agree_their_de = mean(sign(oc[tde]) == sign(f[tde])))
    }))
    st <- unique(sc[, c("comparison", "r_all", "r_de", "n_de", "agree_de", "r_their_de", "n_their_de", "agree_their_de")])
    st$txt <- sprintf(paste0("all expressed genes: r = %.2f\n",
                             "our %d genes > 2-fold: r = %.2f, same direction %.0f%%\n",
                             "their %d genes > 2-fold: r = %.2f, same direction %.0f%%"),
                      st$r_all, st$n_de, st$r_de, 100 * st$agree_de, st$n_their_de, st$r_their_de, 100 * st$agree_their_de)
    labs <- sc[sc$gene %in% c(mk$gene, hox) & (abs(sc$ours) > 1 | abs(sc$theirs) > 1), ]
    p <- ggplot(sc, aes(theirs, ours)) +
      geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
      geom_point(colour = "grey60", size = 0.35, alpha = 0.35) +
      geom_point(data = labs, colour = "#C2402B", size = 1.2) +
      geom_text_repel(data = labs, aes(label = gene), size = 2.4, fontface = "italic", max.overlaps = 30, segment.size = 0.2,
                      min.segment.length = 0, seed = 1) +
      geom_text(data = st, aes(x = -Inf, y = Inf, label = txt), hjust = -0.03, vjust = 1.15, size = 2.6, inherit.aes = FALSE, lineheight = 0.9) +
      facet_wrap(~ comparison, ncol = 2) +
      labs(x = "Published log2 fold change", y = paste0("This study: log2 fold change (", ct$ours[1], " / ", ct$ours[2], ")"),
           title = paste0(ct$title, ": genome-wide agreement with published data"),
           subtitle = "Genes expressed in our cells (>= 5 CPM in one of the two groups); red = markers / HOX genes that change > 2-fold") +
      theme_bw(base_size = 9) + theme(strip.background = element_rect(fill = "#EDEAE4"), plot.title.position = "plot")
    nr <- ceiling(length(fcs) / 2)
    ggsave(file.path(od, "contrast_genome_wide.pdf"), p, width = 10, height = 1 + 4.2 * nr)
    ggsave(file.path(od, "contrast_genome_wide.png"), p, width = 10, height = 1 + 4.2 * nr, dpi = 250)
    sheets[["contrast_agreement"]] <- st[, 1:8]
  }
  info <- pops[pops$key %in% pub, c("paper", "label", "our_group", "role", "n", "type")]
  sheets[["populations"]] <- info
  sheets[["paper_markers"]] <- pm[pm$gene %in% mk$gene, ]
  for (sh in names(sheets)) { addWorksheet(wb, substr(sh, 1, 31)); writeData(wb, substr(sh, 1, 31), sheets[[sh]], headerStyle = hdr)
    freezePane(wb, substr(sh, 1, 31), firstRow = TRUE, firstCol = TRUE); setColWidths(wb, substr(sh, 1, 31), 1:ncol(sheets[[sh]]), 14) }
  addWorksheet(wb, "README")
  writeData(wb, "README", data.frame(Notes = c(
    paste0(g, ": comparison with published bulk RNA-seq (step 14; script scripts/14_published_data_comparison/01_compare_published.R)."),
    "Values are compared only WITHIN each dataset. level = mean log2(CPM + 1) per population (counts -> CPM; TPM / FPKM as provided).",
    "change_vs_hPSC = population minus that dataset's own hPSC / day-0 samples (log2). Not available for datasets without such samples.",
    "contrast = the same biological question in each dataset (log2 fold change); contrast_agreement = Pearson r of our vs their fold",
    "  changes over all genes expressed in our cells, over our genes changing > 2-fold and over their genes changing > 2-fold",
    "  (plus % with the same direction). 'their genes' is the fairer test when our treatment changes many extra genes (e.g. RA targets).",
    "Genes: the clean marker list for this group, up to 2 markers per paper that the paper claims and the clean list lacks",
    "  (paper_markers, with the paper's wording), and the HOX genes expressed in our cells.",
    "Mouse data (Mori 2019, Nemec 2017) use one-to-one human orthologs; Nemec 2017 provides fold changes only.",
    "See 00_data/<paper>/README.md for how each dataset was prepared.")), headerStyle = hdr)
  setColWidths(wb, "README", 1, 130)
  saveWorkbook(wb, file.path(od, paste0(sub("^0[0-9]_", "", folders[[g]]), "_comparison.xlsx")), overwrite = TRUE)
  cat(g, ": ", length(pub), " published populations, ", nrow(mk), " markers\n", sep = "")
}

# ---------------- 00_overview: correlation map ----------------
od <- file.path(base, "00_overview"); dir.create(od, showWarnings = FALSE)
expr_g <- rownames(ours_lg)[apply(ours_lg, 1, max) >= log2(11)]                       # >= 10 CPM in one group
var_g  <- head(expr_g[order(-apply(ours_lg[expr_g, setdiff(our_groups, "hPSC")], 1, var))], 2000)   # variable among mesoderm groups
qg <- setdiff(our_groups, "hPSC")
cand <- pops$key[pops$has_ref & pops$role != "reference"]
cr <- t(sapply(cand, function(k) { v <- change_of(k); g2 <- intersect(var_g, names(v))
  sapply(qg, function(q) cor(ours_chg[g2, q], v[g2])) }))
n_genes <- sapply(cand, function(k) length(intersect(var_g, names(change_of(k)))))
pinfo <- pops[match(cand, pops$key), ]
for (only_match in c(TRUE, FALSE)) {
  keep <- if (only_match) pinfo$role == "match" else rep(TRUE, nrow(pinfo))
  z <- cr[keep, , drop = FALSE]; pi <- pinfo[keep, ]
  rownames(z) <- paste0(pi$label, ifelse(pi$our_group != "none", paste0("  [", pi$our_group, "]"), ""))
  best <- apply(z, 1, which.max)
  ht <- Heatmap(z, name = "Pearson r", col = colorRamp2(c(-0.2, 0, 0.4, 0.8), c("#3C5488", "#F7F7F5", "#F2AE98", "#C2402B")),
                cluster_rows = FALSE, cluster_columns = FALSE,
                row_split = factor(pi$paper, levels = unique(pi$paper)), row_title_rot = 0,
                row_title_gp = gpar(fontsize = 8, fontface = "bold"), row_gap = unit(1.5, "mm"),
                row_names_side = "right", row_names_gp = gpar(fontsize = 7),
                column_names_side = "top", column_names_rot = 0, column_names_centered = TRUE,
                column_names_gp = gpar(fontsize = 8.5, fontface = "bold", col = group_pal[qg]),
                rect_gp = gpar(col = "white", lwd = 0.6), width = unit(length(qg) * 14, "mm"), height = unit(nrow(z) * 4, "mm"),
                cell_fun = function(j, i, x, y, w, h, fill) grid.text(sprintf("%.2f", z[i, j]), x, y,
                  gp = gpar(fontsize = 6, fontface = if (best[i] == j) "bold" else "plain", col = if (z[i, j] > 0.6) "white" else "grey15")),
                heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter", legend_width = unit(4, "cm")))
  save_heatmap(ht, file.path(od, if (only_match) "correlation_map_matched_populations" else "correlation_map_all_populations"),
               paste0("Which of our groups does each published population resemble?\n",
                      "Pearson r of change-vs-own-hPSC profiles\nover the 2000 genes most variable among our mesoderm groups; bold = best match",
                      if (only_match) "\n[ ] = the group the population was mapped to beforehand" else ""))
}
bm <- do.call(rbind, lapply(qg, function(q) { o <- order(-cr[, q]); data.frame(our_group = q, rank = 1:8,
  paper = pinfo$paper[o][1:8], population = pinfo$label[o][1:8], mapped_to = pinfo$our_group[o][1:8], r = round(cr[o, q][1:8], 3)) }))
wb <- createWorkbook()
addWorksheet(wb, "best_matches"); writeData(wb, "best_matches", bm, headerStyle = hdr); setColWidths(wb, "best_matches", 1:6, c(10, 6, 18, 60, 10, 8))
addWorksheet(wb, "correlations"); writeData(wb, "correlations", data.frame(paper = pinfo$paper, population = pinfo$label, mapped_to = pinfo$our_group,
  role = pinfo$role, genes_used = n_genes, round(cr, 3), check.names = FALSE), headerStyle = hdr)
setColWidths(wb, "correlations", 1:(5 + length(qg)), c(18, 60, 10, 8, 8, rep(9, length(qg))))
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Correlation map: for each published population (datasets with their own hPSC / day-0 samples), the change vs that dataset's hPSC",
  "  (mean log2(CPM + 1) difference) is correlated (Pearson) with the change vs our hPSC of each of our groups.",
  "Genes: the 2000 genes most variable among our 6 mesoderm groups (>= 10 CPM in at least one group), present in the dataset.",
  "best_matches: the 8 most similar published populations for each of our groups. Mouse datasets and datasets without",
  "  undifferentiated samples (Mori, Nemec, Yamada 2022, Palpant, Colunga MesoT) are not in the map.")), headerStyle = hdr)
setColWidths(wb, "README", 1, 130)
saveWorkbook(wb, file.path(od, "correlation_map.xlsx"), overwrite = TRUE)
print(bm[bm$rank <= 3, ], row.names = FALSE)
cat("done\n")
