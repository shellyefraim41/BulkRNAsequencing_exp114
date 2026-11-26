# Step 8 (sub-analysis): heatmaps for the user's curated marker list "clean classic marker genes.xlsx" (2026-11-09).
#   Gene sets: basic    = hPSC, LPM, CV, pSp-LPM and general LBM genes
#              extended = basic + the LBM genes split off as "Forelimb / proximal limb" and "Hindlimb"
#   Routes as in 01_differentiation_heatmaps.R: classical (hPSC -> LPM -> LBM / CV; pSp-LPM genes left out, as
#   HOXA5 was) and RA (basic and +RA groups side by side).
#   Group names follow the user's new naming: Cardiac = CV (cardiovascular mesoderm),   # keep-old-names
#   Cardiac + RA ("Gut Mesoderm") = pSp-LPM (posterior splanchnic lateral plate mesoderm), LBM + RA = Forelimb.   # keep-old-names
# Also writes an annotated copy of the list (LBM split, roles, references with PMIDs, observed expression).
# Annotation added here: clean_marker_annotation.tsv, clean_marker_references.tsv
suppressPackageStartupMessages({ library(DESeq2); library(openxlsx) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
here   <- file.path(proj, "scripts/08_classic_differentiation_heatmap")
outdir <- file.path(proj, "08_classic_differentiation_heatmap/clean_marker_list")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_day, lineage_pal, z_cols
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, z_legend_param, save_heatmap

disp <- function(g) sub("^LBM\\+RA$", "Forelimb", sub("^Gut Mesoderm$", "pSp-LPM", sub("^Cardiac", "CV", g)))   # new group names
disp_title <- function(g) paste0(disp(g), "\nDay ", group_day[g])

lin_levels <- c("hPSC", "LPM", "CV", "pSp-LPM", "LBM", "Forelimb / proximal limb", "Hindlimb")
lin_pal <- c("hPSC" = lineage_pal[["hPSC"]], "LPM" = lineage_pal[["LPM"]], "CV" = lineage_pal[["Cardiac"]],
             "pSp-LPM" = lineage_pal[["Gut Mesoderm"]], "LBM" = "#00A087",
             "Forelimb / proximal limb" = "#00705F", "Hindlimb" = "#7FC4B4")
basic_lin <- c("hPSC", "LPM", "CV", "pSp-LPM", "LBM")

# ---- gene list: user file + annotation ----
x <- read.xlsx(file.path(proj, "clean classic marker genes.xlsx"), sep.names = " ")
x[] <- lapply(x, function(v) { v <- trimws(as.character(v)); v[v %in% c("", "-")] <- NA; v })
ann  <- read.delim(file.path(here, "clean_marker_annotation.tsv"), check.names = FALSE, na.strings = "")
refs <- read.delim(file.path(here, "clean_marker_references.tsv"), check.names = FALSE)

ss  <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
sym_all <- cnt$gene_name

user_sym <- toupper(gsub(".", "-", x$Gene, fixed = TRUE))            # Sox17 -> SOX17, NKX2.5 -> NKX2-5
alias    <- toupper(x$Alias)
x$symbol <- ifelse(user_sym %in% sym_all, user_sym, ifelse(!is.na(alias) & alias %in% sym_all, alias, NA))   # OCT4 -> POU5F1
stopifnot(!is.na(x$symbol), ann$gene %in% x$symbol)
x$label  <- ifelse(user_sym == x$symbol, x$symbol, paste0(x$symbol, " (", x$Gene, ")"))

a <- ann[match(x$symbol, ann$gene), ]
x$lineage <- ifelse(!is.na(a$lineage_group), a$lineage_group, x$`Lineage group`)
x$role    <- ifelse(!is.na(a$role), a$role, x$`Role / why it marks this group`)
x$refkeys <- ifelse(!is.na(a$references), a$references, x$`Reference keys`)
x$source  <- ifelse(is.na(x$Source), "Added by user", x$Source)
x$comment <- a$comment
stopifnot(x$lineage %in% lin_levels, !is.na(x$role), unlist(strsplit(x$refkeys, ";\\s*")) %in% refs$key)
x <- x[order(match(x$lineage, lin_levels)), ]                         # user order kept within each group
x$basic <- x$lineage %in% basic_lin

# ---- expression: VST and normalized counts on all genes with >= 10 reads (as in 01_...) ----
m <- as.matrix(cnt[, ss$sample_name]); rownames(m) <- cnt$GeneID
m <- m[!startsWith(rownames(m), "ERCC-") & rowSums(m) >= 10, ]
dds <- DESeqDataSetFromMatrix(m, data.frame(row.names = ss$sample_name, group = ss$group), design = ~ group)
vs  <- assay(vst(dds, blind = TRUE))
nc  <- counts(estimateSizeFactors(dds), normalized = TRUE)
sym <- cnt$gene_name[match(rownames(vs), cnt$GeneID)]
row_of <- function(s) { i <- which(sym == s); if (length(i) == 0) NA else i[which.max(rowMeans(vs[i, , drop = FALSE]))] }
x$row <- sapply(x$symbol, row_of)
x$ensembl <- ifelse(is.na(x$row), cnt$GeneID[match(x$symbol, sym_all)], rownames(vs)[x$row])
gm <- t(sapply(seq_len(nrow(x)), function(k) if (is.na(x$row[k])) rep(0, length(group_levels)) else
  sapply(group_levels, function(g) mean(nc[x$row[k], ss$sample_name[ss$group == g]]))))
colnames(gm) <- group_levels

# ---- heatmaps ----
routes <- list(classical = c("hPSC", "LPM", "LBM", "Cardiac"),
               RA        = c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm"))
route_titles <- c(classical = "hPSC \u2192 LPM \u2192 LBM / CV",
                  RA        = "Basic and +RA: hPSC \u2192 LPM (\u00b1RA) \u2192 LBM or Forelimb / CV or pSp-LPM")
route_drop <- list(classical = "pSp-LPM", RA = character(0))   # lineage blocks not shown on a route
set_titles <- c(basic = "Clean classic marker genes, basic (general LBM genes only)",
                extended = "Clean classic marker genes, extended (LBM genes split: general, forelimb / proximal, hindlimb)")

notes <- c()
for (gs in c("basic", "extended")) for (rt in names(routes)) {
  gl <- x[(gs == "extended" | x$basic) & !x$lineage %in% route_drop[[rt]], ]
  absent <- gl$label[is.na(gl$row)]
  gl <- gl[!is.na(gl$row), ]
  smp <- unlist(lapply(routes[[rt]], function(g) ss$sample_name[ss$group == g]))
  v <- vs[gl$row, smp, drop = FALSE]; rownames(v) <- gl$label
  flat <- rownames(v)[apply(v, 1, sd) == 0]
  z <- row_z(v)
  gl <- gl[match(rownames(z), gl$label), ]
  grp <- factor(ss$group[match(smp, ss$sample_name)], levels = routes[[rt]])
  lin_cols <- lin_pal[intersect(lin_levels, unique(gl$lineage))]
  lin_f <- factor(gl$lineage, levels = names(lin_cols))
  row_h <- if (nrow(z) > 30) 3.8 else 5
  fs <- if (nrow(z) > 30) 7.5 else 9

  left <- rowAnnotation(Lineage = lin_f, col = list(Lineage = lin_cols), show_annotation_name = FALSE,
                        simple_anno_size = unit(3.5, "mm"), annotation_legend_param = list(Lineage = list(nrow = 1)))
  right <- rowAnnotation(
    gene = anno_text(rownames(z), gp = gpar(fontsize = fs, fontface = "italic"), location = 0, just = "left"),
    spacer = anno_empty(border = FALSE, width = unit(2, "mm")),
    group_name = anno_text(gl$lineage, gp = gpar(fontsize = fs, col = lin_pal[gl$lineage]), location = 0, just = "left"),
    show_annotation_name = FALSE, gap = unit(1, "mm"))
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun, left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = grp, column_gap = unit(1.5, "mm"),
                column_title = disp_title(routes[[rt]]), column_title_gp = gpar(fontsize = 9),
                show_column_names = FALSE, row_split = lin_f, cluster_row_slices = FALSE, row_title = NULL,
                row_gap = unit(1.5, "mm"), cluster_rows = TRUE, clustering_distance_rows = "pearson",
                clustering_method_rows = "average", row_dend_side = "left", row_dend_width = unit(12, "mm"),
                show_row_names = FALSE, width = unit(ncol(z) * 6, "mm"), height = unit(nrow(z) * row_h, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.6), heatmap_legend_param = z_legend_param)
  miss <- c(absent, flat)
  save_heatmap(ht, file.path(outdir, paste0("heatmap_", rt, "_", gs)),
               paste0(route_titles[rt], "\n", set_titles[gs],
                      if (length(miss)) paste0("\nnot shown (no reads): ", paste(miss, collapse = ", "))))
  notes <- c(notes, sprintf("%s / %s: %d genes shown%s", rt, gs, nrow(z),
                            if (length(miss)) paste0("; not shown (no reads): ", paste(miss, collapse = ", ")) else ""))
}

# ---- annotated copy of the list ----
gcols <- disp(group_levels)
hi <- apply(gm, 1, which.max)
auto <- ifelse(apply(gm, 1, max) < 20,
               sprintf("barely expressed (highest group mean %.0f, %s)", apply(gm, 1, max), gcols[hi]),
               sprintf("highest in %s (%s)", gcols[hi], formatC(apply(gm, 1, max), format = "d", big.mark = ",")))
tab <- data.frame("Gene" = x$Gene, "Gene symbol (Ensembl 114)" = x$symbol, "Alias" = x$Alias,
                  "Ensembl ID" = x$ensembl, "Lineage group" = x$lineage,
                  "In basic heatmap" = ifelse(x$basic, "yes", "no"), "In extended heatmap" = "yes",
                  "Source" = x$source, "Role / why it marks this group" = x$role, "Reference keys" = x$refkeys,
                  "References" = sapply(strsplit(x$refkeys, ";\\s*"), function(k) paste(refs$citation[match(k, refs$key)], collapse = "\n")),
                  "Observed in Exp 114" = ifelse(is.na(x$comment), auto, x$comment),
                  "Highest group" = gcols[hi], check.names = FALSE)
tab <- data.frame(tab, round(gm, 1), check.names = FALSE)
names(tab)[(ncol(tab) - length(gcols) + 1):ncol(tab)] <- gcols

old_names <- c("hPSC", "LPM", "LPM+RA", "LPM+RAA", "LBM", "LBM+RA", "LBM+RAA", "Cardiac", "Gut Mesoderm", "Cardiac+RAA")   # keep-old-names
grp_x <- data.frame("Old name (older figures)" = old_names, "New name" = gcols,
                    "Day" = group_day[group_levels],
                    "Meaning" = c("human pluripotent stem cells", "lateral plate mesoderm", "LPM + retinoic acid",
                                  "LPM + RA antagonist", "limb bud mesoderm", "forelimb-like limb bud mesoderm (LBM protocol + RA)",
                                  "LBM + RA antagonist", "cardiovascular mesoderm (cardiac protocol)",
                                  "posterior splanchnic lateral plate mesoderm (cardiac protocol + RA)",
                                  "CV + RA antagonist"), check.names = FALSE)
changes <- c(
  "Lineage groups: LBM genes split into 'LBM' (general limb-bud mesenchyme), 'Forelimb / proximal limb' (TBX5, SHOX2, MEIS1, MEIS2) and 'Hindlimb' (TBX4, PITX1). The basic heatmaps use only the general LBM genes; the extended heatmaps use all three.",
  "ALX4 had no lineage group: set to LBM (anterior limb-bud mesenchyme).",
  "Genes added in the user's list (UTF1, CFC1, EOMES, SOX17, THBD, ALX4, RSPO2): role and references filled in; Source = 'Added by user'.",
  "Roles / references updated for the genes moved into the forelimb / proximal and hindlimb groups (TBX5, SHOX2, MEIS1, MEIS2, TBX4, PITX1) and for RSPO2 / ALX4.",
  "Gene names: OCT4 = POU5F1, NKX2.5 = NKX2-5, Sox17 = SOX17, CRIPTO = TDGF1 (official symbols used for the data; heatmaps show POU5F1 (OCT4)).",
  "References: PMIDs added; R17-R31 are new (all checked on PubMed).",
  "Expression: mean DESeq2 normalized counts per group (all genes with >= 10 reads in total, same as the heatmaps). 'Observed in Exp 114' = notes on how the marker behaves in this data set (where it is highest, caveats).",
  "Heatmaps: VST, z-score per gene across the samples shown; genes grouped by lineage and clustered (Pearson) within each group. Classical route leaves out the pSp-LPM genes (that group is not on this route).",
  notes)

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
addWorksheet(wb, "Marker genes")
writeData(wb, "Marker genes", tab, headerStyle = hdr)
freezePane(wb, "Marker genes", firstRow = TRUE, firstCol = TRUE)
setColWidths(wb, "Marker genes", 1:ncol(tab), c(9, 11, 9, 17, 14, 8, 9, 11, 50, 10, 80, 45, 11, rep(8, length(gcols))))
addStyle(wb, "Marker genes", wrap, rows = 2:(nrow(tab) + 1), cols = c(9, 11, 12), gridExpand = TRUE)
for (l in unique(tab$`Lineage group`))
  addStyle(wb, "Marker genes", createStyle(fgFill = lin_pal[[l]], fontColour = "#FFFFFF", textDecoration = "bold", valign = "top"),
           rows = which(tab$`Lineage group` == l) + 1, cols = 5)
conditionalFormatting(wb, "Marker genes", cols = which(names(tab) %in% gcols), rows = 2:(nrow(tab) + 1),
                      style = c("#F7F7F5", "#8491B4", "#3C5488"), rule = c(0, 100, 2000), type = "colourScale")
addFilter(wb, "Marker genes", rows = 1, cols = 1:ncol(tab))
addWorksheet(wb, "References"); writeData(wb, "References", refs, headerStyle = hdr)
setColWidths(wb, "References", 1:2, c(6, 160))
addWorksheet(wb, "Group names"); writeData(wb, "Group names", grp_x, headerStyle = hdr)
setColWidths(wb, "Group names", 1:4, c(26, 24, 6, 70))
addWorksheet(wb, "Notes and changes")
writeData(wb, "Notes and changes", data.frame(note = changes), headerStyle = hdr)
setColWidths(wb, "Notes and changes", 1, 160)
addStyle(wb, "Notes and changes", wrap, rows = 2:(length(changes) + 1), cols = 1)
saveWorkbook(wb, file.path(outdir, "clean classic marker genes.xlsx"), overwrite = TRUE)

cat(notes, sep = "\n")
print(tab[, c("Gene", "Lineage group", "Observed in Exp 114")], row.names = FALSE, right = FALSE)
