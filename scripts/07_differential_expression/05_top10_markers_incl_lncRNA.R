# Step 7e: top 10 marker genes of each group, protein-coding AND lncRNA ranked together (user, 2026-11-11).
#   Same marker definition and routes as 02_top10_markers_heatmaps.R:
#   Route "basic": hPSC, LPM, LBM, Cardiac (untreated)
#   Route "RA":    basic and +RA side by side: hPSC, LPM, LPM+RA, LBM, LBM+RA, Cardiac, Gut Mesoderm
#   Marker of group G = UP in G versus EVERY other group of the route (padj < 0.05, log2FC > 1 in each pairwise
#   comparison), mean normalized count >= 50 in G; ranked by the smallest of those log2FCs.
#   Difference to step 7b: lncRNAs compete with protein-coding genes for the top 10.
# Most lncRNAs have no gene symbol (only an Ensembl ID), so each lncRNA is described by its genomic neighbour:
# the protein-coding gene it overlaps (antisense / same strand) or the nearest one, and whether that neighbour is
# itself highest in the same group (lncRNAs often act on / are co-regulated with their neighbours).
# Outputs (07_differential_expression/04_top10_markers_incl_lncRNA/):
#   top10_markers_incl_lncRNA_<route>   heatmap (VST z-score), lncRNAs marked
#   top10_markers_incl_lncRNA.xlsx      top 10 per group, top 10 lncRNAs only per group, all markers, README,
#                                       lncRNA_literature (what is known on each lncRNA; from lncRNA_literature.tsv)
suppressPackageStartupMessages({ library(DESeq2); library(openxlsx); library(org.Hs.eg.db); library(GenomicRanges) })

proj   <- "D:/Users/Shelly/RNA sequencing Exp 114"
outdir <- file.path(proj, "07_differential_expression/04_top10_markers_incl_lncRNA")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source(file.path(proj, "scripts/common/palette.R"))         # group_levels, group_pal, group_title
source(file.path(proj, "scripts/common/heatmap_utils.R"))   # z_fun, row_z, z_legend_param, save_heatmap

dds <- readRDS(file.path(proj, "07_differential_expression/dds_wald_H78XMW.rds"))
vsd <- readRDS(file.path(proj, "06_QC_post_alignment/vsd_H78XMW.rds"))
cnt <- read.delim(file.path(proj, "05_quantification/gene_counts_H78XMW.tsv"), check.names = FALSE)
info <- cnt[match(rownames(dds), cnt$GeneID), c("GeneID", "gene_name", "gene_biotype")]
info$full_name <- suppressMessages(mapIds(org.Hs.eg.db, info$GeneID, "GENENAME", "ENSEMBL"))
grp_all <- as.character(dds$group)
nc <- counts(dds, normalized = TRUE)
gm_all <- sapply(group_levels, function(g) rowMeans(nc[, grp_all == g, drop = FALSE]))

# ---- gene coordinates (gene lines of the GTF, cached once in reference/) ----
coord_file <- file.path(proj, "reference/gene_coordinates_GRCh38.114.tsv")
if (!file.exists(coord_file)) {
  con <- file(file.path(proj, "reference/Homo_sapiens.GRCh38.114_ERCC92.gtf"), "r"); out <- list()
  while (length(l <- readLines(con, n = 500000))) out[[length(out) + 1]] <- grep("\tgene\t", l, value = TRUE, fixed = TRUE)
  close(con)
  f <- do.call(rbind, strsplit(unlist(out), "\t", fixed = TRUE))
  attr_of <- function(k) { v <- regmatches(f[, 9], regexpr(paste0(k, ' "[^"]+"'), f[, 9]))
                           r <- rep(NA, nrow(f)); r[grepl(paste0(k, ' "'), f[, 9])] <- sub('.* "(.*)"', "\\1", v); r }
  write.table(data.frame(gene_id = attr_of("gene_id"), chr = f[, 1], start = f[, 4], end = f[, 5], strand = f[, 7]),
              coord_file, sep = "\t", quote = FALSE, row.names = FALSE)
}
co <- read.delim(coord_file)
co <- co[co$gene_id %in% cnt$GeneID, ]
co$name <- cnt$gene_name[match(co$gene_id, cnt$GeneID)]
co$biotype <- cnt$gene_biotype[match(co$gene_id, cnt$GeneID)]
gr <- GRanges(co$chr, IRanges(co$start, co$end), strand = co$strand, gene_id = co$gene_id, name = co$name)
pc <- gr[co$biotype == "protein_coding" & !is.na(co$name)]

# neighbour of a lncRNA: overlapping protein-coding gene (antisense preferred) or the nearest one
neighbour <- function(id) {
  q <- gr[match(id, gr$gene_id)]
  hit <- findOverlaps(q, pc, ignore.strand = TRUE)
  sapply(seq_along(q), function(i) {
    h <- subjectHits(hit)[queryHits(hit) == i]
    if (length(h)) {
      anti <- h[as.character(strand(pc[h])) != as.character(strand(q[i]))]
      j <- if (length(anti)) anti[1] else h[1]
      return(c(pc$name[j], pc$gene_id[j], if (length(anti)) "antisense, overlapping" else "inside / overlapping (same strand)"))
    }
    dn <- distanceToNearest(q[i], pc, ignore.strand = TRUE)
    j <- subjectHits(dn); d <- mcols(dn)$distance
    c(pc$name[j], pc$gene_id[j], sprintf("nearest coding gene, %s kb away", formatC(d / 1000, format = "f", digits = 1)))
  })
}

n_top <- 10; min_lfc <- 1; max_padj <- 0.05; min_mean <- 50
routes <- list(basic = c("hPSC", "LPM", "LBM", "Cardiac"),
               RA    = c("hPSC", "LPM", "LPM+RA", "LBM", "LBM+RA", "Cardiac", "Gut Mesoderm"))
route_titles <- c(basic = "Untreated: hPSC \u2192 LPM \u2192 LBM / Cardiac",
                  RA    = "Untreated and +RA: hPSC \u2192 LPM (\u00b1RA) \u2192 LBM (\u00b1RA) / Cardiac or Gut Mesoderm")
type_pal <- c("protein-coding" = "#8F8677", "lncRNA" = "#8E6BB0")

pair_cache <- list()
pair <- function(a, b) {   # results for a vs b
  k <- paste(a, b, sep = "|")
  if (is.null(pair_cache[[k]])) pair_cache[[k]] <<- results(dds, contrast = c("group_id", make.names(a), make.names(b)))
  pair_cache[[k]]
}

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#EDEAE4", border = "bottom", wrapText = TRUE, valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
lnc_fill <- createStyle(fgFill = "#E6DDF0")
add_sheet <- function(sh, x, widths) {
  addWorksheet(wb, sh); writeData(wb, sh, x, headerStyle = hdr)
  freezePane(wb, sh, firstRow = TRUE, firstCol = TRUE); addFilter(wb, sh, rows = 1, cols = 1:ncol(x))
  setColWidths(wb, sh, cols = seq_along(widths), widths = widths)
  r <- which(x$type == "lncRNA") + 1
  if (length(r)) addStyle(wb, sh, lnc_fill, rows = r, cols = which(names(x) == "type"), stack = TRUE)
}
lit <- read.delim(file.path(proj, "scripts/07_differential_expression/lncRNA_literature.tsv"), check.names = FALSE,
                  quote = "", na.strings = "", colClasses = "character")
lit[is.na(lit)] <- ""
lit_cols <- c("relevance", "aliases", "what_is_known", "in_this_dataset", "references")
overview <- list(); lnc_seen <- list()
for (rt in names(routes)) {
  gs <- routes[[rt]]
  tabs <- lapply(gs, function(g) {
    others <- setdiff(gs, g)
    lfc  <- sapply(others, function(o) pair(g, o)$log2FoldChange)
    padj <- sapply(others, function(o) pair(g, o)$padj)
    padj[is.na(padj)] <- 1
    ok <- rowSums(padj < max_padj & lfc > min_lfc) == length(others) & gm_all[, g] >= min_mean &
          info$gene_biotype %in% c("protein_coding", "lncRNA")
    d <- data.frame(route = rt, group = g, gene_id = info$GeneID,
                    type = ifelse(info$gene_biotype == "lncRNA", "lncRNA", "protein-coding"),
                    symbol = info$gene_name, full_name = info$full_name,
                    min_log2FC_vs_other_groups = round(apply(lfc, 1, min), 2),
                    max_padj_vs_other_groups = signif(apply(padj, 1, max), 3),
                    setNames(as.data.frame(round(gm_all[, gs])), paste0("mean_norm_count_", gs)),
                    check.names = FALSE)[ok, ]
    d <- d[order(-d$min_log2FC_vs_other_groups), ]
    d$rank <- seq_len(nrow(d))
    d$rank_within_type <- ave(d$rank, d$type, FUN = seq_along)
    d
  })
  all_m <- do.call(rbind, tabs)
  # describe the lncRNAs by their neighbouring protein-coding gene
  li <- all_m$type == "lncRNA"
  nb <- neighbour(all_m$gene_id[li])
  all_m$neighbour_gene <- ""; all_m$neighbour_relation <- ""; all_m$neighbour_highest_in <- ""
  all_m$neighbour_gene[li] <- nb[1, ]; all_m$neighbour_relation[li] <- nb[3, ]
  nb_row <- match(nb[2, ], rownames(gm_all))   # NA = neighbour too low to be in the model
  nb_txt <- rep("not expressed (filtered out)", length(nb_row)); e <- !is.na(nb_row)
  nb_txt[e] <- paste0(group_levels[max.col(gm_all[nb_row[e], , drop = FALSE], ties.method = "first")], " (",
                      round(gm_all[cbind(nb_row[e], match(all_m$group[li][e], group_levels))]), " in ", all_m$group[li][e], ")")
  all_m$neighbour_highest_in[li] <- nb_txt
  all_m$label <- ifelse(!is.na(all_m$symbol), all_m$symbol, paste0(all_m$gene_id, " (near ", all_m$neighbour_gene, ")"))
  # what is known on the lncRNA (literature table, covers the lncRNAs of the top10 sheets)
  k <- match(all_m$gene_id, lit$gene_id)
  for (cl in lit_cols) all_m[[paste0("lncRNA_", cl)]] <- ifelse(is.na(k), "", lit[[cl]][k])
  front <- c("route", "group", "rank", "type", "rank_within_type", "label", "symbol", "gene_id", "full_name",
             "neighbour_gene", "neighbour_relation", "neighbour_highest_in", paste0("lncRNA_", lit_cols))
  all_m <- all_m[, c(front, setdiff(names(all_m), front))]
  top <- do.call(rbind, lapply(split(all_m, factor(all_m$group, levels = gs)), head, n_top))
  top_lnc <- do.call(rbind, lapply(split(all_m[all_m$type == "lncRNA", ], factor(all_m$group[all_m$type == "lncRNA"], levels = gs)),
                                   head, n_top))
  lnc_seen[[rt]] <- unique(rbind(top, top_lnc)[rbind(top, top_lnc)$type == "lncRNA",
                                               c("route", "group", "rank", "gene_id", "label", "symbol", "neighbour_gene", "neighbour_relation")])
  overview[[rt]] <- data.frame(route = rt, group = gs,
    markers_total = sapply(gs, function(g) sum(all_m$group == g)),
    markers_protein_coding = sapply(gs, function(g) sum(all_m$group == g & all_m$type == "protein-coding")),
    markers_lncRNA = sapply(gs, function(g) sum(all_m$group == g & all_m$type == "lncRNA")),
    lncRNAs_in_top10 = sapply(gs, function(g) sum(top$group == g & top$type == "lncRNA")),
    top10 = sapply(gs, function(g) paste(top$label[top$group == g], collapse = ", ")))
  cat(rt, ":\n"); print(overview[[rt]][, 1:6], row.names = FALSE)

  # heatmap
  smp <- unlist(lapply(gs, function(g) colnames(dds)[grp_all == g]))
  x <- assay(vsd)[top$gene_id, smp]; rownames(x) <- top$label
  z <- t(scale(t(x)))
  row_grp <- factor(top$group, levels = gs)
  col_grp <- factor(grp_all[match(smp, colnames(dds))], levels = gs)
  left <- rowAnnotation(Marker = row_grp, col = list(Marker = group_pal[gs]),
                        show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = unit(3.5, "mm"))
  right <- rowAnnotation(
    Type = factor(top$type, levels = names(type_pal)), col = list(Type = type_pal), simple_anno_size = unit(2.5, "mm"),
    gene = anno_text(top$label, gp = gpar(fontsize = 8, fontface = ifelse(top$type == "lncRNA", "plain", "italic"),
                                          col = ifelse(top$type == "lncRNA", type_pal[["lncRNA"]], "grey10")),
                     location = 0, just = "left"),
    show_annotation_name = FALSE, gap = unit(1.5, "mm"),
    annotation_legend_param = list(Type = list(title = "Gene type", nrow = 1)))
  ht <- Heatmap(z, name = "z-score (VST)", col = z_fun, left_annotation = left, right_annotation = right,
                cluster_columns = FALSE, column_split = col_grp, column_gap = unit(1.5, "mm"),
                column_title = sub("Gut Mesoderm", "Gut\nMesoderm", group_title(gs)), column_title_gp = gpar(fontsize = 9),
                show_column_names = FALSE, cluster_rows = FALSE, row_split = row_grp, row_gap = unit(1.5, "mm"),
                row_title = paste0(gs, "\nmarkers"), row_title_rot = 0, row_title_gp = gpar(fontsize = 9, col = group_pal[gs]),
                show_row_names = FALSE, width = unit(ncol(z) * 6, "mm"), height = unit(nrow(z) * 3.8, "mm"),
                rect_gp = gpar(col = "white", lwd = 0.6), heatmap_legend_param = z_legend_param)
  save_heatmap(ht, file.path(outdir, paste0("top10_markers_incl_lncRNA_", rt)),
               paste0(route_titles[rt], "\nTop ", n_top, " genes (protein-coding or lncRNA) up in each group vs every other group"))

  w <- c(7, 13, 5, 12, 7, 30, 12, 17, 34, 11, 26, 22, 30, 20, 40, 40, 30, 9, 9, rep(9, length(gs)))
  add_sheet(paste0("top10_", rt), top, w)
  add_sheet(paste0("top10_lncRNA_only_", rt), top_lnc, w)
  add_sheet(paste0("all_markers_", rt), all_m, w)
}
ov <- do.call(rbind, overview)
addWorksheet(wb, "Overview", tabColour = "#8E6BB0"); writeData(wb, "Overview", ov, headerStyle = hdr)
setColWidths(wb, "Overview", cols = 1:7, widths = c(7, 13, 9, 11, 9, 9, 120))
addStyle(wb, "Overview", wrap, rows = 2:(nrow(ov) + 1), cols = 7, gridExpand = TRUE)

# one row per lncRNA of the top10 sheets: where it is a marker and what is known about it
ls_all <- do.call(rbind, lnc_seen)
ls_all <- ls_all[order(match(ls_all$group, group_levels), ls_all$route != "basic", ls_all$rank), ]
miss <- setdiff(ls_all$gene_id, lit$gene_id)
if (length(miss)) warning("lncRNAs missing from lncRNA_literature.tsv: ", paste(miss, collapse = ", "))
lit_tab <- ls_all[!duplicated(ls_all$gene_id), c("gene_id", "label", "symbol", "neighbour_gene", "neighbour_relation")]
lit_tab <- data.frame(lit_tab[, c("label", "symbol", "gene_id")],
  marker_of = sapply(lit_tab$gene_id, function(i) { s <- ls_all[ls_all$gene_id == i, ]
                     paste0(s$group, " #", s$rank, " (", ifelse(s$route == "basic", "untreated", "+RA"), " heatmap)", collapse = "; ") }),
  lit_tab[, c("neighbour_gene", "neighbour_relation")],
  lit[match(lit_tab$gene_id, lit$gene_id), lit_cols], check.names = FALSE)
addWorksheet(wb, "lncRNA_literature", tabColour = "#8E6BB0"); writeData(wb, "lncRNA_literature", lit_tab, headerStyle = hdr)
freezePane(wb, "lncRNA_literature", firstRow = TRUE, firstCol = TRUE); addFilter(wb, "lncRNA_literature", rows = 1, cols = 1:ncol(lit_tab))
setColWidths(wb, "lncRNA_literature", cols = 1:ncol(lit_tab), widths = c(30, 12, 17, 30, 12, 24, 30, 24, 70, 50, 50))
addStyle(wb, "lncRNA_literature", wrap, rows = 2:(nrow(lit_tab) + 1), cols = 1:ncol(lit_tab), gridExpand = TRUE)
r <- which(startsWith(lit_tab$relevance, "Fits group")) + 1
if (length(r)) addStyle(wb, "lncRNA_literature", createStyle(fgFill = "#CDE8DF"), rows = r, cols = which(names(lit_tab) == "relevance"), stack = TRUE)
n_sh <- length(names(wb))
worksheetOrder(wb) <- c(n_sh - 1, n_sh, seq_len(n_sh - 2))

addWorksheet(wb, "README")
writeData(wb, "README", data.frame(Notes = c(
  "Top marker genes per group, protein-coding genes and lncRNAs ranked together (07_differential_expression/04_top10_markers_incl_lncRNA).",
  "Routes: basic = untreated groups (hPSC, LPM, LBM, Cardiac); RA = untreated and +RA side by side (hPSC, LPM, LPM+RA, LBM, LBM+RA,",
  "  Cardiac, Gut Mesoderm), so a +RA marker must also be up vs its untreated counterpart (and vice versa).",
  paste0("Marker of group G = UP in G versus EVERY other group of the route: DESeq2 Wald test, padj < ", max_padj,
         " and log2FC > ", min_lfc, " in each pairwise comparison; mean normalized count >= ", min_mean, " in G."),
  "  Same rule as 01_top10_markers (top10_markers.xlsx), which uses protein-coding genes only. Other biotypes (pseudogenes etc.) left out.",
  "min_log2FC_vs_other_groups = the smallest of those fold changes (G vs the next-highest group); genes are ranked by it (rank).",
  "rank_within_type = rank among the markers of the same type (protein-coding or lncRNA) of that group.",
  "label = gene symbol; lncRNAs without a symbol are shown as their Ensembl ID plus their neighbouring protein-coding gene.",
  "neighbour_gene / neighbour_relation (lncRNAs only): the protein-coding gene the lncRNA overlaps (antisense preferred),",
  "  otherwise the nearest protein-coding gene and the distance (Ensembl 114 gene coordinates).",
  "neighbour_highest_in: the group where that neighbour is highest (and its mean normalized count in the lncRNA's group).",
  "  If it is the same group, the lncRNA and its neighbour are co-expressed, which hints at shared regulation.",
  "Sheets: Overview (marker counts, top 10 per group); top10_<route> = genes in the heatmaps; top10_lncRNA_only_<route> = the",
  "  10 best lncRNAs per group even if protein-coding genes outrank them; all_markers_<route> = every gene passing the filters.",
  "lncRNA_literature: one row per lncRNA of the top10 sheets, with what is known about it (literature search, 2026-11-11:",
  "  PubMed, NCBI Gene, HGNC; scripts/07_differential_expression/lncRNA_literature.tsv). Columns:",
  "  marker_of = group and rank in the untreated / +RA heatmap lists; relevance = short verdict (green = fits the group);",
  "  aliases = other names (older papers may use them); what_is_known = published function / expression;",
  "  in_this_dataset = genomic context and expression pattern here (e.g. co-expressed with its neighbouring gene);",
  "  references = first author, year, journal, PMID. The same columns (lncRNA_...) are in the top10 and all_markers sheets;",
  "  lncRNAs further down the all_markers lists were not searched and are left empty.",
  "Note: lncRNAs are usually lower expressed and less studied than protein-coding genes; most have no known function.")),
  headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 140)
saveWorkbook(wb, file.path(outdir, "top10_markers_incl_lncRNA.xlsx"), overwrite = TRUE)
cat("done\n")
