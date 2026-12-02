# Build expr.tsv for Hofbauer2021, Schmidt2023, Okubo2021, Palpant2017
suppressPackageStartupMessages({library(data.table); library(org.Hs.eg.db); library(AnnotationDbi)})
ROOT <- "D:/Users/Shelly/RNA sequencing Exp 114"
OUT  <- file.path(ROOT, "14_published_data_comparison/00_data")
SCR  <- "C:/Users/shellye/AppData/Local/Temp/6/claude/92aebe816911a6d9/85d942e2-d269-45ca-8c1a-1593a39be624/scratchpad"
log <- character()
fgz <- function(f, sep = "	") { con <- gzfile(f); as.data.table(read.table(con, header = TRUE, sep = sep, quote = "\"", check.names = FALSE, comment.char = "", stringsAsFactors = FALSE)) }
say <- function(...) { m <- paste0(...); message(m); log <<- c(log, m) }

## ---------- annotation helpers ----------
ours <- fread(file.path(ROOT, "05_quantification/gene_counts_H78XMW.tsv"), select = c("GeneID", "gene_name"))
ours <- ours[!is.na(gene_name) & gene_name != "" & grepl("^ENSG", GeneID)]
ens2sym_ours <- setNames(ours$gene_name, ours$GeneID)
eg <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "ENSEMBL"),
                                            keytype = "ENSEMBL", columns = "SYMBOL"))
eg <- eg[!is.na(eg$SYMBOL), ]
eg_u <- eg[!duplicated(eg$ENSEMBL) & !(eg$ENSEMBL %in% eg$ENSEMBL[duplicated(eg$ENSEMBL)]), ]  # unique only
ens2sym_eg <- setNames(eg_u$SYMBOL, eg_u$ENSEMBL)
cur_sym <- unique(c(ours$gene_name, keys(org.Hs.eg.db, "SYMBOL")))
al <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "ALIAS"),
                                            keytype = "ALIAS", columns = "SYMBOL"))
al <- unique(al[!is.na(al$SYMBOL), ])
al_n <- table(al$ALIAS)
al_u <- al[al$ALIAS %in% names(al_n)[al_n == 1], ]
alias2sym <- setNames(al_u$SYMBOL, al_u$ALIAS)

map_ens <- function(ids) {
  ids <- sub("\\..*$", "", ids)
  s <- unname(ens2sym_ours[ids]); src <- ifelse(is.na(s), NA, "ours_Ens114")
  i <- is.na(s); s[i] <- unname(ens2sym_eg[ids[i]]); src[i & !is.na(s)] <- "org.Hs.eg.db"
  list(sym = s, src = src)
}
# update outdated symbols: keep if current; else unique alias -> current symbol, unless that symbol already exists in the dataset
update_sym <- function(sym) {
  new <- sym
  bad <- !(sym %in% cur_sym)
  cand <- unname(alias2sym[sym[bad]])
  ok <- !is.na(cand) & !(cand %in% sym)
  idx <- which(bad)[ok]
  new[idx] <- cand[ok]
  list(sym = new, n_updated = length(idx), n_unknown = sum(bad) - length(idx),
       changed = data.frame(old = sym[idx], new = new[idx]))
}
collapse <- function(dt, valcols, fun = c("sum", "max"), idcol = NULL) {
  fun <- match.arg(fun)
  f <- if (fun == "sum") function(x) sum(x, na.rm = TRUE) else function(x) max(x, na.rm = TRUE)
  ndup <- sum(duplicated(dt$gene))
  res <- dt[, lapply(.SD, f), by = gene, .SDcols = valcols]
  if (!is.null(idcol)) {
    ids <- dt[, .(gene_id = paste(unique(get(idcol)), collapse = ";")), by = gene]
    res <- merge(ids, res, by = "gene", sort = FALSE)
  }
  setorder(res, gene)
  list(dt = res, ndup = ndup)
}
wr <- function(dt, id) {
  f <- file.path(OUT, id, "expr.tsv")
  fwrite(dt, f, sep = "\t", quote = FALSE, na = "NA")
  say(id, ": wrote ", nrow(dt), " genes x ", ncol(dt) - 1 - ("gene_id" %in% names(dt)), " samples -> ", f)
}

## ---------- 1. Hofbauer2021 ----------
say("== Hofbauer2021")
fs <- list.files(file.path(OUT, "Hofbauer2021/raw/GSE148025_RAW"), pattern = "_counts.tsv.gz$", full.names = TRUE)
lst <- lapply(fs, function(f) { x <- fgz(f); setnames(x, c("gene", sub("_counts.tsv.gz$", "", basename(f)))); x })
g1 <- lst[[1]]$gene
stopifnot(all(sapply(lst, function(x) identical(x$gene, g1))))
hof <- do.call(cbind, c(list(lst[[1]]), lapply(lst[-1], function(x) x[, 2])))
say("files: ", length(fs), "; genes per file: ", nrow(hof), "; duplicated symbols in source: ", sum(duplicated(hof$gene)))
u <- update_sym(hof$gene); hof$gene <- u$sym
say("symbols not current -> updated via unique alias: ", u$n_updated, "; left as-is (unknown): ", u$n_unknown)
fwrite(u$changed, file.path(SCR, "meta/Hofbauer2021_symbol_updates.tsv"), sep = "\t")
vc <- setdiff(names(hof), "gene")
cc <- collapse(hof, vc, "sum"); say("duplicate symbols collapsed (sum): ", cc$ndup)
wr(cc$dt, "Hofbauer2021")

## ---------- 2. Schmidt2023 ----------
say("== Schmidt2023")
sc <- fgz(file.path(OUT, "Schmidt2023/raw/GSE209677_featurecounts.count.gene.tsv.gz"))
meta <- fread(file.path(SCR, "meta/Schmidt2023.tsv"))
meta <- meta[description_2 == "" | is.na(description_2)]
meta[, bid := sub(".*\\[(\\d+)\\].*", "\\1", title)]
meta[, t := trimws(sub("\\[.*", "", title))]
meta[t == "4OFT_d5.5_R1", t := "OFT_d5.5_R1"]
cols <- names(sc)[-1]
bid <- sub("\\..*", "", cols)
m <- match(bid, meta$bid); stopifnot(!anyNA(m))
# sanity: replicate suffix of column (.N) equals R number in title
rs <- sub(".*\\.", "", cols); rt <- sub(".*_R", "", meta$t[m])
say("column-suffix vs title replicate agreement: ", sum(rs == rt), "/", length(rs))
newn <- meta$t[m]; stopifnot(!anyDuplicated(newn))
fwrite(data.table(column_in_source = cols, sample = newn, gsm = meta$geo_accession[m]), file.path(SCR, "meta/Schmidt2023_colmap.tsv"), sep = "\t")
setnames(sc, c("gene_id", newn))
say("genes in source: ", nrow(sc))
mp <- map_ens(sc$gene_id)
say("mapped via our Ens114 table: ", sum(mp$src == "ours_Ens114", na.rm = TRUE), "; via org.Hs.eg.db: ", sum(mp$src == "org.Hs.eg.db", na.rm = TRUE),
    "; unmapped (dropped): ", sum(is.na(mp$sym)), " (counts in dropped rows: ", round(100 * sum(as.matrix(sc[is.na(mp$sym), -1])) / sum(as.matrix(sc[, -1])), 2), "% of total)")
sc[, gene := mp$sym]; sc <- sc[!is.na(gene)]
cc <- collapse(sc, newn, "sum", idcol = "gene_id"); say("duplicate symbols collapsed (sum): ", cc$ndup)
wr(cc$dt, "Schmidt2023")

## ---------- 3. Okubo2021 ----------
say("== Okubo2021")
ok <- fgz(file.path(OUT, "Okubo2021/raw/GSE156394_day0_20.DESeq2.normalized.csv.gz"), ",")
setnames(ok, 1, "gene")
oka <- fgz(file.path(OUT, "Okubo2021/raw/GSE156394_day20_Ventricular_Atrial_populations.DESeq2.normalized.csv.gz"), ",")
setnames(oka, 1, "gene")
oka <- oka[, c("gene", grep("Atrial", names(oka), value = TRUE)), with = FALSE]
say("day0_20 file: ", nrow(ok), " genes x ", ncol(ok) - 1, "; atrial columns taken from V/A file: ", ncol(oka) - 1, " (", nrow(oka), " genes)")
ok <- merge(ok, oka, by = "gene", all.x = TRUE, sort = FALSE)
say("genes of day0_20 file absent from V/A file (atrial columns NA): ", sum(is.na(ok[[ncol(ok)]])))
u <- update_sym(ok$gene); ok$gene <- u$sym
say("symbols not current -> updated via unique alias: ", u$n_updated, "; left as-is (unknown): ", u$n_unknown)
vc <- setdiff(names(ok), "gene")
cc <- collapse(ok, vc, "sum"); say("duplicate symbols collapsed (sum): ", cc$ndup)
# restore NA for atrial columns where all collapsed inputs were NA (sum(na.rm) gives 0)
na_genes <- ok[, .(allna = all(is.na(get(names(oka)[2])))), by = gene][allna == TRUE, gene]
for (cn in names(oka)[-1]) cc$dt[gene %in% na_genes, (cn) := NA_real_]
wr(cc$dt, "Okubo2021")

## ---------- 4. Palpant2017 ----------
say("== Palpant2017")
pp <- fgz(file.path(OUT, "Palpant2017/raw/GSE97080_RNAseq_samples_TPM.txt.gz"))
pp[, transcript_ids := NULL]
old <- c("C-EC RNAseq rep1", "C-EC RNAseq rep2", "H-EC RNAseq rep1", "H-EC RNAseq rep2", "CPC RNA-seq rep1", "CPC RNA-seq rep2")
newn <- c("C-EC_rep1", "C-EC_rep2", "H-EC_rep1", "H-EC_rep2", "CPC_rep1", "CPC_rep2")
setnames(pp, old, newn)
say("genes in source: ", nrow(pp))
mp <- map_ens(pp$gene_id)
fb <- is.na(mp$sym)
uf <- update_sym(pp$gene_name)
mp$sym[fb] <- uf$sym[fb]
say("mapped via our Ens114 table: ", sum(mp$src == "ours_Ens114", na.rm = TRUE), "; via org.Hs.eg.db: ", sum(mp$src == "org.Hs.eg.db", na.rm = TRUE),
    "; fallback to source gene_name (hg19-era Ensembl IDs, alias-updated): ", sum(fb))
pp[, gene := mp$sym]; pp[, gene_name := NULL]
pp <- pp[!is.na(gene) & gene != ""]
pp[, gene_id := sub("\\..*$", "", gene_id)]
cc <- collapse(pp, newn, "max", idcol = "gene_id"); say("duplicate symbols collapsed (max): ", cc$ndup)
wr(cc$dt, "Palpant2017")

writeLines(log, file.path(SCR, "meta/build_expr_log.txt"))
