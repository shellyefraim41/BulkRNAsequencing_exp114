## Prepare Colunga2019 (+Cliff2017), Mori2019, Nemec2017 in the standard format
suppressMessages({library(data.table); library(babelgene); library(org.Hs.eg.db); library(AnnotationDbi)})
B  <- "D:/Users/Shelly/RNA sequencing Exp 114/14_published_data_comparison/00_data"
SC <- "C:/Users/shellye/AppData/Local/Temp/6/claude/92aebe816911a6d9/85d942e2-d269-45ca-8c1a-1593a39be624/scratchpad/pp3r"
log <- file(file.path(SC, "prep_log.txt"), "w")
say <- function(...) { m <- paste0(...); cat(m, "\n"); writeLines(m, log) }
rdg <- function(f, header = TRUE, sep = "	", ...) as.data.table(read.table(gzfile(f), header = header, sep = sep, quote = "\"", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, ...))
wt  <- function(x, f) fwrite(x, f, sep = "\t", quote = FALSE, na = "NA")

ens <- fread(file.path(SC, "ens114_genes.tsv"), header = FALSE, col.names = c("gene_id", "name", "biotype"))
ens114_names <- unique(ens$name[ens$name != ""])

## ---------------------------------------------------------------- Colunga2019
R <- file.path(B, "Colunga2019/raw")
hc <- rdg(file.path(R, "GSE113090_Dalton_HumanCounts.txt.gz"))
setnames(hc, 1, "gene_id")
mapA <- c(hPSC.MesoT_Rep1 = "MesoT_d18_rep1_A", hPSC.MesoT_Rep2 = "MesoT_d22_rep1",
          hPSC.MesoT_Rep3 = "MesoT_d18_rep2_A", hPSC.MesoT_Rep4 = "MesoT_d22_rep2",
          hPSC.MLCs_Rep1 = "MLC_A_rep1", hPSC.MLCs_Rep2 = "MLC_A_rep2")
setnames(hc, names(mapA), mapA)
indf <- c(MesoT_day18_counts_rep1 = "MesoT_d18_rep1_B", MesoT_day18_counts_rep2 = "MesoT_d18_rep2_B",
          MesoT_FCS_counts_rep1 = "MesoT_FBS_p4_rep1", MesoT_FCS_counts_rep2 = "MesoT_FBS_p4_rep2",
          MLC_counts_rep1 = "MLC_B_rep1", MLC_counts_rep2 = "MLC_B_rep2",
          ESC_der_SMC_counts_rep1 = "SplM_SMC_rep1")
ind <- NULL
for (f in names(indf)) {
  d <- rdg(file.path(R, paste0("GSE113090_Dalton_", f, ".txt.gz")), header = FALSE, col.names = c("gene_id", indf[[f]]))
  ind <- if (is.null(ind)) d else merge(ind, d, by = "gene_id", all = TRUE)
}
say("Colunga: batch A (HumanCounts) genes=", nrow(hc), "; batch B (single-sample files) genes=", nrow(ind))
nA_only <- length(setdiff(hc$gene_id, ind$gene_id)); nB_only <- length(setdiff(ind$gene_id, hc$gene_id))
cnt <- merge(hc, ind, by = "gene_id")   # inner join on Ensembl IDs
say("Colunga: common Ensembl IDs=", nrow(cnt), "; dropped A-only=", nA_only, " B-only=", nB_only)
stopifnot(!anyNA(cnt))
# symbol mapping: Ens114 GTF first, then org.Hs.eg.db for retired IDs
sym <- ens$name[match(cnt$gene_id, ens$gene_id)]
sym[sym == ""] <- NA
n_ens <- sum(!is.na(sym))
need <- is.na(sym)
fb <- suppressMessages(mapIds(org.Hs.eg.db, keys = cnt$gene_id[need], column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
sym[need] <- unname(fb)
say("Colunga: symbol from Ens114=", n_ens, "; from org.Hs.eg.db fallback=", sum(!is.na(fb)), "; unmapped (dropped)=", sum(is.na(sym)))
# check lost IDs for (any) gene in a set of interest
cnt[, gene := sym]
lostA <- setdiff(hc$gene_id, ind$gene_id); lostB <- setdiff(ind$gene_id, hc$gene_id)
lostsym <- ens$name[match(c(lostA, lostB), ens$gene_id)]
clean <- c("SOX2","NANOG","UTF1","POU5F1","DPPA4","ZFP42","CRIPTO","L1TD1","PRDM14","HAND1","CFC1","EOMES","FOXF1","ISL1","FOXF2",
           "NKX2-5","GATA4","TBX20","MEF2C","MYL7","MYL4","SOX17","ACTC1","HOXA5","HOXA4","HOXB4","HOXB6","BARX1","WT1","THBD","TCF21",
           "PRRX1","MSX1","TBX5","TBX4","PRRX2","MSX2","TWIST1","SHOX2","MEIS1","MEIS2","HAND2","ALX4","RSPO2","PITX1")
say("Colunga: clean-list genes among IDs dropped by inner join: ", paste(intersect(lostsym, clean), collapse = ","))
cnt <- cnt[!is.na(gene)]
scols <- c(unname(mapA), unname(indf))
ndup <- sum(duplicated(cnt$gene))
ex <- cnt[, c(list(gene_id = paste(sort(gene_id), collapse = ";")), lapply(.SD, sum)), by = gene, .SDcols = scols]
say("Colunga GSE113090: duplicate-symbol rows collapsed (sum)=", ndup, "; final genes=", nrow(ex))
say("Colunga: clean-list genes missing from expr.tsv: ", paste(setdiff(clean, ex$gene), collapse = ","))
wt(ex, file.path(B, "Colunga2019/expr.tsv"))

## GSE101655 (Cliff 2017) - Cuffdiff FPKM, MESO vs hESC run
fp <- rdg(file.path(R, "GSE101655_MESO-hESC_FPKM.txt.gz"))
setnames(fp, c("gene", "xloc", "locus", "hESC", "MESO", "l2fc", "stat", "p", "q"))
say("Cliff: rows=", nrow(fp), "; multi-gene loci (comma) dropped=", sum(grepl(",", fp$gene)), "; '-' symbols dropped=", sum(fp$gene %in% c("-", "")))
fp <- fp[!grepl(",", gene) & !gene %in% c("-", "")]
# update outdated (hg19-era) symbols to current where unambiguous
old <- !fp$gene %in% ens114_names
al <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(fp$gene[old]), columns = "ENSEMBL", keytype = "ALIAS"))
al <- as.data.table(al)[, SYMBOL := ens$name[match(ENSEMBL, ens$gene_id)]][!is.na(SYMBOL) & SYMBOL != ""]
al <- al[, .(n = uniqueN(SYMBOL), SYMBOL = SYMBOL[1]), by = ALIAS][n == 1]
al <- rbind(al, data.table(ALIAS = "TDGF1", n = 1L, SYMBOL = "CRIPTO"))   # manual: HGNC renamed TDGF1 -> CRIPTO (alias also hits CRIPTO3)
al <- al[!SYMBOL %in% fp$gene]   # do not merge an alias into an existing current symbol
fp[, orig := gene]
fp[gene %in% al$ALIAS, gene := al$SYMBOL[match(gene, al$ALIAS)]]
say("Cliff: symbols not in Ens114=", sum(old), "; updated via unique alias=", sum(fp$gene != fp$orig), "; kept as-is (not current)=", sum(!fp$gene %in% ens114_names))
ndup <- sum(duplicated(fp$gene))
fx <- fp[, .(WA09_hESC = max(hESC), SplM_d4 = max(MESO)), by = gene]
say("Cliff: duplicate-symbol rows collapsed (max)=", ndup, "; final genes=", nrow(fx))
say("Cliff: clean-list genes missing: ", paste(setdiff(clean, fx$gene), collapse = ","))
wt(fx, file.path(B, "Colunga2019/expr_GSE101655.tsv"))


## ---------------------------------------------------------------- ortholog table (mouse -> human, 1:1)
db <- as.data.table(babelgene:::orthologs_df)[taxon_id == 10090 & support_n >= 3 & !is.na(symbol) & !is.na(human_symbol)]
# harmonise human symbols to Ens114 names (as in our data) via the human Ensembl ID; drop human pseudogenes
db[, hname := ens$name[match(human_ensembl, ens$gene_id)]]
db[, hbt := ens$biotype[match(human_ensembl, ens$gene_id)]]
db[is.na(hname) | hname == "", hname := human_symbol]
n_pseudo <- uniqueN(db[grepl("pseudogene", hbt), hname])
db <- db[!grepl("pseudogene", hbt) | is.na(hbt)]
pairs <- unique(db[, .(hname, symbol)])
pairs[, n_h := uniqueN(hname), by = symbol][, n_m := uniqueN(symbol), by = hname]
o2o <- pairs[n_h == 1 & n_m == 1, .(mouse = symbol, human = hname)]
say("babelgene ", as.character(packageVersion("babelgene")), ": human pseudogene symbols removed=", n_pseudo,
    "; mouse-human pairs (support>=3)=", nrow(pairs), "; one-to-one=", nrow(o2o),
    "; human symbols renamed to Ens114 names=", uniqueN(db[hname != human_symbol, human_symbol]))
ens2sym <- unique(db[, .(ensembl, symbol)])
# NCBI mouse gene_info: outdated symbol -> current symbol (via unique synonym), Ensembl -> symbol
gi <- rdg(file.path(SC, "ncbi/Mus_musculus.gene_info.gz"))
setnames(gi, 1, "tax_id")
syn <- gi[Synonyms != "-", .(syn = unlist(strsplit(Synonyms, "|", fixed = TRUE))), by = Symbol]
syn <- syn[!syn %in% gi$Symbol][, .(n = uniqueN(Symbol), Symbol = Symbol[1]), by = syn][n == 1]
gens <- gi[grepl("Ensembl:", dbXrefs), .(ensembl = sub(".*Ensembl:(ENSMUSG[0-9]+).*", "\1", dbXrefs), Symbol)]
update_sym <- function(s, protect) {   # only rename if s is not a known babelgene symbol and target not already present
  out <- s
  i <- !s %in% pairs$symbol & s %in% syn$syn
  tgt <- syn$Symbol[match(s[i], syn$syn)]
  ok <- !tgt %in% protect
  out[which(i)[ok]] <- tgt[ok]
  out
}

## ---------------------------------------------------------------- Mori2019
mo <- rdg(file.path(B, "Mori2019/raw/GSE126387_count_data.csv.gz"), sep = ",")
setnames(mo, 1, "mouse_gene")
say("Mori: rows=", nrow(mo), "; column sums: ", paste(range(round(colSums(mo[, -1]))), collapse = "-"))
cur <- update_sym(mo$mouse_gene, protect = mo$mouse_gene)
say("Mori: outdated mouse symbols updated via NCBI synonyms=", sum(cur != mo$mouse_gene),
    " (e.g. ", paste(head(paste0(mo$mouse_gene[cur != mo$mouse_gene], "->", cur[cur != mo$mouse_gene]), 8), collapse = ", "), ")")
mo[, gene := o2o$human[match(cur, o2o$mouse)]]
say("Mori: mouse symbols with 1:1 human ortholog=", sum(!is.na(mo$gene)), "; without (dropped)=", sum(is.na(mo$gene)),
    " (of which symbol not in babelgene at all=", sum(!cur %in% pairs$symbol), "; Gm/Rik/LOC-type=", sum(is.na(mo$gene) & grepl("^Gm[0-9]|Rik$|^LOC|^Mir|^Snor", mo$mouse_gene)), ")")
mo <- mo[!is.na(gene)]
dd <- mo$gene[duplicated(mo$gene)]
if (length(dd)) say("Mori: duplicated human symbols after mapping: ", paste(dd, collapse = ","))
num <- setdiff(names(mo), c("gene", "mouse_gene"))
mo <- mo[, c(list(mouse_gene = paste(mouse_gene, collapse = ";")), lapply(.SD, sum)), by = gene, .SDcols = num]
say("Mori: final genes=", nrow(mo))
say("Mori: clean-list genes missing: ", paste(setdiff(clean, mo$gene), collapse = ","))
wt(mo, file.path(B, "Mori2019/expr.tsv"))

## ---------------------------------------------------------------- Nemec2017
nf <- c(FLe105_vs_HLe110 = "GSE100727_FLe105_vs_HLe110_GLMRobustDisp_edgeR.txt.gz",
        HLe110_Pitx1_WT_vs_KO = "GSE100727_HLe110Pitx1_WT_vs_KO_GLMRobustDisp_edgeR.txt.gz",
        HLe115_Pitx1_WT_vs_KO = "GSE100727_HLe115Pitx1_WT_vs_KO_GLMRobustDisp_edgeR.txt.gz")
de <- list()
for (cmp in names(nf)) {
  d <- rdg(file.path(B, "Nemec2017/raw", nf[[cmp]]))
  cpm <- grep("Aligned.out.bam$", names(d), value = TRUE)
  g1 <- cpm[1:3]; g2 <- cpm[4:6]
  chk <- log2((rowMeans(d[, ..g2]) + 0.5) / (rowMeans(d[, ..g1]) + 0.5))
  say("Nemec ", cmp, ": rows=", nrow(d), "; group1 cols=", paste(g1, collapse = ","), " group2 cols=", paste(g2, collapse = ","),
      "; cor(logFC, log2(mean group2 / mean group1))=", round(cor(d$logFC, chk), 3),
      "; sign agreement (|logFC|>1)=", round(mean(sign(d$logFC[abs(d$logFC) > 1]) == sign(chk[abs(d$logFC) > 1])), 3),
      "; dup gene_id=", sum(duplicated(d$gene_id)))
  for (g in c("Pitx1", "Tbx4", "Tbx5", "Hoxc10", "Hoxc11", "Rxfp1", "Isl1")) if (g %in% d$gene_symbol) say("   ", g, " logFC=", round(d$logFC[d$gene_symbol == g][1], 2), " FDR=", signif(d$FDR[d$gene_symbol == g][1], 2))
  ms <- ens2sym$symbol[match(d$gene_id, ens2sym$ensembl)]
  n1 <- sum(!is.na(ms))
  i <- is.na(ms); ms[i] <- gens$Symbol[match(d$gene_id[i], gens$ensembl)]
  i <- is.na(ms); ms[i] <- update_sym(d$gene_symbol[i], protect = ms[!is.na(ms)])
  hs <- o2o$human[match(ms, o2o$mouse)]
  say("   mouse ID->babelgene symbol=", n1, "; 1:1 ortholog found=", sum(!is.na(hs)), "; dropped=", sum(is.na(hs)))
  x <- data.table(comparison = cmp, mouse_gene_id = d$gene_id, mouse_gene = d$gene_symbol, gene = hs,
                  log2FC = d$logFC, logCPM = d$logCPM, pvalue = d$PValue, FDR = d$FDR)[!is.na(gene)]
  dup <- x$gene[duplicated(x$gene)]
  if (length(dup)) {
    say("   duplicated human genes (several mouse IDs): ", paste(unique(dup), collapse = ","), " -> kept row with highest logCPM")
    print(x[gene %in% dup])
    setorder(x, gene, -logCPM); x <- x[!duplicated(gene)]
  }
  de[[cmp]] <- x
}
de <- rbindlist(de)
setorder(de, comparison, pvalue)
wt(de, file.path(B, "Nemec2017/de.tsv"))
say("Nemec: de.tsv rows=", nrow(de), "; per comparison: ", paste(names(table(de$comparison)), table(de$comparison), collapse = "; "))
close(log)
