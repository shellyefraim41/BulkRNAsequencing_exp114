# Re-runs steps 06-13 with the new group names and writes everything to new_names_06-13/ (user, 2026-11-10).
#   Cardiac = CV (cardiovascular mesoderm), Cardiac + RA ("Gut Mesoderm") = pSp-LPM (posterior splanchnic LPM),
#   LBM + RA = Forelimb, Cardiac + RAA = CV+RAA. Lineage labels follow (Cardiac -> CV, Gut Mesoderm -> pSp-LPM).
# The original step scripts are not changed: each one is copied with the names (and its input / output paths)
# translated into new_names_06-13/_inputs/scripts/, then run from there. Inputs that carry group names (sample
# sheet, gene lists, annotation tables) are translated the same way. Lines tagged "keep-old-names" are left as is.
# Usage: Rscript run_new_names.R            (all steps)
#        Rscript run_new_names.R 11 13      (only the scripts of these steps; earlier steps must have been run)
proj  <- "D:/Users/Shelly/RNA sequencing Exp 114"
rel   <- "new_names_06-13"
root  <- file.path(proj, rel)
inp   <- file.path(root, "_inputs")
rscript <- file.path(R.home("bin"), "Rscript.exe")
steps <- c("06_QC_post_alignment", "07_differential_expression", "08_classic_differentiation_heatmap", "09_Hox_genes",
           "10_Yamada_comparison", "11_pathway_enrichment", "12_marker_gene_barplots", "13_SHH_pathway")

# ---- name rules (perl regex, applied in this order) ----
name_rules <- rbind(
  c("LBM \\(\\\\u00b1RA\\) / (Cardiac|CV) or (Gut Mesoderm|pSp-LPM)", "LBM or Forelimb / CV or pSp-LPM"),   # route titles
  c("Gut\\\\nMesoderm", "pSp-LPM"),                      # two-line label "Gut\nMesoderm" in the R source
  c("Gut Mesoderm", "pSp-LPM"),
  c("LBM\\+RA \\(forelimb\\)", "Forelimb"),
  c("LBM\\+RA shifts toward forelimb identity", "RA shifts LBM toward forelimb identity (Forelimb group)"),
  c("LBM\\+RA(?!A)", "Forelimb"),
  c("Cardiac protocol", "cardiac protocol"),             # the protocol keeps its name
  c("\\bCardiac\\b(?! (alpha|homeobox|myosin|troponin|transcription|mesoderm))", "CV"))   # not gene descriptions
rename <- function(x) {
  keep <- grepl("keep-old-names", x, fixed = TRUE)
  for (i in seq_len(nrow(name_rules))) x[!keep] <- gsub(name_rules[i, 1], name_rules[i, 2], x[!keep], perl = TRUE)
  x
}
# ---- path rules for the R scripts: read and write inside new_names_06-13/ ----
path_rules <- rbind(
  c("\"00_raw_data/metadata/samplesheet.tsv\"", paste0("\"", rel, "/_inputs/samplesheet.tsv\"")),
  c("\"Classical differentiation genes.txt\"", paste0("\"", rel, "/_inputs/Classical differentiation genes.txt\"")),
  c("\"scripts/", paste0("\"", rel, "/_inputs/scripts/")),
  c("\"((0[6-9]|1[0-3])_)", paste0("\"", rel, "/\\1")))
repath <- function(x) {
  for (i in seq_len(nrow(path_rules))) x <- gsub(path_rules[i, 1], path_rules[i, 2], x, perl = TRUE)
  x
}
translate_file <- function(from, to, paths = FALSE) {
  x <- rename(readLines(from, warn = FALSE, encoding = "UTF-8"))
  if (paths) x <- repath(x)
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  writeLines(x, to, useBytes = TRUE)
}

# ---- translated inputs ----
dir.create(inp, recursive = TRUE, showWarnings = FALSE)
ss <- read.delim(file.path(proj, "00_raw_data/metadata/samplesheet.tsv"), check.names = FALSE)
ss$group <- rename(ss$group); ss$lineage <- rename(ss$lineage)      # sample names / file names unchanged
write.table(ss, file.path(inp, "samplesheet.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
translate_file(file.path(proj, "Classical differentiation genes.txt"), file.path(inp, "Classical differentiation genes.txt"))
translate_file(file.path(proj, "08_classic_differentiation_heatmap/Suggested additional differentiation genes.txt"),
               file.path(root, "08_classic_differentiation_heatmap/Suggested additional differentiation genes.txt"))
geo_to <- file.path(root, "10_Yamada_comparison")
dir.create(geo_to, recursive = TRUE, showWarnings = FALSE)
file.copy(file.path(proj, "10_Yamada_comparison/00_GEO_GSE165620"), geo_to, recursive = TRUE)
for (d in c("common", steps)) {
  for (f in list.files(file.path(proj, "scripts", d), pattern = "\\.(R|tsv|html)$")) {
    translate_file(file.path(proj, "scripts", d, f), file.path(inp, "scripts", d, f), paths = grepl("\\.R$", f))
  }
}

# ---- run ----
only <- commandArgs(trailingOnly = TRUE)
run_steps <- if (length(only)) steps[substr(steps, 1, 2) %in% sprintf("%02d", as.integer(only))] else steps
skip <- "06_QC_post_alignment/02_PCA_trajectory.R"   # trajectory PCA was dropped (user / advisor, 2026-11-02)
for (d in run_steps) for (f in sort(list.files(file.path(inp, "scripts", d), pattern = "^\\d+_.*\\.R$"))) {
  if (file.path(d, f) %in% skip) next
  log <- file.path(proj, "logs", paste0("new_names_", substr(d, 1, 2), "_", sub("\\.R$", ".log", f)))
  cat(format(Sys.time(), "%H:%M:%S"), d, f, "\n")
  st <- system2(rscript, shQuote(file.path(inp, "scripts", d, f)), stdout = log, stderr = log)
  if (st != 0) stop(d, "/", f, " failed (exit ", st, "), see ", log)
}
# GSEA explainer page: the renamed template with the new step-11 figures embedded (self-contained HTML)
if ("11_pathway_enrichment" %in% run_steps) {
  d11  <- file.path(root, "11_pathway_enrichment")
  html <- readLines(file.path(inp, "scripts/11_pathway_enrichment/GSEA_explained_template.html"), encoding = "UTF-8")
  for (src in unique(unlist(regmatches(html, gregexpr("(?<=src=\")[^\"]+\\.png(?=\")", html, perl = TRUE))))) {
    f <- file.path(d11, src)
    b64 <- gsub("[\r\n]", "", jsonlite::base64_enc(readBin(f, "raw", file.size(f))))
    html <- gsub(paste0("src=\"", src, "\""), paste0("src=\"data:image/png;base64,", b64, "\""), html, fixed = TRUE)
  }
  writeLines(enc2utf8(html), file.path(d11, "GSEA_explained.html"), useBytes = TRUE)
}
cat("done\n")
