# One-time setup: R packages for Exp 114 (R 4.6.2, user library, no admin rights needed)
lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
cat("Installing into:", lib, "\n")

options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
BiocManager::install(c("Rsubread", "DESeq2", "apeglm", "ggplot2", "pheatmap", "RColorBrewer", "matrixStats",
                       "ggrepel", "ComplexHeatmap", "circlize", "openxlsx"),
                     lib = lib, ask = FALSE, update = FALSE)

cat("\nBioconductor", as.character(BiocManager::version()), "\n")
for (p in c("Rsubread", "DESeq2", "apeglm", "ggplot2", "pheatmap", "RColorBrewer", "matrixStats", "ggrepel", "ComplexHeatmap", "circlize", "openxlsx"))
  cat(p, as.character(packageVersion(p)), "\n")
