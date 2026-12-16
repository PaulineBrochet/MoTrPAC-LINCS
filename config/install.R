cran <- c("data.table", "dplyr", "tidyr", "tibble", "purrr", "stringr", "matrixStats",
          "future", "future.apply", "pROC", "PRROC", "ggplot2", "ggalluvial", "ggtext",
          "pheatmap", "knitr", "rmarkdown", "BiocManager")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("biomaRt")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)

# Optional raw rat controls: remotes::install_github("MoTrPAC/MotrpacRatTraining6moData")
# Optional full enrichment reruns: fgsea, msigdbr, AnnotationDbi, org.Hs.eg.db,
# OmnipathR, decoupleR and parallelly. Saved enrichment results do not require these packages.
