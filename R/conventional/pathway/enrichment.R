#' Recompute the saved LINCS pathway enrichment using the original implementation.
#' @param config Project configuration.
#' @param workers Parallel workers, set explicitly for the local machine.
#' @return Invisibly returns NULL; writes dataset enrichment files.
run_lincs_pathway_enrichment <- function(config, workers = 1L) {
  # Loading libraries
  suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(tidyr)
    library(stringr)
    library(fgsea)
    library(msigdbr)
    library(AnnotationDbi)
    library(future.apply)
    library(org.Hs.eg.db)  # OrgDb used in compile_reactome()
  })

  score_signed_z <- function(logFC, p) {
    p <- pmax(p, 1e-300)                               # avoid Inf
    sign(logFC) * qnorm(p/2, lower.tail = FALSE)       # two-sided signed z
  }

  rank_signed_pm1 <- function(x) {
    out <- numeric(length(x))
    pos <- x > 0
    neg <- x < 0
    if (any(pos)) {
      rp <- rank(x[pos], ties.method = "average")         # larger pos -> larger rank
      out[pos] <- rp / max(rp)                            # (0, 1]
    }
    if (any(neg)) {
      rn <- rank(-x[neg], ties.method = "average")        # more negative -> larger rank
      out[neg] <- - rn / max(rn)                          # [-1, 0)
    }
    out[!pos & !neg] <- 0                                 # exact zeros map to 0
    out
  }

  data <- read_table(file.path(config$analysis$gene_mapping, "Tables/Common_genes.txt"))
  all_ids <- as.character(data$x)


  LINCS_gene_metadata <- data.frame(fread(file.path(config$data, "02.LINCS/03.Metadata/geneinfo_beta.txt"), sep = '\t', header = TRUE))

  suppressPackageStartupMessages({
    library(data.table)
    library(fgsea)
    library(msigdbr)
    library(AnnotationDbi)
  })

  ## ---------- 1) COMPILE ONCE ----------
  compile_reactome <- function(organism = c("rat","human","mouse"),
                               keytype   = "ENSEMBL",
                               all_ids   = NULL) {
    organism <- match.arg(organism)
    species  <- c(rat="Rattus norvegicus", human="Homo sapiens", mouse="Mus musculus")[organism]

    msig <- msigdbr(species = species, category = "C2", subcategory = "REACTOME")
    pathways <- split(msig$entrez_gene, msig$gs_name)
    pathways <- lapply(pathways, unique)

    pkg <- switch(organism,
                  human = "org.Hs.eg.db",
                  rat   = "org.Rn.eg.db",
                  mouse = "org.Mm.eg.db")
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg)
    OrgDb <- get(pkg)

    kt <- toupper(keytype)

    if (is.null(all_ids)) {
      all_ids <- AnnotationDbi::keys(OrgDb, keytype = kt)
    } else {
      if (kt == "ENSEMBL") all_ids <- sub("\\.\\d+$","", all_ids)
      all_ids <- unique(all_ids)
    }

    map <- AnnotationDbi::select(OrgDb, keys = all_ids,
                                 columns = c("ENTREZID"),
                                 keytype = kt)
    setDT(map)
    setnames(map, kt, "input_id")
    map <- map[!is.na(input_id) & !is.na(ENTREZID)]
    setkey(map, input_id)

    list(pathways = pathways, map = map, OrgDb = OrgDb, keytype = kt)
  }

  ## ---------- 2) TINY, FAST RUNNER (called per column) ----------
  fast_gsea_one <- function(df, compiled,
                            gene_col   = "ensembl_id",
                            rank_col   = "score",
                            decreasing = TRUE,
                            minSize    = 10,
                            maxSize    = 500,
                            eps        = 1e-10) {
    dt <- as.data.table(df)[, .(gene = as.character(get(gene_col)),
                                score = as.numeric(get(rank_col)))]
    dt <- dt[!is.na(gene) & !is.na(score)]
    if (compiled$keytype == "ENSEMBL") dt[, gene := sub("\\.\\d+$","", gene)]

    ## fast join to Entrez using prebuilt map
    dt <- compiled$map[dt, on = .(input_id = gene)]
    dt <- dt[!is.na(ENTREZID)]
    if (!nrow(dt)) return(data.table())

    ## order by |score| then score, de-duplicate ENTRESID
    dt[, abs_score := abs(score)]
    data.table::setorder(dt, -abs_score, -score)
    dt <- dt[!duplicated(ENTREZID)]
    dt[, abs_score := NULL]

    stats <- dt$score
    names(stats) <- dt$ENTREZID
    stats <- sort(stats, decreasing = decreasing)
    if (length(stats) < minSize) return(data.table())

    res <- fgsea::fgseaMultilevel(
      pathways = compiled$pathways,
      stats    = stats,
      minSize  = minSize,
      maxSize  = maxSize,
      eps      = eps
    )
    setDT(res)
    res[]
  }

  ## ===========================
  ## 3) IO paths
  ## ===========================
  in_dir   <- file.path(config$data, "02.LINCS/07.Zscore")
  out_dir  <- conventional_dir(config, "pathway", "LINCS", create = TRUE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  files <- list.files(in_dir, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(files)) stop("No TSV files found in: ", in_dir)

  ## ===========================
  ## 4) rid -> ensembl mapping (small & reusable)
  ## ===========================
  gene_conv <- fread(file.path(config$data, "02.LINCS/03.Metadata/geneinfo_beta.txt"),
                     sep = "\t", header = TRUE, check.names = FALSE)
  if (!all(c("rid","ensembl_id") %in% names(gene_conv))) {
    ## first column may be rid without header name; normalize
    setnames(gene_conv, old = names(gene_conv)[1], new = "rid")
  }
  gene_conv[, ensembl_id := sub("\\.\\d+$","", as.character(ensembl_id))]
  gene_conv <- unique(gene_conv[, .(rid, ensembl_id)])
  setkey(gene_conv, rid)

  ## (Optional) restrict to shared universe if you have it; otherwise keep all:

  ## ===========================
  ## 5) Compile Reactome once
  ## ===========================
  compiled <- compile_reactome("human", keytype = "ENSEMBL", all_ids = all_ids)

  ## ===========================
  ## 6) Parallel plan — PSOCK, not fork
  ## ===========================
  #future::plan(multisession, workers = workers)
  future::plan(multisession, workers = workers)
  options(future.globals.maxSize = 8 * 1024^3)  ## 8 GiB cap (shouldn’t be hit now)

  ## ===========================
  ## 7) Process each file
  ## ===========================
  for (f in files) {
    message("Processing: ", f)
    cell_id <- sub("^Zscore[_-]*", "", tools::file_path_sans_ext(basename(f)))

    ## Read header only to discover numeric columns (avoid loading full table)
    hdr <- fread(f, sep = "\t", header = TRUE, nrows = 0)
    cols <- names(hdr)

    ## Columns we will consider as signatures: numeric columns (we’ll check per col)
    ## We don’t know which are numeric from header alone, so we’ll read type on demand.

    ## Build the list of candidate columns excluding 'rid'
    cand_cols <- setdiff(cols, "rid")
    if (!length(cand_cols)) {
      warning("No candidate columns in ", f, "; skipping.")
      next
    }

    ## In parallel across columns: each worker reads only rid + that column
    res_list <- future_lapply(
      cand_cols,
      function(colname) {
        ## Read just two columns from disk
        dt_col <- tryCatch(
          fread(f, sep = "\t", header = TRUE, select = c("rid", colname)),
          error = function(e) NULL
        )
        if (is.null(dt_col) || !nrow(dt_col)) return(NULL)

        ## Ensure numeric signature
        suppressWarnings({
          dt_col[[colname]] <- as.numeric(dt_col[[colname]])
        })
        if (!any(is.finite(dt_col[[colname]]))) return(NULL)

        ## Merge to ensembl_id (small join)
        setDT(dt_col)
        setkey(dt_col, rid)
        df <- merge(gene_conv, dt_col, by = "rid", all.x = FALSE, all.y = TRUE)
        df <- df[!is.na(ensembl_id)]
        if (!nrow(df)) return(NULL)

        ## Run fast GSEA for this column
        gse <- fast_gsea_one(
          df = df[, .(ensembl_id, score = get(colname))],
          compiled = compiled,
          gene_col = "ensembl_id",
          rank_col = "score"
        )
        if (is.null(gse) || nrow(gse) == 0) return(NULL)

        gse[, test_id := colname][]
        as.data.frame(gse)
      },
      future.seed = TRUE,
      future.chunk.size = 8
    )

    ## Name and drop empties
    names(res_list) <- cand_cols
    res_list <- Filter(Negate(is.null), res_list)

    ## Save one RDS per cell line
    saveRDS(res_list, file = file.path(out_dir, paste0(cell_id, ".RDS")))
  }

  message("Done.")
  invisible(NULL)
}
