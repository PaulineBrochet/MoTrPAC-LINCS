#' Recompute the saved LINCS tf enrichment using the original implementation.
#' @param config Project configuration.
#' @param workers Parallel workers, set explicitly for the local machine.
#' @return Invisibly returns NULL; writes dataset enrichment files.
run_lincs_tf_enrichment <- function(config, workers = 1L) {
  # The complete batch loop is retained; an unfinished trailing scratch block
  # remains in the archived original script.
  # Loading libraries
  library(dplyr)
  library(qs)
  library(data.table)
  library(tidyr)
  library(parallel)
  library(preprocessCore)
  library(reshape2)
  library(stats)
  library(dplyr)
  library(tidyr)
  library(stringr)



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

  # ---- Helper: add HUMAN_ENSEMBL_ID (and a few useful fields) ----
  add_human_ensembl <- function(df, rat_col = "feature_id") {
    stopifnot(rat_col %in% names(df))

    # clean possible version suffixes like "ENSRNOG... .1"
    rat_ids <- unique(sub("\\.\\d+$", "", df[[rat_col]]))

    mart_rn <- useEnsembl(biomart = "ensembl", dataset = "rnorvegicus_gene_ensembl")
    # fetch rat→human orthologs
    map <- getBM(
      attributes = c(
        "ensembl_gene_id",
        "hsapiens_homolog_ensembl_gene",
        "hsapiens_homolog_associated_gene_name",
        "hsapiens_homolog_orthology_type",
        "hsapiens_homolog_perc_id"
      ),
      filters = "ensembl_gene_id",
      values  = rat_ids,
      mart    = mart_rn
    )

    # keep rows that actually have a human ortholog
    map <- map %>% filter(nzchar(hsapiens_homolog_ensembl_gene))

    # choose the "best" ortholog per rat gene:
    #  1) ortholog_one2one (or apparent_one2one) first
    #  2) then highest percent identity
    type_rank <- c(
      "ortholog_one2one"            = 1,
      "apparent_ortholog_one2one"   = 1,
      "ortholog_one2many"           = 2,
      "ortholog_many2many"          = 3
    )
    map$._type_rank <- type_rank[map$hsapiens_homolog_orthology_type]
    map$._type_rank[is.na(map$._type_rank)] <- 4
    map$hsapiens_homolog_perc_id[is.na(map$hsapiens_homolog_perc_id)] <- -Inf

    best <- map %>%
      group_by(ensembl_gene_id) %>%
      arrange(._type_rank, desc(hsapiens_homolog_perc_id), hsapiens_homolog_ensembl_gene) %>%
      slice(1L) %>%
      ungroup() %>%
      transmute(
        !!rat_col := ensembl_gene_id,
        HUMAN_ENSEMBL_ID = hsapiens_homolog_ensembl_gene,
        HUMAN_SYMBOL     = hsapiens_homolog_associated_gene_name,
        ORTHOLOGY_TYPE   = hsapiens_homolog_orthology_type,
        ORTHO_PERC_ID    = hsapiens_homolog_perc_id
      )

    df %>%
      mutate(!!rat_col := sub("\\.\\d+$", "", .data[[rat_col]])) %>%
      left_join(best, by = rat_col)
  }

  # --- Preferred (biomaRt) + fallback (org.Hs.eg.db) ---
  add_human_ids <- function(df, id_col = "feature_id") {
    stopifnot(id_col %in% names(df))
    # strip version suffix: ENSG...".14" -> ENSG...
    df <- df %>% mutate(HUMAN_ENSEMBL_ID = sub("\\.\\d+$", "", .data[[id_col]]))
    lookups <- unique(df$HUMAN_ENSEMBL_ID)

    # Try biomaRt first
    sym_map <- NULL
    try({
      suppressPackageStartupMessages(library(biomaRt))
      mart <- biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
      m <- biomaRt::getBM(
        attributes = c("ensembl_gene_id","hgnc_symbol","external_gene_name"),
        filters    = "ensembl_gene_id",
        values     = lookups,
        mart       = mart
      )
      sym_map <- m %>%
        mutate(HUMAN_SYMBOL = dplyr::coalesce(na_if(hgnc_symbol, ""), external_gene_name)) %>%
        select(HUMAN_ENSEMBL_ID = ensembl_gene_id, HUMAN_SYMBOL) %>%
        distinct()
    }, silent = TRUE)

    # Fallback: org.Hs.eg.db
    if (is.null(sym_map)) {
      suppressPackageStartupMessages({
        library(org.Hs.eg.db)
        library(AnnotationDbi)
      })
      m <- AnnotationDbi::select(org.Hs.eg.db,
                                 keys = lookups,
                                 keytype = "ENSEMBL",
                                 columns = c("SYMBOL"))
      sym_map <- m %>%
        transmute(HUMAN_ENSEMBL_ID = ENSEMBL, HUMAN_SYMBOL = SYMBOL) %>%
        distinct()
    }

    df %>% left_join(sym_map, by = "HUMAN_ENSEMBL_ID")
  }

  LINCS_gene_metadata <- data.frame(fread(file.path(config$data, "02.LINCS/03.Metadata/geneinfo_beta.txt"), sep = '\t', header = TRUE))

  suppressPackageStartupMessages({
    library(dplyr)
    library(OmnipathR)
  })

  # levels: e.g. c("A","B","C") or widen to c("A","B","C","D")
  make_dorothea_network <- function(levels = c("A","B","C")) {
    # Prefer the current interface and retain compatibility with older package versions.
    db <- tryCatch(
      {
        if ("dorothea" %in% getNamespaceExports("OmnipathR")) {
          OmnipathR::dorothea(organism = 9606, levels = levels)
        } else {
          OmnipathR::import_dorothea_interactions(
            organism = 9606, dorothea_levels = levels
          )
        }
      },
      error = function(e) {
        OmnipathR::import_dorothea_interactions(
          organism = 9606, dorothea_levels = levels
        )
      }
    )

    # Map levels to numeric likelihood weights (tweak if you prefer)
    lvl_w <- c(A=1.0, B=0.9, C=0.8, D=0.7, E=0.6)

    # mor from consensus if available; else from is_stimulation / is_inhibition
    db <- db %>%
      mutate(
        mor = dplyr::case_when(
          !is.na(consensus_stimulation) & consensus_stimulation == 1 &
            !is.na(consensus_inhibition) & consensus_inhibition == 0 ~  1L,
          !is.na(consensus_stimulation) & consensus_stimulation == 0 &
            !is.na(consensus_inhibition) & consensus_inhibition == 1 ~ -1L,
          !is.na(is_stimulation) & is_stimulation == 1 &
            !is.na(is_inhibition) & is_inhibition == 0 ~  1L,
          !is.na(is_stimulation) & is_stimulation == 0 &
            !is.na(is_inhibition) & is_inhibition == 1 ~ -1L,
          TRUE ~ 0L
        ),
        likelihood = as.numeric(dplyr::recode(dorothea_level, !!!lvl_w, .default = 0.5))
      ) %>%
      # Keep only the columns needed downstream (plus symbols for nice outputs)
      dplyr::select(source, target, source_genesymbol, target_genesymbol, mor, likelihood) %>%
      distinct()

    db
  }

  suppressPackageStartupMessages({
    library(dplyr)
    library(decoupleR)
  })

  # Required columns: HUMAN_SYMBOL and the selected signed score.
  run_dorothea_viper_robust <- function(df,
                                        symbol_col = "HUMAN_SYMBOL",
                                        score_col  = "rank_signed",
                                        dorothea_net,
                                        minsize    = 5,
                                        seed       = 1) {
    stopifnot(symbol_col %in% names(df), score_col %in% names(df))

    # collapse duplicates per gene symbol (robust median)
    sig_df <- df %>%
      transmute(target_genesymbol = as.character(.data[[symbol_col]]),
                score = as.numeric(.data[[score_col]])) %>%
      filter(!is.na(target_genesymbol), nzchar(target_genesymbol), is.finite(score)) %>%
      group_by(target_genesymbol) %>%
      summarise(score = median(score), .groups = "drop")

    if (!nrow(sig_df)) return(tibble::tibble())

    # map gene symbols to DoRothEA 'target' IDs used in the network
    target_map <- dorothea_net %>%
      distinct(target, target_genesymbol) %>%
      filter(!is.na(target_genesymbol), nzchar(target_genesymbol))


    sig_df <- sig_df %>% left_join(target_map, by = "target_genesymbol")
    sig_df <- sig_df[!is.na(sig_df$target),]

    if (!nrow(sig_df)) return(tibble::tibble())

    # 1-sample matrix: rows = targets (IDs used in network), 1 column "signature"
    sig <- setNames(sig_df$score, sig_df$target)
    mat <- matrix(sig, ncol = 1, dimnames = list(names(sig), "signature"))

    set.seed(seed)
    res <- decoupleR::run_viper(
      mat,
      dorothea_net,
      minsize     = minsize,
      eset.filter = FALSE
    )

    # add TF symbols for readability
    tf_sym <- dorothea_net %>% distinct(source, source_genesymbol)
    res <- left_join(res, dorothea_net[, c('source', 'source_genesymbol', 'target_genesymbol')])
    res <- res[res$target_genesymbol %in% df$HUMAN_SYMBOL,]
    res_agg <- res %>%
      group_by(
        statistic, source, condition, score, p_value, source_genesymbol
      ) %>%
      summarise(
        targets    = paste(sort(unique(na.omit(target_genesymbol))), collapse = ","),
        n_targets  = n_distinct(target_genesymbol, na.rm = TRUE),
        .groups = "drop"
      )

    res_agg
  }

  augment_tf_act_with_targets <- function(tf_act, dorothea_net, present_genes = NULL, sep = ", ") {
    reg <- dorothea_net %>%
      transmute(source,
                TF_SYMBOL = source_genesymbol,
                target_symbol = target_genesymbol) %>%
      filter(!is.na(target_symbol), nzchar(target_symbol))

    if (!is.null(present_genes)) {
      reg <- reg %>% filter(target_symbol %in% present_genes)
    }

    reg_sum <- reg %>%
      group_by(source, TF_SYMBOL) %>%
      summarise(
        n_targets = n_distinct(target_symbol),
        targets   = paste(sort(unique(target_symbol)), collapse = sep),
        .groups   = "drop"
      )

    tf_act %>%
      mutate(.ord = dplyr::row_number()) %>%
      left_join(reg_sum, by = c("TF" = "source")) %>%
      arrange(.ord) %>%
      dplyr::select(-.ord)
  }

  suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(future.apply)
    library(AnnotationDbi); library(org.Hs.eg.db)
    library(OmnipathR)
  })

  # Build the DoRothEA network once before processing the LINCS files.
  dor_levels   <- c("A","B","C")
  #dorothea_net <- make_dorothea_network(levels = dor_levels)
  dorothea_net <- OmnipathR::import_dorothea_interactions(organism = 9606, dorothea_levels = c("A","B","C"))

  # --- 1) Inputs & output ---
  in_dir  <- file.path(config$data, "02.LINCS/07.Zscore")
  out_dir <- conventional_dir(config, "tf", "LINCS", create = TRUE)   # Dataset-specific TF enrichment output.
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  files <- list.files(in_dir, pattern = "\\.tsv$", full.names = TRUE)

  # --- 2) Gene conversion (rid -> Ensembl -> HUMAN_SYMBOL) ONCE ---
  gene_conv <- read.table(file.path(config$data, "02.LINCS/03.Metadata/geneinfo_beta.txt"),
                          sep = "\t", header = TRUE, check.names = FALSE)
  colnames(gene_conv)[1] <- "rid"

  # Restrict the reference profiles to the saved shared gene universe.
  
  data <- read_table(file.path(config$analysis$gene_mapping, "Tables/Common_genes.txt"))
  all_ids <- as.character(data$x)
  gene_conv$ensembl_id <- sub("\\.\\d+$", "", gene_conv$ensembl_id)
  gene_conv <- gene_conv %>% filter(ensembl_id %in% all_ids)

  # Prefer an existing symbol column if present; else map via org.Hs.eg.db
  gene_conv <- gene_conv %>% mutate(HUMAN_SYMBOL = gene_symbol)

  gene_conv <- gene_conv %>%
    distinct(rid, HUMAN_SYMBOL) %>%
    filter(!is.na(HUMAN_SYMBOL), nzchar(HUMAN_SYMBOL))

  setDT(gene_conv)

  # --- 3) Parallel plan ONCE ---
  future::plan(multicore, workers = workers)
  # future::plan(multisession, workers = ...)  # Windows

  # --- 4) Loop per cell-line file ---
  library(data.table)
  setDT(gene_conv)  # rid + HUMAN_SYMBOL (only!)
  setkey(gene_conv, rid)

  # map table (target IDs) prepared once outside the loop:
  map <- unique(dorothea_net[, c("target","target_genesymbol")])
  setDT(map)[, target_genesymbol := toupper(target_genesymbol)]
  setkey(map, target_genesymbol)

  batch_viper <- function(mat, net, batch_size = 50, cores = 1) {
    cols <- colnames(mat)
    batches <- split(cols, ceiling(seq_along(cols)/batch_size))
    out_list <- vector("list", length(batches))
    i <- 0L
    for (b in batches) {
      i <- i + 1L
      m <- mat[, b, drop = FALSE]
      # subset network to present targets (shrinks objects)
      net_sub <- net[net$target %in% rownames(m), ]
      # run with low cores to avoid extra overhead
      v <- decoupleR::run_viper(m, net_sub, minsize = 3, eset.filter = FALSE, cores = cores)
      out_list[[i]] <- v
      rm(m, net_sub, v); invisible(gc())
    }
    data.table::rbindlist(out_list, use.names = TRUE, fill = TRUE)
  }

  for (f in files) {
    message("Processing: ", f)
    cell_id <- sub("^Zscore[_-]*", "", tools::file_path_sans_ext(basename(f)))

    dt <- fread(f, sep = "\t", header = TRUE)                 # rid + many numeric cols
    setDT(dt)
    # keep only rids present in gene_conv to avoid huge joins
    dt <- dt[rid %in% gene_conv$rid]
    # join symbols (data.table merge—CONS-light)
    dt <- gene_conv[dt, on = "rid"][, rid := NULL]
    # drop any non-numeric
    num_cols <- names(dt)[vapply(dt, is.numeric, logical(1))]
    if (!length(num_cols)) next

    # collapse by target once (median)
    dt[, HUMAN_SYMBOL := toupper(HUMAN_SYMBOL)]
    dt <- dt[HUMAN_SYMBOL %in% map$target_genesymbol]
    dt <- map[dt, on = .(target_genesymbol = HUMAN_SYMBOL)]
    dt <- dt[!is.na(target)]
    collapsed <- dt[, lapply(.SD, function(x) as.numeric(stats::median(x, na.rm = TRUE))),
                    by = target, .SDcols = num_cols]

    # build matrix
    mat <- as.matrix(collapsed[, ..num_cols])
    rownames(mat) <- collapsed$target
    rm(collapsed, dt); invisible(gc())

    # run viper in batches (e.g., 50 signatures at a time)
    vres <- batch_viper(mat, dorothea_net, batch_size = 1000, cores = 5)

    # light aggregation without huge joins
    # keep only columns we truly need
    setDT(vres)  # columns: statistic, source, condition, score, p_value
    # bring TF symbols via a small lookup
    tf_sym <- unique(dorothea_net[, c("source","source_genesymbol")])
    setDT(tf_sym); setkey(tf_sym, source)
    vres <- tf_sym[vres, on = "source"]

    # Aggregate targets per (source, condition) with a compact pass
    # (if you truly need target lists, compute per-batch earlier instead of full join)
    res_agg <- vres[, .(
      score    = mean(score, na.rm = TRUE),   # or keep as-is if already per-condition
      p_value  = min(p_value, na.rm = TRUE),
      n_targets = NA_integer_                 # omit target listing to save CONS;
                                              # or compute separately if required
    ), by = .(statistic, source, source_genesymbol, condition)]

    saveRDS(res_agg, file = file.path(out_dir, paste0(cell_id, ".rds")))
    rm(vres, res_agg, mat, tf_sym)
    invisible(gc())
  }
  invisible(NULL)
}
