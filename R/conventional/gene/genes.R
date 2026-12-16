#' Read LINCS profile identifiers from a per-cell expression-table header.
#' @keywords internal
get_lincs_colnames <- function(zscore_file) {
  hdr <- data.table::fread(zscore_file, sep = "\t", header = TRUE, nrows = 0, showProgress = FALSE)
  cn  <- colnames(hdr)
  setdiff(cn, c("rid", "gene_id"))
}

#' Extract numeric treatment hours from LINCS profile names.
#' @keywords internal
parse_time_from_colname <- function(x) {
  out <- sub("^.*:", "", x)
  out <- sub("h$", "", out)
  suppressWarnings(as.integer(out))
}

#' Standardize each gene across reference profiles.
#' @keywords internal
zscore_by_gene <- function(M) {
  M  <- as.matrix(M)
  mu <- rowMeans(M, na.rm = TRUE)
  sdg <- matrixStats::rowSds(M, na.rm = TRUE)
  bad <- which(is.na(sdg) | !is.finite(sdg) | sdg == 0)
  if (length(bad)) sdg[bad] <- 1
  sweep(sweep(M, 1, mu, "-"), 1, sdg, "/")
}

#' Build a named gene-score query from one exercise contrast.
#' @keywords internal
build_query_from_df <- function(df_entry,
                                id_universe,
                                landmarks = NULL,
                                zscore_genes = TRUE) {
  stopifnot(all(c("HUMAN_ENSEMBL_ID","rank_signed") %in% colnames(df_entry)))
  df <- df_entry %>%
    dplyr::filter(!is.na(HUMAN_ENSEMBL_ID), nzchar(HUMAN_ENSEMBL_ID)) %>%
    dplyr::distinct(HUMAN_ENSEMBL_ID, .keep_all = TRUE)

  keep <- intersect(df$HUMAN_ENSEMBL_ID, id_universe)
  if (!length(keep)) return(NULL)
  if (!is.null(landmarks)) keep <- intersect(keep, landmarks)
  if (!length(keep)) return(NULL)

  sig <- df$rank_signed[match(keep, df$HUMAN_ENSEMBL_ID)]
  names(sig) <- keep

  if (zscore_genes) {
    mu  <- mean(sig, na.rm = TRUE)
    sdv <- stats::sd(sig,  na.rm = TRUE)
    if (!is.finite(sdv) || sdv == 0) sdv <- 1
    sig <- (sig - mu) / sdv
  }
  sig[is.finite(sig)]
}

#' Read and align LINCS profiles to the selected gene universe.
#' @keywords internal
build_lincs_matrix <- function(zscore_file,
                               columns_to_keep,
                               gene_metadata,
                               id_universe,
                               landmarks = NULL,
                               aggregate = c("median","mean"),
                               zscore_genes = TRUE) {
  aggregate <- match.arg(aggregate)
  stopifnot(length(columns_to_keep) > 0)

  Z <- data.table::fread(
    zscore_file, sep = "\t", header = TRUE,
    select = c("rid", columns_to_keep), showProgress = FALSE
  )
  Z <- data.frame(Z, check.names = FALSE)
  colnames(Z)[colnames(Z) == "rid"] <- "gene_id"

  gm <- gene_metadata[, c("gene_id","ensembl_id")]
  Z  <- dplyr::left_join(gm, Z, by = "gene_id")
  Z$gene_id <- NULL

  keep <- intersect(Z$ensembl_id, id_universe)
  if (!length(keep)) return(NULL)
  if (!is.null(landmarks)) keep <- intersect(keep, landmarks)
  if (!length(keep)) return(NULL)

  Z <- Z[Z$ensembl_id %in% keep, , drop = FALSE]

  val_cols <- setdiff(colnames(Z), "ensembl_id")
  if (!length(val_cols)) return(NULL)
  Z[val_cols] <- lapply(Z[val_cols], function(x) suppressWarnings(as.numeric(x)))

  Z <- Z %>%
    dplyr::group_by(ensembl_id) %>%
    dplyr::summarise(
      across(
        dplyr::all_of(val_cols),
        ~ if (aggregate == "median") median(., na.rm = TRUE) else mean(., na.rm = TRUE)
      ),
      .groups = "drop"
    ) %>%
    as.data.frame(check.names = FALSE)

  rownames(Z) <- Z$ensembl_id
  Z$ensembl_id <- NULL

  if (zscore_genes && ncol(Z) > 1) Z <- zscore_by_gene(Z)
  Z
}

#' Select features using the configured score-mass threshold.
#' @keywords internal
trim_by_mass <- function(w, mass_keep = 0.90, min_genes = 25L, max_genes = Inf) {
  if (is.null(w)) return(w)
  w[!is.finite(w)] <- 0
  w[is.na(w)] <- 0
  tot <- sum(w)
  if (!is.finite(tot) || tot <= 0) return(w * 0)
  ord <- order(w, decreasing = TRUE)
  cs  <- cumsum(w[ord])
  k0  <- which(cs >= mass_keep * tot)[1]
  if (is.na(k0)) k0 <- length(w)
  k   <- min(max(k0, min_genes), length(w), max_genes)
  keep_idx <- ord[seq_len(k)]
  out <- w * 0
  out[keep_idx] <- w[keep_idx]
  out
}

#' Count genes retained by the configured score-mass threshold.
#' @keywords internal
count_kept_genes <- function(score_vec, p = 1, mass_keep = 0.90,
                             min_genes = 25L, max_genes = Inf) {
  w_up   <- pmax(score_vec,  0)^p
  w_down <- pmax(-score_vec, 0)^p
  w_up_k   <- trim_by_mass(w_up,   mass_keep, min_genes, max_genes)
  w_down_k <- trim_by_mass(w_down, mass_keep, min_genes, max_genes)
  as.integer(sum(w_up_k > 0) + sum(w_down_k > 0))
}

#' Calculate the weighted running-sum enrichment score.
#' @keywords internal
es_weighted <- function(ranked_genes, gene_weights, rank_tau = NULL) {
  ranked_genes <- as.character(ranked_genes)
  w <- gene_weights[ranked_genes]
  in_set <- !is.na(w) & (w > 0)
  N  <- length(ranked_genes)
  Nh <- sum(in_set)
  if (Nh == 0L || Nh == N) return(0)

  w_hit <- numeric(N)
  w_hit[in_set] <- w[in_set] / sum(w[in_set])
  miss_w <- 1 / (N - Nh)

  if (!is.null(rank_tau) && is.finite(rank_tau) && rank_tau > 0) {
    decay <- exp(- (seq_len(N) - 1) / rank_tau)
    decay <- decay / mean(decay)
    step  <- ifelse(in_set,  w_hit, -miss_w) * decay
  } else {
    step  <- ifelse(in_set,  w_hit, -miss_w)
  }

  rs <- cumsum(step)
  pos <- max(rs); neg <- min(rs)
  if (abs(pos) >= abs(neg)) pos else neg
}

#' Calculate one direction of weighted signed connectivity.
#' @keywords internal
wtcs_one_direction_soft <- function(score_A, score_B,
                                    p = 1,
                                    mass_keep = 0.90,
                                    min_genes = 25L,
                                    max_genes = Inf,
                                    rank_tau  = NULL) {
  rB <- names(sort(score_B, decreasing = TRUE))
  w_up   <- pmax(score_A,  0)^p
  w_down <- pmax(-score_A, 0)^p
  w_up   <- trim_by_mass(w_up,   mass_keep, min_genes, max_genes)
  w_down <- trim_by_mass(w_down, mass_keep, min_genes, max_genes)
  ES_up   <- es_weighted(rB,      w_up,   rank_tau = rank_tau)
  ES_down <- es_weighted(rev(rB), w_down, rank_tau = rank_tau)
  (ES_up + ES_down) / 2
}

#' Calculate signed connectivity between aligned query and reference gene scores.
#' @keywords internal
tau_connectivity_soft <- function(score_A, score_B,
                                  p = 1,
                                  mass_keep = 0.90,
                                  min_genes = 25L,
                                  max_genes = Inf,
                                  rank_tau  = NULL) {
  common <- intersect(names(score_A), names(score_B))
  if (length(common) < 10) return(NA_real_)
  sA <- scale(score_A[common])[,1]; names(sA) <- common
  sB <- scale(score_B[common])[,1]; names(sB) <- common
  mean(c(
    wtcs_one_direction_soft(sA, sB, p, mass_keep, min_genes, max_genes, rank_tau),
    wtcs_one_direction_soft(sB, sA, p, mass_keep, min_genes, max_genes, rank_tau)
  ))
}

#' Score a query against reference profiles at one parameter setting.
#' @keywords internal
tau_against_matrix_soft_onep <- function(sigA, lincs_M,
                                         p = 1,
                                         mass_keep = 0.90,
                                         min_genes = 25L,
                                         max_genes = Inf,
                                         rank_tau  = NULL) {
  n_keep_A <- count_kept_genes(sigA, p, mass_keep, min_genes, max_genes)

  tau_vals <- numeric(ncol(lincs_M))
  n_keep_B <- integer(ncol(lincs_M))

  for (j in seq_len(ncol(lincs_M))) {
    sB <- lincs_M[, j]; names(sB) <- rownames(lincs_M)
    tau_vals[j] <- tau_connectivity_soft(sigA, sB, p, mass_keep, min_genes, max_genes, rank_tau)
    n_keep_B[j] <- count_kept_genes(sB, p, mass_keep, min_genes, max_genes)
  }

  data.frame(
    Column_name     = colnames(lincs_M),
    tau             = tau_vals,
    p               = p,
    n_keep_query    = n_keep_A,
    n_keep_lincs    = n_keep_B,
    stringsAsFactors = FALSE
  )
}

#' Score a query against reference profiles across the parameter grid.
#' @keywords internal
tau_against_matrix_soft_grid <- function(sigA, lincs_M,
                                         p_grid = c(0.5, 1, 2, 3, 4, 5),
                                         mass_keep = 0.90,
                                         min_genes = 25L,
                                         max_genes = Inf,
                                         rank_tau  = NULL) {
  out <- lapply(p_grid, function(pp) {
    tau_against_matrix_soft_onep(sigA, lincs_M, p = pp,
                                 mass_keep = mass_keep,
                                 min_genes = min_genes,
                                 max_genes = max_genes,
                                 rank_tau  = rank_tau)
  })
  dplyr::bind_rows(out)
}

#' Split exercise response tables into named gene-score queries.
#' @keywords internal
build_motrpac_queries <- function(tissue_df,
                                  id_universe,
                                  landmarks = NULL,
                                  zscore_genes = TRUE) {
  stopifnot(all(c("HUMAN_ENSEMBL_ID","comparison_group","sex","rank_signed") %in% names(tissue_df)))
  tissue_df <- tissue_df %>%
    dplyr::filter(is.finite(rank_signed), !is.na(HUMAN_ENSEMBL_ID), nzchar(HUMAN_ENSEMBL_ID))

  splits <- split(tissue_df, paste(tissue_df$comparison_group, tissue_df$sex, sep = "||"))

  qs <- lapply(names(splits), function(k) {
    qv <- build_query_from_df(splits[[k]][, c("HUMAN_ENSEMBL_ID","rank_signed")],
                              id_universe = id_universe,
                              landmarks   = landmarks,
                              zscore_genes = zscore_genes)
    if (is.null(qv)) return(NULL)
    qv
  })
  names(qs) <- names(splits)
  Filter(Negate(is.null), qs)
}

#' Run gene connectivity between exercise contrasts and LINCS profiles.
#' @keywords internal
run_tau_pipeline_soft_motrpac <- function(mapping_df,
                                          motrpac_signatures,
                                          gene_metadata,
                                          all_ids,
                                          zscore_dir_lincs = "../00.Data/02.LINCS/07.Zscore",
                                          landmarks        = NULL,
                                          lincs_time_filter = NULL,     # optional integer hours to keep in LINCS columns (if encoded in names)
                                          aggregate        = c("median","mean"),
                                          lincs_gene_z     = TRUE,
                                          query_gene_z     = TRUE,
                                          p_grid           = c(0.5, 1, 1.5, 2, 3, 4, 5),
                                          mass_keep        = 0.25,
                                          min_genes        = 25L,
                                          max_genes        = Inf,
                                          rank_tau         = NULL,
                                          n_cores          = 4,
                                          seed             = 1,
                                          lincs_col_filter = NULL       # optional regex to limit LINCS columns
) {
  aggregate <- match.arg(aggregate)
  set.seed(seed)

  # --- Pre-validate mapping and available tissues ---
  stopifnot(all(c("Cell_line","Tissue") %in% names(mapping_df)))
  tissues_avail <- intersect(unique(mapping_df$Tissue), names(motrpac_signatures))
  mapping_df <- mapping_df %>% dplyr::filter(Tissue %in% tissues_avail)
  if (!nrow(mapping_df)) {
    warning("No valid (Cell_line, Tissue) pairs after intersecting with motrpac_signatures names.")
    return(data.frame())
  }

  # --- Build job list (per Cell_line × Tissue) ---
  jobs <- mapping_df %>%
    dplyr::distinct(Cell_line, Tissue) %>%
    dplyr::mutate(zfile = file.path(zscore_dir_lincs, paste0("Zscore_", Cell_line, ".tsv"))) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(exists = file.exists(zfile)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(exists) %>%
    dplyr::select(-exists)

  if (!nrow(jobs)) {
    warning("No LINCS Z-score files found for the mapping.")
    return(data.frame())
  }


  # --- Run per job ---
  res_list <- future.apply::future_lapply(seq_len(nrow(jobs)), function(i) {
    cell_line <- jobs$Cell_line[i]
    tissue    <- jobs$Tissue[i]
    zfile     <- jobs$zfile[i]

    # Build LINCS col universe for this cell line (allow filters)
    all_cols <- get_lincs_colnames(zfile)
    if (!length(all_cols)) return(NULL)

    if (!is.null(lincs_time_filter)) {
      t_all <- parse_time_from_colname(all_cols)
      all_cols <- all_cols[which(t_all == lincs_time_filter)]
    }
    if (!is.null(lincs_col_filter)) {
      all_cols <- grep(lincs_col_filter, all_cols, value = TRUE)
    }
    if (!length(all_cols)) return(NULL)

    # Build LINCS matrix once per cell line (for selected columns)
    M_lincs <- build_lincs_matrix(
      zscore_file     = zfile,
      columns_to_keep = all_cols,
      gene_metadata   = gene_metadata,
      id_universe     = all_ids,
      landmarks       = landmarks,
      aggregate       = aggregate,
      zscore_genes    = lincs_gene_z
    )
    if (is.null(M_lincs) || ncol(M_lincs) == 0) return(NULL)

    # Build MoTrPAC queries for this tissue (split by comparison_group × sex)
    tissue_df <- motrpac_signatures[[tissue]]
    qlist <- build_motrpac_queries(tissue_df,
                                   id_universe = all_ids,
                                   landmarks   = landmarks,
                                   zscore_genes = query_gene_z)
    if (!length(qlist)) return(NULL)

    # For each query, compute τ against the same LINCS matrix (grid over p)
    out_each <- lapply(names(qlist), function(qname) {
      sigA <- qlist[[qname]]
      qu <- strsplit(qname, "\\|\\|")[[1]]
      comparison_group <- qu[1]; sex <- qu[2]

      tau_df <- tau_against_matrix_soft_grid(
        sigA, M_lincs,
        p_grid    = p_grid,
        mass_keep = mass_keep,
        min_genes = min_genes,
        max_genes = max_genes,
        rank_tau  = rank_tau
      )
      tau_df$Cell_line        <- cell_line
      tau_df$Tissue           <- tissue
      tau_df$comparison_group <- comparison_group
      tau_df$sex              <- sex
      tau_df
    })
    dplyr::bind_rows(out_each)
  }, future.seed = TRUE)

  res_list <- Filter(Negate(is.null), res_list)
  if (!length(res_list)) {
    warning("No results produced (check overlaps/filters).")
    return(data.frame())
  }

  # Final tidy table
  out <- dplyr::bind_rows(res_list) %>%
    dplyr::select(Cell_line, Tissue, comparison_group, sex,
                  Column_name, p, tau, n_keep_query, n_keep_lincs) %>%
    dplyr::arrange(Cell_line, Tissue, comparison_group, sex, desc(tau))

  out
}

