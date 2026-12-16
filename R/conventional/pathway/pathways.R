#' Normalize pathway identifier, enrichment-score and significance column names.
#' @keywords internal
.standardize_gsea_df <- function(df) {
  stopifnot(is.data.frame(df))
  nm <- names(df)

  id_candidates   <- c("ID","ID_term","term","pathway","pathway_id","gs_id","term_id","Description","term.name")
  nes_candidates  <- c("NES","nes","NormalizedEnrichmentScore","normalized_enrichment_score","score","NES_combined")
  padj_candidates <- c("padj","adj.P.Val","qval","q_value","FDR","padjust","p.adjust","qvalue")

  term_col <- id_candidates[id_candidates %in% nm][1]
  nes_col  <- nes_candidates[nes_candidates %in% nm][1]
  padj_col <- padj_candidates[padj_candidates %in% nm][1]

  if (is.na(term_col) || is.na(nes_col)) {
    stop("Cannot find required columns. Have: ", paste(nm, collapse=", "))
  }

  # Prepare vectors
  term_id <- as.character(df[[term_col]])
  NES     <- suppressWarnings(as.numeric(df[[nes_col]]))
  padj    <- if (!is.na(padj_col)) {
    suppressWarnings(as.numeric(df[[padj_col]]))
  } else {
    rep(NA_real_, nrow(df))
  }

  # Build a real data.frame (not a list), then filter
  out <- data.frame(
    term_id = term_id,
    NES     = NES,
    padj    = padj,
    stringsAsFactors = FALSE
  )

  out <- out[is.finite(out$NES) & !is.na(out$term_id) & nzchar(out$term_id), , drop = FALSE]

  # De-duplicate if needed: keep the strongest |NES|
  if (nrow(out)) {
    ord <- order(out$term_id, -abs(out$NES))
    out <- out[ord, , drop=FALSE]
    out <- out[!duplicated(out$term_id), , drop=FALSE]
    rownames(out) <- NULL
  }

  out
}

#' Convert an enrichment table to a named pathway-score vector.
#' @keywords internal
.build_term_vector <- function(gsea_df,
                               universe        = NULL,
                               score           = c("NES","NES_logp"),
                               zscore_terms    = TRUE,
                               eps             = 1e-300) {
  score <- match.arg(score)
  df <- .standardize_gsea_df(gsea_df)

  if (!is.null(universe)) {
    keep <- intersect(df$term_id, universe)
    if (!length(keep)) return(NULL)
    df <- df[keep, , drop = FALSE]
  }
  if (nrow(df) == 0) return(NULL)

  if (score == "NES_logp") {
    lp <- ifelse(is.finite(df$padj), -log10(pmax(df$padj, eps)), 0)
    vec <- df$NES * lp
  } else {
    vec <- df$NES
  }
  names(vec) <- df$term_id

  if (zscore_terms && length(vec) > 1) {
    mu <- mean(vec, na.rm = TRUE); sdv <- stats::sd(vec, na.rm = TRUE)
    if (!is.finite(sdv) || sdv == 0) sdv <- 1
    vec <- (vec - mu) / sdv
  }
  vec[is.finite(vec)]
}

#' Select features using the configured score-mass threshold.
#' @keywords internal
trim_by_mass <- function(w, mass_keep = 0.90, min_items = 10L, max_items = Inf) {
  if (is.null(w)) return(w)
  w[!is.finite(w)] <- 0; w[is.na(w)] <- 0
  tot <- sum(w)
  if (!is.finite(tot) || tot <= 0) return(w * 0)

  ord <- order(w, decreasing = TRUE)
  cs  <- cumsum(w[ord])
  k0  <- which(cs >= mass_keep * tot)[1]
  if (is.na(k0)) k0 <- length(w)
  k   <- min(max(k0, min_items), length(w), max_items)

  keep_idx <- ord[seq_len(k)]
  out <- w * 0
  out[keep_idx] <- w[keep_idx]
  out
}

#' Count terms retained by the configured score-mass threshold.
#' @keywords internal
count_kept_items <- function(score_vec, p = 1, mass_keep = 0.90,
                             min_items = 10L, max_items = Inf) {
  w_up   <- pmax(score_vec,  0)^p
  w_down <- pmax(-score_vec, 0)^p
  w_up_k   <- trim_by_mass(w_up,   mass_keep, min_items, max_items)
  w_down_k <- trim_by_mass(w_down, mass_keep, min_items, max_items)
  as.integer(sum(w_up_k > 0) + sum(w_down_k > 0))
}

#' Calculate the weighted running-sum enrichment score.
#' @keywords internal
es_weighted <- function(ranked_ids, id_weights, rank_tau = NULL) {
  ranked_ids <- as.character(ranked_ids)
  w <- id_weights[ranked_ids]
  in_set <- !is.na(w) & (w > 0)
  N  <- length(ranked_ids)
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

#' Calculate directional weighted connectivity while retaining signed responses.
#' @keywords internal
wtcs_one_direction_both <- function(score_A, score_B,
                                    p = 1,
                                    mass_keep = 0.90,
                                    min_items = 10L,
                                    max_items = Inf,
                                    rank_tau  = NULL) {
  # Rank B descending once
  rB <- names(sort(score_B, decreasing = TRUE))

  # Build up/down sets from A
  w_up   <- pmax(score_A,  0)^p
  w_down <- pmax(-score_A, 0)^p

  # Trim by mass
  w_up   <- trim_by_mass(w_up,   mass_keep, min_items, max_items)
  w_down <- trim_by_mass(w_down, mass_keep, min_items, max_items)

  # Concordant (mimetic): up(A) at TOP(B), down(A) at BOTTOM(B)
  ES_up_top      <- es_weighted(rB,      w_up,   rank_tau = rank_tau)     # + if up genes are early
  ES_down_bottom <- es_weighted(rev(rB), w_down, rank_tau = rank_tau)     # + if down genes are late
  wtcs_same <- (ES_up_top + ES_down_bottom) / 2

  # Opposite (reversal): up(A) at BOTTOM(B), down(A) at TOP(B)
  ES_up_bottom   <- es_weighted(rev(rB), w_up,   rank_tau = rank_tau)     # + if up genes are late
  ES_down_top    <- es_weighted(rB,      w_down, rank_tau = rank_tau)     # + if down genes are early
  wtcs_opp <- (ES_up_bottom + ES_down_top) / 2

  c(same = wtcs_same, opposite = wtcs_opp)
}

#' Calculate signed enrichment connectivity between pathway-score vectors.
#' @keywords internal
tau_connectivity_terms_both <- function(score_A, score_B,
                                        p = 1,
                                        mass_keep = 0.90,
                                        min_items = 10L,
                                        max_items = Inf,
                                        rank_tau  = NULL) {
  common <- intersect(names(score_A), names(score_B))
  if (length(common) < 5) return(c(tau_same = NA_real_, tau_opposite = NA_real_))

  sA <- scale(score_A[common])[,1]; names(sA) <- common
  sB <- scale(score_B[common])[,1]; names(sB) <- common

  d1 <- wtcs_one_direction_both(sA, sB, p, mass_keep, min_items, max_items, rank_tau)
  d2 <- wtcs_one_direction_both(sB, sA, p, mass_keep, min_items, max_items, rank_tau)

  # tau_same ∈ [-1, +1], positive = mimetic
  tau_same <- mean(c(d1["same"], d2["same"]))

  # tau_opposite ∈ [-1, +1], negative = reversal (we return NEGATIVE on purpose)
  tau_opp_mag <- mean(c(d1["opposite"], d2["opposite"]))
  tau_opposite <- -tau_opp_mag

  c(tau_same = tau_same, tau_opposite = tau_opposite)
}

#' Score pathway queries against references at one parameter setting.
#' @keywords internal
tau_against_term_matrix_soft_onep <- function(sigA, lincs_term_M,
                                              p = 1,
                                              mass_keep = 0.90,
                                              min_items = 10L,
                                              max_items = Inf,
                                              rank_tau  = NULL) {
  n_keep_A <- count_kept_items(sigA, p, mass_keep, min_items, max_items)

  tau_same_vals <- numeric(ncol(lincs_term_M))
  tau_opp_vals  <- numeric(ncol(lincs_term_M))
  n_keep_B      <- integer(ncol(lincs_term_M))

  for (j in seq_len(ncol(lincs_term_M))) {
    sB <- lincs_term_M[, j]; names(sB) <- rownames(lincs_term_M)
    taus <- tau_connectivity_terms_both(sigA, sB, p, mass_keep, min_items, max_items, rank_tau)
    tau_same_vals[j] <- taus["tau_same"]
    tau_opp_vals[j]  <- taus["tau_opposite"]
    n_keep_B[j]      <- count_kept_items(sB, p, mass_keep, min_items, max_items)
  }

  data.frame(
    Column_name    = colnames(lincs_term_M),
    tau_same       = tau_same_vals,      # +1 best mimetic
    tau_opposite   = tau_opp_vals,       # −1 best reversal
    p              = p,
    mass_keep      = mass_keep,
    n_keep_query   = n_keep_A,
    n_keep_target  = n_keep_B,
    stringsAsFactors = FALSE
  )
}

#' Score pathway queries across the signed-connectivity parameter grid.
#' @keywords internal
tau_against_term_matrix_soft_grid <- function(sigA, lincs_term_M,
                                              p_grid           = c(0.5, 1.0, 1.25, 1.5, 2.0),
                                              mass_keep_grid   = c(0.25, 0.50, 0.75, 0.90),
                                              min_items        = 10L,
                                              max_items        = Inf,
                                              rank_tau         = NULL) {
  out <- vector("list", length(p_grid) * length(mass_keep_grid))
  k <- 1L
  for (pp in p_grid) {
    for (mk in mass_keep_grid) {
      out[[k]] <- tau_against_term_matrix_soft_onep(
        sigA, lincs_term_M,
        p = pp, mass_keep = mk,
        min_items = min_items, max_items = max_items,
        rank_tau = rank_tau
      )
      k <- k + 1L
    }
  }
  dplyr::bind_rows(out)
}

#' Align per-profile LINCS pathway responses into a reference matrix.
#' @keywords internal
build_lincs_term_matrix <- function(LINCS_list,
                                    columns_to_keep = names(LINCS_list),
                                    universe_terms = NULL,
                                    score = c("NES","NES_logp"),
                                    zscore_terms = TRUE) {
  score <- match.arg(score)
  cols <- intersect(columns_to_keep, names(LINCS_list))
  if (!length(cols)) return(NULL)

  vecs <- lapply(cols, function(k) .build_term_vector(LINCS_list[[k]],
                                                      universe = universe_terms,
                                                      score = score,
                                                      zscore_terms = zscore_terms))
  names(vecs) <- cols
  vecs <- vecs[!vapply(vecs, is.null, logical(1))]
  if (!length(vecs)) return(NULL)

  all_terms <- unique(unlist(lapply(vecs, names), use.names = FALSE))
  if (!is.null(universe_terms)) all_terms <- intersect(all_terms, universe_terms)
  if (!length(all_terms)) return(NULL)

  M <- matrix(NA_real_, nrow = length(all_terms), ncol = length(vecs),
              dimnames = list(all_terms, names(vecs)))
  for (j in seq_along(vecs)) {
    v <- vecs[[j]]
    M[names(v), j] <- v
  }

  if (zscore_terms && ncol(M) > 1) {
    mu  <- rowMeans(M, na.rm = TRUE)
    sdg <- matrixStats::rowSds(M, na.rm = TRUE)
    sdg[!is.finite(sdg) | sdg == 0] <- 1
    M <- sweep(sweep(M, 1, mu, "-"), 1, sdg, "/")
  }
  M
}

#' Prepare pathway-score queries for the available exercise contrasts.
#' @keywords internal
build_motrpac_term_signatures <- function(motrpac_tissue_obj,
                                          universe_terms = NULL,
                                          score = c("NES","NES_logp"),
                                          zscore_terms = TRUE) {
  score <- match.arg(score)

  .time_sex_split <- function(df) {
    stopifnot(is.data.frame(df))
    nm <- names(df)
    # timepoint column
    tp_col <- if ("comparison_group" %in% nm) "comparison_group" else NULL
    if (is.null(tp_col)) stop("MoTrPAC df must contain a 'comparison_group' column.")
    # ensure sex exists
    if (!"sex" %in% nm) df$sex <- "both"
    df$sex <- tolower(as.character(df$sex))
    split(df, paste0(df[[tp_col]], "|", df$sex))
  }

  out <- list()

  if (is.list(motrpac_tissue_obj) && !is.data.frame(motrpac_tissue_obj)) {
    # Case A: named list of timepoints -> data.frame
    for (tp in names(motrpac_tissue_obj)) {
      d <- motrpac_tissue_obj[[tp]]
      if (!is.data.frame(d)) next
      if (!"sex" %in% names(d)) d$sex <- "both"
      d$sex <- tolower(as.character(d$sex))
      by_sex <- split(d, d$sex)
      for (sx in names(by_sex)) {
        key <- paste0(tp, "|", sx)
        v <- .build_term_vector(by_sex[[sx]], universe = universe_terms,
                                score = score, zscore_terms = zscore_terms)
        if (!is.null(v) && length(v) >= 5) out[[key]] <- v
      }
    }
  } else if (is.data.frame(motrpac_tissue_obj)) {
    # Case B: single data.frame containing comparison_group (+/- sex)
    pieces <- .time_sex_split(motrpac_tissue_obj)
    for (k in names(pieces)) {
      v <- .build_term_vector(pieces[[k]], universe = universe_terms,
                              score = score, zscore_terms = zscore_terms)
      if (!is.null(v) && length(v) >= 5) out[[k]] <- v
    }
  } else {
    stop("Unexpected MoTrPAC tissue object format.")
  }

  out
}

#' Load and cache saved LINCS enrichment results for one cell model.
#' @keywords internal
load_lincs_gsea_for_cellline <- (function() {
  cache <- new.env(parent = emptyenv())
  function(cell_line, lincs_folder) {
    key <- paste0(normalizePath(lincs_folder, mustWork = FALSE), "||", cell_line)
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))
    file <- file.path(lincs_folder, paste0(cell_line, ".RDS"))
    if (!file.exists(file)) {
      warning("LINCS GSEA file missing for cell line: ", cell_line, " at ", file)
      assign(key, NULL, envir = cache); return(NULL)
    }
    obj <- readRDS(file)
    if (!is.list(obj) || is.null(names(obj))) {
      warning("LINCS rds for ", cell_line, " is not a named list; got: ", class(obj)[1])
      assign(key, NULL, envir = cache); return(NULL)
    }
    assign(key, obj, envir = cache)
    obj
  }
})()

#' Load and cache saved exercise enrichment results for one tissue.
#' @keywords internal
load_motrpac_gsea_for_tissue <- (function() {
  cache <- new.env(parent = emptyenv())
  function(tissue, motrpac_folder) {
    key <- paste0(normalizePath(motrpac_folder, mustWork = FALSE), "||", tissue)
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))
    file <- file.path(motrpac_folder, paste0(tissue, ".rds"))
    if (!file.exists(file)) {
      warning("MoTrPAC GSEA file missing for tissue: ", tissue, " at ", file)
      assign(key, NULL, envir = cache); return(NULL)
    }
    obj <- readRDS(file)
    assign(key, obj, envir = cache)
    obj
  }
})()

#' Run signed pathway connectivity between exercise and LINCS responses.
#' @keywords internal
run_gsea_tau_pipeline_soft_motrpac <- function(mapping_df,
                                               motrpac_folder,
                                               lincs_folder,
                                               universe_terms   = NULL,
                                               score_type       = c("NES","NES_logp"),
                                               zscore_terms     = TRUE,
                                               p_grid           = c(2),
                                               mass_keep_grid   = c(0.25),
                                               min_items        = 10L,
                                               max_items        = Inf,
                                               rank_tau         = NULL,
                                               lincs_col_filter = NULL,   # e.g. "CPC0(12|14|15)_PHH_24H"
                                               seed             = 1) {
  score_type <- match.arg(score_type)
  set.seed(seed)

  # Pre-build job list: each job = list(cell_line, tissue, tp, sex, sigA_vector)
  jobs <- list()

  for (cell_line in unique(mapping_df$Cell_line)) {
    # Load LINCS list once to know available columns and optionally filter now
    lincs_obj <- load_lincs_gsea_for_cellline(cell_line, lincs_folder)
    if (is.null(lincs_obj)) next

    lincs_cols <- names(lincs_obj)
    if (!is.null(lincs_col_filter) && nzchar(lincs_col_filter)) {
      lincs_cols <- lincs_cols[stringr::str_detect(lincs_cols, lincs_col_filter)]
    }
    if (!length(lincs_cols)) next

    # For each tissue mapped to this cell line, load MoTrPAC tissue and build queries (tp|sex)
    mapping_cell <- mapping_df %>% dplyr::filter(Cell_line == cell_line) %>% dplyr::distinct(Tissue)
    for (tissue in mapping_cell$Tissue) {
      motrpac_obj <- load_motrpac_gsea_for_tissue(tissue, motrpac_folder)
      if (is.null(motrpac_obj)) next
      queries <- build_motrpac_term_signatures(motrpac_obj,
                                               universe_terms = universe_terms,
                                               score = score_type,
                                               zscore_terms = zscore_terms)
      if (!length(queries)) next

      # Build the LINCS term matrix once per (cell_line) (after filtering), to save time
      # (We defer building to inside jobs to avoid copying giant matrices across processes;
      #  instead, we pass the column subset and rebuild per worker using cached rds.)
      for (qs in names(queries)) {
        sp <- strsplit(qs, "\\|")[[1]]
        tp  <- sp[1]
        sex <- ifelse(length(sp) >= 2, sp[2], "both")
        jobs[[length(jobs) + 1L]] <- list(
          cell_line = cell_line,
          tissue    = tissue,
          timepoint = tp,
          sex       = sex,
          sigA      = queries[[qs]],
          lincs_cols = lincs_cols
        )
      }
    }
  }

  if (!length(jobs)) {
    warning("No jobs created (check mapping_df and input folders).")
    return(data.frame())
  }

  # Run in parallel
  res_list <- future_lapply(jobs, function(J) {
    # Re-load cached LINCS list inside worker (cheap due to cache)
    lincs_obj <- load_lincs_gsea_for_cellline(J$cell_line, lincs_folder)
    if (is.null(lincs_obj)) return(NULL)

    # Build LINCS term matrix for the selected columns
    M <- build_lincs_term_matrix(
      LINCS_list      = lincs_obj,
      columns_to_keep = J$lincs_cols,
      universe_terms  = universe_terms,
      score           = score_type,
      zscore_terms    = zscore_terms
    )
    if (is.null(M) || ncol(M) == 0) return(NULL)

    tau_df <- tau_against_term_matrix_soft_grid(
      sigA            = J$sigA,
      lincs_term_M    = M,
      p_grid          = p_grid,
      mass_keep_grid  = mass_keep_grid,
      min_items       = min_items,
      max_items       = max_items,
      rank_tau        = rank_tau
    )
    if (is.null(tau_df) || nrow(tau_df) == 0) return(NULL)

    tau_df$Tissue           <- J$tissue
    tau_df$Cell_line        <- J$cell_line
    tau_df$comparison_group <- J$timepoint
    tau_df$sex              <- J$sex

    # ---- SAFE COLUMN SELECTION (works with old 'tau' or new 'tau_same'+'tau_opposite') ----
    base_cols <- c("Tissue","Cell_line","comparison_group","sex","Column_name")
    tau_cols  <- if (any(c("tau_same","tau_opposite") %in% names(tau_df))) {
      c("tau_same","tau_opposite")
    } else {
      "tau"
    }
    tail_cols <- c("p","mass_keep","n_keep_query","n_keep_target")

    sel <- c(base_cols, tau_cols, tail_cols)
    sel <- sel[sel %in% names(tau_df)]  # drop any that aren't present
    tau_df <- tau_df[, sel, drop = FALSE]

  })

  out <- dplyr::bind_rows(res_list)
  if (nrow(out)) {
    tau_cols  <- intersect(c("tau_same","tau_opposite","tau"), names(out))
    order_cols <- c("Tissue","Cell_line","comparison_group","sex",
                    "Column_name", tau_cols, "p","mass_keep","n_keep_query","n_keep_target")
    keep <- intersect(order_cols, names(out))
    out <- out[, c(keep, setdiff(names(out), keep)), drop = FALSE]
  }
  out
}

