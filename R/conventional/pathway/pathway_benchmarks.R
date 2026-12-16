#' Normalize pathway identifier, enrichment-score and significance column names.
#' @keywords internal
.standardize_gsea_df <- function(df) {
  stopifnot(is.data.frame(df))
  nm <- names(df)

  id_candidates  <- c("ID","ID_term","term","pathway","pathway_id","gs_id","term_id","Description","term.name")
  nes_candidates <- c("NES","nes","NormalizedEnrichmentScore","normalized_enrichment_score")
  padj_candidates<- c("padj","adj.P.Val","qvalues","qvalue","q.val","FDR","fdr")
  p_candidates   <- c("p.adjust","pval","p.value","pvalue","PValue","P.Value","p")

  id_col  <- id_candidates[id_candidates %in% nm][1]
  nes_col <- nes_candidates[nes_candidates %in% nm][1]
  padj_col<- padj_candidates[padj_candidates %in% nm][1]
  if (is.na(padj_col)) padj_col <- p_candidates[p_candidates %in% nm][1]

  if (is.na(id_col))  stop("GSEA table missing an ID/term column.")
  if (is.na(nes_col)) stop("GSEA table missing an NES column.")

  out <- df[, c(id_col, nes_col), drop = FALSE]
  names(out) <- c("term_id", "NES")
  out$padj <- if (!is.na(padj_col)) suppressWarnings(as.numeric(df[[padj_col]])) else NA_real_
  out$NES  <- suppressWarnings(as.numeric(out$NES))

  out <- out[is.finite(out$NES) & !is.na(out$term_id) & nzchar(out$term_id), , drop = FALSE]
  out <- out[!duplicated(out$term_id), , drop = FALSE]
  rownames(out) <- out$term_id
  out
}

#' Convert an enrichment table to a named pathway-score vector.
#' @keywords internal
.build_term_vector <- function(gsea_df,
                               universe        = NULL,
                               score           = c("NES","NES_logp"),
                               zscore_terms    = FALSE,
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

#' Retain terms carrying the requested fraction of absolute score mass.
#' @keywords internal
trim_by_abs_mass <- function(v, mass_keep = 0.90, min_items = 10L, max_items = Inf) {
  if (is.null(v)) return(v)
  v[!is.finite(v)] <- 0; v[is.na(v)] <- 0
  w <- abs(v); tot <- sum(w)
  if (!is.finite(tot) || tot <= 0) return(v * 0)

  ord <- order(w, decreasing = TRUE)
  cs  <- cumsum(w[ord])
  k0  <- which(cs >= mass_keep * tot)[1]; if (is.na(k0)) k0 <- length(v)
  k   <- min(max(k0, min_items), length(v), max_items)

  keep <- ord[seq_len(k)]
  out <- v * 0
  out[keep] <- v[keep]
  out
}

#' Count terms retained by an absolute score-mass threshold.
#' @keywords internal
count_kept_abs <- function(v, mass_keep = 0.90, min_items = 10L, max_items = Inf) {
  vv <- trim_by_abs_mass(v, mass_keep, min_items, max_items)
  sum(vv != 0, na.rm = TRUE)
}

#' Compute inverse-frequency weights for terms in the reference collection.
#' @keywords internal
compute_idf_weights <- function(M, thr = 0) {
  N  <- ncol(M)
  df <- rowSums(abs(M) > thr, na.rm = TRUE)
  w  <- log1p(N / pmax(1, df))
  names(w) <- rownames(M)
  w
}

#' Calculate cosine similarity between aligned term-score vectors.
#' @keywords internal
cosine_terms <- function(a, b, w = NULL) {
  common <- intersect(names(a), names(b))
  if (length(common) < 5) return(NA_real_)
  x <- a[common]; y <- b[common]
  if (!is.null(w)) {
    ww <- w[common]
    x <- x * ww; y <- y * ww
  }
  num <- sum(x * y, na.rm = TRUE)
  den <- sqrt(sum(x^2, na.rm = TRUE)) * sqrt(sum(y^2, na.rm = TRUE))
  if (!is.finite(num) || !is.finite(den) || den == 0) return(NA_real_)
  num / den
}

#' Compare signed pathway responses using cosine similarity.
#' @keywords internal
tau_connectivity_terms_cosine <- function(score_A, score_B,
                                          mass_keep = 0.90,
                                          min_items = 10L,
                                          max_items = Inf,
                                          weights = NULL) {
  a <- trim_by_abs_mass(score_A, mass_keep, min_items, max_items)
  b <- trim_by_abs_mass(score_B, mass_keep, min_items, max_items)
  cosine_terms(a, b, w = weights)   # +1 mimic, −1 reverse
}

#' Score a query against the pathway reference matrix.
#' @keywords internal
tau_against_term_matrix_cosine <- function(sigA, lincs_term_M,
                                           mass_keep = 0.90,
                                           min_items = 10L,
                                           max_items = Inf,
                                           idf_thr   = 0) {
  # precompute IDF on the reference matrix
  idf_w <- compute_idf_weights(lincs_term_M, thr = idf_thr)

  n_keep_A <- count_kept_abs(sigA, mass_keep, min_items, max_items)
  tau_vals <- numeric(ncol(lincs_term_M))
  n_keep_B <- integer(ncol(lincs_term_M))

  for (j in seq_len(ncol(lincs_term_M))) {
    sB <- lincs_term_M[, j]; names(sB) <- rownames(lincs_term_M)
    tau_vals[j] <- tau_connectivity_terms_cosine(sigA, sB,
                                                 mass_keep, min_items, max_items,
                                                 weights = idf_w)
    n_keep_B[j] <- count_kept_abs(sB, mass_keep, min_items, max_items)
  }

  data.frame(
    Column_name   = colnames(lincs_term_M),
    tau           = tau_vals,            # +1 mimic, −1 reverse
    mass_keep     = mass_keep,
    n_keep_query  = n_keep_A,
    n_keep_target = n_keep_B,
    p             = NA_real_,            # keep column for compatibility
    stringsAsFactors = FALSE
  )
}

#' Score pathway queries across the configured parameter grid.
#' @keywords internal
tau_against_term_matrix_cosine_grid <- function(sigA, lincs_term_M,
                                                mass_keep_grid = c(0.25, 0.50, 0.75, 0.90),
                                                min_items = 10L, max_items = Inf,
                                                idf_thr = 0) {
  out <- lapply(mass_keep_grid, function(mk)
    tau_against_term_matrix_cosine(sigA, lincs_term_M,
                                   mass_keep = mk,
                                   min_items = min_items,
                                   max_items = max_items,
                                   idf_thr   = idf_thr)
  )
  dplyr::bind_rows(out)
}

#' Align per-profile LINCS pathway responses into a reference matrix.
#' @keywords internal
build_lincs_term_matrix <- function(LINCS_list,
                                    columns_to_keep,
                                    universe_terms = NULL,
                                    score = c("NES","NES_logp"),
                                    zscore_terms = FALSE) {
  score <- match.arg(score)
  cols <- intersect(columns_to_keep, names(LINCS_list))
  if (!length(cols)) return(NULL)

  vecs <- lapply(cols, function(k) .build_term_vector(LINCS_list[[k]],
                                                      universe = universe_terms,
                                                      score = score,
                                                      zscore_terms = FALSE))  # <- keep raw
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

  # DO NOT z-score across columns (leave magnitudes intact)
  if (isTRUE(zscore_terms) && ncol(M) > 1) {
    mu  <- rowMeans(M, na.rm = TRUE)
    sdg <- matrixStats::rowSds(M, na.rm = TRUE)
    sdg[!is.finite(sdg) | sdg == 0] <- 1
    M <- sweep(sweep(M, 1, mu, "-"), 1, sdg, "/")
  }
  M
}

#' Prepare an external control pathway-score query.
#' @keywords internal
build_knowles_term_signature <- function(knowles_gsea_df,
                                         universe_terms = NULL,
                                         score = c("NES","NES_logp"),
                                         zscore_terms = FALSE) {
  score <- match.arg(score)
  .build_term_vector(knowles_gsea_df,
                     universe = universe_terms,
                     score = score,
                     zscore_terms = FALSE)   # <- keep raw
}

#' Evaluate drug retrieval from pathway-connectivity comparisons.
#' @keywords internal
evaluate_pairs_gsea <- function(pairs_df, mapping_df) {
  if (!("p" %in% names(pairs_df)))         pairs_df$p <- NA_real_
  if (!("mass_keep" %in% names(pairs_df))) pairs_df$mass_keep <- NA_real_

  df <- pairs_df %>%
    dplyr::left_join(mapping_df[, c("Column_name","Drug")] %>% dplyr::distinct(),
                     by = "Column_name") %>%
    dplyr::mutate(
      Same_drug = ifelse(!is.na(Drug) & Drug_Knowles == Drug, "Yes", "No"),
      label     = as.integer(Same_drug == "Yes")
    ) %>%
    dplyr::filter(is.finite(tau))

  grp_base    <- c("cell_line","tissue")
  grp_params  <- intersect(c("p","mass_keep"), names(df))
  grp_query   <- c(grp_base, grp_params, "Drug_Knowles")
  grp_metrics <- c(grp_base, grp_params)

  .ap_mrr_for_group <- function(scores, labels) {
    n_pos <- sum(labels == 1L, na.rm = TRUE)
    n_all <- length(labels)
    if (n_pos == 0L) {
      return(list(AP=NA_real_,MRR=NA_real_,best_rank=NA_integer_,n_pos=0L,n_all=n_all))
    }
    ord <- order(scores, decreasing = TRUE)
    rel <- labels[ord] == 1L
    hit <- which(rel)
    best_rank <- if (length(hit)) min(hit) else NA_integer_
    if (length(hit)) {
      prec_at_i <- cumsum(rel)[hit] / hit
      list(AP=mean(prec_at_i), MRR=1/best_rank, best_rank=best_rank, n_pos=n_pos, n_all=n_all)
    } else {
      list(AP=0, MRR=0, best_rank=NA_integer_, n_pos=n_pos, n_all=n_all)
    }
  }

  per_query <- df %>%
    dplyr::group_by(dplyr::across(all_of(grp_query))) %>%
    dplyr::group_modify(~{
      s <- .x$tau; y <- .x$label
      o <- .ap_mrr_for_group(s, y)
      tibble::tibble(AP=o$AP, MRR=o$MRR, best_rank=o$best_rank, n_pos=o$n_pos, n_all=o$n_all)
    }) %>%
    dplyr::ungroup()

  compute_one_group <- function(g) {
    g <- dplyr::filter(g, is.finite(tau), !is.na(label))
    ro <- tryCatch(pROC::roc(g$label, g$tau, quiet = TRUE), error = function(e) NULL)
    AUROC <- if (is.null(ro)) NA_real_ else as.numeric(pROC::auc(ro))
    pos <- g$tau[g$label == 1L]; neg <- g$tau[g$label == 0L]
    AUPRC <- if (length(pos) == 0 || length(neg) == 0) NA_real_ else
      PRROC::pr.curve(scores.class0 = pos, scores.class1 = neg)$auc.integral

    tibble::tibble(
      AUROC = AUROC, AUPRC = AUPRC,
      MeanTerms_Query  = mean(g$n_keep_query,  na.rm = TRUE),
      SDTerms_Query    = stats::sd(g$n_keep_query,  na.rm = TRUE),
      MeanTerms_Target = mean(g$n_keep_target, na.rm = TRUE),
      SDTerms_Target   = stats::sd(g$n_keep_target, na.rm = TRUE)
    )
  }

  group_metrics <- df %>%
    dplyr::group_by(dplyr::across(all_of(grp_metrics))) %>%
    dplyr::group_modify(~ compute_one_group(.x)) %>%
    dplyr::ungroup()

  agg_query <- per_query %>%
    dplyr::group_by(dplyr::across(all_of(grp_metrics))) %>%
    dplyr::summarise(
      MAP   = mean(AP,  na.rm = TRUE),
      MRR   = mean(MRR, na.rm = TRUE),
      MedianBestRank = stats::median(best_rank, na.rm = TRUE),
      Q1BestRank     = as.numeric(stats::quantile(best_rank, 0.25, na.rm = TRUE)),
      Q3BestRank     = as.numeric(stats::quantile(best_rank, 0.75, na.rm = TRUE)),
      n_queries      = dplyr::n(),
      total_pos      = sum(n_pos, na.rm = TRUE),
      total_items    = sum(n_all, na.rm = TRUE),
      .groups = "drop"
    )

  out <- dplyr::left_join(group_metrics, agg_query, by = grp_metrics) %>%
    dplyr::mutate(
      RB_effect = ifelse(is.finite(AUROC), 2*AUROC - 1, NA_real_),
      n_yes = total_pos,
      n_no  = total_items - total_pos
    )

  list(pairs = df, per_query = per_query, metrics = out)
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
      warning("LINCS RDS for ", cell_line, " is not a named list; got: ", class(obj)[1])
      assign(key, NULL, envir = cache); return(NULL)
    }
    assign(key, obj, envir = cache)
    obj
  }
})()

#' Load and cache external control enrichment results for one tissue.
#' @keywords internal
load_knowles_gsea_for_tissue <- (function() {
  cache <- new.env(parent = emptyenv())
  function(tissue, knowles_folder) {
    key <- paste0(normalizePath(knowles_folder, mustWork = FALSE), "||", tissue)
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))

    file <- file.path(knowles_folder, paste0(tissue, ".RDS"))
    if (!file.exists(file)) {
      warning("Knowles GSEA file missing for tissue: ", tissue, " at ", file)
      assign(key, NULL, envir = cache); return(NULL)
    }
    obj <- readRDS(file)
    if (!is.list(obj) || is.null(names(obj))) {
      warning("Knowles RDS for ", tissue, " is not a named list; got: ", class(obj)[1])
      assign(key, NULL, envir = cache); return(NULL)
    }
    assign(key, obj, envir = cache)
    obj
  }
})()

#' Run external-control pathway retrieval using cosine connectivity.
#' @keywords internal
run_gsea_match_pipeline_cosine <- function(lincs_folder,
                                           knowles_folder,
                                           match_tab,
                                           universe_terms      = NULL,
                                           negatives_per_query = 100,
                                           score_type          = c("NES","NES_logp"),
                                           zscore_terms        = FALSE,      # keep raw by default
                                           mass_keep_grid      = c(0.25, 0.50, 0.75, 0.90),
                                           min_items           = 10L,
                                           max_items           = Inf,
                                           idf_thr             = 0,
                                           seed                = 1) {

  score_type <- match.arg(score_type)
  set.seed(seed)

  choose_negatives <- function(all_cols, pos_cols, mapping_cell_tissue, knowles_drug, n) {
    cand <- setdiff(all_cols, pos_cols)
    if (!length(cand)) return(character(0))

    map_vec <- mapping_cell_tissue$Drug
    names(map_vec) <- mapping_cell_tissue$Column_name

    mapped_other <- intersect(names(map_vec)[!is.na(map_vec) & map_vec != knowles_drug], cand)
    unmapped     <- setdiff(cand, names(map_vec))

    pool <- unique(c(sample(mapped_other, length(mapped_other)),
                     sample(unmapped,     length(unmapped))))
    if (!length(pool)) pool <- cand

    k <- min(length(pool), max(n * 3L, n))
    sample(pool, k, replace = FALSE)
  }

  all_pairs <- list()

  for (cell_line in unique(match_tab$Cell_line)) {
    LINCS_gsea <- load_lincs_gsea_for_cellline(cell_line, lincs_folder)
    if (is.null(LINCS_gsea)) next

    lincs_all_cols <- names(LINCS_gsea)
    if (!length(lincs_all_cols)) next

    mapping_cell <- match_tab %>%
      dplyr::filter(Cell_line == cell_line) %>%
      dplyr::distinct(Tissue, Column_name, Drug)

    for (tissue in unique(mapping_cell$Tissue)) {
      Knowles_GSEA <- load_knowles_gsea_for_tissue(tissue, knowles_folder)
      if (is.null(Knowles_GSEA)) next

      mapping_cell_tissue <- mapping_cell %>% dplyr::filter(Tissue == tissue)

      for (knowles_drug in unique(mapping_cell_tissue$Drug)) {
        # locate Knowles entry inside this tissue list
        k_candidates <- c(knowles_drug, paste0(tissue, "_", knowles_drug), paste0(tissue, ":", knowles_drug))
        k_name <- k_candidates[k_candidates %in% names(Knowles_GSEA)][1]
        if (is.na(k_name)) {
          nn  <- names(Knowles_GSEA)
          hit <- nn[tolower(nn) == tolower(knowles_drug)]
          k_name <- hit[1]
        }
        if (is.na(k_name)) next

        sigA <- build_knowles_term_signature(
          knowles_gsea_df = Knowles_GSEA[[k_name]],
          universe_terms  = universe_terms,
          score           = score_type,
          zscore_terms    = FALSE   # keep raw
        )
        if (is.null(sigA)) next

        # positives for this (cell_line, tissue, drug)
        pos_cols <- intersect(
          mapping_cell_tissue$Column_name[mapping_cell_tissue$Drug == knowles_drug],
          lincs_all_cols
        )

        # negatives from ALL other LINCS columns for that cell line
        neg_pool0 <- choose_negatives(lincs_all_cols, pos_cols, mapping_cell_tissue, knowles_drug, negatives_per_query)
        sel_cols0 <- unique(c(pos_cols, neg_pool0))
        if (!length(sel_cols0)) next

        # build term matrix from selected columns
        M_sel0 <- build_lincs_term_matrix(
          LINCS_list      = LINCS_gsea,
          columns_to_keep = sel_cols0,
          universe_terms  = universe_terms,
          score           = score_type,
          zscore_terms    = FALSE   # keep raw
        )
        if (is.null(M_sel0) || ncol(M_sel0) == 0) next

        present_cols <- colnames(M_sel0)
        present_pos  <- intersect(pos_cols, present_cols)
        present_neg  <- setdiff(present_cols, present_pos)

        # top-up if < desired negatives
        if (length(present_neg) < negatives_per_query) {
          more_cand <- setdiff(setdiff(lincs_all_cols, pos_cols), present_neg)
          mm <- mapping_cell_tissue$Drug; names(mm) <- mapping_cell_tissue$Column_name
          more_cand <- c(
            intersect(names(mm)[!is.na(mm) & mm != knowles_drug], more_cand),
            setdiff(more_cand, names(mm))
          )
          need <- negatives_per_query - length(present_neg)
          if (need > 0 && length(more_cand) > 0) {
            more_pick <- unique(sample(more_cand, min(need * 3L, length(more_cand)), replace = FALSE))
            M_topup <- build_lincs_term_matrix(
              LINCS_list      = LINCS_gsea,
              columns_to_keep = unique(c(present_cols, more_pick)),
              universe_terms  = universe_terms,
              score           = score_type,
              zscore_terms    = FALSE
            )
            if (!is.null(M_topup) && ncol(M_topup) > ncol(M_sel0)) {
              M_sel0 <- M_topup
              present_cols <- colnames(M_sel0)
              present_pos  <- intersect(pos_cols, present_cols)
              present_neg  <- setdiff(present_cols, present_pos)
            }
          }
        }

        # trim to exactly desired negatives (keep all positives)
        if (length(present_neg) > negatives_per_query) {
          keep_neg <- sample(present_neg, negatives_per_query, replace = FALSE)
          keep_all <- c(present_pos, keep_neg)
          M_sel0   <- M_sel0[, keep_all, drop = FALSE]
        }

        # compute cosine grid (mass_keep only)
        tau_df <- tau_against_term_matrix_cosine_grid(
          sigA, M_sel0,
          mass_keep_grid = mass_keep_grid,
          min_items      = min_items,
          max_items      = max_items,
          idf_thr        = idf_thr
        )
        tau_df$Drug_Knowles <- knowles_drug
        tau_df$tissue       <- tissue
        tau_df$cell_line    <- cell_line

        all_pairs[[length(all_pairs)+1]] <- tau_df
      }
    }
  }

  if (!length(all_pairs)) {
    warning("No pairwise GSEA results produced.")
    return(list(pairs = data.frame(), per_query = data.frame(), metrics = data.frame()))
  }

  pairs_df <- dplyr::bind_rows(all_pairs)

  evaluate_pairs_gsea(
    pairs_df,
    mapping_df = match_tab[, c("Column_name","Drug")] %>% dplyr::distinct()
  )
}

