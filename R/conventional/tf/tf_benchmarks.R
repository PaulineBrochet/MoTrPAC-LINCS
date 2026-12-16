#' .
#' @keywords internal
if (!exists("count_kept_items", mode = "function")) {
  count_kept_items <- function(x, p = 1, mass_keep = 0.9, min_items = 10L, max_items = Inf) {
    x <- x[is.finite(x)]
    if (!length(x)) return(0L)
    w <- abs(x)^p
    ord <- order(w, decreasing = TRUE)
    cw <- cumsum(w[ord]); thr <- mass_keep * sum(w)
    k <- which(cw >= thr)[1]; if (is.na(k)) k <- length(x)
    k <- max(k, min_items)
    k <- min(k, length(x), ifelse(is.finite(max_items), max_items, length(x)))
    as.integer(k)
  }
}

#' .
#' @keywords internal
if (!exists("tau_connectivity_terms_soft", mode = "function")) {
  tau_connectivity_terms_soft <- function(sigA, sigB,
                                          p = 1, mass_keep = 0.90,
                                          min_items = 10L, max_items = Inf,
                                          rank_tau = NULL) {
    common <- intersect(names(sigA), names(sigB))
    if (!length(common)) return(NA_real_)
    a <- sigA[common]; b <- sigB[common]
    if (!is.null(rank_tau)) { a <- rank_tau(a); b <- rank_tau(b) }
    kA <- count_kept_items(a, p, mass_keep, min_items, max_items)
    kB <- count_kept_items(b, p, mass_keep, min_items, max_items)
    wA <- abs(a)^p; wB <- abs(b)^p
    topA <- names(sort(wA, decreasing = TRUE))[seq_len(min(kA, length(wA)))]
    topB <- names(sort(wB, decreasing = TRUE))[seq_len(min(kB, length(wB)))]
    keep <- union(topA, topB)
    aa <- a[keep]; bb <- b[keep]
    if (!length(aa) || !length(bb)) return(NA_real_)
    num <- sum(aa * bb, na.rm = TRUE)
    den <- sqrt(sum(aa^2, na.rm = TRUE) * sum(bb^2, na.rm = TRUE))
    if (den == 0) return(NA_real_)
    as.numeric(num / den)
  }
}

#' Load and cache saved LINCS TF activity results for one cell model.
#' @keywords internal
load_lincs_tf_for_cellline <- (function() {
  cache <- new.env(parent = emptyenv())
  function(cell_line, lincs_folder) {
    key <- paste0(normalizePath(lincs_folder, mustWork = FALSE), "||", cell_line)
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))
    file <- file.path(lincs_folder, paste0(cell_line, ".RDS"))
    if (!file.exists(file)) { warning("LINCS TF file missing for cell line: ", cell_line, " at ", file)
      assign(key, NULL, envir = cache); return(NULL) }
    obj <- readRDS(file)
    # LINCS can be tibble OR list; both supported
    if (!is.list(obj) && !is.data.frame(obj)) {
      warning("LINCS TF RDS for ", cell_line, " must be tibble or list; got: ", class(obj)[1])
      assign(key, NULL, envir = cache); return(NULL)
    }
    assign(key, obj, envir = cache); obj
  }
})()

#' Load and cache external control TF activity results for one tissue.
#' @keywords internal
load_knowles_tf_for_tissue <- (function() {
  cache <- new.env(parent = emptyenv())
  function(tissue, knowles_folder) {
    key <- paste0(normalizePath(knowles_folder, mustWork = FALSE), "||", tissue)
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))
    file <- file.path(knowles_folder, paste0(tissue, ".RDS"))
    if (!file.exists(file)) { warning("Knowles TF file missing for tissue: ", tissue, " at ", file)
      assign(key, NULL, envir = cache); return(NULL) }
    obj <- readRDS(file)
    if (!is.list(obj) || is.null(names(obj))) {
      warning("Knowles TF RDS for ", tissue, " should be a named list; got: ", class(obj)[1])
      assign(key, NULL, envir = cache); return(NULL)
    }
    assign(key, obj, envir = cache); obj
  }
})()

#' Convert a TF activity result into a named score vector.
#' @keywords internal
.as_tf_vector <- function(x,
                          score_col_candidates = c("score","activity","NES","stat","t","viper"),
                          tf_col_candidates    = c("source_genesymbol","TF","tf","source","symbol","gene","genesymbol"),
                          agg_fun = c("mean","maxabs")) {
  agg_fun <- match.arg(agg_fun)

  # 1) Already named numeric vector
  if (is.numeric(x) && length(names(x)) && any(nzchar(names(x)))) {
    v <- as.numeric(x); names(v) <- names(x)
    return(v[is.finite(v)])
  }

  # 2) List-like (vector map or parallel vectors)
  if (is.list(x) && !is.data.frame(x)) {
    if (length(names(x)) && all(vapply(x, function(y) length(y)==1 && is.numeric(y), TRUE))) {
      v <- unlist(x, use.names = TRUE); v <- v[is.finite(v) & nzchar(names(v))]; return(v)
    }
    nms <- tolower(names(x))
    tf_field    <- names(x)[match(tf_col_candidates, nms, nomatch = 0)][1]
    score_field <- names(x)[match(score_col_candidates, nms, nomatch = 0)][1]
    if (!is.na(tf_field) && !is.na(score_field)) {
      tf <- as.character(x[[tf_field]])
      sc <- suppressWarnings(as.numeric(x[[score_field]]))
      ok <- is.finite(sc) & !is.na(tf) & nzchar(tf)
      if (any(ok)) {
        d <- data.frame(tf = tf[ok], val = sc[ok], stringsAsFactors = FALSE)
        if (agg_fun == "mean") d <- aggregate(val ~ tf, d, mean) else d <- aggregate(val ~ tf, d, function(v) v[which.max(abs(v))])
        v <- d$val; names(v) <- d$tf; return(v)
      }
    }
    return(numeric(0))
  }

  # 3) Data.frame / tibble
  if (is.data.frame(x)) {
    nms <- tolower(names(x))
    tf_col    <- names(x)[match(tf_col_candidates, nms, nomatch = 0)][1]
    score_col <- names(x)[match(score_col_candidates, nms, nomatch = 0)][1]
    if (is.na(tf_col) || is.na(score_col)) return(numeric(0))
    tf <- as.character(x[[tf_col]])
    sc <- suppressWarnings(as.numeric(x[[score_col]]))
    ok <- is.finite(sc) & !is.na(tf) & nzchar(tf)
    if (!any(ok)) return(numeric(0))
    d <- data.frame(tf = tf[ok], val = sc[ok], stringsAsFactors = FALSE)
    if (agg_fun == "mean") d <- aggregate(val ~ tf, d, mean) else d <- aggregate(val ~ tf, d, function(v) v[which.max(abs(v))])
    v <- d$val; names(v) <- d$tf; return(v)
  }

  numeric(0)
}

#' Collapse repeated TF activity rows using the configured scoring rule.
#' @keywords internal
.collapse_tf_table <- function(tf_obj,
                               score_col = "score",
                               tf_col    = "source_genesymbol",
                               agg_fun   = c("mean","maxabs")) {
  .as_tf_vector(tf_obj,
                score_col_candidates = c(score_col, "activity","NES","stat","t","viper"),
                tf_col_candidates    = c(tf_col, "TF","tf","source","symbol","gene","genesymbol"),
                agg_fun = match.arg(agg_fun))
}

#' Split a LINCS TF activity table into per-profile results.
#' @keywords internal
.lincs_table_to_list <- function(tbl, condition_col = "condition") {
  if (is.data.frame(tbl) && (condition_col %in% names(tbl))) {
    # split rows by condition; each element keeps the same columns
    sp <- split(tbl, tbl[[condition_col]], drop = TRUE)
    # names are the condition strings (Column_name in mapping)
    return(sp)
  }
  # Already a list? return as-is
  if (is.list(tbl)) return(tbl)
  list()
}

#' Prepare a TF activity query from an external control result.
#' @keywords internal
build_knowles_tf_signature <- function(knowles_tf_df,
                                       universe_tfs = NULL,
                                       score_col    = "score",
                                       tf_col       = "source_genesymbol",
                                       agg_fun      = c("mean","maxabs"),
                                       zscore_tfs   = FALSE) {
  agg_fun <- match.arg(agg_fun)
  v <- .collapse_tf_table(knowles_tf_df, score_col = score_col, tf_col = tf_col, agg_fun = agg_fun)
  if (!length(v)) return(NULL)
  if (!is.null(universe_tfs)) v <- v[intersect(names(v), universe_tfs)]
  v <- v[is.finite(v)]
  if (!length(v)) return(NULL)
  if (isTRUE(zscore_tfs)) v <- as.numeric(scale(v))
  v
}

#' Align LINCS TF activity profiles into a reference matrix.
#' @keywords internal
build_lincs_tf_matrix <- function(LINCS_obj,                   # tibble (one per cell line) OR list
                                  columns_to_keep = NULL,      # vector of LINCS "condition" names to keep
                                  universe_tfs    = NULL,
                                  score_col       = "score",
                                  tf_col          = "source_genesymbol",
                                  agg_fun         = c("mean","maxabs"),
                                  zscore_tfs      = FALSE,
                                  condition_col   = "condition") {
  agg_fun <- match.arg(agg_fun)

  # Normalize to list(condition -> tibble)
  LINCS_list <- .lincs_table_to_list(LINCS_obj, condition_col = condition_col)

  cols <- if (is.null(columns_to_keep)) names(LINCS_list) else intersect(columns_to_keep, names(LINCS_list))
  if (!length(cols)) return(NULL)

  vecs <- lapply(cols, function(cc) {
    v <- .collapse_tf_table(LINCS_list[[cc]], score_col = score_col, tf_col = tf_col, agg_fun = agg_fun)
    if (!length(v)) return(NULL)
    if (!is.null(universe_tfs)) v <- v[intersect(names(v), universe_tfs)]
    v[is.finite(v)]
  })
  names(vecs) <- cols
  vecs <- vecs[lengths(vecs) > 0]
  if (!length(vecs)) return(NULL)

  all_tfs <- Reduce(union, lapply(vecs, names))
  if (!length(all_tfs)) return(NULL)

  M <- matrix(NA_real_, nrow = length(all_tfs), ncol = length(vecs),
              dimnames = list(all_tfs, names(vecs)))
  for (j in seq_along(vecs)) M[names(vecs[[j]]), j] <- vecs[[j]]
  if (isTRUE(zscore_tfs)) M[] <- scale(M)

  good_r <- rowSums(is.finite(M)) > 0
  good_c <- colSums(is.finite(M)) > 0
  M <- M[good_r, good_c, drop = FALSE]
  if (!nrow(M) || !ncol(M)) return(NULL)
  M
}

#' Score TF activity queries against references at one parameter setting.
#' @keywords internal
tau_against_tf_matrix_soft_onep <- function(sigA, lincs_tf_M,
                                            p = 1, mass_keep = 0.90,
                                            min_items = 10L, max_items = Inf,
                                            rank_tau  = NULL) {
  n_keep_A <- count_kept_items(sigA, p, mass_keep, min_items, max_items)
  tau_vals <- numeric(ncol(lincs_tf_M))
  n_keep_B <- integer(ncol(lincs_tf_M))
  for (j in seq_len(ncol(lincs_tf_M))) {
    sB <- lincs_tf_M[, j]; names(sB) <- rownames(lincs_tf_M)
    tau_vals[j] <- tau_connectivity_terms_soft(sigA, sB, p, mass_keep, min_items, max_items, rank_tau)
    n_keep_B[j] <- count_kept_items(sB, p, mass_keep, min_items, max_items)
  }
  data.frame(
    Column_name   = colnames(lincs_tf_M),
    tau           = tau_vals,
    p             = p,
    mass_keep     = mass_keep,
    n_keep_query  = n_keep_A,
    n_keep_target = n_keep_B,
    stringsAsFactors = FALSE
  )
}

#' Score TF activity queries across the configured parameter grid.
#' @keywords internal
tau_against_tf_matrix_soft_grid <- function(sigA, lincs_tf_M,
                                            p_grid         = c(0.5, 1.0, 1.25, 1.5, 2.0),
                                            mass_keep_grid = c(0.25, 0.50, 0.75, 0.90),
                                            min_items      = 10L,
                                            max_items      = Inf,
                                            rank_tau       = NULL) {
  out <- vector("list", length(p_grid) * length(mass_keep_grid))
  k <- 1L
  for (pp in p_grid) for (mk in mass_keep_grid) {
    out[[k]] <- tau_against_tf_matrix_soft_onep(
      sigA, lincs_tf_M,
      p = pp, mass_keep = mk,
      min_items = min_items, max_items = max_items,
      rank_tau = rank_tau
    )
    k <- k + 1L
  }
  dplyr::bind_rows(out)
}

#' Evaluate drug retrieval from TF connectivity comparisons.
#' @keywords internal
evaluate_pairs_tf <- function(pairs_df, mapping_df) {
  if (!("p" %in% names(pairs_df)))         pairs_df$p <- NA_real_
  if (!("mass_keep" %in% names(pairs_df))) pairs_df$mass_keep <- NA_real_

  df <- pairs_df %>%
    dplyr::left_join(mapping_df[, c("Column_name","Drug")] %>% dplyr::distinct(), by = "Column_name") %>%
    dplyr::mutate(
      Same_drug = ifelse(!is.na(Drug) & Drug_Knowles == Drug, "Yes", "No"),
      label     = as.integer(Same_drug == "Yes")
    ) %>%
    dplyr::filter(is.finite(tau))

  grp_base   <- c("cell_line","tissue")
  grp_params <- intersect(c("p","mass_keep"), names(df))
  grp_query  <- c(grp_base, grp_params, "Drug_Knowles")
  grp_metrics<- c(grp_base, grp_params)

  .ap_mrr_for_group <- function(scores, labels) {
    n_pos <- sum(labels == 1L, na.rm = TRUE)
    n_all <- length(labels)
    if (n_pos == 0L) return(list(AP=NA_real_,MRR=NA_real_,best_rank=NA_integer_,n_pos=0L,n_all=n_all))
    ord <- order(scores, decreasing = TRUE); rel <- labels[ord] == 1L
    hit <- which(rel); best_rank <- if (length(hit)) min(hit) else NA_integer_
    if (length(hit)) {
      prec_at_i <- cumsum(rel)[hit] / hit
      list(AP=mean(prec_at_i), MRR=1/best_rank, best_rank=best_rank, n_pos=n_pos, n_all=n_all)
    } else list(AP=0,MRR=0,best_rank=NA_integer_,n_pos=n_pos,n_all=n_all)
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
    AUPRC <- if (length(pos) == 0 || length(neg) == 0) NA_real_
    else PRROC::pr.curve(scores.class0 = pos, scores.class1 = neg)$auc.integral

    tibble::tibble(
      AUROC = AUROC, AUPRC = AUPRC,
      MeanTFs_Query  = mean(g$n_keep_query,  na.rm = TRUE),
      SDTFs_Query    = stats::sd(g$n_keep_query,  na.rm = TRUE),
      MeanTFs_Target = mean(g$n_keep_target, na.rm = TRUE),
      SDTFs_Target   = stats::sd(g$n_keep_target, na.rm = TRUE)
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

  dplyr::left_join(group_metrics, agg_query, by = grp_metrics) %>%
    dplyr::mutate(RB_effect = ifelse(is.finite(AUROC), 2*AUROC - 1, NA_real_),
                  n_yes = total_pos, n_no = total_items - total_pos)
}

#' Run TF connectivity evaluations for an external control collection.
#' @keywords internal
run_tf_match_pipeline_soft <- function(lincs_folder,
                                       knowles_folder,
                                       match_tab,                 # Cell_line, Tissue, Drug, Column_name
                                       universe_tfs        = NULL,
                                       negatives_per_query = 100,
                                       score_col           = "score",
                                       tf_col              = "source_genesymbol",
                                       agg_fun             = c("mean","maxabs"),
                                       zscore_tfs          = FALSE,
                                       p_grid              = c(0.5, 1.0, 1.25, 1.5, 2.0),
                                       mass_keep_grid      = c(0.25, 0.50, 0.75, 0.90),
                                       mass_keep           = NULL,
                                       min_items           = 10L,
                                       max_items           = Inf,
                                       rank_tau            = NULL,
                                       seed                = 1,
                                       negative_columns    = NULL,  # preferred controls (LINCS conditions)
                                       condition_col       = "condition") {

  agg_fun <- match.arg(agg_fun)
  set.seed(seed)
  if (!is.null(mass_keep) && (is.null(mass_keep_grid) || length(mass_keep_grid) == 0)) {
    mass_keep_grid <- mass_keep
  }

  choose_negatives <- function(all_cols, pos_cols, mapping_cell_tissue, knowles_drug, n, neg_pref = NULL) {
    cand <- setdiff(all_cols, pos_cols)
    if (!length(cand)) return(character(0))
    if (!is.null(neg_pref)) {
      pool <- setdiff(intersect(neg_pref, cand), pos_cols)
      if (length(pool)) return(sample(pool, size = min(n, length(pool)), replace = FALSE))
    }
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
    LINCS_obj <- load_lincs_tf_for_cellline(cell_line, lincs_folder)
    if (is.null(LINCS_obj)) next

    # convert to list by 'condition'; names are the Column_name values
    LINCS_list <- .lincs_table_to_list(LINCS_obj, condition_col = condition_col)
    lincs_all_cols <- names(LINCS_list)
    if (!length(lincs_all_cols)) next

    mapping_cell <- match_tab %>%
      dplyr::filter(Cell_line == cell_line) %>%
      dplyr::distinct(Tissue, Column_name, Drug)

    for (tissue in unique(mapping_cell$Tissue)) {
      Knowles_TF <- load_knowles_tf_for_tissue(tissue, knowles_folder)
      if (is.null(Knowles_TF)) next

      mapping_cell_tissue <- mapping_cell %>% dplyr::filter(Tissue == tissue)

      for (knowles_drug in unique(mapping_cell_tissue$Drug)) {

        # flex name matching (drug, tissue_drug, tissue:drug, case-insensitive)
        k_candidates <- c(knowles_drug, paste0(tissue, "_", knowles_drug), paste0(tissue, ":", knowles_drug))
        k_name <- k_candidates[k_candidates %in% names(Knowles_TF)][1]
        if (is.na(k_name)) {
          nn  <- names(Knowles_TF)
          hit <- nn[tolower(nn) == tolower(knowles_drug)]
          k_name <- hit[1]
        }
        if (is.na(k_name)) next

        sigA <- build_knowles_tf_signature(
          knowles_tf_df = Knowles_TF[[k_name]],
          universe_tfs  = universe_tfs,
          score_col     = score_col,
          tf_col        = tf_col,
          agg_fun       = agg_fun,
          zscore_tfs    = zscore_tfs
        )
        if (is.null(sigA)) next

        pos_cols <- intersect(
          mapping_cell_tissue$Column_name[mapping_cell_tissue$Drug == knowles_drug],
          lincs_all_cols
        )

        neg_pool0 <- choose_negatives(
          lincs_all_cols, pos_cols, mapping_cell_tissue, knowles_drug,
          n = negatives_per_query, neg_pref = negative_columns
        )

        sel_cols0 <- unique(c(pos_cols, neg_pool0))
        if (!length(sel_cols0)) next

        # Build matrix directly from (now) list-like LINCS
        M_sel0 <- build_lincs_tf_matrix(
          LINCS_obj       = LINCS_list,
          columns_to_keep = sel_cols0,
          universe_tfs    = universe_tfs,
          score_col       = score_col,
          tf_col          = tf_col,
          agg_fun         = agg_fun,
          zscore_tfs      = zscore_tfs,
          condition_col   = condition_col
        )
        if (is.null(M_sel0) || ncol(M_sel0) == 0) next

        present_cols <- colnames(M_sel0)
        present_pos  <- intersect(pos_cols, present_cols)
        present_neg  <- setdiff(present_cols, present_pos)

        if (length(present_neg) < negatives_per_query) {
          more_cand <- setdiff(setdiff(lincs_all_cols, pos_cols), present_neg)
          mm <- mapping_cell_tissue$Drug; names(mm) <- mapping_cell_tissue$Column_name
          more_cand <- c(
            intersect(names(mm)[!is.na(mm) & mm != knowles_drug], more_cand),
            setdiff(more_cand, names(mm))
          )
          if (!is.null(negative_columns)) more_cand <- intersect(more_cand, negative_columns)

          need <- negatives_per_query - length(present_neg)
          if (need > 0 && length(more_cand) > 0) {
            more_pick <- unique(sample(more_cand, min(need * 3L, length(more_cand)), replace = FALSE))
            M_topup <- build_lincs_tf_matrix(
              LINCS_obj       = LINCS_list,
              columns_to_keep = unique(c(present_cols, more_pick)),
              universe_tfs    = universe_tfs,
              score_col       = score_col,
              tf_col          = tf_col,
              agg_fun         = agg_fun,
              zscore_tfs      = zscore_tfs,
              condition_col   = condition_col
            )
            if (!is.null(M_topup) && ncol(M_topup) > ncol(M_sel0)) {
              M_sel0 <- M_topup
              present_cols <- colnames(M_sel0)
              present_pos  <- intersect(pos_cols, present_cols)
              present_neg  <- setdiff(present_cols, present_pos)
            }
          }
        }

        if (length(present_neg) > negatives_per_query) {
          keep_neg <- sample(present_neg, negatives_per_query, replace = FALSE)
          keep_all <- c(present_pos, keep_neg)
          M_sel0   <- M_sel0[, keep_all, drop = FALSE]
        }

        tau_df <- tau_against_tf_matrix_soft_grid(
          sigA, M_sel0,
          p_grid         = p_grid,
          mass_keep_grid = mass_keep_grid,
          min_items      = min_items,
          max_items      = max_items,
          rank_tau       = rank_tau
        )
        tau_df$Drug_Knowles <- knowles_drug
        tau_df$tissue       <- tissue
        tau_df$cell_line    <- cell_line

        all_pairs[[length(all_pairs)+1]] <- tau_df
      }
    }
  }

  if (!length(all_pairs)) {
    warning("No pairwise TF results produced (no overlap or empty matrices).")
    return(list(pairs = data.frame(), per_query = data.frame(), metrics = data.frame()))
  }

  pairs_df <- dplyr::bind_rows(all_pairs)

  evaluate_pairs_tf(
    pairs_df,
    mapping_df = match_tab[, c("Column_name","Drug")] %>% dplyr::distinct()
  )
}

