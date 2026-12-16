#' Read LINCS profile identifiers from a per-cell expression-table header.
#' @keywords internal
get_lincs_colnames <- function(zscore_file) {
  hdr <- data.table::fread(zscore_file, sep = "\t", header = TRUE, nrows = 0, showProgress = FALSE)
  cn  <- colnames(hdr)
  # LINCS files usually use "rid" for the gene id; be robust to "gene_id" too
  setdiff(cn, c("rid", "gene_id"))
}

#' Extract numeric treatment hours from LINCS profile names.
#' @keywords internal
parse_time_from_colname <- function(x) {
  out <- sub("^.*:", "", x)
  out <- sub("h$", "", out)
  suppressWarnings(as.integer(out))
}

#' Build a named gene-score query within the selected gene universe.
#' @keywords internal
build_query_from_list <- function(df_entry,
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
                               time_filter = NULL,
                               aggregate = c("median","mean"),
                               zscore_genes = TRUE) {
  aggregate <- match.arg(aggregate)
  stopifnot(length(columns_to_keep) > 0)

  # Read only needed columns (+ rid)
  Z <- data.table::fread(
    zscore_file, sep = "\t", header = TRUE,
    select = c("rid", columns_to_keep), showProgress = FALSE
  )
  Z <- data.frame(Z, check.names = FALSE)
  colnames(Z)[colnames(Z) == "rid"] <- "gene_id"

  # Map gene_id -> HUMAN Ensembl ID (expects gene_metadata with gene_id, ensembl_id)
  gm <- gene_metadata[, c("gene_id","ensembl_id")]
  Z  <- dplyr::left_join(gm, Z, by = "gene_id")
  Z$gene_id <- NULL

  # Optional filter by timepoint encoded in column names "...:##h"
  if (!is.null(time_filter)) {
    times <- parse_time_from_colname(colnames(Z)[-1])
    cols_keep <- colnames(Z)[-1][which(times == time_filter)]
    if (length(cols_keep)) {
      Z <- Z[, c("ensembl_id", cols_keep), drop = FALSE]
    } else {
      return(NULL)
    }
  }

  # Keep only IDs in universe (and landmarks if provided)
  keep <- intersect(Z$ensembl_id, id_universe)
  if (!length(keep)) return(NULL)
  if (!is.null(landmarks)) keep <- intersect(keep, landmarks)
  if (!length(keep)) return(NULL)
  Z <- Z[Z$ensembl_id %in% keep, , drop = FALSE]

  # Numeric coercion for value columns
  val_cols <- setdiff(colnames(Z), "ensembl_id")
  if (!length(val_cols)) return(NULL)
  Z[val_cols] <- lapply(Z[val_cols], function(x) suppressWarnings(as.numeric(x)))

  # Aggregate duplicates per Ensembl ID
  Z <- Z %>%
    dplyr::group_by(ensembl_id) %>%
    dplyr::summarise(
      across(
        dplyr::all_of(val_cols),
        ~ if (aggregate == "median") median(., na.rm = TRUE) else mean(., na.rm = TRUE)
      ),
      .groups = "drop"
    )

  Z <- as.data.frame(Z, check.names = FALSE)
  rownames(Z) <- Z$ensembl_id
  Z$ensembl_id <- NULL

  # Optional per-gene z-scoring across columns
  if (zscore_genes && ncol(Z) > 1) {
    Z <- zscore_by_gene(Z)
  }

  Z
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
                                         p_grid             = c(0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5),
                                         mass_keep_grid     = c(0.10, 0.25, 0.50),
                                         min_genes          = 25L,
                                         max_genes          = Inf,
                                         rank_tau           = NULL) {
  out <- vector("list", length(p_grid) * length(mass_keep_grid))
  k <- 1L
  for (pp in p_grid) {
    for (mk in mass_keep_grid) {
      out[[k]] <- tau_against_matrix_soft_onep(
        sigA, lincs_M,
        p        = pp,
        mass_keep= mk,
        min_genes= min_genes,
        max_genes= max_genes,
        rank_tau = rank_tau
      )
      out[[k]]$mass_keep <- mk   # annotate
      k <- k + 1L
    }
  }
  dplyr::bind_rows(out)
}

#' Calculate average precision and reciprocal-rank summaries for a query group.
#' @keywords internal
.ap_mrr_for_group <- function(scores, labels) {
  n_pos <- sum(labels == 1L, na.rm = TRUE)
  n_all <- length(labels)
  if (n_pos == 0L) {
    return(list(AP = NA_real_, MRR = NA_real_, best_rank = NA_integer_,
                n_pos = 0L, n_all = n_all))
  }
  ord <- order(scores, decreasing = TRUE)
  rel <- labels[ord] == 1L
  hit_idx <- which(rel)
  best_rank <- if (length(hit_idx)) min(hit_idx) else NA_integer_
  if (length(hit_idx)) {
    prec_at_i <- cumsum(rel)[hit_idx] / hit_idx
    AP  <- mean(prec_at_i)
    MRR <- 1 / best_rank
  } else {
    AP  <- 0
    MRR <- 0
  }
  list(AP = AP, MRR = MRR, best_rank = best_rank, n_pos = n_pos, n_all = n_all)
}

#' Evaluate known drug matches in bulk or perturbation control queries.
#' @keywords internal
evaluate_pairs_bulk <- function(pairs_df, mapping_df) {
  # Ensure p / mass_keep columns exist (if missing, create NA)
  if (!("p" %in% names(pairs_df)))         pairs_df$p <- NA_real_
  if (!("mass_keep" %in% names(pairs_df))) pairs_df$mass_keep <- NA_real_

  df <- pairs_df %>%
    dplyr::left_join(mapping_df[, c("Column_name","Drug")] %>% dplyr::distinct(),
                     by = "Column_name") %>%
    dplyr::mutate(
      Same_drug = ifelse(!is.na(Drug) & Drug_Bulk == Drug, "Yes", "No"),
      label     = as.integer(Same_drug == "Yes")
    ) %>%
    dplyr::filter(is.finite(tau))

  # ----- per-query metrics (keeps p & mass_keep) -----
  per_query <- df %>%
    dplyr::group_by(cell_line, p, mass_keep, Drug_Bulk) %>%
    dplyr::group_modify(~{
      s <- .x$tau; y <- .x$label
      out <- .ap_mrr_for_group(s, y)
      best_tau <- if (any(y == 1L, na.rm = TRUE)) suppressWarnings(max(s[y == 1L], na.rm = TRUE)) else NA_real_
      tibble::tibble(AP = out$AP, MRR = out$MRR, best_rank = out$best_rank,
                     best_tau = best_tau, n_pos = out$n_pos, n_all = out$n_all)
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
      MeanGenes_Query = mean(g$n_keep_query, na.rm = TRUE),
      SDGenes_Query   = stats::sd(g$n_keep_query, na.rm = TRUE),
      MeanGenes_LINCS = mean(g$n_keep_lincs,   na.rm = TRUE),
      SDGenes_LINCS   = stats::sd(g$n_keep_lincs,   na.rm = TRUE)
    )
  }

  group_metrics <- df %>%
    dplyr::group_by(cell_line, p, mass_keep) %>%
    dplyr::group_modify(~ compute_one_group(.x)) %>%
    dplyr::ungroup()

  agg_query <- per_query %>%
    dplyr::group_by(cell_line, p, mass_keep) %>%
    dplyr::summarise(
      MAP   = mean(AP,  na.rm = TRUE),
      MRR   = mean(MRR, na.rm = TRUE),
      MedianBestRank = stats::median(best_rank, na.rm = TRUE),
      Q1BestRank     = as.numeric(stats::quantile(best_rank, 0.25, na.rm = TRUE)),
      Q3BestRank     = as.numeric(stats::quantile(best_rank, 0.75,  na.rm = TRUE)),
      MedianBestTau  = stats::median(best_tau, na.rm = TRUE),
      n_queries      = dplyr::n(),
      total_pos      = sum(n_pos, na.rm = TRUE),
      total_items    = sum(n_all, na.rm = TRUE),
      .groups = "drop"
    )

  out <- dplyr::left_join(group_metrics, agg_query,
                          by = c("cell_line","p","mass_keep")) %>%
    dplyr::mutate(RB_effect = ifelse(is.finite(AUROC), 2*AUROC - 1, NA_real_),
                  n_yes = total_pos, n_no = total_items - total_pos)

  list(pairs = df, per_query = per_query, metrics = out)
}

#' Run gene-connectivity evaluations for an external control collection.
#' @keywords internal
run_tau_pipeline_soft_bulk_list <- function(match_tab,
                                            bulk_controls_zscore,
                                            gene_metadata,
                                            all_ids,
                                            zscore_dir_lincs = "../00.Data/02.LINCS/07.Zscore",
                                            landmarks        = NULL,
                                            time_filter      = NULL,
                                            negatives_per_query = 100,
                                            aggregate        = c("median","mean"),
                                            lincs_gene_z     = TRUE,
                                            query_gene_z     = TRUE,
                                            p_grid           = c(0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5),
                                            mass_keep_grid   = c(0.10, 0.25, 0.50),   # <---
                                            min_genes        = 25L,
                                            max_genes        = Inf,
                                            rank_tau         = NULL,
                                            seed             = 1,
                                            n_cores          = 4,
                                            negative_columns = NULL) {   # <-- NEW ARG

  aggregate <- match.arg(aggregate)
  set.seed(seed)

  # Precompute available drugs from the list
  all_drugs <- names(bulk_controls_zscore)
  if (length(all_drugs) == 0) stop("bulk_controls_zscore is empty.")

  # Build job list = every (cell_line, drug) pair that appears in either mapping (positives) or list (queries)
  jobs <- list()
  for (cell_line in unique(match_tab$Cell_line)) {
    zfile <- file.path(zscore_dir_lincs, paste0("Zscore_", cell_line, ".tsv"))
    if (!file.exists(zfile)) { message("Missing LINCS zscore: ", zfile); next }
    all_cols_cell <- get_lincs_colnames(zfile)
    if (!length(all_cols_cell)) next

    if (!is.null(time_filter)) {
      t_all <- parse_time_from_colname(all_cols_cell)
      all_cols_cell <- all_cols_cell[which(t_all == time_filter)]
    }
    if (!length(all_cols_cell)) next

    sub_map <- match_tab %>% dplyr::filter(Cell_line == cell_line)
    if (!nrow(sub_map)) next

    # candidate drugs = intersection of mapping drugs and the provided list
    candidate_drugs <- intersect(unique(sub_map$Drug), all_drugs)
    if (!length(candidate_drugs)) next

    for (drug_name in candidate_drugs) {
      jobs[[length(jobs) + 1L]] <- list(cell_line = cell_line,
                                        zfile = zfile,
                                        all_cols_cell = all_cols_cell,
                                        sub_map = sub_map,
                                        drug_name = drug_name)
    }
  }

  if (!length(jobs)) {
    warning("No jobs to run (check match_tab drugs vs bulk_controls_zscore names).")
    return(list(pairs = data.frame(), per_query = data.frame(), metrics = data.frame()))
  }

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(multisession, workers = n_cores)

  results <- future.apply::future_lapply(jobs, function(job) {
    cell_line    <- job$cell_line
    zfile        <- job$zfile
    all_cols_cell<- job$all_cols_cell
    sub_map      <- job$sub_map
    drug_name    <- job$drug_name

    # Build query vector from the list entry
    sigA <- build_query_from_list(
      df_entry     = bulk_controls_zscore[[drug_name]],
      id_universe  = all_ids,
      landmarks    = landmarks,
      zscore_genes = query_gene_z
    )
    if (is.null(sigA)) return(NULL)

    # Positives = LINCS columns mapped to the same drug
    pos_cols <- intersect(sub_map$Column_name[sub_map$Drug == drug_name], all_cols_cell)

    # -----------------------------
    # Negatives (NEW LOGIC)
    # -----------------------------
    neg_cols_pool <- character(0)

    if (!is.null(negative_columns)) {
      # Only keep the user-provided column names that are present
      # in this cell line and not in positives
      neg_cols_pool <- intersect(negative_columns, all_cols_cell)
      neg_cols_pool <- setdiff(neg_cols_pool, pos_cols)
    }

    # Fallback to old behavior if user-specified pool is empty
    if (length(neg_cols_pool) == 0) {
      neg_pool_random <- setdiff(all_cols_cell, pos_cols)
      neg_cols <- if (length(neg_pool_random) > 0) {
        sample(neg_pool_random, size = min(negatives_per_query, length(neg_pool_random)), replace = FALSE)
      } else character(0)
    } else {
      # Sample from the user-specified negative columns
      neg_cols <- sample(neg_cols_pool, size = min(negatives_per_query, length(neg_cols_pool)), replace = FALSE)
    }

    sel_cols <- unique(c(pos_cols, neg_cols))


    if (!length(sel_cols)) return(NULL)

    # LINCS matrix restricted to selected columns
    M_sel <- build_lincs_matrix(
      zscore_file     = zfile,
      columns_to_keep = sel_cols,
      gene_metadata   = gene_metadata,
      id_universe     = all_ids,
      landmarks       = landmarks,
      time_filter     = NULL,
      aggregate       = aggregate,
      zscore_genes    = lincs_gene_z
    )
    if (is.null(M_sel) || ncol(M_sel) == 0) return(NULL)

    tau_df <- tau_against_matrix_soft_grid(
      sigA, M_sel,
      p_grid    = p_grid,
      mass_keep_grid  = mass_keep_grid,   # <---
      min_genes = min_genes,
      max_genes = max_genes,
      rank_tau  = rank_tau
    )
    tau_df$Drug_Bulk  <- drug_name
    tau_df$cell_line  <- cell_line
    tau_df
  }, future.seed = TRUE)

  results <- Filter(Negate(is.null), results)
  if (!length(results)) {
    warning("No pairwise results produced (no overlap or no positives/negatives).")
    return(list(pairs = data.frame(), per_query = data.frame(), metrics = data.frame()))
  }

  pairs_df <- dplyr::bind_rows(results)

  evaluate_pairs_bulk(
    pairs_df,
    mapping_df = match_tab[, c("Column_name","Drug")] %>% dplyr::distinct()
  )
}

