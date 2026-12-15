#' Prepare a bulk drug-response signature from matched controls.
#' @param expr_file Normalized gene-by-sample expression TSV.
#' @param metadata_df Sample and treatment metadata.
#' @param drug_label Treatment label matching the metadata.
#' @param id_universe Human Ensembl identifiers to retain.
#' @param rat2human_map Optional explicit rat-to-human mapping.
#' @param landmarks Optional landmark gene identifiers.
#' @param zscore_genes Standardize the resulting gene vector.
#' @param group_col,sample_col Metadata treatment and sample columns.
#' @param control_label Vehicle/control group label.
#' @return Human gene identifiers and signed response scores.
build_bulk_signature <- function(expr_file,
                                 metadata_df,
                                 drug_label,                 # e.g., "atorvastatin" (must match Group values)
                                 id_universe,                # character vector of HUMAN ensembl ids you allow
                                 rat2human_map = NULL,       # data.frame(ensembl_gene_id, HUMAN_ENSEMBL_ID) OR NULL to infer with biomaRt
                                 landmarks = NULL,
                                 zscore_genes = TRUE,
                                 group_col = "Group",
                                 sample_col = "Sample",
                                 control_label = "control") {

  # 1) read expression matrix
  expr <- data.table::fread(expr_file, sep = "\t", header = TRUE, check.names = FALSE) |> as.data.frame()
  stopifnot("Gene_ID" %in% names(expr))
  rownames(expr) <- expr$Gene_ID
  expr$Gene_ID <- NULL

  # 2) subset metadata to present samples + order
  md <- metadata_df[metadata_df[[sample_col]] %in% colnames(expr), , drop = FALSE]
  md <- md[match(colnames(expr), md[[sample_col]]), , drop = FALSE]

  # 3) define groups
  ctrl_samples  <- md[[sample_col]][tolower(md[[group_col]]) == tolower(control_label)]
  treat_samples <- md[[sample_col]][tolower(md[[group_col]]) == tolower(drug_label)]

  if (length(ctrl_samples) == 0L || length(treat_samples) == 0L)
    return(NULL)

  # 4) control mean & sd
  ctrl_mean <- rowMeans(expr[, colnames(expr) %in% ctrl_samples], na.rm = TRUE)
  ctrl_sd   <- apply(expr[, colnames(expr) %in% ctrl_samples], 1, sd, na.rm = TRUE)
  ctrl_sd[!is.finite(ctrl_sd) | ctrl_sd == 0] <- NA_real_

  # 5) z per treatment sample, then average across replicates
  z_mat <- sweep(expr[, colnames(expr) %in% treat_samples], 1, ctrl_mean, FUN = "-")
  z_mat <- sweep(z_mat, 1, ctrl_sd,   FUN = "/")
  z_vec_rat <- rowMeans(z_mat, na.rm = TRUE)           # names = rat ensembl

  # 6) rat -> human mapping
  if (is.null(rat2human_map)) {
    # On-the-fly via biomaRt (requires internet). If offline, pass the map precomputed.
    suppressPackageStartupMessages(library(biomaRt))
    rat_mart <- biomaRt::useEnsembl(biomart = "ensembl", dataset = "rnorvegicus_gene_ensembl")
    mapping <- biomaRt::getBM(
      attributes = c("ensembl_gene_id", "hsapiens_homolog_ensembl_gene"),
      filters    = "ensembl_gene_id",
      values     = names(z_vec_rat),
      mart       = rat_mart
    )
    rat2human_map <- mapping |>
      dplyr::filter(!is.na(hsapiens_homolog_ensembl_gene), nzchar(hsapiens_homolog_ensembl_gene)) |>
      dplyr::distinct(ensembl_gene_id, hsapiens_homolog_ensembl_gene) |>
      dplyr::rename(HUMAN_ENSEMBL_ID = hsapiens_homolog_ensembl_gene)
  } else {
    rat2human_map <- rat2human_map |>
      dplyr::filter(ensembl_gene_id %in% names(z_vec_rat)) |>
      dplyr::distinct(ensembl_gene_id, HUMAN_ENSEMBL_ID)
  }

  # Many-to-many collapse: average rat genes mapping to the same human id
  sig_df <- tibble::tibble(ensembl_gene_id = names(z_vec_rat), val = unname(z_vec_rat)) |>
    dplyr::inner_join(rat2human_map, by = "ensembl_gene_id") |>
    dplyr::filter(!is.na(HUMAN_ENSEMBL_ID), nzchar(HUMAN_ENSEMBL_ID)) |>
    dplyr::group_by(HUMAN_ENSEMBL_ID) |>
    dplyr::summarise(val = mean(val, na.rm = TRUE), .groups = "drop")

  if (!nrow(sig_df)) return(NULL)

  # Keep only desired universe (+ optional landmarks)
  keep_ids <- intersect(sig_df$HUMAN_ENSEMBL_ID, id_universe)
  if (!length(keep_ids)) return(NULL)
  if (!is.null(landmarks)) keep_ids <- intersect(keep_ids, landmarks)
  if (!length(keep_ids)) return(NULL)

  sig_vec <- sig_df$val[match(keep_ids, sig_df$HUMAN_ENSEMBL_ID)]
  names(sig_vec) <- keep_ids

  if (zscore_genes) {
    mu <- mean(sig_vec, na.rm = TRUE); sdv <- stats::sd(sig_vec, na.rm = TRUE); if (!is.finite(sdv) || sdv == 0) sdv <- 1
    sig_vec <- (sig_vec - mu) / sdv
  }
  return_df <- data.frame(HUMAN_ENSEMBL_ID = names(sig_vec), rank_signed = sig_vec)
  return(return_df)
}
