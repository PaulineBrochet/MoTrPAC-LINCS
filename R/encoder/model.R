#' Register the six transferred encoder runs and their original settings.
#' @param config Project configuration.
#' @return One row per saved run, with its canonical model directory.
encoder_runs <- function(config) {
  d <- data.frame(
    run = c("01.Baseline_16epochs", "02.Drug_32epochs", "03.Drug_cell_32epochs",
            "04.Noise_0.05", "05.Temperature_0.05", "06.Temperature_0.15"),
    epochs = c(16L, rep(32L, 5)),
    label_scope = c("drug", "drug", "drug_in_cellline", rep("drug", 3)),
    temperature = c(.15, .10, .10, .10, .05, .15),
    p_drop = c(.05, .02, .05, .02, .02, .02),
    noise_std = c(.02, .01, .02, .05, .01, .01),
    stringsAsFactors = FALSE)
  d$model_dir <- file.path(config$encoder$models, d$run)
  d
}

#' Resolve an imported, nonduplicated query matrix.
#' @param config Project configuration.
#' @param dataset PRECAWG, PASS1AC, PASS1B, Knowles_native, Knowles_logFC,
#'   Knowles_zscore or Bulk_zscore.
#' @return Absolute path. Antagonistic queries use the same matrix and are
#'   negated by predict_encoder.py before training normalization. Knowles_native
#'   is an alias of the byte-identical Knowles_logFC input.
encoder_query_path <- function(config, dataset) {
  cohorts <- c("PRECAWG", "PASS1AC", "PASS1B")
  controls <- c("Knowles_native", "Knowles_logFC", "Knowles_zscore", "Bulk_zscore")
  if (length(dataset) != 1L || !dataset %in% c(cohorts, controls)) stop("Unknown encoder dataset: ", dataset)
  if (dataset == "Knowles_native") dataset <- "Knowles_logFC"
  file.path(config$encoder$inputs, if (dataset %in% cohorts) "02.MoTrPAC" else "01.Controls",
            paste0(dataset, ".tsv"))
}

#' Locate the preserved exercise prediction tables used by the report.
#' @param config Project configuration.
#' @param cohort PRECAWG, PASS1AC or PASS1B.
#' @param direction mimetic or antagonistic.
#' @return Canonical prediction directory.
encoder_prediction_dir <- function(config, cohort, direction = c("mimetic", "antagonistic")) {
  direction <- match.arg(direction)
  if (!cohort %in% c("PRECAWG", "PASS1AC", "PASS1B")) stop("Unknown cohort: ", cohort)
  file.path(config$encoder$predictions, "01.MoTrPAC", cohort,
            c(mimetic = "Mimetic", antagonistic = "Antagonistic")[[direction]])
}

#' Build a training command using the registered model settings and data paths.
#' @param config Project configuration.
#' @param run Registered run identifier.
#' @param outdir Output for a new run; a populated model directory is protected.
#' @param python Python executable with python/requirements.txt installed.
#' @return Character vector: executable followed by its arguments.
encoder_training_command <- function(config, run = "02.Drug_32epochs", outdir = NULL,
                                     python = Sys.getenv("MOTRPAC_PYTHON", "python3")) {
  d <- encoder_runs(config); d <- d[d$run == run, , drop = FALSE]
  if (nrow(d) != 1L) stop("Unknown encoder run: ", run)
  if (is.null(outdir)) outdir <- d$model_dir
  c(python, file.path(config$scripts, "python/encoder.py"),
    "--expr", config$encoder$expression, "--meta", config$encoder$metadata,
    "--outdir", outdir, "--label_scope", d$label_scope,
    "--epochs", as.character(d$epochs), "--batch", "2048", "--emb", "128",
    "--hidden", "1024", "512", "--lr", "0.001",
    "--temperature", as.character(d$temperature), "--p_drop", as.character(d$p_drop),
    "--noise_std", as.character(d$noise_std), "--seed", "1337",
    "--warmup_frac", "0.1", "--ema_decay", "0.999")
}

#' Build a prediction command with explicit preprocessing and scoring settings.
#' @param config Project configuration.
#' @param dataset Prepared query dataset.
#' @param run Registered model identifier.
#' @param direction Sign of the query before model normalization.
#' @param score_mode centroid, nearest or logreg.
#' @param winsor Clipping threshold after normalization; zero disables clipping.
#' @param outdir Required output directory. Existing scientific tables are not
#'   overwritten unless overwrite is explicitly TRUE.
#' @param python Python executable.
#' @param cell_lines Optional exact LINCS cell identifiers.
#' @param model_dir Optional new model directory instead of the registered run.
#' @param overwrite Whether existing score tables may be replaced.
#' @return Character vector: executable followed by its arguments.
encoder_prediction_command <- function(config, dataset, run = "02.Drug_32epochs",
    direction = c("mimetic", "antagonistic"), score_mode = c("nearest", "centroid", "logreg"),
    winsor = 0, outdir, python = Sys.getenv("MOTRPAC_PYTHON", "python3"),
    cell_lines = character(), overwrite = FALSE, model_dir = NULL) {
  direction <- match.arg(direction); score_mode <- match.arg(score_mode)
  d <- encoder_runs(config); d <- d[d$run == run, , drop = FALSE]
  if (nrow(d) != 1L) stop("Unknown encoder run: ", run)
  if (is.null(model_dir)) model_dir <- d$model_dir
  cmd <- c(python, file.path(config$scripts, "python/predict_encoder.py"),
    "--controls", encoder_query_path(config, dataset), "--direction", direction,
    "--model_dir", model_dir, "--outdir", outdir,
    "--score_mode", score_mode, "--nearest_agg", "max", "--bag_reps", "1",
    "--winsor", as.character(winsor))
  if (length(cell_lines)) cmd <- c(cmd, "--cell_lines", paste(cell_lines, collapse = ","))
  if (isTRUE(overwrite)) cmd <- c(cmd, "--overwrite")
  cmd
}

#' Execute a command already displayed in the notebook.
#' @param command Vector returned by an encoder command builder.
#' @return Invisibly returns the successful exit status; errors propagate.
run_encoder_command <- function(command) {
  status <- system2(command[1], args = vapply(command[-1], shQuote, character(1)))
  if (!identical(status, 0L)) stop("Encoder command failed (status ", status, ").")
  invisible(status)
}

#' Verify every encoder input, model file and report prediction path.
#' @param config Project configuration.
#' @return Invisible data frame of checked input paths. Output directories are
#'   inspected without creating files or launching an analysis.
validate_encoder_paths <- function(config) {
  paths <- c(expression = config$encoder$expression, metadata = config$encoder$metadata,
    setNames(vapply(c("PRECAWG", "PASS1AC", "PASS1B", "Knowles_logFC",
                     "Knowles_zscore", "Bulk_zscore"), function(d) encoder_query_path(config, d), character(1)),
             c("PRECAWG", "PASS1AC", "PASS1B", "Knowles_logFC", "Knowles_zscore", "Bulk_zscore")))
  files <- c("config.json", "encoder.pt", "encoder_last.pt", "norm_stats.npz", "sample_embeddings.tsv",
             "drug_centroids.tsv", "drug_in_cellline_centroids.tsv", "per_drug_learnability_latent.tsv")
  runs <- encoder_runs(config)
  paths <- c(paths, unlist(lapply(seq_len(nrow(runs)), function(i)
    setNames(file.path(runs$model_dir[i], files), paste(runs$run[i], files, sep = "/")))))
  for (cohort in c("PRECAWG", "PASS1AC", "PASS1B")) for (direction in c("mimetic", "antagonistic"))
    paths <- c(paths, setNames(file.path(encoder_prediction_dir(config, cohort, direction),
      "control_scores_long__global.tsv"), paste(cohort, direction, sep = "/")))
  present <- file.exists(paths)
  if (any(!present)) stop("Missing encoder paths:\n", paste(paths[!present], collapse = "\n"))
  invisible(data.frame(input = names(paths), path = unname(paths)))
}

#' Summarize the saved per-drug evaluations from all transferred models.
#' @param config Project configuration.
#' @return Data frame; no fitting, scoring or filtering of saved results.
encoder_performance_summary <- function(config) {
  runs <- encoder_runs(config)
  do.call(rbind, lapply(seq_len(nrow(runs)), function(i) {
    d <- read_table(file.path(runs$model_dir[i], "per_drug_learnability_latent.tsv"))
    data.frame(Run = runs$run[i], Cell_drug_pairs = nrow(d), Cells = length(unique(d$Cell_line)),
      Drugs = length(unique(d$Drug)), Median_AUROC = median(d$AUROC, na.rm = TRUE),
      Median_AUPRC = median(d$AUPRC, na.rm = TRUE))
  }))
}
