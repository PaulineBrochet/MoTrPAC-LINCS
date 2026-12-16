source("config/project.R")
paths <- validate_encoder_paths(config)
stopifnot(nrow(paths) == 62L, !anyDuplicated(paths$path))
runs <- encoder_runs(config)
stopifnot(nrow(runs) == 6L, !anyDuplicated(runs$model_dir))

command <- encoder_training_command(config, outdir = tempfile("new model "))
value <- function(flag, x = command) x[match(flag, x) + 1L]
stopifnot(identical(value("--expr"), config$encoder$expression),
          identical(value("--meta"), config$encoder$metadata), value("--epochs") == "32")
commands <- lapply(c("mimetic", "antagonistic"), function(direction)
  encoder_prediction_command(config, "PASS1B", direction = direction,
    outdir = tempfile(paste0(direction, " "))))
stopifnot(identical(value("--controls", commands[[1]]), value("--controls", commands[[2]])),
          value("--direction", commands[[2]]) == "antagonistic",
          value("--nearest_agg", commands[[1]]) == "max")
predictions <- read_drug_predictions(config)
stopifnot(length(predictions) == 6L)
stopifnot(identical(vapply(predictions, function(d) length(unique(d$Column_name)), integer(1)),
  c(PRECAWG_mimetic = 12L, PRECAWG_antagonistic = 12L,
    PASS1AC_mimetic = 238L, PASS1AC_antagonistic = 238L,
    PASS1B_mimetic = 142L, PASS1B_antagonistic = 142L)))
cat("Encoder path, settings, direction and saved-query checks passed.\n")

stopifnot(identical(encoder_query_path(config, "Knowles_native"), encoder_query_path(config, "Knowles_logFC")))
