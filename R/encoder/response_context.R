tissues_rat   <- c("HEART", "SKMVL", "SKMGN")

tissues_human <- c("SKMGN")  # Human muscle context retained by the saved plotting rules.

#' Convert descending drug scores to percentiles with minimum ranks for ties.
#' @keywords internal
safe_percentile <- function(x){
  n <- length(x)
  if (n <= 1) return(rep(0, n))
  r <- rank(-x, ties.method = "min")
  100 * (r - 1) / (n - 1)
}

#' Format numeric acute time points as hours with one decimal place.
#' @keywords internal
fmt_h <- function(n) sprintf("%.1fh", as.numeric(n))  # -> "4.0h", "24.0h", "0.5h"

#' Apply the saved human time-label correspondence used by the context plots.
#' @keywords internal
harmonize_tp_human <- function(tp) {
  # Preserve the time-label correspondence used in the saved analysis.
  overrides <- c(
    "post_10_min" = "0.5h",
    "post_4_hr"   = "4.0h",
    "post_24_hr"  = "24.0h"
  )
  if (tp %in% names(overrides)) return(overrides[[tp]])

  # Generic rules (kept in case other mins/hrs appear in SKMGN later):
  if (str_detect(tp, "^post_\\d+_hr$")) {
    hrs <- str_match(tp, "^post_(\\d+)_hr$")[,2]
    return(fmt_h(hrs))
  }
  if (str_detect(tp, "^post_\\d+_min$")) {
    mins <- as.numeric(str_match(tp, "^post_(\\d+)_min$")[,2])
    return(fmt_h(round(mins/60, 1)))
  }
  # keep as-is if it's something like pre_exercise/during_* you didn't request to convert
  tp
}

#' Format acute rat time labels while retaining training-week labels.
#' @keywords internal
harmonize_tp_rat <- function(tp) {
  # PASS1AC already in hours; enforce one decimal place if needed
  if (str_detect(tp, "^\\d+(?:\\.\\d+)?h$")) {
    num <- as.numeric(str_remove(tp, "h"))
    return(fmt_h(num))
  }
  # Leave training labels (1w, 2w, …) as-is
  tp
}

#' Parse cohort condition labels and prepare the saved heart/muscle ranking tables.
#' @keywords internal
process_table <- function(df, dataset_name) {
  stopifnot(all(c("Column_name","Drug","Score") %in% names(df)))
  is_human <- str_detect(dataset_name, "(?i)PRECAWG|HUMAN")

  if (is_human) {
    # PRECAWG: TISSUE_<phase>_<time> (no sex)
    parsed <- df %>%
      transmute(
        Tissue    = str_extract(Column_name, "^[^_]+"),
        Timepoint = str_replace(Column_name, "^[^_]+_", ""),  # tail after first "_"
        Sex       = "all",
        Drug, Score
      ) %>%
      filter(Tissue %in% tissues_human) %>%
      mutate(Timepoint = vapply(Timepoint, harmonize_tp_human, character(1)))

    rank_keys <- c("Tissue", "Timepoint")

  } else {
    # PASS1AC/PASS1B: TISSUE_<time>_<sex>
    parsed <- df %>%
      transmute(
        Tissue    = str_extract(Column_name, "^[A-Z]+"),
        Timepoint = str_extract(Column_name, "(?<=_)[^_]+(?=_)"),  # middle chunk
        Sex       = case_when(
          str_detect(Column_name, "(?i)female$") ~ "female",
          str_detect(Column_name, "(?i)male$")   ~ "male",
          TRUE ~ NA_character_
        ),
        Drug, Score
      ) %>%
      filter(Tissue %in% tissues_rat) %>%
      mutate(Timepoint = vapply(Timepoint, harmonize_tp_rat, character(1)))

    rank_keys <- c("Tissue", "Timepoint", "Sex")
  }

  ranked <- parsed %>%
    group_by(across(all_of(rank_keys))) %>%
    mutate(Percentile = safe_percentile(Score)) %>%
    ungroup()

  #top_drugs <- ranked %>% filter(Percentile <= 10) %>% distinct(Drug)

  #ranked %>%
  #  filter(Drug %in% top_drugs$Drug) %>%
  #  select(Tissue, Timepoint, Sex, Drug, Score, Percentile)
}

#' male cols.
