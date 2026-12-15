tissues_rat   <- c("HEART", "SKMVL", "SKMGN")

tissues_human <- c("SKMGN")  # your human tissue of interest

#' safe percentile.
#' @keywords internal
safe_percentile <- function(x){
  n <- length(x)
  if (n <= 1) return(rep(0, n))
  r <- rank(-x, ties.method = "min")
  100 * (r - 1) / (n - 1)
}

#' fmt h.
#' @keywords internal
fmt_h <- function(n) sprintf("%.1fh", as.numeric(n))  # -> "4.0h", "24.0h", "0.5h"

#' harmonize tp human.
#' @keywords internal
harmonize_tp_human <- function(tp) {
  # Custom overrides EXACTLY as you asked:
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

#' harmonize tp rat.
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

#' process table.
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
#' @keywords internal
male_cols   <- function() colorRampPalette(c("#FFFFFF", "#E6F0FA", "#2E6FBE", "#0B4F71"))(200)

#' female cols.
#' @keywords internal
female_cols <- function() colorRampPalette(c("#FFFFFF", "#FBEAEA", "#C65D5D", "#8C1515"))(200)

#' build breaks.
#' @keywords internal
build_breaks <- function(mat) {
  vmin <- suppressWarnings(min(mat, na.rm = TRUE)); if (!is.finite(vmin)) vmin <- 0
  vmax <- suppressWarnings(max(mat, na.rm = TRUE)); if (!is.finite(vmax)) vmax <- 1
  if (vmin == vmax) { vmin <- vmax - 1e-6 }
  seq(vmin, vmax, length.out = 201)
}

#' plot mimetic acute training.
#' @keywords internal
plot_mimetic_acute_training <- function(processed_tables,
                                        tissue = "HEART",
                                        sex = c("male","female"),
                                        title_prefix = "S1B+1AC — mimetic (★ Top-10%)") {
  sex <- match.arg(sex)
  stopifnot(all(c("PASS1AC_mimetic","PASS1B_mimetic") %in% names(processed_tables)))
  ac <- processed_tables$PASS1AC_mimetic
  tr <- processed_tables$PASS1B_mimetic

  tp_order <- c("IPE","0.5h","1.0h","4.0h","7.0h","24.0h","48.0h","1w","2w","4w","8w")

  ensure_top10 <- function(df) {
    if (!("Percentile" %in% names(df))) {
      df <- df %>%
        dplyr::group_by(Tissue, Timepoint, Sex) %>%
        dplyr::mutate({
          x <- Score
          n <- sum(is.finite(x))
          Percentile = if (n <= 1) NA_real_ else {
            r <- rank(-x, ties.method = "min", na.last = "keep")
            100 * (r - 1) / (n - 1)
          }
        }) %>% dplyr::ungroup()
    }
    dplyr::mutate(df, Top10 = is.finite(Percentile) & Percentile <= 10)
  }

  male_cols   <- function() colorRampPalette(c("#FFFFFF", "#E6F0FA", "#2E6FBE", "#0B4F71"))(200)
  female_cols <- function() colorRampPalette(c("#FFFFFF", "#FBEAEA", "#C65D5D", "#8C1515"))(200)
  build_breaks <- function(mat) {
    vmin <- suppressWarnings(min(mat, na.rm = TRUE)); if (!is.finite(vmin)) vmin <- 0
    vmax <- suppressWarnings(max(mat, na.rm = TRUE)); if (!is.finite(vmax)) vmax <- 1
    if (vmin == vmax) vmin <- vmax - 1e-6
    seq(vmin, vmax, length.out = 201)
  }

  ac2 <- ac %>% dplyr::select(Tissue, Timepoint, Sex, Drug, Score, dplyr::any_of("Percentile")) %>% ensure_top10()
  tr2 <- tr %>% dplyr::select(Tissue, Timepoint, Sex, Drug, Score, dplyr::any_of("Percentile")) %>% ensure_top10()

  D <- dplyr::bind_rows(ac2, tr2) %>%
       dplyr::filter(Tissue == tissue, Sex == sex, Timepoint %in% tp_order) %>%
       dplyr::mutate(Timepoint = factor(Timepoint, levels = tp_order))

  if (nrow(D) == 0) { message("No rows after filtering."); return(invisible(NULL)) }

  keep_drugs <- D %>% dplyr::group_by(Drug) %>% dplyr::summarise(any_top = any(Top10), .groups="drop") %>%
                dplyr::filter(any_top) %>% dplyr::pull(Drug)
  if (!length(keep_drugs)) { message("No Top10 drugs."); return(invisible(NULL)) }
  Dk <- D %>% dplyr::filter(Drug %in% keep_drugs)

  # Wide matrix
  mat <- Dk %>% dplyr::select(Drug, Timepoint, Score) %>%
         tidyr::pivot_wider(names_from = Timepoint, values_from = Score) %>% as.data.frame()
  rownames(mat) <- mat$Drug; mat$Drug <- NULL
  cols_use <- tp_order[tp_order %in% colnames(mat)]
  mat <- as.matrix(mat[, cols_use, drop = FALSE])

  # ★ matrix
  stars <- Dk %>%
    dplyr::group_by(Drug, Timepoint) %>%
    dplyr::summarise(Top10 = any(Top10), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Timepoint, values_from = Top10, values_fill = FALSE) %>% as.data.frame()
  rownames(stars) <- stars$Drug; stars$Drug <- NULL
  stars <- as.matrix(stars[rownames(mat), colnames(mat), drop = FALSE])

  # ---------- Manual ordering ----------
  tp_idx <- seq_along(cols_use)
  # Spearman trend
  spearman <- apply(mat, 1, function(x) {
    if (sum(is.finite(x)) < 2) return(NA_real_)
    suppressWarnings(suppressMessages(cor(tp_idx, x, method = "spearman", use = "pairwise.complete.obs")))
  })
  mean_sc <- rowMeans(mat, na.rm = TRUE)

  # Peak TP (handle NAs)
  repl_neginf <- function(x) { x2 <- x; x2[is.na(x2)] <- -Inf; x2 }
  peak_col <- apply(mat, 1, function(x) {
    xi <- which.max(repl_neginf(x))
    if (length(xi)==0 || !is.finite(x[xi])) NA_character_ else colnames(mat)[xi]
  })

  # Bucket by peak time
  bucket <- dplyr::case_when(
    peak_col %in% c("IPE","0.5h","1.0h","4.0h","7.0h") ~ "Acute-early",
    peak_col %in% c("24.0h","48.0h")                  ~ "Acute-late",
    peak_col %in% c("1w","2w")                        ~ "Training-early",
    peak_col %in% c("4w","8w")                        ~ "Training-late",
    TRUE                                              ~ "Unassigned"
  )
  bucket <- factor(bucket, levels = c("Acute-early","Acute-late","Training-early","Training-late","Unassigned"))

  ord <- order(bucket, -mean_sc, -spearman, rownames(mat))
  mat   <- mat[ord, , drop = FALSE]
  stars <- stars[rownames(mat), , drop = FALSE]
  bucket_ord <- bucket[ord]

  # Row gaps between buckets
  run <- rle(as.character(bucket_ord))
  gaps_row <- cumsum(run$lengths)
  gaps_row <- gaps_row[-length(gaps_row)]

  # Row annotation (optional legend for bucket)
  ann_row <- data.frame(PeakBucket = bucket_ord, row.names = rownames(mat))
  ann_cols <- list(PeakBucket = c(
    "Acute-early"   = "#A6CEE3",
    "Acute-late"    = "#1F78B4",
    "Training-early"= "#FB9A99",
    "Training-late" = "#E31A1C",
    "Unassigned"    = "#BBBBBB"
  ))

  # Dynamic scale + palette
  brks <- build_breaks(mat)
  cols <- if (sex == "male") male_cols() else female_cols()

  pheatmap::pheatmap(
    mat,
    color  = cols,
    breaks = brks,
    scale  = "none",
    cluster_rows = FALSE,            # <- no clustering
    cluster_cols = FALSE,
    show_rownames = FALSE,
    display_numbers = ifelse(stars, "*", ""),
    number_color = "black",
    fontsize_number = 9,
    annotation_row = ann_row,
    annotation_colors = ann_cols,
    gaps_row = gaps_row,
    main = paste0(title_prefix, " — ", tissue, " — ", sex),
    border_color = NA
  )
}

#' jaccard.
#' @keywords internal
jaccard <- function(a, b){
  a <- unique(a); b <- unique(b)
  u <- union(a,b); if (length(u)==0) return(NA_real_)
  length(intersect(a,b)) / length(u)
}

#' heart top10 sets.
#' @keywords internal
heart_top10_sets <- function(processed_tables,
                             tissue_heart="HEART",
                             tp_order = c("IPE","0.5h","1.0h","4.0h","7.0h","24.0h","48.0h","1w","2w","4w","8w")){
  pull <- function(tbl){
    tcol <- guess_time_col(tbl)
    tbl %>%
      filter(Tissue == tissue_heart, Sex %in% c("male","female")) %>%
      mutate(Time = .data[[tcol]],
             Drug_lc = tolower(Drug),
             Top10 = is.finite(Percentile) & Percentile <= 10) %>%
      select(Sex, Time, Drug_lc, Top10)
  }

  heart <- bind_rows(
    pull(processed_tables$PASS1B_mimetic),
    pull(processed_tables$PASS1AC_mimetic)
  ) %>%
    mutate(Time = factor(as.character(Time), levels = tp_order, ordered = TRUE)) %>%
    filter(!is.na(Time))

  # UNION across stages: keep drugs that are Top10 in PASS1B OR PASS1AC at that timepoint
  sets <- heart %>%
    group_by(Sex, Time, Drug_lc) %>%
    summarise(any_top = any(Top10, na.rm = TRUE), .groups="drop_last") %>%
    filter(any_top) %>%
    summarise(drugs = list(unique(Drug_lc)), .groups="drop") %>%
    arrange(Sex, Time)

  sets
}

#' jaccard time mats.
#' @keywords internal
jaccard_time_mats <- function(sets_df){
  out <- sets_df %>%
    group_split(Sex) %>%
    setNames(unique(sets_df$Sex))

  mats <- lapply(out, function(df){
    times <- as.character(df$Time)
    lst   <- setNames(df$drugs, times)
    M <- matrix(NA_real_, nrow=length(times), ncol=length(times),
                dimnames=list(times, times))
    for(i in seq_along(times)){
      for(j in seq_along(times)){
        M[i,j] <- jaccard(lst[[i]], lst[[j]])
      }
    }
    M
  })
  mats
}

#' jaccard long.
#' @keywords internal
jaccard_long <- function(M, sex_label){
  as.data.frame(as.table(M)) %>%
    rename(Time1 = Var1, Time2 = Var2, Jaccard = Freq) %>%
    mutate(Sex = sex_label)
}

#' make jaccard plot.
#' @keywords internal
make_jaccard_plot <- function(JL, sex, high_col) {
  df <- JL %>% filter(Sex == sex) %>% mutate(is_diag = (Time1 == Time2))
  max_off <- max(df$Jaccard[!df$is_diag], na.rm = TRUE)  # best non-diagonal overlap

  ggplot() +
    # off-diagonal tiles use sex-specific scale up to max_off
    geom_tile(data = df %>% filter(!is_diag),
              aes(Time1, Time2, fill = Jaccard)) +
    # diagonal tiles shown, but neutral (don’t affect scale)
    geom_tile(data = df %>% filter(is_diag),
              aes(Time1, Time2),
              fill = "grey88", color = "grey70", linewidth = 0.2) +
    scale_fill_gradient(low = "white", high = high_col,
                        limits = c(0, max_off), oob = scales::squish,
                        name = "Jaccard\n(off-diag)") +
    coord_fixed() +
    labs(
      title = paste("HEART Top-10% drug-set similarity —", sex),
      subtitle = paste0("Color max set to best off-diagonal Jaccard = ", round(max_off, 2),
                        " (diagonal = 1 shown in grey)"),
      x = "Timepoint", y = "Timepoint"
    ) +
    theme_minimal(base_size = 16) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")
}

#' normalize drug.
#' @keywords internal
normalize_drug <- function(x) x %>% tolower() %>% str_replace_all("[^a-z0-9]+", "")

#' ensure top10.
#' @keywords internal
ensure_top10 <- function(df) {
  need_top10 <- !("Top10" %in% names(df))
  if (need_top10) {
    df <- df %>%
      group_by(Dataset, Tissue, Timepoint, Sex) %>%
      mutate(
        # higher Score = better (mimetic)
        Percentile = {
          x <- Score
          n <- sum(is.finite(x))
          if (n <= 1) rep(NA_real_, length(x)) else {
            r <- rank(-x, ties.method = "min", na.last = "keep")
            100 * (r - 1) / (n - 1)
          }
        },
        Top10 = is.finite(Percentile) & Percentile <= 10
      ) %>%
      ungroup()
  }
  df
}

#' plot cvd binary heatmap.
#' @keywords internal
plot_cvd_binary_heatmap <- function(df_sex, sex_label = c("male","female")) {
  sex_label <- match.arg(sex_label)

  # union Top10 across datasets at each Drug×Timepoint
  W <- df_sex %>%
    group_by(Drug, Drug_norm, Timepoint) %>%
    summarise(Top10_any = any(Top10, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Timepoint, values_from = Top10_any, values_fill = FALSE) %>%
    arrange(Drug)

  # keep drugs with at least 1 TRUE across the timeline
  keep <- W %>%
    mutate(n_hits = rowSums(across(all_of(tp_order), ~ .x))) %>%
    filter(n_hits > 0) %>%
    mutate(first_hit_idx = apply(across(all_of(tp_order), as.integer), 1, function(v) {
      idx <- which(v == 1)
      if (length(idx) == 0) Inf else min(idx)
    })) %>%
    arrange(first_hit_idx, desc(n_hits), Drug)  # deterministic, early→late, then dense
  W <- W %>% filter(Drug %in% keep$Drug)

  # order rows
  row_order <- match(W$Drug, keep$Drug)  # already aligned after filter/arrange above
  W <- W[row_order, , drop = FALSE]

  # to matrix 0/1
  mat <- W %>% select(all_of(tp_order[tp_order %in% names(W)])) %>% as.matrix()
  storage.mode(mat) <- "numeric"  # cast FALSE/TRUE → 0/1
  rownames(mat) <- W$Drug

  # pick sex colors
  cols <- if (sex_label == "male") col_male else col_female

  # draw
  pheatmap(
    mat,
    color = cols,
    breaks = binary_breaks,
    scale  = "none",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    main = paste0("CVD drugs with ≥1 Top-10% hit — ", tissue_of_interest, " — ", sex_label),
    border_color = 'darkgrey'
  )
}

tissue_default <- "HEART"

pal_male   <- colorRampPalette(c("#EEF4FB","#9DC0E6","#5C8CCB","#2E6FBE","#174A8B"))

pal_female <- colorRampPalette(c("#FDECEF","#F6B7C1","#E9798C","#CF3A55","#8C1A2B"))

#' add top10 flag.
#' @keywords internal
add_top10_flag <- function(df) {
  pct <- if ("Percentile" %in% names(df)) df$Percentile else
         if ("Percentile_side" %in% names(df)) df$Percentile_side else
         rep(NA_real_, nrow(df))
  top10_raw <- if ("Top10" %in% names(df)) df$Top10 else
               if ("Top10_mimetic" %in% names(df)) df$Top10_mimetic else
               if (any(!is.na(pct))) pct <= 10 else
               rep(FALSE, nrow(df))
  df$.__pct   <- pct
  df$.__top10 <- as.logical(replace(top10_raw, is.na(top10_raw), FALSE))
  df
}

#' prep heatmap data.
#' @keywords internal
prep_heatmap_data <- function(processed_tables, list_drug_cvd, tissue, sex) {
  stopifnot(all(c("PASS1AC_mimetic","PASS1B_mimetic") %in% names(processed_tables)))

  # lowercase CVD list
  cvd_lc <- tolower(trimws(list_drug_cvd[[1]]))

  df <- bind_rows(
    processed_tables$PASS1AC_mimetic,
    processed_tables$PASS1B_mimetic
  ) %>%
    add_top10_flag() %>%
    filter(Tissue == tissue, Sex == sex) %>%
    mutate(Drug_lc = tolower(Drug)) %>%
    filter(Drug_lc %in% cvd_lc) %>%
    mutate(Timepoint = factor(Timepoint, levels = tp_order))

  if (nrow(df) == 0) return(NULL)

  # If duplicates exist per Drug×TP, keep the highest score
  df_uniq <- df %>%
    arrange(desc(Score)) %>%
    distinct(Drug, Timepoint, .keep_all = TRUE)

  # Keep only drugs with ≥1 Top-10 hit anywhere
  keep <- df_uniq %>%
    group_by(Drug) %>%
    summarise(any_top = any(.__top10), .groups="drop") %>%
    filter(any_top) %>% pull(Drug)

  df_uniq <- df_uniq %>% filter(Drug %in% keep)
  if (nrow(df_uniq) == 0) return(NULL)

  # Score matrix
  mat <- df_uniq %>%
    select(Drug, Timepoint, Score) %>%
    pivot_wider(names_from = Timepoint, values_from = Score) %>%
    as.data.frame()
  rownames(mat) <- mat$Drug; mat$Drug <- NULL
  mat <- as.matrix(mat[, tp_order[tp_order %in% colnames(mat)], drop = FALSE])

  # Star mask (Top-10)
  stars <- df_uniq %>%
    select(Drug, Timepoint, .__top10) %>%
    pivot_wider(names_from = Timepoint, values_from = .__top10, values_fill = FALSE) %>%
    as.data.frame()
  rownames(stars) <- stars$Drug; stars$Drug <- NULL
  stars <- as.matrix(stars[rownames(mat), colnames(mat), drop = FALSE])

  list(mat = mat, stars = stars)
}

#' plot cvd mimetic scores.
#' @keywords internal
plot_cvd_mimetic_scores <- function(processed_tables, list_drug_cvd,
                                    tissue = tissue_default,
                                    sex = c("male","female")) {
  sex <- match.arg(sex)
  D <- prep_heatmap_data(processed_tables, list_drug_cvd, tissue, sex)
  if (is.null(D)) {
    message("No CVD drugs with ≥1 Top-10% hit for ", tissue, " — ", sex, ".")
    return(invisible(NULL))
  }

  # Color range from current data
  vmin <- suppressWarnings(min(D$mat, na.rm = TRUE)); if (!is.finite(vmin)) vmin <- 0
  vmax <- suppressWarnings(max(D$mat, na.rm = TRUE)); if (!is.finite(vmax)) vmax <- 1
  if (abs(vmax - vmin) < 1e-6) { vmin <- 0; vmax <- vmin + 1e-3 }
  breaks <- seq(vmin, vmax, length.out = 201)
  cols   <- if (sex == "male") pal_male(200) else pal_female(200)

  pheatmap(
    D$mat,
    color = cols, breaks = breaks, scale = "none",
    cluster_rows = TRUE, cluster_cols = FALSE,
    show_rownames = TRUE, show_colnames = TRUE,
    display_numbers = ifelse(D$stars, "*", ""),
    number_color = "black", fontsize_number = 20,
    main = paste0("CVD drugs (mimetic) — colored by score; ★ Top-10% — ",
                  tissue, " — ", sex),
    border_color = NA
  )
}

stage_levels <- c("HEART — PASS1B", "HEART — PASS1AC", "SKMVL — PASS1B", "SKMVL — PASS1AC", "HUMAN — PRECAWG")

col_top_male   <- "#2E6FBE"

col_top_female <- "#CF3A55"

col_no         <- "#C8CCD1"

#' top10 flag.
#' @keywords internal
top10_flag <- function(df) {
  if (!("Percentile" %in% names(df))) df$Percentile <- NA_real_
  df %>% mutate(Top10 = is.finite(Percentile) & Percentile <= 10)
}

#' have top10 any tp.
#' @keywords internal
have_top10_any_tp <- function(tbl, tissue, sex_or_all, drugs_lc) {
  x <- tbl %>% filter(Tissue == tissue, tolower(Drug) %in% drugs_lc)
  if (!identical(sex_or_all, "all")) x <- x %>% filter(Sex == sex_or_all)
  x %>%
    group_by(Drug) %>%
    summarise(any_top = any(Top10, na.rm = TRUE), .groups = "drop") %>%
    mutate(Drug_lc = tolower(Drug)) %>%
    select(Drug_lc, any_top)
}

#' plot alluvial summary.
#' @keywords internal
plot_alluvial_summary <- function(processed_tables,
                                  sex = c("male","female"),
                                  tissue_heart = "HEART",
                                  tissue_skmvl = "SKMVL",
                                  tissue_human = "SKMGN",
                                  filter_cvd = FALSE,
                                  list_drug_cvd = NULL,
                                  start_from = c("heart_only","union_all")) {
  sex <- match.arg(sex)
  start_from <- match.arg(start_from)

  P1B <- processed_tables$PASS1B_mimetic %>% top10_flag()
  P1A <- processed_tables$PASS1AC_mimetic %>% top10_flag()
  HUM <- processed_tables$PRECAWG_mimetic %>% top10_flag()  # Sex == "all"

  # optional CVD filter
  cvd_set <- NULL
  if (filter_cvd) {
    stopifnot(!is.null(list_drug_cvd))
    cvd_set <- tolower(trimws(list_drug_cvd[[1]]))
  }

  # helper to get Top10-any status per drug for a stage
  stage_any <- function(tbl, tissue, sex_or_all) {
    x <- tbl %>% filter(Tissue == tissue)
    if (!identical(sex_or_all, "all")) x <- x %>% filter(Sex == sex_or_all)
    x %>%
      mutate(Drug_lc = tolower(Drug)) %>%
      group_by(Drug_lc, Drug) %>%
      summarise(any_top = any(Top10, na.rm = TRUE), .groups = "drop")
  }

  # per-stage Top10-any
  heart_train_any <- stage_any(P1B, tissue_heart, sex)   # HEART — PASS1B
  heart_acute_any <- stage_any(P1A, tissue_heart, sex)   # HEART — PASS1AC  (NEW)
  skmvl_train_any <- stage_any(P1B, tissue_skmvl, sex)   # SKMVL — PASS1B
  skmvl_acute_any <- stage_any(P1A, tissue_skmvl, sex)   # SKMVL — PASS1AC
  human_any       <- stage_any(HUM, tissue_human, "all") # HUMAN — PRECAWG

  # build universe
  if (start_from == "heart_only") {
    start <- heart_train_any %>% filter(any_top)    # HEART/PASS1B Top10 only
  } else { # union_all
    start <- bind_rows(
      heart_train_any %>% mutate(Stage = "HEART_TRAIN"),
      heart_acute_any %>% mutate(Stage = "HEART_ACUTE"),
      skmvl_train_any %>% mutate(Stage = "SKMVL_TRAIN"),
      skmvl_acute_any %>% mutate(Stage = "SKMVL_ACUTE"),
      human_any %>% mutate(Stage = "HUMAN")
    ) %>%
      group_by(Drug_lc) %>%
      slice_head(n = 1) %>%                   # keep a single (Drug_lc, Drug)
      ungroup() %>%
      select(Drug_lc, Drug)
  }

  if (filter_cvd) start <- start %>% filter(tolower(Drug_lc) %in% cvd_set)
  if (nrow(start) == 0) {
    message("No drugs in start set for sex = ", sex, "."); return(invisible(NULL))
  }

  # vectorized Top10/No per stage
  s_heart_train <- start %>% left_join(heart_train_any %>% select(Drug_lc, any_top), by="Drug_lc") %>%
    mutate(`HEART — PASS1B` = ifelse(replace_na(any_top, FALSE), "Top10", "No")) %>%
    select(Drug_lc, `HEART — PASS1B`)

  s_heart_acute <- start %>% left_join(heart_acute_any %>% select(Drug_lc, any_top), by="Drug_lc") %>%
    mutate(`HEART — PASS1AC` = ifelse(replace_na(any_top, FALSE), "Top10", "No")) %>%
    select(Drug_lc, `HEART — PASS1AC`)

  s_skmvl_train <- start %>% left_join(skmvl_train_any %>% select(Drug_lc, any_top), by="Drug_lc") %>%
    mutate(`SKMVL — PASS1B` = ifelse(replace_na(any_top, FALSE), "Top10", "No")) %>%
    select(Drug_lc, `SKMVL — PASS1B`)

  s_skmvl_acute <- start %>% left_join(skmvl_acute_any %>% select(Drug_lc, any_top), by="Drug_lc") %>%
    mutate(`SKMVL — PASS1AC` = ifelse(replace_na(any_top, FALSE), "Top10", "No")) %>%
    select(Drug_lc, `SKMVL — PASS1AC`)

  s_human <- start %>% left_join(human_any %>% select(Drug_lc, any_top), by="Drug_lc") %>%
    mutate(`HUMAN — PRECAWG` = ifelse(replace_na(any_top, FALSE), "Top10", "No")) %>%
    select(Drug_lc, `HUMAN — PRECAWG`)

  # merge stages
  S <- start %>%
    select(Drug, Drug_lc) %>%
    left_join(s_heart_train, by="Drug_lc") %>%
    left_join(s_heart_acute, by="Drug_lc") %>%
    left_join(s_skmvl_train, by="Drug_lc") %>%
    left_join(s_skmvl_acute, by="Drug_lc") %>%
    left_join(s_human, by="Drug_lc") %>%
    select(Drug, all_of(stage_levels))

  # long for alluvial
  A <- S %>%
    pivot_longer(cols = all_of(stage_levels), names_to="Stage", values_to="Status") %>%
    mutate(Stage = factor(Stage, levels = stage_levels),
           FlowID = Drug, Weight = 1L)

  library(ggrepel)

  lab_df <- A %>%
    dplyr::count(Stage, Status, name = "n") %>%
    dplyr::group_by(Stage) %>%
    dplyr::arrange(Stage, Status) %>%                # order doesn't really matter (2 strata)
    dplyr::mutate(
      x_num = as.numeric(factor(Stage, levels = stage_levels)),
      ymin  = dplyr::lag(cumsum(n), default = 0),
      ymax  = cumsum(n),
      y_mid = (ymin + ymax) / 2
    ) %>%
    dplyr::ungroup()

  col_top <- if (sex == "male") col_top_male else col_top_female
  fill_map <- c(`Top10` = col_top, `No` = col_no)

  col_top <- if (sex == "male") col_top_male else col_top_female
  fill_map <- c(`Top10` = col_top, `No` = col_no)

  ggplot(A, aes(x = Stage, stratum = Status, alluvium = FlowID, y = Weight, fill = Status)) +
    geom_flow(alpha = 0.6, knot.pos = 0.4) +
    geom_stratum(width = 0.25, color = "grey30") +
    # ---- removed geom_text(stat="stratum", ...) ----
    # labels: white boxes just to the right of each bar
    #geom_label_repel(
    #  data = lab_df,
    #  aes(x = x_num + 0.35, y = y_mid, label = n),    # nudge right of bar
    #  seed = 1, inherit.aes = FALSE,
    #  min.segment.length = 0,
    #  box.padding = 0.15, point.padding = 0.1,
    #  label.size = 0, label.r = unit(0.08, "lines"),
    #  fill = "white", color = "black", size = 3.2,
    #  segment.color = "grey50", segment.size = 0.2,
    #  max.overlaps = Inf
    #) +
    scale_fill_manual(values = fill_map) +
    labs(
      title = paste0("Cross-dataset consistency of mimetic drugs — ", sex),
      subtitle = if (start_from=="union_all")
        "Universe = drugs that are Top-10% in ≥1 timepoint in any stage; each flow is a drug."
      else
        "Start = HEART/PASS1B Top-10% in ≥1 timepoint; each flow is a drug.",
      y = "Drug count", x = NULL, fill = NULL
    ) +
    coord_cartesian(clip = "off") +                   # let labels hang outside
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      plot.margin = margin(5.5, 30, 5.5, 5.5)        # extra right margin for labels
    )

}

#' list consistent drugs.
#' @keywords internal
list_consistent_drugs <- function(processed_tables,
                                  sex = c("male","female"),
                                  tissue_heart = "HEART",
                                  tissue_skmvl = "SKMVL",
                                  tissue_human = "SKMGN",
                                  include_human = TRUE) {
  sex <- match.arg(sex)

  P1B <- processed_tables$PASS1B_mimetic %>% top10_flag()
  P1A <- processed_tables$PASS1AC_mimetic %>% top10_flag()
  HUM <- processed_tables$PRECAWG_mimetic %>% top10_flag()  # Sex == "all"

  stage_any <- function(tbl, tissue, sex_or_all) {
    x <- tbl %>% filter(Tissue == tissue)
    if (!identical(sex_or_all, "all")) x <- x %>% filter(Sex == sex_or_all)
    x %>%
      mutate(Drug_lc = tolower(Drug)) %>%
      group_by(Drug_lc, Drug) %>%
      summarise(any_top = any(Top10, na.rm = TRUE), .groups = "drop")
  }

  heart_train_any <- stage_any(P1B, tissue_heart, sex)   # HEART — PASS1B
  heart_acute_any <- stage_any(P1A, tissue_heart, sex)   # HEART — PASS1AC
  skmvl_train_any <- stage_any(P1B, tissue_skmvl, sex)   # SKMVL — PASS1B
  skmvl_acute_any <- stage_any(P1A, tissue_skmvl, sex)   # SKMVL — PASS1AC
  human_any       <- stage_any(HUM, tissue_human, "all") # HUMAN — PRECAWG

  # Start with one stage, then intersect with others (keep only TRUEs)
  out <- heart_train_any %>% filter(any_top) %>%
    select(Drug_lc, Drug) %>%
    inner_join(heart_acute_any %>% filter(any_top) %>% select(Drug_lc), by="Drug_lc") %>%
    inner_join(skmvl_train_any %>% filter(any_top) %>% select(Drug_lc), by="Drug_lc") %>%
    inner_join(skmvl_acute_any %>% filter(any_top) %>% select(Drug_lc), by="Drug_lc")

  if (include_human) {
    out <- out %>%
      inner_join(human_any %>% filter(any_top) %>% select(Drug_lc), by="Drug_lc")
  }

  out %>%
    distinct(Drug) %>%
    arrange(Drug)
}

tp_order <- c("IPE","0.5h","1.0h","4.0h","7.0h","24.0h","48.0h","1w","2w","4w","8w")

col_male   <- "#2E6FBE"

col_female <- "#CF3A55"

col_all    <- "green3"

#' guess time col.
#' @keywords internal
guess_time_col <- function(df) {
  cands <- c("Timepoint","TP","timepoint","time","Time","Week","visit","Visit","Group","group")
  hit <- cands[cands %in% names(df)]
  if (length(hit) == 0) stop("Couldn't find a time column. Add one of: ", paste(cands, collapse=", "))
  hit[1]
}

#' gather drug rank.
#' @keywords internal
gather_drug_rank <- function(processed_tables, drugs, tissue_heart="HEART", tissue_skmvl="SKMVL", tissue_human="SKMGN") {
  # add stage + species tags + keep only relevant tissues/drugs
  add_block <- function(tbl, stage, species) {
    if (!("Percentile" %in% names(tbl))) stop("Percentile column missing in ", stage)
    time_col <- guess_time_col(tbl)
    tbl %>%
      filter(Tissue %in% c(tissue_heart, tissue_skmvl),
             tolower(Drug) %in% tolower(drugs)) %>%
      mutate(Stage = stage,
             Species = species,
             Time = .data[[time_col]],
             Drug_std = Drug) %>%
      select(Drug_std, Drug, Tissue, Sex, Time, Percentile, Stage, Species)
  }

  P1B <- processed_tables$PASS1B_mimetic
  P1A <- processed_tables$PASS1AC_mimetic
  HUM <- processed_tables$PRECAWG_mimetic
  HUM$Tissue <- rep('SKMVL', nrow(HUM))

  bind_rows(
    add_block(P1B, "Training",  "Rat"),
    add_block(P1A, "Acute",  "Rat"),
    add_block(HUM, "Acute",  "Human")
  ) %>%
    # normalize Drug labels so same case across tables
    group_by(Drug_std) %>% mutate(Drug = first(Drug)) %>% ungroup() %>%
    # order facets: muscle left, heart right
    mutate(Tissue = factor(Tissue, levels = c(tissue_skmvl, tissue_heart)),
           Sex = factor(Sex, levels = c("male","female","all")))
}

#' plot mimetic percentiles.
#' @keywords internal
plot_mimetic_percentiles <- function(processed_tables, drugs = c("crizotinib","alectinib","olaparib",'veliparib', 'troglitazone', 'imatinib', 'estrone', 'dienestrol', 'simvastatin'),
                                     tissue_heart="HEART", tissue_skmvl="SKMVL", tissue_human="SKMGN", tp_order = c("IPE","0.5h","1.0h","4.0h","7.0h","24.0h","48.0h","1w","2w","4w","8w")) {


  D <- gather_drug_rank(processed_tables, drugs, tissue_heart, tissue_skmvl, tissue_human)

  # 2) ENFORCE your exact timepoint order (and keep any unexpected labels at the end):
  present <- unique(as.character(D$Time))
  levels_primary <- tp_order[tp_order %in% present]
  levels_extra   <- setdiff(present, tp_order)  # if any weird labels show up
  D <- D %>%
    mutate(Time = factor(as.character(Time), levels = c(levels_primary, levels_extra), ordered = TRUE))
  # Flag Top10 once here
  D <- D %>%
    mutate(Top10 = is.finite(Percentile) & Percentile <= 10)

  sex_cols <- c(male = col_male, female = col_female, all = col_all)

  ggplot(D, aes(x = Time, y = Percentile,
                group = interaction(Sex, Stage, Species))) +
    # lines by stage (solid ACUTE, dashed TRAIN, dotted HUMAN)
    geom_line(aes(color = Sex, linetype = Stage), alpha = 0.7) +
    # points: single shape 21; border colored by Sex; fill only if Top10
    geom_point(aes(color = Sex,
                   fill  = ifelse(Top10, as.character(Sex), NA_character_)),
               shape = 21, size = 2.8, stroke = 0.9) +
    scale_color_manual(values = sex_cols, drop = FALSE, name = "Sex") +
    scale_fill_manual(values = sex_cols, drop = FALSE, guide = "none") +
    scale_linetype_manual(values = c(Acute = "solid", Training = "22", HUMAN = "dotted"),
                          breaks = c("Acute","Training","HUMAN"), name = "Stage") +
    scale_y_reverse(limits = c(100,0),
                    expand = expansion(mult = c(0.03,0.05)),
                    breaks = c(10,25,50,75,100)) +
    facet_grid(Drug ~ Tissue, scales = "free_x", switch = "y") +
    labs(
      title = "Percentile rank across timepoints for spotlight drugs",
      subtitle = "Border color = sex; filled points = Top-10%; hollow = not Top-10%; line linetype = stage; species not shown",
      x = NULL, y = "% rank (lower is better/more mimetic)"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0),
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )

}

