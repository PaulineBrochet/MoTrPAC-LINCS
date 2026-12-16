#' Plot the overview of top-ranked drug sets.
#' @param PRECAWG Human acute prediction table.
#' @param PASS1AC Rat acute prediction table.
#' @param PASS1B Rat training prediction table.
#' @return ggplot object.
plot_drug_overview <- function(PRECAWG, PASS1AC, PASS1B) {


suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(purrr); library(ggtext)
})

# -------------------- settings --------------------
tissue_order <- c("BAT","WATSC","COLON","SMLINT","HIPPOC","HYPOTH","CORTEX",
                  "KIDNEY","LIVER","LUNG","SKMGN","SKMVL","HEART","VENACV",
                  "SPLEEN","BLOOD","OVARY","TESTES","ADRNL")

row_order <- c("Common",
               "Endurance training | Rat",
               "Common acute exercise",
               "Acute exercise | Rat",
               "Acute exercise | Human")

common_rows <- c("Common acute exercise", "Common")

# per-row palettes (low→high within row)
pal_green  <- colorRampPalette(c("#e5f5e0", "#31a354"))   # Acute | Human
pal_blue   <- colorRampPalette(c("#deebf7", "#3182bd"))   # Acute | Rat
pal_orange <- colorRampPalette(c("#fee6ce", "#e6550d"))   # Endurance | Rat
pal_red    <- colorRampPalette(c("#fee0d2", "#cb181d"))   # both "common" rows

# -------------------- helpers --------------------
#' Retain the top-ranked compound fraction within each condition.
#' @keywords internal
top10_by_condition <- function(df, drop_during = FALSE) {
  if (drop_during) df <- df %>% filter(!grepl("during", Column_name, ignore.case = TRUE))
  df %>%
    mutate(Tissue = sub("_.*$", "", Column_name)) %>%
    group_by(Column_name) %>%
    slice_max(order_by = Score, prop = 0.10, with_ties = TRUE) %>%
    ungroup()
}
#' Collect unique top-ranked compounds for each tissue.
#' @keywords internal
per_tissue_sets <- function(df_top) {
  df_top %>%
    group_by(Tissue) %>%
    summarise(drug_set = list(unique(Drug)), .groups = "drop") %>%
    mutate(n = lengths(drug_set))
}

# -------------------- per-dataset sets --------------------
pre_sets <- PRECAWG %>% top10_by_condition(TRUE)  %>% per_tissue_sets() %>% mutate(Dataset = "HumanAcute")
ac_sets  <- PASS1AC %>% top10_by_condition(FALSE) %>% per_tissue_sets() %>% mutate(Dataset = "RatAcute")
b_sets   <- PASS1B  %>% top10_by_condition(FALSE) %>% per_tissue_sets() %>% mutate(Dataset = "Endurance")

all_sets <- bind_rows(pre_sets, ac_sets, b_sets) %>%
  complete(Dataset, Tissue = tissue_order, fill = list(drug_set = list(NULL), n = NA_integer_))

S_pre <- all_sets %>% filter(Dataset == "HumanAcute") %>% select(Tissue, drug_set, n)
S_ac  <- all_sets %>% filter(Dataset == "RatAcute")   %>% select(Tissue, drug_set, n)
S_b   <- all_sets %>% filter(Dataset == "Endurance")  %>% select(Tissue, drug_set, n)

# -------------------- overlaps --------------------
# Common acute exercise (only where BOTH are present; else NA later)
overlap_acute <- S_pre %>%
  inner_join(S_ac, by = "Tissue", suffix = c("_pre", "_ac")) %>%
  mutate(inter = map2(drug_set_pre, drug_set_ac, intersect),
         n = lengths(inter)) %>%
  select(Tissue, n) %>%
  right_join(tibble(Tissue = tissue_order), by = "Tissue") %>%
  mutate(row = "Common acute exercise")

# Common across the three datasets (intersection if >=2 datasets present; else NA later)
avail_sets <- bind_rows(
  S_pre %>% mutate(src = "HumanAcute"),
  S_ac  %>% mutate(src = "RatAcute"),
  S_b   %>% mutate(src = "Endurance")
)

overlap_all3 <- avail_sets %>%
  filter(!is.na(n)) %>%
  group_by(Tissue) %>%
  summarise(
    k = n(),
    inter = if (k >= 2) list(Reduce(intersect, drug_set)) else list(NULL),
    n = ifelse(k >= 2, lengths(inter), NA_integer_),
    .groups = "drop"
  ) %>%
  right_join(tibble(Tissue = tissue_order), by = "Tissue") %>%
  mutate(row = "Common")

# dataset rows
rows_tbl <- all_sets %>%
  mutate(row = recode(Dataset,
                      HumanAcute = "Acute exercise | Human",
                      RatAcute   = "Acute exercise | Rat",
                      Endurance  = "Endurance training | Rat")) %>%
  select(Tissue, row, n)

# -------------------- assemble --------------------
main_df <- bind_rows(
  overlap_all3,
  rows_tbl,
  overlap_acute
) %>%
  mutate(
    Tissue = factor(Tissue, levels = tissue_order),
    row    = factor(row, levels = row_order)
  )

# presence flags (to blank tiles where dataset is missing)
present_flags <- all_sets %>%
  mutate(present = !is.na(n)) %>%
  select(Dataset, Tissue, present) %>%
  pivot_wider(names_from = Dataset, values_from = present,
              values_fill = FALSE, names_prefix = "has_")

# BLANK where data truly missing
main_df <- main_df %>%
  left_join(present_flags, by = "Tissue") %>%
  mutate(
    datasets_present = has_HumanAcute + has_RatAcute + has_Endurance,
    n = case_when(
      # acute rows blank if that dataset missing
      row == "Acute exercise | Human" & !has_HumanAcute ~ NA_integer_,
      row == "Acute exercise | Rat"   & !has_RatAcute   ~ NA_integer_,
      # common acute requires BOTH present
      row == "Common acute exercise"  & !(has_HumanAcute & has_RatAcute) ~ NA_integer_,
      # common across 3 requires at least TWO present
      row == "Common" & datasets_present < 2 ~ NA_integer_,
      TRUE ~ n
    )
  )

# -------------------- per-row scaling + labels --------------------
main_df <- main_df %>%
  group_by(row) %>%
  mutate(
    row_min = suppressWarnings(min(n, na.rm = TRUE)),
    row_max = suppressWarnings(max(n, na.rm = TRUE)),
    row_min = ifelse(is.infinite(row_min), NA, row_min),
    row_max = ifelse(is.infinite(row_max), NA, row_max),
    frac    = ifelse(is.na(n) | is.na(row_min) | is.na(row_max) | row_max == row_min,
                     NA_real_, (n - row_min)/(row_max - row_min))
  ) %>%
  ungroup() %>%
  mutate(
    fill_hex = case_when(
      row == "Acute exercise | Human"                      & !is.na(frac) ~ pal_green(100)[floor(frac*99)+1],
      row == "Acute exercise | Rat"                        & !is.na(frac) ~ pal_blue(100)[floor(frac*99)+1],
      row == "Endurance training | Rat"                    & !is.na(frac) ~ pal_orange(100)[floor(frac*99)+1],
      row %in% c("Common acute exercise",
                 "Common")       & !is.na(frac) ~ pal_red(100)[floor(frac*99)+1],
      TRUE ~ NA_character_
    ),
    label    = ifelse(is.na(n), "", sprintf("%d", n)),
    lab_face = ifelse(row %in% common_rows, "bold", "plain")
  )

# -------------------- plot --------------------
p <- ggplot(main_df, aes(x = Tissue, y = row)) +
  geom_tile(aes(fill = fill_hex), color = "white", linewidth = 0.5, show.legend = FALSE) +
  scale_fill_identity(na.value = "white") +
  geom_text(aes(label = label, fontface = lab_face), size = 3.8, na.rm = TRUE) +
  # Preserve the configured tissue order.
  scale_x_discrete(limits = tissue_order, drop = FALSE) +
  scale_y_discrete(
    limits = row_order,
    labels = function(lab) ifelse(lab %in% common_rows, paste0("<b>", lab, "</b>"), lab)
  ) +
  labs(x = NULL, y = NULL,
       title = "Top-10% unique drugs by tissue\nRow colors scaled within row; red rows are intersections") +
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 40, hjust = 1),
    plot.title = element_text(face = "bold"),
    axis.text.y = ggtext::element_markdown()
  )

  p
}

