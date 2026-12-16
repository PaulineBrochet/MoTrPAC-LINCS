source("config/project.R")
# Nested knitr calls can open devices; keep those test-only devices in memory.
options(device = function(...) grDevices::pdf(file = NULL))

# A report opened with rerun=false must override a child's true default.
fixture <- tempfile(fileext = ".qmd")
writeLines(c("---", "params:", "  rerun: true", "---",
  "```{r}", "#| eval: false", "stop('Disabled R chunk executed')", "```",
  "```{bash}", "#| eval: false", "exit 42", "```",
  "```{r}", "if (isTRUE(params$rerun)) stop('Heavy computation executed')",
  "cat('Cached output only')", "```"), fixture)
device <- tempfile(fileext = ".pdf")
grDevices::pdf(device)
old <- knitr::opts_chunk$get("error")
knitr::opts_chunk$set(error = FALSE)
output <- knit_section(fixture, rerun = FALSE)
knitr::opts_chunk$set(error = old)
grDevices::graphics.off()
unlink(c(fixture, device))
stopifnot(any(grepl("Cached output only", output)))

# Newly prepared outputs take precedence over the original saved inputs.
cached <- config
cache_root <- tempfile()
cached$prepared <- file.path(cache_root, "Prepared")
cached$analysis$tissue_cell_mapping <- file.path(cache_root, "Tissue_cell_mapping")
dir.create(file.path(cached$prepared, "01.Signatures"), recursive = TRUE)
path <- file.path(cached$prepared, "01.Signatures/PRECAWG.rds")
saveRDS(list(cached = TRUE), path)
stopifnot(identical(unname(motrpac_signature_paths(cached)["PRECAWG"]), path),
          isTRUE(read_motrpac_signatures(cached)$PRECAWG$cached))
dir.create(file.path(cached$analysis$tissue_cell_mapping, "Tables"), recursive = TRUE)
saveRDS(list(male = "cached", female = "cached", final = "cached"),
        file.path(cached$analysis$tissue_cell_mapping, "Tables/associations.rds"))
stopifnot(identical(read_tissue_associations(cached)$final, "cached"))
unlink(cache_root, recursive = TRUE)

cat("Report execution guards and cached-input precedence checks passed.\n")
