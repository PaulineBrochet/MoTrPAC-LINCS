source("config/project.R")

# Ortholog priority precedes sequence identity; input row order is retained.
mapping <- data.frame(
  ensembl_gene_id = c("rat1", "rat1", "rat2"),
  hsapiens_homolog_ensembl_gene = c("human_many", "human_one", "human2"),
  hsapiens_homolog_associated_gene_name = c("MANY", "ONE", "TWO"),
  hsapiens_homolog_orthology_type = c("ortholog_one2many", "ortholog_one2one", "ortholog_one2one"),
  hsapiens_homolog_perc_id = c(99, 80, 90))
mapped <- map_rat_to_human(data.frame(feature_id = c("rat2.4", "rat1.2", "unmapped")), mapping)
stopifnot(identical(mapped$HUMAN_ENSEMBL_ID, c("human2", "human_one", NA_character_)))

# Each cohort must contribute its own gene universe, particularly PASS1B.
cohorts <- list(PRECAWG = list(t = data.frame(HUMAN_ENSEMBL_ID = c("a", "b", "c"))),
                PASS1AC = list(t = data.frame(HUMAN_ENSEMBL_ID = c("a", "b"))),
                PASS1B = list(t = data.frame(HUMAN_ENSEMBL_ID = c("b", "c"))))
stopifnot(identical(shared_gene_universe(cohorts, c("a", "b", "c")), "b"))
stopifnot(isTRUE(all.equal(signed_z(c(-1, 0, 1), c(0.05, 1, 0.05)), c(-1, 0, 1) * qnorm(0.975))))

# Gene matching is by identifier rather than row position.
x <- setNames(c(-3, -1, 1, 4), letters[1:4])
m <- cbind(same = x[c(4, 1, 3, 2)], opposite = -x[c(4, 1, 3, 2)])
direct <- compare_signatures(x, m)
stopifnot(isTRUE(all.equal(direct$Spearman, c(1, -1))),
          isTRUE(all.equal(direct$Cosine, c(1, -1))))

# The connectivity implementations remain numerically identical to the source.
genes <- connectivity_module("genes")
stopifnot(isTRUE(all.equal(genes$tau_connectivity_soft(x, x), NA_real_)))
set.seed(1)
x <- setNames(rnorm(100), paste0("gene", 1:100))
stopifnot(isTRUE(all.equal(genes$tau_connectivity_soft(x, x), 1)),
          isTRUE(all.equal(genes$tau_connectivity_soft(x, -x), -1)))

canonical <- function(d) {
  d <- as.data.frame(d)
  d <- d[do.call(order, d), sort(names(d)), drop = FALSE]
  rownames(d) <- NULL
  d
}
if (file.exists(file.path(config$data, "02.LINCS/03.Metadata/MoTrPAC_LINCS_associations.txt"))) {
  associations <- read_tissue_associations(config)
  for (sex in c("male", "female")) {
    scored <- score_tissue_associations(associations[[sex]])
    stopifnot(identical(as.integer(scored$Association_Score),
                        as.integer(associations[[sex]]$Association_Score)))
  }
  curated <- curate_tissue_associations(associations$male, associations$female)
  stopifnot(isTRUE(all.equal(canonical(curated), canonical(associations$final))))
}

archive <- file.path(config$archive, "01.Scripts/02.R_scripts")
if (dir.exists(archive)) {
  files <- c(genes = "Connectivity_score_genes.R",
              gene_benchmarks = "Connectivity_score_genes_controls.R",
              pathways = "Connectivity_score_pathway.R",
              pathway_benchmarks = "Connectivity_score_fgsea_controls.R")
  for (name in names(files)) {
    module <- connectivity_module(name)
    for (expr in parse(file.path(archive, files[[name]]))) {
      if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
          is.call(expr[[3]]) && "function" %in% all.names(expr[[3]])) {
        original <- eval(expr[[3]])
        extracted <- get(as.character(expr[[2]]), envir = module)
        stopifnot(identical(formals(original), formals(extracted)),
                  identical(body(original), body(extracted)))
      }
    }
  }
}

if (file.exists(file.path(config$results, "09.ML_analysis/MoTrPAC_PASS1B/Mimetic/control_scores_long__global.tsv"))) {
  predictions <- read_drug_predictions(config)
  annotations <- read_table("config/drug_annotations.tsv")
  persistent <- persistent_training_drugs(predictions$PASS1B_mimetic)
  selected <- persistent[tolower(persistent$Drug) %in% tolower(annotations$Drug), ]
  stopifnot(length(unique(selected$Drug)) == 16L)
}

cat("Preparation, identifier alignment, connectivity, and tissue-mapping checks passed.\n")
