# MoTrPAC–LINCS

Identify candidate exercise-mimetic compounds by comparing human and rat exercise-response signatures from MoTrPAC with drug-induced gene-expression signatures from LINCS/CMap.

## Analyses

1. [Gene mapping](analyses/01_gene_mapping.qmd): harmonize gene identifiers and prepare exercise-response signatures.
2. [Tissue and cell mapping](analyses/02_tissue_cell_mapping.qmd): relate MoTrPAC tissues to LINCS cell models using control expression, tissue markers and annotations.
3. [Conventional approaches](analyses/03_conventional_approaches.qmd): compare responses at the gene, pathway and transcription-factor levels, with results grouped by dataset.
4. [Encoder](analyses/04_encoder.qmd): learn drug-response representations, score exercise queries and summarize priorities across cohorts and training weeks.
5. [Benchmark](analyses/05_benchmark.qmd): compare retrieval performance using external perturbation and bulk-tissue controls.
6. [Case studies](analyses/06_case_studies.qmd): inspect cardiac patterns and specific compound examples.

## Organization

```text
MoTrPAC_LINCS/
  report.html
  00.Data/                        Original data and prepared inputs
  01.Scripts/                     This code repository
    analyses/                    Six editable Quarto analysis notebooks
    R/                           Functions grouped by analysis
    python/                      Data parsing, training and prediction
    config/                      Setup and annotations
    tests/                       Validation checks
    report.qmd                   Combined report source
    report.scss                  Report appearance
  02.Results/
    01.Gene_mapping/
    02.Tissue_cell_mapping/
    03.Conventional_approaches/
      01.Gene_level/
      02.Pathway_level/
      03.TF_level/
    04.Encoder/
    05.Benchmark/
    06.Case_studies/
  99.Archive/                     Previous layouts, source files and transfers
```

Conventional results are grouped by representation, then dataset (PRECAWG, PASS1AC, PASS1B, LINCS, Knowles or Bulk). Each dataset contains its relevant enrichment, connectivity, evaluation tables or figures. Encoder checkpoints and predictions stay with the encoder analysis; comparison figures and individual compound examples have their own analysis folders. Paths are defined in `R/project.R`.

## Data and saved results

This repository contains the analysis code and small annotation tables. Data,
fitted models and result files are stored outside the Git checkout. To use the
existing paths, clone the repository into the `01.Scripts` folder shown above
and provide the corresponding `00.Data` and `02.Results` folders. Set
`MOTRPAC_WORKSPACE` to use a different parent project directory.

The human MoTrPAC workflow uses gene-by-contrast differential-expression summary
statistics and prepared condition-level queries. Individual-level human
MoTrPAC expression and phenotype files are not inputs to the current pipeline.
Rat control expression and LINCS cell-model profiles are used for tissue mapping.

Rendering the complete report requires the saved cohort summaries, conventional
evaluations, figures, six encoder runs and exercise prediction tables. A fresh
code-only clone will need these files before it can render the full report.
Training a new encoder additionally requires the LINCS expression matrix and
profile metadata specified in `R/project.R`.

## Running the analysis

Requires R, Python and Quarto. From `01.Scripts`:

```sh
Rscript config/install.R
python3 -m pip install -r python/requirements.txt
quarto render
```

The combined report is written to `../report.html`. Figures generated during rendering are saved in their analysis results folders and embedded in the HTML. Edit the introduction in `report.qmd` and the analysis text in `analyses/`, then render again.

By default, `rerun: false` reuses saved inputs and numerical results. Full enrichment, encoder training and prediction have additional switches. Set `MOTRPAC_PYTHON` when using a dedicated Python environment. The original saved evaluations and model checkpoints are preserved; the report distinguishes encoder learnability from external retrieval performance.

## Validation and project status

Run these checks from `01.Scripts` after installing the dependencies. The encoder
path check and saved-result checks require the local data/results described above.

```sh
Rscript tests/test_preparation.R
Rscript tests/test_report.R
Rscript tests/test_encoder.R
python3 -m unittest discover -s tests -p 'test_*.py'
```

The code has been checked with R 4.5.2, Python 3.11.6 and Quarto 1.10.18;
encoder smoke tests use PyTorch 2.4.1. Dependency versions are not locked.

This is an ongoing research project. The notebooks document the scope of each
evaluation and the exploratory plots that still need review. Normal rendering
does not repeat model training or recompute the saved scientific results.
