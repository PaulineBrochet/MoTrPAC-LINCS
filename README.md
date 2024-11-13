# MoTrPAC-LINCS

The purpose of this study is to identify physical exercise-mimetic drugs using LINCS database.

Usefull links:
- (LINCS datasets)[https://lincsproject.org/LINCS/centers/data-and-signature-generating-centers/lincs-transcriptomics]
- (LINCS level descriptions)[https://clue.io/connectopedia/data_levels]
- (LINCS download page for transcriptomics data)[https://clue.io/data/CMap2020#LINCS2020]

Ideas to perform the association:
- LINCS-base:
    - Starting by perform a 'simple' correlation between LINCS signature and MoTrPAC genes/proteins
    - Unsupervised analysis (PCA, NMF...)
- MoTrPAC-base:
    - Identify signature of training impact
        - Clustering analysis
        - Correlation with clinical data (VO2max...)
    - Integrate this signatures with LINCS signatures
        - Signature Commons (SigCom) LINCS search engine (REST API)
        - Other method?


# Expected plan for the paper

This plan is expected to change, depending on the results

## 1st part:

Human and rat acute exercise (PRECOV and PASS1A/C):
- Human: muscle and blood
- Rat: ?
- Multi-species comparison with muscle and blood

## 2nd part:

Rat chronic exercise

## 3nd part:

Application to diseases:
- Diseases known to be affected by identified drugs
- Gene/protein opposite effect with diseases (paper PASS1B heart companion, others non-cardiac diseases? Depending of the results)