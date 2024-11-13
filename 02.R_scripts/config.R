#########################
# Normalized data files #
#########################

# Muscle normalization files
NORM_DATA_MUSCLE_TRANSCRIPTO_FILE = data.frame(fread("../00.Data/transcriptomics/qc-norm/human-precovid-sed-adu_t06-muscle_transcript-rna-seq_qc-norm_log-cpm_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)
NORM_DATA_MUSCLE_PROTEO_PR_FILE = data.frame(fread("../00.Data/proteomics/qc-norm/human-precovid-sed-adu_t10-muscle_prot-pr_qc-norm_log2-mn_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)
NORM_DATA_MUSCLE_PROTEO_PH_FILE = data.frame(fread("../00.Data/proteomics/qc-norm/human-precovid-sed-adu_t10-muscle_prot-ph_qc-norm_log2-mn_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)

# Blood normalization files
NORM_DATA_MUSCLE_TRANSCRIPTO_FILE = data.frame(fread("../00.Data/transcriptomics/qc-norm/human-precovid-sed-adu_t04-blood-rna_transcript-rna-seq_qc-norm_log-cpm_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)



#################
# DE data files #
#################

# Heart DE files
DE_DATA_HEART_TRANSCRIPTO_FILE = TRNSCRPT_HEART_DA
DE_DATA_HEART_PROTEO_PR_FILE = PROT_HEART_DA
DE_DATA_HEART_METABOLOMIC_FILE = METAB_HEART_DA
DE_DATA_HEART_METHYLOMIC_FILE = data.frame(fread('../00.Data/motrpac-data-download-b5f24a254ecd7d494f76130e6dbd06be/pass1b-06/analysis/epigenomics/epigen-rrbs/dea/pass1b-06_t58-heart_epigen-rrbs_timewise-dea-fdr_20211006.txt', sep = '\t', header = TRUE), check.names = FALSE)
DE_DATA_HEART_ATAC_SEQ_FILE = data.frame(fread('../00.Data/motrpac-data-download-b5f24a254ecd7d494f76130e6dbd06be/pass1b-06/analysis/epigenomics/epigen-atac-seq/dea/pass1b-06_t58-heart_epigen-atac-seq_timewise-dea-fdr_20211005.txt', sep = '\t', header = TRUE), check.names = FALSE)
DE_DATA_HEART_PROTEO_AC_FILE = ACETYL_HEART_DA
DE_DATA_HEART_PROTEO_PH_FILE = PHOSPHO_HEART_DA
DE_DATA_HEART_PROTEO_UB_FILE = UBIQ_HEART_DA


