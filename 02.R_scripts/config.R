#########################
# Normalized data files #
#########################

###### Human

# Transcriptomic
HUMAN_NORM_DATA_MUSCLE_TRANSCRIPTO_FILE = data.frame(fread("../00.Data/transcriptomics/qc-norm/human-precovid-sed-adu_t06-muscle_transcript-rna-seq_qc-norm_log-cpm_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)
NORM_DATA_BLOOD_TRANSCRIPTO_FILE = data.frame(fread("../00.Data/transcriptomics/qc-norm/human-precovid-sed-adu_t04-blood-rna_transcript-rna-seq_qc-norm_log-cpm_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)

# Proteomic
HUMAN_NORM_DATA_MUSCLE_PROTEO_PR_FILE = data.frame(fread("../00.Data/proteomics/qc-norm/human-precovid-sed-adu_t10-muscle_prot-pr_qc-norm_log2-mn_v1.0.txt", sep = '\t', header = TRUE), check.names = FALSE)


###### Human
NORM_DATA_HEART_TRANSCRIPTO_FILE = TRNSCRPT_HEART_NORM_DATA
NORM_DATA_HEART_PROTEO_PR_FILE = PROT_HEART_NORM_DATA

NORM_DATA_SKMGN_TRANSCRIPTO_FILE = TRNSCRPT_SKMGN_NORM_DATA
NORM_DATA_SKMGN_PROTEO_PR_FILE = PROT_SKMGN_NORM_DATA

NORM_DATA_SKMVL_TRANSCRIPTO_FILE = TRNSCRPT_SKMVL_NORM_DATA
