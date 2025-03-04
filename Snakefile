# gcloud compute scp --recurse ~/Desktop/MoTrPAC_LINCS/01.Scripts pb-lincs:/home/paulinebrochet/rstudio_home --project=motrpac-portal-dev --zone=us-central1-f



/home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

# Configuration file
configfile: "02.Config/config.yaml"

# Rules
include: "03.Rules/01.RNAsequencing_analysis.smk"
include: "03.Rules/02.Tissue_methylation_analysis.smk"
include: "03.Rules/03.Blood_methylation_analysis.smk"

# Function to parse the analysis comparison file
def get_comparisons(wildcards):
    import pandas as pd
    df = pd.read_csv("analyses_comparisons.tsv", sep="\t")
    return df.apply(lambda row: f"{row.LINCS_cell_lines}_{row.Bulk_data}", axis=1).tolist()

# Read unique LINCS cell lines
def get_lincs(wildcards):
    import pandas as pd
    df = pd.read_csv("analyses_comparisons.tsv", sep="\t")
    return df["LINCS_cell_lines"].unique().tolist()

# Read unique bulk data
def get_bulk(wildcards):
    import pandas as pd
    df = pd.read_csv("analyses_comparisons.tsv", sep="\t")
    return df["Bulk_data"].unique().tolist()

# Get origins
def get_origins(wildcards):
    import pandas as pd
    df = pd.read_csv("analyses_comparisons.tsv", sep="\t")
    return df["Origine"].unique().tolist()

# All steps
rule all:
    input:
        ### RNA-seq steps
            # Include all fastQC analysis on raw data
        multiqc_raw = expand("{path}/01.QualityControl/01.fastQC/multiqc/multiqc_report.html", path = config["path"]["result"]["RNAseq"])
            # Include quality control of all preprocessed steps : trimming, alignment, gene quantification
        multiqc = expand("{path}/01.QualityControl/Total_QC/multiqc_report.html", path = config["path"]["result"]["RNAseq"]),
            # Not necessary, include gene normalization and differential expression test, for each phenotype of interest
        degs = expand("{path}/04.Differential_expression/{test}/DEGs_test.tab", path = config["path"]["result"]["RNAseq"], test=TEST),
            # Deconvolution analysis to identify cell proportion in heart tissue samples
        cellProportion = expand("{path}/06.cellTypeProportion/{test}/All_enrichment.tab", path = config["path"]["result"]["RNAseq"], test = TEST),

        ### Tissue methylation steps
            # Include all tissue methylation steps : quality control, normalization, batch effect correction, differential methylation position test, differential methylation region test (necessite DEGs results)
        dmr = expand("{path}/05.DMR/myDMR_DEG.bed", path = config["path"]["result"]["Tissue_methylation"]),
       
        ### Transcription factor analysis steps
            # Include ReMap database subsetting, OLOGRAM pairwise and OLOGRAM N-wise analysis 
        ologramGraph = expand("{path}/06.TF/05.OlogramNwise/Ologram_finalGraph.pdf", path = config["path"]["result"]["Tissue_methylation"]),

        ### Need to add JASPAR analysis ###

        ### Blood methylation steps
            # Include all blood methylation steps : quality control, normalization, batch effect correction, differential methylation position test
        dmp_blood = expand("{path}/04.DMP/modCCC_sevCCC.tab", path = config["path"]["result"]["Blood"]["Blood_methylation"])

        ### Need to add biomarker analysis ###