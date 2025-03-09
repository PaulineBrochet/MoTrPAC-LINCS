import pandas as pd
import numpy as np
from scipy.stats import ranksums
from snakemake import snakemake

def compute_zscore(expression_data_file, metadata_file, gene_metadata_file, data_type, output_file):
    print(f"Running compute_zscore with data_type: {data_type}")

    # Read expression data
    sep_char = ',' if expression_data_file.endswith('.csv') else '\t'
    data = pd.read_csv(expression_data_file, sep=sep_char, index_col=0)

    # Read metadata
    metadata = pd.read_csv(metadata_file, sep=sep_char)

    if "Sample" not in metadata.columns or "Group" not in metadata.columns:
        raise ValueError("Error: Metadata file must contain 'Sample' and 'Group' columns")

    # Extract control samples
    control_samples = metadata.loc[metadata["Group"] == "control", "Sample"]
    control_data = data.loc[:, data.columns.intersection(control_samples)]

    if control_data.shape[1] == 0:
        raise ValueError("Error: No matching control samples found in expression data!")

    # Compute control mean and standard deviation
    control_mean = control_data.mean(axis=1)
    control_sd = control_data.std(axis=1, ddof=0)  # ddof=0 for population std dev

    # Prepare case samples
    case_metadata = metadata.loc[metadata["Group"] != "control"].groupby(["Group", "Covariables", "Sex"])["Sample"].apply(list).reset_index()

    results = {}

    for _, row in case_metadata.iterrows():
        group, covariables, sex, case_samples = row["Group"], row["Covariables"], row["Sex"], row["Sample"]
        sample_cols = [col for col in case_samples if col in data.columns]

        if len(sample_cols) == 0:
            continue

        # Compute case mean
        case_mean = data[sample_cols].mean(axis=1)

        # Compute Z-score
        z_scores = (case_mean - control_mean) / control_sd

        # Compute Wilcoxon p-values efficiently
        p_values = []
        for gene in data.index:
            control_vals = control_data.loc[gene].dropna().values
            case_vals = data.loc[gene, sample_cols].dropna().values

            if len(control_vals) > 0 and len(case_vals) > 0:
                _, pval = ranksums(control_vals, case_vals)
            else:
                pval = np.nan

            p_values.append(pval)

        p_values = np.array(p_values)

        # Transform scores: Z × -log10(P)
        transformed_scores = z_scores * -np.log10(p_values)
        transformed_scores.replace(np.nan, 0, inplace=True)  # Replace NaN with 0

        colname = f"{group}_{sex}_{covariables}"
        results[colname] = transformed_scores

    # Convert results dictionary to DataFrame
    adj_scores_matrix = pd.DataFrame(results)
    adj_scores_matrix.insert(0, "Gene_ID", data.index)

    # Read gene metadata for conversion
    gene_metadata = pd.read_csv(gene_metadata_file, sep='\t')
    gene_metadata.rename(columns={'gene_id': 'Gene_ID'}, inplace=True)

    if data_type == 'LINCS':
        adj_scores_matrix = adj_scores_matrix.merge(gene_metadata[['Gene_ID', 'gene_symbol']], on='Gene_ID', how='left')
        adj_scores_matrix.drop(columns=['Gene_ID'], inplace=True)
        adj_scores_matrix.rename(columns={'gene_symbol': 'Gene_ID'}, inplace=True)
    else:
        rat_to_human = gene_metadata[['RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL']].drop_duplicates()
        rat_to_human.rename(columns={'RAT_ENSEMBL_ID': 'Gene_ID'}, inplace=True)
        adj_scores_matrix = adj_scores_matrix.merge(rat_to_human, on='Gene_ID', how='left')
        adj_scores_matrix.drop(columns=['Gene_ID'], inplace=True)
        adj_scores_matrix.rename(columns={'HUMAN_ORTHOLOG_SYMBOL': 'Gene_ID'}, inplace=True)

    # Save output
    adj_scores_matrix.to_csv(output_file, sep='\t', index=False, na_rep="NA")

# **Run Snakemake Input Parameters**
expression_data_file = snakemake.input["expression_data_file"]
metadata_file = snakemake.input["metadata_file"]
gene_metadata_file = snakemake.input["gene_metadata_file"]
data_type = snakemake.params["dataset_type"]
output_file = snakemake.output[0]

compute_zscore(expression_data_file, metadata_file, gene_metadata_file, data_type, output_file)
