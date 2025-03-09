import pandas as pd
import numpy as np
from scipy.stats import wilcoxon
import sys

def compute_zscore(expression_data_file, metadata_file, gene_metadata_file, dataset_type, output_file):
    print(f"Running compute_zscore with dataset_type: {dataset_type}")

    # Read expression data
    sep_char = "," if expression_data_file.endswith(".csv") else "\t"
    
    # Read data with the first column as index (ensuring it's a string)
    data = pd.read_csv(expression_data_file, sep=sep_char, dtype=str)

    if dataset_type == "LINCS":
        # Ensure first column is treated as Gene_ID and convert values to numeric
        first_col_name = data.columns[0]
        data.set_index(first_col_name, inplace=True)
        data.index = data.index.astype(str)  # Ensure Gene_IDs are treated as strings

    # Convert expression values to float (while keeping index intact)
    data = data.apply(pd.to_numeric, errors="coerce")

    # Read metadata
    sep_meta = "," if metadata_file.endswith(".csv") else "\t"
    metadata = pd.read_csv(metadata_file, sep=sep_meta, dtype=str)
    metadata["Sex"] = metadata["Sex"].fillna("None")

    # Ensure metadata sample names and data column names are strings
    metadata["Sample"] = metadata["Sample"].astype(str).str.strip()
    data.columns = data.columns.astype(str).str.strip()

    # **Filter metadata to retain only samples present in expression matrix**
    metadata = metadata[metadata["Sample"].isin(data.columns)]

    # Ensure data only includes valid samples
    data = data[metadata["Sample"]]  # Keep only columns available in metadata
    # Ensure metadata has required columns
    if "Sample" not in metadata.columns or "Group" not in metadata.columns:
        raise ValueError("Metadata file must contain 'Sample' and 'Group' columns")

    # Extract control samples
    control_samples = metadata.loc[metadata["Group"] == "control", "Sample"]
    control_data = data[control_samples]
    if control_data.shape[1] == 0:
        raise ValueError("No matching control samples found in expression data!")

    control_mean = control_data.mean(axis=1, skipna=True)
    control_sd = control_data.std(axis=1, skipna=True)

    # Compute case means & adjusted scores
    case_metadata = metadata[metadata["Group"] != "control"]
    case_metadata = case_metadata.groupby(["Group", "Covariables", "Sex"])

    results = {}

    for (Group, Covariables, Sex), case_samples in case_metadata:
        case_sample_ids = case_samples["Sample"].values
        case_data = data[case_sample_ids]
        if case_data.shape[1] > 1:
            case_mean = case_data.mean(axis=1, skipna=True)
            z_scores = (case_mean - control_mean) / control_sd

            # Compute Wilcoxon p-values
            p_values = []
            for gene in data.index:
                try:
                    case_vals = case_data.loc[gene].dropna()
                    control_vals = control_data.loc[gene].dropna()

                    # Ensure both case and control have the same index
                    common_index = case_vals.index.intersection(control_vals.index)
                    case_vals = case_vals.loc[common_index]
                    control_vals = control_vals.loc[common_index]

                    # Debugging Prints
                    if gene in data.index[:5]:  # Print only for first 5 genes
                        print(f"🔹 Gene: {gene}")
                        print(f"🔹 Case values ({len(case_vals)} samples): {case_vals.values}")
                        print(f"🔹 Control values ({len(control_vals)} samples): {control_vals.values}")

                    # Check if Wilcoxon can be computed
                    if len(case_vals) < 2 or len(control_vals) < 2:
                        print("⚠️ Skipping Wilcoxon: Not enough values")
                        p_val = 1.0  # Too few values
                    elif np.all(case_vals == control_vals):
                        print("⚠️ Skipping Wilcoxon: Identical values")
                        p_val = 1.0  # Identical values
                    else:
                        p_val = wilcoxon(case_vals, control_vals, alternative="two-sided")[1]
                        print(f"✅ Wilcoxon p-value: {p_val}")

                    # Ensure no zero p-values (log(0) issue)
                    p_val = max(p_val, 1e-300)

                except Exception as e:
                    print(f"⚠️ Warning: Wilcoxon failed for {gene} - {str(e)}")
                    p_val = 1.0  # Assign a default non-significant value

                p_values.append(p_val)

            p_values = np.array(p_values)


            # Convert to NumPy array and fix zero p-values
            p_values = np.array(p_values)
            p_values[p_values == 0] = 1e-300  # Avoid log(0) errors


            # Compute Adjusted Scores: Z × -log10(P)
            transformed_scores = z_scores * -np.log10(p_values)
            transformed_scores = transformed_scores.fillna(0)  # Replace NaNs with 0

            col_name = f"{Group}_{Sex}_{Covariables}"
            results[col_name] = transformed_scores

    # Convert results to DataFrame and ensure Gene_ID is included
    results_df = pd.DataFrame(results, index=data.index).reset_index()

    if dataset_type == "LINCS":
       results_df.rename(columns={"rid": "Gene_ID"}, inplace=True)
    else:
        results_df.rename(columns={"index": "Gene_ID"}, inplace=True)  # Ensure Gene_ID column is correctly labeled

    # Convert to human gene symbols if LINCS
    # if dataset_type == "LINCS":
    #     gene_metadata = pd.read_csv(gene_metadata_file, sep="\t", dtype=str)
    #     gene_metadata = gene_metadata.rename(columns={"gene_id": "Gene_ID"})
    #     results_df = results_df.merge(gene_metadata[["Gene_ID", "gene_symbol"]], on="Gene_ID", how="left")
    #     results_df["Gene_ID"] = results_df["gene_symbol"].fillna(results_df["Gene_ID"])
    #     results_df.drop(columns=["gene_symbol"], inplace=True)

    # Save results (ensure Gene_ID is the first column)
    results_df.to_csv(output_file, sep="\t", index=True, na_rep="NA")


if __name__ == "__main__":
    try:
        expression_data_file = snakemake.input["expression_data_file"]
        metadata_file = snakemake.input["metadata_file"]
        gene_metadata_file = snakemake.input["gene_metadata_file"]
        output_file = snakemake.output[0]
        dataset_type = snakemake.params["dataset_type"]
    except NameError:
        raise RuntimeError("This script must be executed via Snakemake")

    compute_zscore(expression_data_file, metadata_file, gene_metadata_file, dataset_type, output_file)
