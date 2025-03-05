import os
import pandas as pd
from cmapPy.pandasGEXpress.parse import parse
import gc

# Paths
gctx_folder = "../../00.Data/02.LINCS/00.Gcp/"
metadata_file = "../../00.Data/02.LINCS/02.Metadata/instinfo_beta.txt"
output_folder = "../../00.Data/02.LINCS/01.Cell_lines_level_3/"
summary_file = os.path.join(output_folder, "summary_table.csv")

# Ensure output directory exists
os.makedirs(output_folder, exist_ok=True)

# List of target cell lines
target_cell_lines = {"HUH7"}

# Read metadata
metadata = pd.read_csv(metadata_file, sep="\t", usecols=["sample_id", "cell_iname"])
metadata = metadata[metadata["cell_iname"].isin(target_cell_lines)]

# Define the control file as the base dataset
base_gctx_file = "level3_beta_ctl_n188708x12328.gctx"
base_gctx_path = os.path.join(gctx_folder, base_gctx_file)

# List all other GCTX files
gctx_files = sorted([f for f in os.listdir(gctx_folder) if f.endswith(".gctx") and f != base_gctx_file])

# **Step 1: Initialize with Control Data**
if os.path.exists(base_gctx_path):
    print(f"Initializing with control file: {base_gctx_file}...")

    # **Step 1.1: Extract all available gene IDs ('rid')**
    gct_object = parse(base_gctx_path, rid=None, cid=None, make_multiindex=False)
    
    # Check available columns in row_metadata_df
    print("Available columns in row_metadata_df:", gct_object.row_metadata_df.columns)

    # Ensure 'rid' is correctly extracted and treated as a string
    rid_values = gct_object.row_metadata_df["rid"].astype(str).str.strip()

    # **Step 1.2: Reload data with explicit rid list to ensure it's included**
    gct_object = parse(base_gctx_path, rid=rid_values.tolist(), cid=None, make_multiindex=False)
    gct_data = gct_object.data_df  # Keep gene expression data

    # Set gene IDs as index
    gct_data.index = rid_values

    # Convert sample IDs to string
    gct_data.columns = gct_data.columns.astype(str)

    # Save the control data as the base file
    output_file = os.path.join(output_folder, f"HUH7.csv")
    gct_data.to_csv(output_file)

    # **Store the gene list for alignment**
    gene_list = gct_data.index.tolist()

    print(f"Control dataset saved from {base_gctx_file}.\n")

else:
    print(f"Error: Base control file {base_gctx_file} not found!")
    exit(1)

# **Step 2: Loop Over Remaining GCTX Files and Merge**
for gctx_file in gctx_files:
    print(f"Processing {gctx_file}...")

    gctx_path = os.path.join(gctx_folder, gctx_file)

    # **Step 2.1: Extract all available gene IDs ('rid')**
    gct_object = parse(gctx_path, rid=None, cid=None, make_multiindex=False)

    # Ensure 'rid' is correctly extracted and treated as a string
    rid_values = gct_object.row_metadata_df["rid"].astype(str).str.strip()

    # **Step 2.2: Reload data with explicit rid list to ensure it's included**
    gct_object = parse(gctx_path, rid=rid_values.tolist(), cid=None, make_multiindex=False)
    gct_data = gct_object.data_df

    # Set gene IDs as index
    gct_data.index = rid_values

    # Convert sample IDs to string
    gct_data.columns = gct_data.columns.astype(str)

    # Read the existing base data
    existing_data = pd.read_csv(output_file, index_col=0)

    # **Debugging Check: Print Gene Lists**
    print(f"Genes in control file ({base_gctx_file}):", existing_data.index.tolist()[:5])
    print(f"Genes in {gctx_file}:", gct_data.index.tolist()[:5])

    # **Step 3: Align Genes Using Intersection**
    common_genes = existing_data.index.intersection(gct_data.index)
    print(f"Common genes between {base_gctx_file} and {gctx_file}: {len(common_genes)}")

    # **Step 4: Reindex to Only Keep Common Genes**
    gct_data = gct_data.loc[common_genes]
    existing_data = existing_data.loc[common_genes]

    # **Step 5: Merge Data**
    merged_data = pd.concat([existing_data, gct_data], axis=1)

    # **Step 6: Save Merged Data**
    merged_data.to_csv(output_file)

    print(f"Finished merging {gctx_file}.")

    # Free memory
    del gct_data, existing_data, merged_data
    gc.collect()

print("Processing completed.")
