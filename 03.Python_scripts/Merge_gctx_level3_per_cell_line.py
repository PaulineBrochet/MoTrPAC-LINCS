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

# Keep sample IDs as a list (no case change)
sample_ids = metadata["sample_id"].astype(str).tolist()

# Define the control file as the base dataset
base_gctx_file = "level3_beta_ctl_n188708x12328.gctx"
base_gctx_path = os.path.join(gctx_folder, base_gctx_file)

# List all other GCTX files
gctx_files = sorted([f for f in os.listdir(gctx_folder) if f.endswith(".gctx") and f != base_gctx_file])

# **Step 1: Initialize with Control Data**
if os.path.exists(base_gctx_path):
    print(f"Initializing with control file: {base_gctx_file}...")

    # Load control GCTX file
    gct_object = parse(base_gctx_path, rid=None, cid=None, make_multiindex=False)
    gct_data = gct_object.data_df  # Gene expression data

    # **Ensure Gene IDs (rid) are Always Strings**
    gct_data.index = gct_data.index.astype(str)

    # **Filter samples: Keep only columns that exist in sample_ids**
    matching_sample_ids = [s for s in sample_ids if s in gct_data.columns]
    gct_data = gct_data[matching_sample_ids]  # Keep only matching samples

    # Save the control data as the base file
    output_file = os.path.join(output_folder, f"HUH7.csv")
    gct_data.to_csv(output_file)

    print(f"Control dataset saved from {base_gctx_file}.\n")

else:
    print(f"Error: Base control file {base_gctx_file} not found!")
    exit(1)

# **Step 2: Loop Over Remaining GCTX Files and Merge**
for gctx_file in gctx_files:
    print(f"Processing {gctx_file}...")

    gctx_path = os.path.join(gctx_folder, gctx_file)

    # Load new GCTX file
    gct_object = parse(gctx_path, rid=None, cid=None, make_multiindex=False)
    gct_data = gct_object.data_df

    # **Ensure Gene IDs (rid) are Always Strings**
    gct_data.index = gct_data.index.astype(str)

    # **Filter samples: Keep only columns that exist in sample_ids**
    matching_sample_ids = [s for s in sample_ids if s in gct_data.columns]
    gct_data = gct_data[matching_sample_ids]  # Keep only matching samples

    # Read the existing base data
    existing_data = pd.read_csv(output_file, index_col=0)

    # **Ensure Gene IDs (rid) in Existing Data are Also Strings**
    existing_data.index = existing_data.index.astype(str)

    # **Step 3: Merge Data with a FULL JOIN**
    merged_data = pd.concat([existing_data, gct_data], axis=1, join="outer")

    # **Step 4: Save Merged Data**
    merged_data.to_csv(output_file)

    print(f"Finished merging {gctx_file}.")

    # Free memory
    del gct_data, existing_data, merged_data
    gc.collect()

print("Processing completed.")
