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
# target_cell_lines = {
#     "MNEU", "MICROGLIA-PSEN1", "ASC", "SNUC4", "PHH", "HUH751", "HUH7",
#     "SKB", "HL60", "HEPG2", "NCIH508", "CD34", "SW948", "SKL", "CL34",
#     "HT115", "MKN45", "JHH5", "NEU", "THP1", "SUDHL4", "PL21", "U937",
#     "NPC", "IMR90", "SHSY5Y", "NOMO1", "OCILY10", "HBL1", "TF1", "OCILY3",
#     "NALM6", "WI38", "SKNSH", "HFL1", "NCIH1563", "RCC10RGB", "NKDBA",
#     "MINO", "KMS34", "P2X2B2", "WSUDLCL2", "SKM1", "TMD8", "JHH7", "GI1", "JURKAT"}

target_cell_lines = {"HUH7"}

# Read metadata
metadata = pd.read_csv(metadata_file, sep="\t", usecols=["sample_id", "cell_iname"])

# Filter metadata to include only the target cell lines
metadata = metadata[metadata["cell_iname"].isin(target_cell_lines)]

# Dictionary to track which GCTX files contribute to each cell line
cell_line_sources = {}

# Define the control file as the base dataset
base_gctx_file = "level3_beta_ctl_n188708x12328.gctx"
base_gctx_path = os.path.join(gctx_folder, base_gctx_file)

# List all GCTX files except the base file
gctx_files = sorted([f for f in os.listdir(gctx_folder) if f.endswith(".gctx") and f != base_gctx_file])

# **Step 1: Initialize with Control Data**
if os.path.exists(base_gctx_path):
    print(f"Initializing with control file: {base_gctx_file}...")

    # Load control GCTX file
    gct_object = parse(base_gctx_path, rid=None, cid=None, make_multiindex=False)
    available_sample_ids = set(gct_object.data_df.columns.astype(str))

    # Find which samples belong to the target cell lines
    matched_metadata = metadata[metadata["sample_id"].isin(available_sample_ids)]
    cell_line_groups = matched_metadata.groupby("cell_iname")["sample_id"].apply(list).to_dict()

    del gct_object  # Free memory
    gc.collect()

    for cell_line, sample_ids in cell_line_groups.items():
        print(f"  - Extracting {len(sample_ids)} samples for {cell_line} from {base_gctx_file}")

        output_file = os.path.join(output_folder, f"{cell_line}.csv")

        # Read only the required sample IDs from the base GCTX file
        gct_data = parse(base_gctx_path, cid=sample_ids).data_df

        # **Ensure 'rid' is the index (genes)**
        gct_data.reset_index(inplace=True)
        gct_data.rename(columns={"id": "rid"}, inplace=True)
        gct_data.set_index("rid", inplace=True)

        # Convert sample IDs to string
        gct_data.columns = gct_data.columns.astype(str)

        # Save the first extracted dataset (control data)
        gct_data.to_csv(output_file)

        # Store gene list for later alignment
        gene_list = gct_data.index.tolist()

        del gct_data
        gc.collect()

    print(f"Control dataset initialized from {base_gctx_file}.\n")

else:
    print(f"Error: Base control file {base_gctx_file} not found!")
    exit(1)

# **Step 2: Loop Over Remaining GCTX Files and Merge**
for gctx_file in gctx_files:
    print(f"Processing {gctx_file}...")

    gctx_path = os.path.join(gctx_folder, gctx_file)

    # Load metadata for sample filtering
    gct_object = parse(gctx_path, rid=None, cid=None, make_multiindex=False)
    available_sample_ids = set(gct_object.data_df.columns.astype(str))

    matched_metadata = metadata[metadata["sample_id"].isin(available_sample_ids)]
    cell_line_groups = matched_metadata.groupby("cell_iname")["sample_id"].apply(list).to_dict()

    del gct_object  # Free memory
    gc.collect()

    for cell_line, sample_ids in cell_line_groups.items():
        print(f"  - Extracting {len(sample_ids)} samples for {cell_line} from {gctx_file}")

        output_file = os.path.join(output_folder, f"{cell_line}.csv")

        # Read only the required sample IDs from the GCTX file
        gct_data = parse(gctx_path, cid=sample_ids).data_df

        # Ensure 'rid' is the index (genes)
        gct_data.reset_index(inplace=True)
        gct_data.rename(columns={"id": "rid"}, inplace=True)
        gct_data.set_index("rid", inplace=True)

        # Convert sample IDs to string
        gct_data.columns = gct_data.columns.astype(str)

        # Read the existing data to merge with (starting from the control dataset)
        existing_data = pd.read_csv(output_file, index_col=0)

        # **Ensure Gene Order Matches**
        gct_data = gct_data.reindex(existing_data.index)

        # **Check for Missing Data**
        print("Number of missing values before merge:", gct_data.isna().sum().sum())

        # **Merge, Ensuring Column Alignment**
        merged_data = pd.concat([existing_data, gct_data], axis=1, join="outer")  # Use "inner" if you want common genes only

        # **Remove Completely Missing Genes**
        merged_data = merged_data.dropna(how="all")

        # Save updated dataset
        merged_data.to_csv(output_file)

        del gct_data, existing_data, merged_data
        gc.collect()

# Save summary table
summary_df = pd.DataFrame({
    "cell_line": list(cell_line_sources.keys()),
    "gctx_files": [", ".join(sorted(files)) for files in cell_line_sources.values()]
})
summary_df.to_csv(summary_file, index=False)

print("Processing completed.")
