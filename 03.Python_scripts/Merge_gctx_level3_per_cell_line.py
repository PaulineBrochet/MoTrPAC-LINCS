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
target_cell_lines = {
    "HUH7"}
# target_cell_lines = {
#     "MNEU", "MICROGLIA-PSEN1", "ASC", "SNUC4", "PHH", "HUH751", "HUH7",
#     "SKB", "HL60", "HEPG2", "NCIH508", "CD34", "SW948", "SKL", "CL34",
#     "HT115", "MKN45", "JHH5", "NEU", "THP1", "SUDHL4", "PL21", "U937",
#     "NPC", "IMR90", "SHSY5Y", "NOMO1", "OCILY10", "HBL1", "TF1", "OCILY3",
#     "NALM6", "WI38", "SKNSH", "HFL1", "NCIH1563", "RCC10RGB", "NKDBA",
#     "MINO", "KMS34", "P2X2B2", "WSUDLCL2", "SKM1", "TMD8", "JHH7", "GI1", "JURKAT"}

# Read metadata
metadata = pd.read_csv(metadata_file, sep="\t", usecols=["sample_id", "cell_iname"])

# Filter metadata to include only the target cell lines
metadata = metadata[metadata["cell_iname"].isin(target_cell_lines)]

# Dictionary to track which GCTX files contribute to each cell line
cell_line_sources = {}

# List all GCTX files
gctx_files = [f for f in os.listdir(gctx_folder) if f.endswith(".gctx")]

for gctx_file in gctx_files:
    print(f"Processing {gctx_file}...")

    gctx_path = os.path.join(gctx_folder, gctx_file)

    # Load metadata first (fastest way to get available sample IDs)
    gct_object = parse(gctx_path, rid=None, cid=None, make_multiindex=False)
    available_sample_ids = set(gct_object.data_df.columns.astype(str))

    # Find which samples belong to the target cell lines
    matched_metadata = metadata[metadata["sample_id"].isin(available_sample_ids)]
    cell_line_groups = matched_metadata.groupby("cell_iname")["sample_id"].apply(list).to_dict()

    del gct_object  # Free memory
    gc.collect()

    for cell_line, sample_ids in cell_line_groups.items():
        print(f"  - Extracting {len(sample_ids)} samples for {cell_line} from {gctx_file}")

        output_file = os.path.join(output_folder, f"{cell_line}.csv")

        # Read only the required sample IDs from the GCTX file
        gct_data = parse(gctx_path, cid=sample_ids).data_df

        # Check if the file already exists (to append new data)
        if os.path.exists(output_file):
            existing_data = pd.read_csv(output_file, index_col=0)  # Read existing CSV

            # **Ensure Gene Order Matches**
            existing_data = existing_data.sort_index()
            gct_data = gct_data.reindex(existing_data.index).sort_index()

            # **Check for Missing Data**
            print("Number of missing values before merge:", gct_data.isna().sum().sum())

            # **Merge, Ensuring Column Alignment**
            merged_data = pd.concat([existing_data, gct_data], axis=1)

            # **Remove Completely Missing Genes**
            merged_data = merged_data.dropna(how="all")
        else:
            merged_data = gct_data

        # **Save Output File**
        merged_data.to_csv(output_file)

        # **Free Memory**
        del gct_data, merged_data
        gc.collect()


# Save summary table
summary_df = pd.DataFrame({
    "cell_line": list(cell_line_sources.keys()),
    "gctx_files": [", ".join(sorted(files)) for files in cell_line_sources.values()]
})
summary_df.to_csv(summary_file, index=False)

print("Processing completed.")
