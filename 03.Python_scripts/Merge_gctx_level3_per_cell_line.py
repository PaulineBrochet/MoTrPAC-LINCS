import os
import pandas as pd
from cmapPy.pandasGEXpress.parse import parse
import gc

# Paths
gctx_folder = "../../../00.Data/02.LINCS/00.Gcp/"
metadata_file = "../../../00.Data/02.LINCS/02.Metadata/instinfo_beta.txt"
output_folder = "../../../00.Data/02.LINCS/01.Cell_lines_level_3/"
summary_file = os.path.join(output_folder, "summary_table.csv")

# Ensure output directory exists
os.makedirs(output_folder, exist_ok=True)

# List of target cell lines
target_cell_lines = {
    'PHH.MGH', 'ASC.C', 'ASC', 'NPC-3', 'MNEU.E', 'PHH', 'NPC-4', 'SKB', 'MICROGLIA-PSEN1', 'SKL', 'SKL.C', 'NPC-6', 'SNUC4', 'AGS', 'NPC-5', 'NEU', 'HUH7', 'SAD2_1_NPC_2', 'NPC-8', 'HL60', 'HUH751', 'SW948', 'HEPG2', 'CD34', 'NCIH508', 'NPC-2', 'CL34', 'HT115', 'APP1_1_NPC_1', 'SB1_NPC_3', 'MKN45', 'LOVO', 'CW2', 'JHH5', 'SUDHL4', 'THP1', '15_2_NPC_2', 'PL21', 'NOMO1', 'IMR90', 'U937', 'OCILY10', 'HBL1', 'MINO', 'NALM6', 'OCILY19', 'WSUDLCL2', 'WI38', 'HFL1', 'H1563', 'NPC', '22_1_NPC_1', 'NPC.CAS9', 'NPC.TAK', 'RCC10RGB', 'NKDBA', 'HA1E', 'HEK293T', 'G401', 'KMS34', 'TMD8', 'SKM1', 'OCILY3', 'OV7', 'OVTOKO', 'EFO27', 'RMGI', 'TYKNU'
}

# Read metadata
metadata = pd.read_csv(metadata_file, sep="\t", usecols=["sample_id", "cell_mfc_name", "qc_pass", "pert_type"])

# Define the control file as the base dataset
base_gctx_file = "level3_beta_ctl_n188708x12328.gctx"
base_gctx_path = os.path.join(gctx_folder, base_gctx_file)

# List all other GCTX files
gctx_files = sorted([f for f in os.listdir(gctx_folder) if f.endswith(".gctx") and f != base_gctx_file])

# **Loop Over Each Cell Line**
for cell_line in target_cell_lines:
    output_file = os.path.join(output_folder, f"{cell_line}.csv")
    
    # Skip processing if the output file already exists
    if os.path.exists(output_file):
        print(f"⏭️  Skipping {cell_line}, output file already exists.")
        continue

    print(f"\n🚀 Processing cell line: {cell_line}")

    # Filter metadata for the current cell line and qc_pass = 1
    cell_metadata = metadata[(metadata["cell_mfc_name"] == cell_line) & (metadata["qc_pass"] == 1)]
    sample_ids = cell_metadata["sample_id"].astype(str).tolist()

    # Skip if no samples exist for this cell line
    if len(sample_ids) == 0:
        print(f"⚠️ No samples found for {cell_line}. Skipping...")
        continue

    # **Step 1: Initialize with Control Data**
    if os.path.exists(base_gctx_path):
        print(f"Initializing with control file: {base_gctx_file} for {cell_line}...")

        # Load control GCTX file
        gct_object = parse(base_gctx_path, rid=None, cid=None, make_multiindex=False)
        gct_data = gct_object.data_df  # Gene expression data

        # **Ensure Gene IDs (rid) are Always Strings**
        gct_data.index = gct_data.index.astype(str)

        # **Filter samples: Keep only columns that exist in sample_ids**
        matching_sample_ids = [s for s in sample_ids if s in gct_data.columns]
        gct_data = gct_data[matching_sample_ids]  # Keep only matching samples

        # **Filter for 'ctl_vehicle' in pert_type column (for the control dataset)**
        control_metadata = cell_metadata[cell_metadata["pert_type"] == "ctl_vehicle"]
        control_sample_ids = control_metadata["sample_id"].astype(str).tolist()
        gct_data = gct_data[control_sample_ids]  # Keep only ctl_vehicle samples

        # Save the control data as the base file
        gct_data.to_csv(output_file)
        print(f"✅ Control dataset saved for {cell_line}.\n")
    else:
        print(f"❌ Error: Base control file {base_gctx_file} not found! Skipping {cell_line}.")
        continue

    # **Step 2: Loop Over Remaining GCTX Files and Merge**
    for gctx_file in gctx_files:
        print(f"Processing {gctx_file} for {cell_line}...")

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
        print(f"✅ Finished merging {gctx_file} for {cell_line}.")

        # Free memory
        del gct_data, existing_data, merged_data
        gc.collect()

    print(f"🎉 Processing completed for {cell_line}.")

print("\n🚀 All cell lines processed successfully!")
