import os
import pandas as pd
from cmapPy.pandasGEXpress.parse import parse
import gc

# Paths
gctx_folder = "../../../00.Data/02.LINCS/00.Gcp/"
metadata_file = "../../../00.Data/02.LINCS/02.Metadata/instinfo_beta.txt"
output_folder = "../../../00.Data/02.LINCS/01.Cell_lines_level_3/"

# Ensure output directory exists
os.makedirs(output_folder, exist_ok=True)

# List of target cell lines
target_cell_lines = {
    'PHH.MGH', 'ASC.C', 'ASC', 'NPC-3', 'MNEU.E', 'PHH', 'NPC-4', 'SKB', 'MICROGLIA-PSEN1', 'SKL', 'SKL.C', 'NPC-6', 
    'SNUC4', 'AGS', 'NPC-5', 'NEU', 'HUH7', 'SAD2_1_NPC_2', 'NPC-8', 'HL60', 'HUH751', 'SW948', 'HEPG2', 'CD34', 
    'NCIH508', 'NPC-2', 'CL34', 'HT115', 'APP1_1_NPC_1', 'SB1_NPC_3', 'MKN45', 'LOVO', 'CW2', 'JHH5', 'SUDHL4', 'THP1', 
    '15_2_NPC_2', 'PL21', 'NOMO1', 'IMR90', 'U937', 'OCILY10', 'HBL1', 'MINO', 'NALM6', 'OCILY19', 'WSUDLCL2', 'WI38', 
    'HFL1', 'H1563', 'NPC', '22_1_NPC_1', 'NPC.CAS9', 'NPC.TAK', 'RCC10RGB', 'NKDBA', 'HA1E', 'HEK293T', 'G401', 'KMS34', 
    'TMD8', 'SKM1', 'OCILY3', 'OV7', 'OVTOKO', 'EFO27', 'RMGI', 'TYKNU'
}

# Read metadata
metadata = pd.read_csv(metadata_file, sep="\t", usecols=["sample_id", "cell_mfc_name", "qc_pass", "pert_type"])

# Define the control file as the base dataset
base_gctx_file = "level3_beta_ctl_n188708x12328.gctx"
base_gctx_path = os.path.join(gctx_folder, base_gctx_file)

# List all other GCTX files
gctx_files = sorted([f for f in os.listdir(gctx_folder) if f.endswith(".gctx") and f != base_gctx_file])

# **Step 1: Process the Control Data (once for all cell lines)**
if os.path.exists(base_gctx_path):
    print(f"Processing the control file {base_gctx_file}...")

    # Load the control GCTX file
    gct_object = parse(base_gctx_path, rid=None, cid=None, make_multiindex=False)
    base_data = gct_object.data_df  # Gene expression data

    # **Ensure Gene IDs (rid) are Always Strings**
    base_data.index = base_data.index.astype(str)

    # **Step 1a: Save Control Data Per Cell Line**
    for cell_line in target_cell_lines:
        # Check if control data already exists
        control_output_file = os.path.join(output_folder, f"{cell_line}_control.csv")
        
        if os.path.exists(control_output_file):
            print(f"⚠️ Control data already exists for {cell_line}. Skipping...\n")
            continue

        # Filter metadata for the current cell line and qc_pass = 1
        cell_metadata = metadata[(metadata["cell_mfc_name"] == cell_line) & (metadata["qc_pass"] == 1)]
        sample_ids = cell_metadata["sample_id"].astype(str).tolist()

        # Skip if no samples exist for this cell line
        if len(sample_ids) == 0:
            print(f"⚠️ No samples found for {cell_line}. Skipping...")
            continue

        # Filter the base data to only include the columns (samples) for the current cell line
        matching_sample_ids = [s for s in sample_ids if s in base_data.columns]
        filtered_base_data = base_data[matching_sample_ids]  # Keep only matching samples

        # Save the control data for this cell line
        filtered_base_data.to_csv(control_output_file)
        print(f"✅ Control dataset saved for {cell_line}.\n")

else:
    print(f"❌ Error: Base control file {base_gctx_file} not found!")
    exit()

# **Step 2: Process Additional GCTX Files and Save Case Data**
for gctx_file in gctx_files:
    print(f"\n🚀 Processing GCTX file: {gctx_file}...")

    gctx_path = os.path.join(gctx_folder, gctx_file)

    # Load new GCTX file
    gct_object = parse(gctx_path, rid=None, cid=None, make_multiindex=False)
    new_data = gct_object.data_df  # Gene expression data

    # **Ensure Gene IDs (rid) are Always Strings**
    new_data.index = new_data.index.astype(str)

    # **Step 2a: For Each Cell Line, Save Case Data (new GCTX data) Separately**
    for cell_line in target_cell_lines:
        print(f"Processing cell line: {cell_line}...")

        # Filter the new data to only include the genes (rows) that exist in both control and new data
        control_file = os.path.join(output_folder, f"{cell_line}_control.csv")
        
        # Skip processing if control data does not exist (skip previously processed cell lines)
        if not os.path.exists(control_file):
            print(f"⚠️ Control data for {cell_line} not found. Skipping GCTX file processing.")
            continue
        
        # Ensure both dataframes are sorted by the gene names (index)
        control_data = pd.read_csv(control_file, index_col=0)
        control_data = control_data.sort_index()
        new_data = new_data.sort_index()

        # **Filter the new data to only include the genes (rows) that exist in both control and new data**
        common_genes = control_data.index.intersection(new_data.index)
        print(f"⚠️ Found {len(common_genes)} common genes for cell line {cell_line}.")
        
        # Check if there are common genes to process
        if len(common_genes) == 0:
            print(f"⚠️ No common genes found for {cell_line}. Skipping saving case data.")
            continue

        # Filter both dataframes to keep only the common genes
        filtered_new_data = new_data.loc[common_genes]

        # Save the case data for this cell line
        case_output_file = os.path.join(output_folder, f"{cell_line}_case.csv")
        filtered_new_data.to_csv(case_output_file)
        print(f"✅ Case dataset saved for {cell_line}.\n")

        # Free memory
        del filtered_new_data
        gc.collect()

# **Step 3: Merge Control and Case Data**
for cell_line in target_cell_lines:
    print(f"\n🚀 Merging control and case data for {cell_line}...")

    control_file = os.path.join(output_folder, f"{cell_line}_control.csv")
    case_file = os.path.join(output_folder, f"{cell_line}_case.csv")
    
    if not os.path.exists(control_file) or not os.path.exists(case_file):
        print(f"⚠️ Skipping {cell_line} as control or case data is missing.")
        continue
    
    control_data = pd.read_csv(control_file, index_col=0)
    case_data = pd.read_csv(case_file, index_col=0)

    # Merge the data (by matching genes)
    merged_data = pd.concat([control_data, case_data], axis=1, join="outer")

    # Save the merged data
    merged_output_file = os.path.join(output_folder, f"{cell_line}_merged.csv")
    merged_data.to_csv(merged_output_file)
    print(f"✅ Merged data saved for {cell_line}.")

    # Free memory
    del control_data, case_data, merged_data
    gc.collect()

print("\n🚀 All cell lines processed successfully!")
