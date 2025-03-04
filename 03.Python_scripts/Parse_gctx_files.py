import pandas as pd
from cmapPy.pandasGEXpress import parse
import os

# Define file paths
gctx_file = "../../00.Data/02.LINCS/01.Raw_data/level3_beta_trt_cp_n1805898x12328.gctx"
metadata_file = "../../00.Data/02.LINCS/02.Metadata/Cell_lines_infos_counts.txt"
output_dir = "../../00.Data/02.LINCS/04.Cell_lines_total_normalized_expression/02.Compounds/"

# Ensure output directory exists
os.makedirs(output_dir, exist_ok=True)

# Load cell line metadata and filter
cell_info = pd.read_csv(metadata_file, sep="\t")
selected_cell_lines = ['ASC.C','ASC','CD34','THP1','PL21','JURKAT','NOMO1','SKM1','U937','WSUDLCL2','AGS','MNEU.E','NEU','SKL.C','SKB','PHH','HUH7','HEPG2','HUVEC']

# Filter metadata for selected cell lines
filtered_info = cell_info[cell_info['cell_id'].isin(selected_cell_lines)]

# Group inst_ids by cell_id
cell_id_to_inst_ids = filtered_info.groupby('cell_id')['inst_id'].apply(list).to_dict()

# Process each cell line individually (reducing memory load)
chunk_size = 500  # Adjust based on memory

for cell_id, inst_ids in cell_id_to_inst_ids.items():
    print(f"Processing cell line: {cell_id}")

    # Process in chunks to reduce memory usage
    for start in range(0, len(inst_ids), chunk_size):
        chunk_ids = inst_ids[start:start + chunk_size]

        # Parse only these columns from the GCTX file
        try:
            gex_chunk = parse.parse(gctx_file, cid=chunk_ids).data_df
            gex_chunk.to_csv(f"{output_dir}{cell_id}.csv", mode='a', sep=",", index=True)
            del gex_chunk
        except Exception as e:
            print(f"Error processing chunk for cell line {cell_id}: {e}")

    print(f"Finished processing {cell_id}")

print("All selected cell lines processed.")
















##########


import pandas as pd
from cmapPy.pandasGEXpress import parse
import numpy as np

# Define file paths
files = ["../../00.Data/02.LINCS/01.Raw_data/level3_beta_trt_cp_n1805898x12328.gctx"]


# Load the GCTX files
gex_data1 = parse.parse(files[0])
gex_data1 = gex_data1.data_df
# gex_data2 = parse.parse(files[1])
# gex_data2 = gex_data2.data_df


# Load the cell line metadata file
cell_info = pd.read_csv("../../00.Data/02.LINCS/02.Metadata/Cell_lines_infos_counts.txt", sep="\t")  # Adjust separator if needed

# Merge the two datasets based on 'cid'
# merged_gex = pd.merge(gex_data1, gex_data2, on='rid', how='outer')

# Ensure 'inst_id' is treated as a string
# merged_gex.columns = merged_gex.columns.astype(str)

# Filter cell_info to only keep matching inst_id
cell_info = cell_info[cell_info['inst_id'].isin(gex_data1.columns)]

# Cell infos:
selected_cell_lines = ['ASC.C','ASC','CD34','THP1','PL21','JURKAT','NOMO1','SKM1','U937','WSUDLCL2','AGS','MNEU.E','NEU','SKL.C','SKB','PHH','HUH7','HEPG2','HUVEC']

cell_info = cell_info[cell_info['cell_id'].isin(selected_cell_lines)]

# Group by 'cell_id' and create one file per unique cell_id
output_dir = "../../00.Data/02.LINCS/04.Cell_lines_total_normalized_expression/02.Compounds/"


for cell_id, group in cell_info.groupby('cell_id'):
    inst_ids = group['inst_id'].values
    subset = gex_data1[inst_ids]  # Select corresponding columns
    subset.to_csv(f"{output_dir}{cell_id}.csv", sep=",", index=True)



print("Columns in gex_data1:", gex_data1.columns)
print("Columns in gex_data2:", gex_data2.columns)



###############



import pandas as pd
from cmapPy.pandasGEXpress import parse
import numpy as np

# Define file paths
files = [
    "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_epsilon_n1269922x978.gctx",
    "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_delta_n49216x978.gctx",
    "../../00.Data/02.LINCS/00.Raw_data/GSE70138_Broad_LINCS_Level2_GEX_n345976x978_2017-03-06.gctx"
]


# Load the GCTX files
gex_data1 = parse.parse(files[0])
gex_data1 = gex_data1.data_df
gex_data2 = parse.parse(files[1])
gex_data2 = gex_data2.data_df
gex_data3 = parse.parse(files[2])
gex_data3 = gex_data3.data_df

# Identify unique rownames in each DataFrame
unique_1 = gex_data1.index.difference(gex_data2.index).difference(gex_data3.index)
unique_2 = gex_data2.index.difference(gex_data1.index).difference(gex_data3.index)
unique_3 = gex_data3.index.difference(gex_data1.index).difference(gex_data2.index)

with open('Genes_to_remove.txt', 'w') as f:
    for row in unique_2:
        f.write(f"{row}\n")  # Write each row name on a new line

# Print out the rownames that are unique in each DataFrame
print(f"Unique rownames in gex_data1:\n{unique_1}")
print(f"Unique rownames in gex_data2:\n{unique_2}")
print(f"Unique rownames in gex_data3:\n{unique_3}")

# Load the cell line metadata file
cell_info = pd.read_csv("../../00.Data/02.LINCS/02.Metadata/Cell_lines_infos_counts.txt", sep="\t")  # Adjust separator if needed

# Filter for cells with pert_dose == -666
selected_cells = cell_info.loc[cell_info["pert_dose"] == -666, "inst_id"]

print(selected_cells)

# Subset dataframes to keep only selected cells
gex_data1_filtered = gex_data1.loc[:, gex_data1.columns.intersection(selected_cells)]
gex_data2_filtered = gex_data2.loc[:, gex_data2.columns.intersection(selected_cells)]
gex_data3_filtered = gex_data3.loc[:, gex_data3.columns.intersection(selected_cells)]

# Merge dataframes on "rid"
final_merged_df = gex_data1_filtered.join([gex_data2_filtered, gex_data3_filtered], how="outer")

output_file = "../../00.Data/02.LINCS/Merge_control_counts_expression_transposed.csv"

final_merged_df.to_csv(output_file, sep="\t", index=True)

# Step 3: Transpose the dataframe
final_merged_df_T = final_merged_df.T

# Step 4: Save to CSV
final_merged_df_T.to_csv(output_file, sep="\t", index=True)





















from cmapPy.pandasGEXpress import parse
import pandas as pd
import os

# Path to your .gctx file
gctx_file_path = "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_epsilon_n1269922x978.gctx"
output_folder = "../../00.Data/02.LINCS/01.Cell_lines_gene_expression_matrix/01.Controls"

gctx_file_path = "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_delta_n49216x978.gctx"

=#gctx_file_path = '../../00.Data/02.LINCS/00.Raw_data/level3_beta_trt_cp_n1805898x12328.gctx'

# Read the .gctx file
gct_data = parse.parse(gctx_file_path)
data_df = gct_data.data_df

# Extract the column names
columns = data_df.columns


# Parse the second element in each column name
cell_lines = [col.split('_')[1] for col in columns]

# Get unique cell line IDs
unique_cell_lines = set(cell_lines)

# Create a folder to store the output files
os.makedirs(output_folder, exist_ok=True)
 

"MNEU"
"XC.L100"  

matching_columns = [col for col in data_df.columns if 'XC.L100' in col]
unique_second_elements = set(item.split('_')[1] for item in matching_columns)
unique_second_elements = list(unique_second_elements)
print(unique_second_elements)

# Loop through each unique cell line and extract the subset
for cell_line in unique_cell_lines:
    # Select columns corresponding to the current cell line
    cell_line_columns = [col for col in columns if f"_{cell_line}_" in col]
    cell_line_df = data_df[cell_line_columns]
    
    # Save the subset dataframe to a CSV file
    output_path = os.path.join(output_folder, f"{cell_line}_subset.csv")
    cell_line_df.to_csv(output_path, index=True)
    print(f"Saved subset for cell line {cell_line} to {output_path}")

# # Access the data matrix (pandas DataFrame)
# data_df = gct_data.data_df

# # Access row and column metadata
# row_metadata_df = gct_data.row_metadata_df
# col_metadata_df = gct_data.col_metadata_df

# # Display information``
# print("Data matrix:")
# print(data_df.head())

# print("\nRow metadata:")
# print(row_metadata_df.head())

# print("\nColumn metadata:")
# print(col_metadata_df.head())



import pandas as pd
from cmapPy.pandasGEXpress import parse
import numpy as np

# Define file paths
files = [
    "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_epsilon_n1269922x978.gctx",
    "../../00.Data/02.LINCS/00.Raw_data/GSE92742_Broad_LINCS_Level2_GEX_delta_n49216x978.gctx",
    "../../00.Data/02.LINCS/00.Raw_data/GSE70138_Broad_LINCS_Level2_GEX_n345976x978_2017-03-06.gctx"
]


# Load the GCTX files
gex_data1 = parse.parse(files[0])
gex_data1 = gex_data1.data_df
gex_data2 = parse.parse(files[1])
gex_data2 = gex_data2.data_df
gex_data3 = parse.parse(files[2])
gex_data3 = gex_data3.data_df

# Identify unique rownames in each DataFrame
unique_1 = gex_data1.index.difference(gex_data2.index).difference(gex_data3.index)
unique_2 = gex_data2.index.difference(gex_data1.index).difference(gex_data3.index)
unique_3 = gex_data3.index.difference(gex_data1.index).difference(gex_data2.index)

with open('Genes_to_remove.txt', 'w') as f:
    for row in unique_2:
        f.write(f"{row}\n")  # Write each row name on a new line

# Print out the rownames that are unique in each DataFrame
print(f"Unique rownames in gex_data1:\n{unique_1}")
print(f"Unique rownames in gex_data2:\n{unique_2}")
print(f"Unique rownames in gex_data3:\n{unique_3}")

# Load the cell line metadata file
cell_info = pd.read_csv("../../00.Data/02.LINCS/02.Metadata/Cell_lines_infos_counts.txt", sep="\t")  # Adjust separator if needed

# Filter for cells with pert_dose == -666
selected_cells = cell_info.loc[cell_info["pert_dose"] == -666, "inst_id"]

print(selected_cells)

# Subset dataframes to keep only selected cells
gex_data1_filtered = gex_data1.loc[:, gex_data1.columns.intersection(selected_cells)]
gex_data2_filtered = gex_data2.loc[:, gex_data2.columns.intersection(selected_cells)]
gex_data3_filtered = gex_data3.loc[:, gex_data3.columns.intersection(selected_cells)]

# Merge dataframes on "rid"
final_merged_df = gex_data1_filtered.join([gex_data2_filtered, gex_data3_filtered], how="outer")

output_file = "../../00.Data/02.LINCS/Merge_control_counts_expression_transposed.csv"

final_merged_df.to_csv(output_file, sep="\t", index=True)

# Step 3: Transpose the dataframe
final_merged_df_T = final_merged_df.T

# Step 4: Save to CSV
final_merged_df_T.to_csv(output_file, sep="\t", index=True)





















# Extract column names from each file
# columns1 = gex_data1.columns
# columns2 = gex_data2.columns
# columns3 = gex_data3.columns

# Find the maximum length of the columns
# max_length = max(len(columns1), len(columns2), len(columns3))

# # Pad the columns with NaN to make them equal length
# columns1 = list(columns1) + [np.nan] * (max_length - len(columns1))
# columns2 = list(columns2) + [np.nan] * (max_length - len(columns2))
# columns3 = list(columns3) + [np.nan] * (max_length - len(columns3))

# # Create a dataframe with columns from each file
# column_df = pd.DataFrame({
#     'Phase1_epsilon_Columns': columns1,
#     'Phase1_delta_Columns': columns2,
#     'Phase2_Columns': columns3
# })

# # Save the dataframe to a CSV file
# column_df.to_csv("../../00.Data/02.LINCS/00.Raw_data/column_names_comparison.csv", index=False)

# print(len(gex_data1))
# print(len(gex_data2))
# print(len(gex_data3))
