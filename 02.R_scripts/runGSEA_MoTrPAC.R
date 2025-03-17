failed files

LINCS_NALM6

# Load required libraries
library(data.table)

# Define the folder containing the files
folder_path <- "../../02.Results/03.Biological_processes/01.GSEA_enrichment/"  # Change this to your actual folder path

# Define the required columns
required_columns <- c("pathway", "NES", "pval", "padj", "Condition", "Leading_Edge_Genes")

# List all files in the folder
files <- list.files(folder_path, full.names = TRUE, pattern = "\\.txt$")  # Adjust pattern if files have different extensions

# Initialize an empty vector to store files missing required columns
missing_columns_files <- c()

# Loop through each file
for (file in files) {
  # Read the file (using fread for efficiency)
  df <- tryCatch(fread(file, nrows = 5), error = function(e) NULL)  # Read only first 5 rows to check column names
  
  # Check if the file was read successfully
  if (!is.null(df)) {
    # Check if all required columns are present
    missing_cols <- setdiff(required_columns, colnames(df))
    
    # If any required column is missing, store the filename
    if (length(missing_cols) > 0) {
      missing_columns_files <- c(missing_columns_files, basename(file))
    }
  } else {
    # If the file couldn't be read, store its name
    missing_columns_files <- c(missing_columns_files, basename(file))
  }
}

# Print files missing required columns
if (length(missing_columns_files) > 0) {
  cat("Files missing required columns:\n")
  print(missing_columns_files)
} 

[1] "LINCS_EFO27_gsea_results.txt"   "LINCS_HBL1_gsea_results.txt"   
[3] "LINCS_HEK293T_gsea_results.txt" "LINCS_IMR90_gsea_results.txt"  
[5] "LINCS_NALM6_gsea_results.txt"   "LINCS_NEU_gsea_results.txt"  