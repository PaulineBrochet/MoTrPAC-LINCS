library(data.table)

# Function to filter LINCS data based on metadata sample names
filter_lincs_data <- function(input_file, metadata_file, output_file) {
    # Read input LINCS expression data
    data <- data.frame(fread(input_file, sep = ",", header = TRUE, check.names = FALSE), check.names = FALSE)
    
    # Read metadata file
    metadata <- fread(metadata_file, header = TRUE, sep = "\t")
    
    # Filter data to include only 'rid' and metadata sample names
    filtered_data <- data[, colnames(data) %in% c("rid", metadata$Sample)]
    
    # Write filtered data to the output file
    fwrite(filtered_data, output_file, sep = ",", row.names = FALSE)
}

# Read Snakemake input/output
input_file <- snakemake@input[["input_file"]]
print(input_file)
metadata_file <- snakemake@input[["metadata_file"]]
output_file <- snakemake@output[['filtered_lincs_data']]

# Run function
filter_lincs_data(input_file, metadata_file, output_file)
