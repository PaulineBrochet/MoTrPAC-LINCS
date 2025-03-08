library(data.table)

# Function to remove duplicate genes by taking the mean
remove_duplicate_genes <- function(input_file, output_file) {
    # Read input file in chunks
    con <- file(input_file, "r")
    header <- readLines(con, n = 1)
    
    # Read file in chunks (to reduce memory usage)
    chunk_size <- 10000  # Process 10,000 lines at a time
    data_list <- list()
    
    repeat {
        data_chunk <- fread(con, sep = "\t", header = FALSE, nrows = chunk_size, skip = 1, col.names = strsplit(header, "\t")[[1]])
        if (nrow(data_chunk) == 0) break
        data_list <- append(data_list, list(data_chunk))
    }
    
    close(con)
    
    # Combine all chunks
    data <- rbindlist(data_list)

    # Check if Gene_ID exists
    if (!"Gene_ID" %in% colnames(data)) {
        stop(paste("Error: 'Gene_ID' column not found in", input_file))
    }

    # Aggregate duplicate genes by mean (faster and memory-efficient)
    data_cleaned <- data[, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID]

    # Write cleaned data to the output file
    fwrite(data_cleaned, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Read Snakemake input/output
input_file <- snakemake@input[[1]]
output_file <- snakemake@output[[1]]

# Run function for one file at a time
remove_duplicate_genes(input_file, output_file)
