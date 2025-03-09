# Load required libraries
library(data.table)
library(mclust)
library(FactoMineR)

# **1. Load LINCS z-score matrix**
lincs_data <- fread(snakemake@input[["lincs_zscores"]])

# **2. Preprocess Data**
# Remove Gene_ID column and transpose (drugs as rows, genes as columns)
lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
rownames(lincs_matrix) <- lincs_data$Gene_ID
lincs_matrix <- t(lincs_matrix)  # Drugs as rows

# **3. Perform PCA to Reduce Dimensionality**
pca_res <- PCA(lincs_matrix, graph = FALSE, scale.unit = TRUE)
var_explained <- cumsum(pca_res$eig[,2]) / 100  # Convert to cumulative variance ratio

# Select number of components that retain the threshold variance
variance_threshold <- as.numeric(snakemake@params[["variance_threshold"]])
num_components <- which(var_explained >= variance_threshold)[1]

# Extract reduced data
pca_data <- pca_res$ind$coord[, 1:num_components]

# **4. Run GMM Clustering**
set.seed(123)
gmm_res <- Mclust(pca_data)  # Automatically selects the best number of clusters

# **5. Store Cluster Assignments**
drug_clusters <- data.table(Drug = rownames(lincs_matrix), Cluster = gmm_res$classification)

# **6. Save Output**
fwrite(drug_clusters, snakemake@output[["clusters"]], sep = "\t")