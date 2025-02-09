library(data.table)
library(dplyr)
library(Seurat)
library(qs)


seurat_obj <- qread("Second_step_seurat_umap.qs", nthreads = 58)

# Select the active resolution
Idents(seurat_obj) <- paste0("RNA_snn_res.", 0.15)

# Inspect Cluster Composition using FindMarkers
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

saveRDS(cluster_markers, 'Third_step_markers.RDS')

# Cursor VS code AI