#############################################
#  1. Load required libraries
#############################################
library(Seurat)
library(dplyr)
library(stringr)
library(Matrix)

#############################################
#  2. Locate all CellRanger GEX outputs
#############################################
# Adjust this path if needed
gex_dirs <- Sys.glob("/Volumes/CAVD/internal/cellranger_result/G002_run0025/*_GEX/outs/filtered_feature_bc_matrix")

cat("Found datasets:\n")
print(gex_dirs)

#############################################
#  3. Define a function to read one dataset
#############################################
read_one_sample <- function(path) {
  # Read the 10x matrix
  counts <- Read10X(data.dir = path)
  
  # Extract sample ID from folder name (the "_GEX" directory one level up)
  sample_id <- basename(dirname(dirname(path)))
  
  # Create Seurat object
  seu <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  # Keep track of sample origin
  seu$sample <- sample_id
  return(seu)
}

#############################################
#  4. Read all datasets into a list of Seurat objects
#############################################
seurat_list <- lapply(gex_dirs, read_one_sample)

#############################################
#  5. Merge all Seurat objects
#############################################
seurat_merged <- Reduce(function(x, y) merge(x, y), seurat_list)

cat("Merged object has", ncol(seurat_merged), "cells and", nrow(seurat_merged), "genes\n")

#############################################
#  6. Quality Control Metrics
#############################################

# --- (a) Housekeeping gene counts ---
# Example housekeeping gene set (add your full curated list here)
hk_genes <- c("ACTB", "GAPDH", "RPL13A", "B2M", "HPRT1", "TBP")

# Count # of housekeeping genes detected per cell
hk_detected <- rownames(seurat_merged) %in% hk_genes
seurat_merged$hk_gene_count <- Matrix::colSums(seurat_merged[hk_detected, ] > 0)

# --- (b) Number of features (already in metadata) ---
# nFeature_RNA is added automatically by CreateSeuratObject()

# --- (c) % mitochondrial genes ---
seurat_merged[["percent.mito"]] <- PercentageFeatureSet(seurat_merged, pattern = "^MT-")

#############################################
#  7. Visualize QC metrics
#############################################

# Violin plots for QC metrics
VlnPlot(seurat_merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mito", "hk_gene_count"), ncol = 4)

# Scatterplots to check relationships
FeatureScatter(seurat_merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  FeatureScatter(seurat_merged, feature1 = "nCount_RNA", feature2 = "percent.mito") +
  FeatureScatter(seurat_merged, feature1 = "nCount_RNA", feature2 = "hk_gene_count")

#############################################
#  8. (Optional) Save merged object for later
#############################################
saveRDS(seurat_merged, file = "/Users/wuw5/Desktop/notes/20250912_G002_FNA_seurat_scanpy/G002_run0025_merged_seurat.rds")

cat("✅ Script complete. QC metrics added and object saved.\n")