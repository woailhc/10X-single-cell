#############################################
#  1. Load required libraries
#############################################
library(Seurat)
library(dplyr)
library(stringr)
library(Matrix)

#############################################
#  2. Locate CellRanger GEX outputs
#############################################
# Adjust base path to where your runs live
gex_dirs <- Sys.glob("/Volumes/CAVD/internal/cellranger_result/G002_run0025/*_GEX/outs/filtered_feature_bc_matrix")

cat("Found datasets:\n")
print(gex_dirs)

#############################################
#  3. Function to read one dataset properly
#     IMPORTANT: in Seurat v5 we can tell it
#     to only keep default "counts" layer
#############################################
read_one_sample <- function(path) {
  counts <- Read10X(data.dir = path)    # returns a sparse matrix
  sample_id <- basename(dirname(dirname(path)))
  
  seu <- CreateSeuratObject(
    counts = counts,
    assay = "RNA",
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seu$sample <- sample_id
  return(seu)
}

#############################################
#  4. Read all samples and merge cleanly
#############################################
seurat_list <- lapply(gex_dirs, read_one_sample)

# Use Seurat's merge function — this will properly merge layers
seurat_merged <- Reduce(function(x, y) merge(x, y), seurat_list)

cat("Merged Seurat object has", ncol(seurat_merged), "cells and", nrow(seurat_merged), "genes\n")

#############################################
#  5. Define a long housekeeping gene list
#############################################
hk_genes <- c(
  "ACTB","B2M","HNRPLL","HPRT","PSMB2","PSMB4","PPIA","PRPS1","PRPS1L1",
  "PRPS1L3","PRPS2","PRPSAP1","PRPSAP2","RPL10","RPL10A","RPL10L","RPL11",
  "RPL12","RPL13","RPL14","RPL15","RPL17","RPL18","RPL19","RPL21","RPL22",
  "RPL22L1","RPL23","RPL24","RPL26","RPL27","RPL28","RPL29","RPL3","RPL30",
  "RPL32","RPL34","RPL35","RPL36","RPL37","RPL38","RPL39","RPL39L","RPL3L",
  "RPL4","RPL41","RPL5","RPL6","RPL7","RPL7A","RPL7L1","RPL8","RPL9","RPLP0",
  "RPLP1","RPLP2","RPS10","RPS11","RPS12","RPS13","RPS14","RPS15","RPS15A",
  "RPS16","RPS17","RPS18","RPS19","RPS20","RPS21","RPS24","RPS25","RPS26",
  "RPS27","RPS27A", "RPS27L","RPS28","RPS29","RPS3","RPS3A","RPS4X","RPS5",
  "RPS6","RPS6KA1","RPS6KA2", "RPS6KA3","RPS6KA4","RPS6KA5","RPS6KA6",
  "RPS6KB1","RPS6KB2","RPS6KC1","RPS6KL1","RPS7","RPS8","RPS9","RPSA","TRPS1","UBB"

)

hk_genes_use <- hk_genes[hk_genes %in% rownames(seurat_merged)]
cat(length(hk_genes_use), "housekeeping genes found in dataset\n")

#############################################
#  6. QC metrics in Seurat v5 style
#############################################

# percent housekeeping
setwd("/Users/wuw5/Desktop/notes/20250912_G002_FNA_seurat_scanpy")
source("FixCountsLayers_Seurat5.R")
seurat_merged <- FixCountsLayers_Seurat5(seurat_merged)
# Check available layers now
Layers(seurat_merged[["RNA"]])

# Confirm DefaultLayer is "counts"
DefaultLayer(seurat_merged[["RNA"]])

# Extract unified counts layer (make sure FixCountsLayers_Seurat5 has been run)
counts <- LayerData(seurat_merged[["RNA"]], layer = "counts")

# Subset HK genes that are present in the dataset
hk_genes_use <- hk_genes[hk_genes %in% rownames(counts)]
cat("Using", length(hk_genes_use), "housekeeping genes for QC\n")

# Calculate number of HK genes expressed (detected > 0) per cell
seurat_merged$n.exp.hkgenes <- Matrix::colSums(counts[hk_genes_use, , drop = FALSE] > 0)

# Also keep mitochondrial percentage as a standard QC metric
seurat_merged[["percent.mito"]] <- PercentageFeatureSet(seurat_merged, pattern = "^MT-")

# include housekeeping gene percentage
# housekeeping gene counts per cell
seurat_merged$hk.sum <- Matrix::colSums(
  counts[hk_genes_use, , drop = FALSE]
)

# total gene counts per cell
seurat_merged$total.counts <- Matrix::colSums(counts)

# percentage of housekeeping gene expression per cell
seurat_merged$percent.hkgenes <- (seurat_merged$hk.sum / seurat_merged$total.counts) *100
#############################################
#  7. QC summary
#############################################
seurat_merged$hk_gene_count <- Matrix::colSums(counts[hk_genes_use, ] > 0)
qc_summary <- seurat_merged@meta.data %>%
  group_by(sample) %>%
  summarise(
    n_cells            = n(),
    median_genes       = median(nFeature_RNA),
    median_UMIs        = median(nCount_RNA),
    median_mito        = median(percent.mito),
    median_exp_hkgenes = median(n.exp.hkgenes),
    median_percent.hkgenes = median(percent.hkgenes),
  .groups = "drop"
  )

print(qc_summary)
write.csv(qc_summary, "QC_summary_per_sample_2.csv", row.names = FALSE)


qc_fail_summary <- seurat_merged@meta.data %>%
  group_by(sample) %>%
  summarise(
    n_cells       = n(),
    n_fail_mito   = sum(percent.mito > 5, na.rm = TRUE),
    n_fail_hk     = sum(n.exp.hkgenes < 25, na.rm = TRUE),
    n_fail_either = sum(percent.mito > 5 | n.exp.hkgenes < 25, na.rm = TRUE),
    pct_fail_mito = 100 * n_fail_mito / n_cells,
    pct_fail_hk   = 100 * n_fail_hk / n_cells,
    pct_fail_either = 100 * n_fail_either / n_cells,
    .groups = "drop"
  )
write.csv(qc_fail_summary, "qc_fail_summary_medium.csv", row.names = FALSE)

#############################################
#  8. QC visualization
#############################################

# Violin plots
VlnPlot(
  seurat_merged,
  features = c("nFeature_RNA", "percent.mito", "n.exp.hkgenes"),
  ncol = 3,
  pt.size = 0.1
) + NoLegend()
VlnPlot(
  seurat_merged, 
  features = c("IGHM", "MS4A1", "CD38","SDC1","ICOS","IGHG1","IGHG2","IGHG3","IGHG4"),  # gene IDs, not protein names
  group.by = "sample",
  pt.size = 0.2,
  ncol = 3
)


