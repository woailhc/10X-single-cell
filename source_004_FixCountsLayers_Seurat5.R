FixCountsLayers_Seurat5 <- function(seurat_obj, new_layer = "counts") {
  # Get all per-sample counts layers
  layer_names <- Layers(seurat_obj[["RNA"]])
  layer_names <- layer_names[grepl("^counts", layer_names)]
  
  message("Found counts layers: ", paste(layer_names, collapse = ", "))
  
  # Extract and align each layer
  counts_list <- lapply(layer_names, function(ln) LayerData(seurat_obj[["RNA"]], layer = ln))
  
  all_genes <- unique(unlist(lapply(counts_list, rownames)))
  
  align_matrix <- function(mat, all_genes) {
    mat_aligned <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat), sparse = TRUE)
    rownames(mat_aligned) <- all_genes
    colnames(mat_aligned) <- colnames(mat)
    mat_aligned[rownames(mat), ] <- mat
    return(mat_aligned)
  }
  
  counts_list_aligned <- lapply(counts_list, align_matrix, all_genes = all_genes)
  
  # Combine all counts
  counts_merged <- do.call(cbind, counts_list_aligned)
  
  # Save as a single clean "counts" layer
  LayerData(seurat_obj[["RNA"]], layer = new_layer) <- counts_merged
  DefaultLayer(seurat_obj[["RNA"]]) <- new_layer
  
  message("Unified counts layer added as '", new_layer, 
          "' with dimensions: ", nrow(counts_merged), " genes x ", ncol(counts_merged), " cells")
  
  return(seurat_obj)
}
