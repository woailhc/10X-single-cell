library(dplyr)
library(plyr)
library(Seurat)
library(gridExtra)
library(properties)
library(combinat) 
library(tidyseurat)
cellranger_path <- "/Users/wuw5/Desktop/notes/20240920_CITEseq_230829_sorted/citeseq_240829/cellranger_result/feature_barcode/"
AnalysisPath_PerRunPerPool <- "/Users/wuw5/Desktop/notes/20240920_CITEseq_230829_sorted/R/temp/"
myPool_2 <- Read10X(data.dir = paste0(cellranger_path,"240829_P02_CSO/outs/filtered_feature_bc_matrix/"))

dim(myPool_2)
### [1]    16 761
### It means, there are 4 features/HashTags and 900 cells/barcodes

rownames(myPool_2)
## [1] "HTO-0254" "HTO-0258" "APC"      "FITC"
### It means that the above are the 2 hashtags used in this experiment
### "HTO-0254" "HTO-0258" are the hashtags, and "APC"      "FITC" is actually a Probe
matrix_02 <- as.data.frame(t(myPool_2))
## Save the Data for "APC"      "FITC" into a Separate Variable
probe_names <- c("APC","FITC")
Probe_data_2 <- myPool_2[probe_names, , drop = FALSE]
## drop = FALSE argument ensures that the result is returned as a matrix rather than a vector, which is useful if to maintain the same data structure

### Probes Only, NO  hashTags                     ###

mySeurat_PROBES_2 <- CreateSeuratObject(counts = Probe_data_2, assay = "probes")

mySeurat_PROBES_2@meta.data$barcode_ORIGINAL <- colnames(mySeurat_PROBES_2)

myPROBES_metadata_2 <- mySeurat_PROBES_2@meta.data

my_POSITIVE_Probes_Metadata_2 <- subset(myPROBES_metadata_2, nCount_probes >= 0)

dim(my_POSITIVE_Probes_Metadata_2)
#[1] 761   4

# Remove the row feature barcode from myPool_CSO
myPool_CSO_2 <- myPool_2[rownames(myPool_2) != probe_names, ]

rownames(myPool_CSO_2)
## [1] "HTO-0254" "HTO-0258"

mySeurat_02 <- CreateSeuratObject(counts = myPool_CSO_2, assay = "HTO")

mySeurat_02 <- NormalizeData(mySeurat_02, assay = "HTO", normalization.method = "LogNormalize")

mySeurat_02 <- MULTIseqDemux(mySeurat_02, assay = "HTO", quantile = 0.75)


Idents(mySeurat_02) <- "MULTI_ID"
table(Idents(mySeurat_02))
### Doublet HTO-0254 HTO-0258 
###    5      147      609

mySeurat_02@meta.data$barcode_ORIGINAL <- colnames(mySeurat_02)

mySeurat_02 <-left_join(mySeurat_02,my_POSITIVE_Probes_Metadata_2, by=c("barcode_ORIGINAL"))

#saveRDS(mySeurat_11, file = paste0(AnalysisPath_PerRunPerPool,"/005010_MySeurat_Cells_with_CSO_and_VDJ.rds"))

mySeurat_02_df <- mySeurat_02@meta.data
dim(mySeurat_02_df)
#[1] 761   9
mySeurat_02_df <- mySeurat_02_df[,c(4,6)]
#matrix_02 <- as.data.frame(t(myPool_2))
matrix_02$barcode_ORIGINAL <- rownames(matrix_02)

meta_02 <- merge(mySeurat_02_df, matrix_02,by="barcode_ORIGINAL")
meta_02$pool_ID <- "240829_P02"
write.csv(meta_02, file = paste0(AnalysisPath_PerRunPerPool, "240829_P02/Cells_with_CSO_and_FB_MetaData.csv"), row.names = FALSE)

myPool_3 <- Read10X(data.dir = paste0(cellranger_path,"240829_P03_CSO/outs/filtered_feature_bc_matrix/"))

dim(myPool_3)
### [1]    4 735
### It means, there are 4 features/HashTags and 900 cells/barcodes

rownames(myPool_3)
## [1] "HTO-0254" "HTO-0258" "APC"      "FITC"
### It means that the above are the 2 hashtags used in this experiment
### "HTO-0254" "HTO-0258" are the hashtags, and "APC"      "FITC" is actually a Probe
matrix_03 <- as.data.frame(t(myPool_3))
## Save the Data for "APC"      "FITC" into a Separate Variable
probe_names <- c("APC","FITC")
Probe_data_3 <- myPool_3[probe_names, , drop = FALSE]
## drop = FALSE argument ensures that the result is returned as a matrix rather than a vector, which is useful if to maintain the same data structure

### Probes Only, NO  hashTags                     ###

mySeurat_PROBES_3 <- CreateSeuratObject(counts = Probe_data_3, assay = "probes")

mySeurat_PROBES_3@meta.data$barcode_ORIGINAL <- colnames(mySeurat_PROBES_3)

myPROBES_metadata_3 <- mySeurat_PROBES_3@meta.data

my_POSITIVE_Probes_Metadata_3 <- subset(myPROBES_metadata_3, nCount_probes >= 0)

dim(my_POSITIVE_Probes_Metadata_3)
#[1] 735   4

# Remove the row feature barcode from myPool_CSO
myPool_CSO_3 <- myPool_3[rownames(myPool_3) != probe_names, ]

rownames(myPool_CSO_3)
## [1] "HTO-0254" "HTO-0258"

mySeurat_03 <- CreateSeuratObject(counts = myPool_CSO_3, assay = "HTO")

mySeurat_03 <- NormalizeData(mySeurat_03, assay = "HTO", normalization.method = "LogNormalize")

mySeurat_03 <- MULTIseqDemux(mySeurat_03, assay = "HTO", quantile = 0.75)


Idents(mySeurat_03) <- "MULTI_ID"
table(Idents(mySeurat_03))
### Doublet HTO-0254 HTO-0258 
###    1      126      608

mySeurat_03@meta.data$barcode_ORIGINAL <- colnames(mySeurat_03)

mySeurat_03 <-left_join(mySeurat_03,my_POSITIVE_Probes_Metadata_3, by=c("barcode_ORIGINAL"))

#saveRDS(mySeurat_11, file = paste0(AnalysisPath_PerRunPerPool,"/005010_MySeurat_Cells_with_CSO_and_VDJ.rds"))

mySeurat_03_df <- mySeurat_03@meta.data
dim(mySeurat_03_df)
#[1] 735   9
mySeurat_03_df <- mySeurat_03_df[,c(4,6)]
#matrix_03 <- as.data.frame(t(myPool_3))
matrix_03$barcode_ORIGINAL <- rownames(matrix_03)

meta_03 <- merge(mySeurat_03_df, matrix_03,by="barcode_ORIGINAL")
meta_03$pool_ID <- "240829_P03"
write.csv(meta_03, file = paste0(AnalysisPath_PerRunPerPool, "240829_P03/Cells_with_CSO_and_FB_MetaData.csv"), row.names = FALSE)

myPool_1 <- Read10X(data.dir = paste0(cellranger_path,"240829_P01_CSO/outs/filtered_feature_bc_matrix/"))


rownames(myPool_1)
## [1] "HTO-0254" "HTO-0258" "APC"      "FITC"
### It means that the above are the 2 hashtags used in this experiment
### "HTO-0254" "HTO-0258" are the hashtags, and "APC"      "FITC" is actually a Probe
matrix_01 <- as.data.frame(t(myPool_1))
## Save the Data for "APC"      "FITC" into a Separate Variable
probe_names <- c("APC","FITC")
Probe_data_1 <- myPool_1[probe_names, , drop = FALSE]
## drop = FALSE argument ensures that the result is returned as a matrix rather than a vector, which is useful if to maintain the same data structure

### Probes Only, NO  hashTags                     ###

mySeurat_PROBES_1 <- CreateSeuratObject(counts = Probe_data_1, assay = "probes")

mySeurat_PROBES_1@meta.data$barcode_ORIGINAL <- colnames(mySeurat_PROBES_1)

myPROBES_metadata_1 <- mySeurat_PROBES_1@meta.data

my_POSITIVE_Probes_Metadata_1 <- subset(myPROBES_metadata_1, nCount_probes >= 0)

dim(my_POSITIVE_Probes_Metadata_1)
#[1] 900   4

# Remove the row feature barcode from myPool_CSO
myPool_CSO_1 <- myPool_1[rownames(myPool_1) != probe_names, ]

rownames(myPool_CSO_1)
## [1] "HTO-0254" "HTO-0258"

mySeurat_01 <- CreateSeuratObject(counts = myPool_CSO_1, assay = "HTO")

mySeurat_01 <- NormalizeData(mySeurat_01, assay = "HTO", normalization.method = "LogNormalize")

mySeurat_01 <- MULTIseqDemux(mySeurat_01, assay = "HTO", quantile = 0.75)


Idents(mySeurat_01) <- "MULTI_ID"
table(Idents(mySeurat_01))
### Doublet HTO-0254 HTO-0258 
###     4      162      734

mySeurat_01@meta.data$barcode_ORIGINAL <- colnames(mySeurat_01)

mySeurat_01 <-left_join(mySeurat_01,my_POSITIVE_Probes_Metadata_1, by=c("barcode_ORIGINAL"))

#saveRDS(mySeurat_11, file = paste0(AnalysisPath_PerRunPerPool,"/005010_MySeurat_Cells_with_CSO_and_VDJ.rds"))

mySeurat_01_df <- mySeurat_01@meta.data
dim(mySeurat_01_df)
#[1] 890   9
mySeurat_01_df <- mySeurat_01_df[,c(4,6)]
#matrix_01 <- as.data.frame(t(myPool_1))
matrix_01$barcode_ORIGINAL <- rownames(matrix_01)

meta_01 <- merge(mySeurat_01_df, matrix_01,by="barcode_ORIGINAL")
meta_01$pool_ID <- "240829_P01"
write.csv(meta_01, file = paste0(AnalysisPath_PerRunPerPool, "240829_P01/Cells_with_CSO_and_FB_MetaData.csv"), row.names = FALSE)

myPool_4 <- Read10X(data.dir = paste0(cellranger_path,"240829_P04_CSO/outs/filtered_feature_bc_matrix/"))

dim(myPool_4)
### [1]    4 890
### It means, there are 4 features/HashTags and 900 cells/barcodes

rownames(myPool_4)
## [1] "HTO-0254" "HTO-0258" "APC"      "FITC"
### It means that the above are the 2 hashtags used in this experiment
### "HTO-0254" "HTO-0258" are the hashtags, and "APC"      "FITC" is actually a Probe
matrix_04 <- as.data.frame(t(myPool_4))
## Save the Data for "APC"      "FITC" into a Separate Variable
probe_names <- c("APC","FITC")
Probe_data_4 <- myPool_4[probe_names, , drop = FALSE]
## drop = FALSE argument ensures that the result is returned as a matrix rather than a vector, which is useful if to maintain the same data structure

### Probes Only, NO  hashTags                     ###

mySeurat_PROBES_4 <- CreateSeuratObject(counts = Probe_data_4, assay = "probes")

mySeurat_PROBES_4@meta.data$barcode_ORIGINAL <- colnames(mySeurat_PROBES_4)

myPROBES_metadata_4 <- mySeurat_PROBES_4@meta.data

my_POSITIVE_Probes_Metadata_4 <- subset(myPROBES_metadata_4, nCount_probes >= 0)

dim(my_POSITIVE_Probes_Metadata_4)


# Remove the row feature barcode from myPool_CSO
myPool_CSO_4 <- myPool_4[rownames(myPool_4) != probe_names, ]

rownames(myPool_CSO_4)
## [1] "HTO-0254" "HTO-0258"

mySeurat_04 <- CreateSeuratObject(counts = myPool_CSO_4, assay = "HTO")

mySeurat_04 <- NormalizeData(mySeurat_04, assay = "HTO", normalization.method = "LogNormalize")

mySeurat_04 <- MULTIseqDemux(mySeurat_04, assay = "HTO", quantile = 0.75)


Idents(mySeurat_04) <- "MULTI_ID"
table(Idents(mySeurat_04))
### Doublet HTO-0254 HTO-0258 
###    2      197      691

mySeurat_04@meta.data$barcode_ORIGINAL <- colnames(mySeurat_04)

mySeurat_04 <-left_join(mySeurat_04,my_POSITIVE_Probes_Metadata_4, by=c("barcode_ORIGINAL"))

#saveRDS(mySeurat_11, file = paste0(AnalysisPath_PerRunPerPool,"/005010_MySeurat_Cells_with_CSO_and_VDJ.rds"))

mySeurat_04_df <- mySeurat_04@meta.data
dim(mySeurat_04_df)
#[1] 890   9
mySeurat_04_df <- mySeurat_04_df[,c(4,6)]
#matrix_04 <- as.data.frame(t(myPool_4))
matrix_04$barcode_ORIGINAL <- rownames(matrix_04)

meta_04 <- merge(mySeurat_04_df, matrix_04,by="barcode_ORIGINAL")
meta_04$pool_ID <- "240829_P04"
write.csv(meta_04, file = paste0(AnalysisPath_PerRunPerPool, "240829_P04/Cells_with_CSO_and_FB_MetaData.csv"), row.names = FALSE)


#rbind 4 pools

mega_df <- rbind(meta_01,meta_02,meta_03,meta_04)
dim(mega_df)
# [1] 3286    7
##total 3286 cells

APC_negative_cells <- subset(mega_df, pool_ID %in% c("240829_P02", "240829_P04"))
dim(APC_negative_cells)
table(APC_negative_cells$pool_ID)
#240829_P02 240829_P04 
#  761        890 
APC_false_positive <- subset(APC_negative_cells, APC > 20)
dim(APC_false_positive)
p1 <- ggplot(mega_df, aes(x=pool_ID, y=APC)) + geom_jitter(aes(colour = MULTI_ID)) + theme_classic() + ggtitle("APC") + theme(axis.text=element_text(size=14), plot.title = element_text(size = 40, face = "bold"))
p2 <- ggplot(mega_df, aes(x=pool_ID, y=FITC)) + geom_jitter(aes(colour = MULTI_ID)) + theme_classic() + ggtitle("FITC") + theme(axis.text=element_text(size=14), plot.title = element_text(size = 40, face = "bold"))

p3 <-  ggplot(APC_negative_cells, aes(x=FITC, y=APC, color = MULTI_ID)) + 
  geom_point(shape=16, size=4,alpha =0.7) + 
  theme_classic() + ggtitle("FITC VS APC count on the cells") +
  geom_smooth(method = "lm", colour="black", linewidth=0.5)