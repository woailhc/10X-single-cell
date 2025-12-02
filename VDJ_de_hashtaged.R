vdj_S1 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO1_2_eOT/filtered_contig_annotations.csv', sep=",")
vdj_S2 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO1_2_KO11/filtered_contig_annotations.csv', sep=",")
vdj_S3 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO3_4_5_eOT/filtered_contig_annotations.csv', sep=",")
vdj_S4 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO3_4_5_KO11/filtered_contig_annotations.csv', sep=",")
vdj_S5 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO6_7_8_9_10_eOT/filtered_contig_annotations.csv', sep=",")
vdj_S6 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO6_7_KO11/filtered_contig_annotations.csv', sep=",")
vdj_S7 <- read.csv('C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO7_8_9_10_KO11/filtered_contig_annotations.csv', sep=",")
library(Seurat)

CSO_1_seurat <- Read10X(data.dir = "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO1_2_eOT/filtered_feature_bc_matrix")
CSO_1 <- t(as.matrix(CSO_1_seurat))
dim(CSO_1)
#[1] 1225  10
CSO_2_seurat <- Read10X(data.dir = "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO1_2_KO11/filtered_feature_bc_matrix")
CSO_2 <- t(as.matrix(CSO_2_seurat))
CSO_3_seurat <- Read10X(data.dir = "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO3_4_5_eOT/filtered_feature_bc_matrix")
CSO_3 <- t(as.matrix(CSO_3_seurat))
CSO_4_seurat <- Read10X(data.dir = "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/cellranger_results/HTO3_4_5_KO11/filtered_feature_bc_matrix")
CSO_4 <- t(as.matrix(CSO_4_seurat))


HTO_251_S1 <- CSO_1[CSO_1[,1] >= 100,]
HTO_252_S1 <- CSO_1[CSO_1[,2] >= 100,]
dim(HTO_251_S1)
#[1] 95 10
dim(HTO_252_S2)
#[1] 1140   10
VDJ_0251_S1 <- vdj_S1[which(vdj_S1$barcode %in% rownames(HTO_251_S1)),]
VDJ_0252_S1 <- vdj_S1[which(vdj_S1$barcode %in% rownames(HTO_252_S1)),]

HTO_251_S2 <- CSO_2[CSO_2[,1] >= 100,]
HTO_252_S2 <- CSO_2[CSO_2[,2] >= 100,]
VDJ_0251_S2 <- vdj_S2[which(vdj_S2$barcode %in% rownames(HTO_251_S2)),]
VDJ_0252_S2 <- vdj_S2[which(vdj_S2$barcode %in% rownames(HTO_252_S2)),]


HTO_253_S3 <- CSO_3[CSO_3[,3] >= 100,]
HTO_254_S3 <- CSO_3[CSO_3[,4] >= 100,]
HTO_255_S3 <- CSO_3[CSO_3[,5] >= 100,]

HTO_253_S4 <- CSO_4[CSO_4[,3] >= 100,]
HTO_254_S4 <- CSO_4[CSO_4[,4] >= 100,]
HTO_255_S4 <- CSO_4[CSO_4[,5] >= 100,]

VDJ_0253_S3 <- vdj_S3[which(vdj_S3$barcode %in% rownames(HTO_253_S3)),]
VDJ_0254_S3 <- vdj_S3[which(vdj_S3$barcode %in% rownames(HTO_254_S3)),]
VDJ_0255_S3 <- vdj_S3[which(vdj_S3$barcode %in% rownames(HTO_255_S3)),]
VDJ_0253_S4 <- vdj_S4[which(vdj_S4$barcode %in% rownames(HTO_253_S4)),]
VDJ_0254_S4 <- vdj_S4[which(vdj_S4$barcode %in% rownames(HTO_254_S4)),]
VDJ_0255_S4 <- vdj_S4[which(vdj_S4$barcode %in% rownames(HTO_255_S4)),]


length(intersect(rownames(HTO_251_S1),rownames(HTO_252_S1)))
#[1] 10
# 10 cells CSO count of both HTO_0251 and HTO_0252, is higher than 100.
HTO_intersect_S1 <- intersect(rownames(HTO_251_S1),rownames(HTO_252_S1))
HTO_intersect_CSO1 <- CSO_1[rownames(CSO_1) %in% HTO_intersect_S1,]
dim(HTO_intersect_CSO1)
#[1] 10 10

# remove the doublets, 35 cells are in both HTO_0251 and HTO_0252
VDJ_0251_S1 <- VDJ_0251_S1[-which(VDJ_0251_S1$barcode %in% rownames(HTO_intersect_CSO1)),]
dim(VDJ_0251_S1)
#[1] 92   8
VDJ_0252_S1 <- VDJ_0252_S1[-which(VDJ_0252_S1$barcode %in% rownames(HTO_intersect_CSO1)),]
dim(VDJ_0252_S1)

#S2
HTO_intersect_S2 <- intersect(rownames(HTO_251_S2),rownames(HTO_252_S2))
HTO_intersect_CSO2 <- CSO_2[rownames(CSO_2) %in% HTO_intersect_S2,]
dim(HTO_intersect_CSO2)

# remove the doublets, 35 cells are in both HTO_0251 and HTO_0252
VDJ_0251_S2 <- VDJ_0251_S2[-which(VDJ_0251_S2$barcode %in% rownames(HTO_intersect_CSO2)),]
dim(VDJ_0251_S2)
#[1] 92   8
VDJ_0252_S2 <- VDJ_0252_S2[-which(VDJ_0252_S2$barcode %in% rownames(HTO_intersect_CSO2)),]
dim(VDJ_0252_S2)

#S3
list1_S3 <- intersect(rownames(HTO_253_S3),rownames(HTO_254_S3))
list2_S3 <- intersect(rownames(HTO_255_S3),rownames(HTO_254_S3))
list3_S3 <- intersect(rownames(HTO_253_S3),rownames(HTO_255_S3))
HTO_intersect_S3 <- append(list1_S3,list2_S3)
HTO_intersect_S3 <- append(HTO_intersect_S3, list3_S3)
HTO_intersect_CSO3 <- CSO_3[rownames(CSO_3) %in% HTO_intersect_S3,]
dim(HTO_intersect_CSO3)

#S3
VDJ_0253_S3 <- VDJ_0253_S3[-which(VDJ_0253_S3$barcode %in% rownames(HTO_intersect_CSO3)),]
dim(VDJ_0253_S3)
#[1] 348   8
VDJ_0254_S3 <- VDJ_0254_S3[-which(VDJ_0254_S3$barcode %in% rownames(HTO_intersect_CSO3)),]
dim(VDJ_0254_S3)
#[1] 165    8
VDJ_0255_S3 <- VDJ_0255_S3[-which(VDJ_0255_S3$barcode %in% rownames(HTO_intersect_CSO3)),]

#S4

list1_S4 <- intersect(rownames(HTO_253_S4),rownames(HTO_254_S4))
list2_S4 <- intersect(rownames(HTO_255_S4),rownames(HTO_254_S4))
list3_S4 <- intersect(rownames(HTO_253_S4),rownames(HTO_255_S4))
HTO_intersect_S4 <- append(list1_S4,list2_S4)
HTO_intersect_S4 <- append(HTO_intersect_S4, list3_S4)
HTO_intersect_CSO4 <- CSO_4[rownames(CSO_4) %in% HTO_intersect_S4,]
dim(HTO_intersect_CSO4)

#S4
VDJ_0253_S4 <- VDJ_0253_S4[-which(VDJ_0253_S4$barcode %in% rownames(HTO_intersect_CSO4)),]
dim(VDJ_0253_S4)
#[1] 564  31
VDJ_0254_S4 <- VDJ_0254_S4[-which(VDJ_0254_S4$barcode %in% rownames(HTO_intersect_CSO4)),]
dim(VDJ_0254_S4)
#[1] 118    8
VDJ_0255_S4 <- VDJ_0255_S4[-which(VDJ_0255_S4$barcode %in% rownames(HTO_intersect_CSO4)),]



write.table(VDJ_0253_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0253_S3.txt",quote = FALSE, sep="\t")
write.table(VDJ_0254_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0254_S3.txt",quote = FALSE, sep="\t")
write.table(VDJ_0255_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0255_S3.txt",quote = FALSE, sep="\t")
write.table(VDJ_0253_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0253_S4.txt",quote = FALSE, sep="\t")
write.table(VDJ_0254_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0254_S4.txt",quote = FALSE, sep="\t")
write.table(VDJ_0255_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0255_S4.txt",quote = FALSE, sep="\t")
write.table(VDJ_0251_S1, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0251_S1.txt",quote = FALSE, sep="\t")
write.table(VDJ_0252_S1, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0252_S1.txt",quote = FALSE, sep="\t")
write.table(VDJ_0251_S2, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0251_S2.txt",quote = FALSE, sep="\t")
write.table(VDJ_0252_S2, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/VDJ_0252_S2.txt",quote = FALSE, sep="\t")

# write the unfiltered files in a different location
#write.table(VDJ_0253_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0253_S3.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0254_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0254_S3.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0255_S3, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0255_S3.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0253_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0253_S4.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0254_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0254_S4.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0255_S4, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0255_S4.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0251_S1, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0251_S1.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0252_S1, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0252_S1.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0251_S2, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0251_S2.txt",quote = FALSE, sep="\t")
#write.table(VDJ_0252_S2, "C:/Users/wuw5/Desktop/WW/Projects/G001_10X_test/R/De_hashtaged/raw_VDJ_0252_S2.txt",quote = FALSE, sep="\t")
