#!/usr/bin/env Rscript
# ==============================================================================
# Title: scRNA-seq T cell subset analysis pipeline (GFP vs ID4)
# Description: Load 10x data -> QC -> T cell subset -> SCTransform -> 
#              clustering -> annotation -> DEG -> cell proportion stats
# Usage: conda activate singlecell; Rscript this_script.R
# ==============================================================================

library(Seurat)
library(patchwork)
library(clustree)
library(tidyverse)
library(plyr)
library(ggpubr)
library(ggsci)
library(ComplexHeatmap)
library(circlize)
library(harmony)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
set.seed(101)
library(future)
library(scDblFinder)
plan("multicore", workers = 10)
options(future.globals.maxSize = 100000 * 1024^2) #50G
options(future.seed = TRUE)
set.resolutions <- seq(0.2, 1.2, by = 0.1)
setwd("/data/activate_data/lanyiheng/sunchengfang/20250902_scRNA/Results")


# ==============================================================================
# Step 1: Define function for doublet removal (scDblFinder)
# ==============================================================================

FunctionScDblFinder.RNA <- function(Seurat.object, clusters = NULL, samples = NULL, nfeatures = 1000, dims = 20, dbr = NULL, n.core = 10, seed = 12345){
  set.seed(seed)
  require(scDblFinder)
  require(BiocParallel)
  sce <- as.SingleCellExperiment(Seurat.object)
  sce <- scDblFinder(sce, clusters = clusters, samples = samples, nfeatures = nfeatures, dims = dims, BPPARAM = MulticoreParam(n.core))
  Seurat.object <- AddMetaData(Seurat.object, sce$scDblFinder.class, "scDblFinder.class")
  Seurat.object <- AddMetaData(Seurat.object, sce$scDblFinder.score, "scDblFinder.score")
  return(Seurat.object)
}

# ==============================================================================
# Step 2: Load 10x data, per-sample QC and doublet removal
# ==============================================================================

samples <- c("GFP", "ID4")
scRNA.list <- sapply(samples, function(x){
  scRNA.data <- Read10X_h5(filename = paste0("/data/activate_data/lanyiheng/sunchengfang/20250902_scRNA/", x, "/outs/filtered_feature_bc_matrix.h5"))
  scRNA.data <- CreateSeuratObject(counts = scRNA.data, project = x, min.cells = 3, min.features = 200)# QC
  scRNA.data[["mt_ratio_RNA"]] <- PercentageFeatureSet(scRNA.data, pattern = "^MT-")
  scRNA.data[["rp_ratio_RNA"]] <- PercentageFeatureSet(scRNA.data, pattern = "^RPL|^RPS")
  scRNA.data <- subset(scRNA.data, subset = nFeature_RNA > 500 & nCount_RNA > 1000 & mt_ratio_RNA < 10) # remove low-quality cells
  scRNA.data <- FunctionScDblFinder.RNA(Seurat.object = scRNA.data, nfeatures = 2000, dims = 30, n.core = 16)
  scRNA.data <- subset(scRNA.data, subset = scDblFinder.class == "singlet") # remove doublets
  return(scRNA.data)
})

scRNA <- merge(scRNA.list[[1]], y = scRNA.list[2:length(scRNA.list)],
               add.cell.ids = c("GFP", "ID4"),
               project = "scRNA")
orig.ident <- mapvalues(scRNA$orig.ident, 
                        from = samples, 
                        to = c("GFP", "ID4"))
scRNA <- AddMetaData(object = scRNA, metadata = orig.ident, col.name = "orig.ident")
scRNA.pro <- subset(scRNA, subset = nFeature_RNA < 6000 & nCount_RNA < 30000) # QC
saveRDS(scRNA.pro, file = "scRNA.pro.rds")#17721 cells


scRNA.pro <- readRDS("scRNA.pro.rds")

# ==============================================================================
# Step 3: T cell screening and QC plots
# ==============================================================================

genes <- c("CD3D", "CD3E", "CD4", "CD8A","CD3G","CD247")#CD3D/E/G/CD247.
cnt_gfp <- GetAssayData(scRNA.pro, assay = "RNA", layer = "counts.GFP")[genes, , drop = FALSE]
cnt_id4 <- GetAssayData(scRNA.pro, assay = "RNA", layer = "counts.ID4")[genes, , drop = FALSE]

keep_gfp <- (cnt_gfp["CD3D", ] > 0 | cnt_gfp["CD3E", ] > 0 | cnt_gfp["CD3G", ] > 0 | cnt_gfp["CD247", ] > 0)
keep_id4 <- (cnt_id4["CD3D", ] > 0 | cnt_id4["CD3E", ] > 0 | cnt_id4["CD3G", ] > 0 | cnt_id4["CD247", ] > 0)

cells_use <- c(colnames(cnt_gfp)[keep_gfp],
               colnames(cnt_id4)[keep_id4])

scRNA.pro <- subset(scRNA.pro, cells = cells_use)

saveRDS(scRNA.pro, file = "scRNA.pro.Tcells.rds") #16692 cells

pdf("1.FinalFiltering.QC.pdf")
VlnPlot(
  object = scRNA.pro,
  features = c("nCount_RNA", "nFeature_RNA"),
  ncol = 2,
  pt.size = 0,
  group.by = 'orig.ident'
) & xlab("") & theme(title = element_text(size=10), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
VlnPlot(
  object = scRNA.pro,
  features = c("mt_ratio_RNA", "rp_ratio_RNA"),
  ncol = 2,
  pt.size = 0,
  group.by = 'orig.ident'
) & xlab("") & theme(title = element_text(size=10), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
# log10
VlnPlot(
  object = scRNA.pro,
  features = c("nCount_RNA", "nFeature_RNA"),
  ncol = 2,
  pt.size = 0,
  group.by = 'orig.ident'
) & xlab("") & yscale("log10", .format = TRUE) & theme(title = element_text(size=10), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()

# ==============================================================================
# Step 4: Normalization, dimensionality reduction and clustering
# ==============================================================================

## 1. NormalizeData + SCT
scRNA.pro <- NormalizeData(scRNA.pro)
scRNA.pro <- SCTransform(
  scRNA.pro,
  vst.flavor     = "v2",
  vars.to.regress= "nCount_RNA",
  verbose        = FALSE
)

## 2. PCA
length(VariableFeatures(scRNA.pro))
scRNA.pro <- RunPCA(scRNA.pro, npcs = 50, features = VariableFeatures(scRNA.pro), verbose = FALSE)
pdf("2.pca_before_batch_effect.pdf")
DimPlot(object = scRNA.pro, reduction = "pca", group.by = "orig.ident")
ElbowPlot(scRNA.pro, ndims = 50)
dev.off()


## 3.clustering
options(future.seed = TRUE)
scRNA.pro <- FindNeighbors(scRNA.pro, dims = 1:30, reduction = "pca", verbose = FALSE)
scRNA.pro <- FindClusters(scRNA.pro, reduction = "pca",resolution = set.resolutions,dims = 1:30, verbose = FALSE)
scRNA.pro <- RunUMAP(scRNA.pro, dims = 1:30,reduction = "pca",verbose = FALSE)
scRNA.pro <- RunTSNE(scRNA.pro, dims = 1:30,reduction = "pca",verbose = FALSE)

## 4. visualization with max resolution
pdf("3.umap&tsne_res.1.2.pdf")
DimPlot(scRNA.pro, reduction = "umap", group.by = "seurat_clusters")
DimPlot(scRNA.pro, reduction = "tsne", group.by = "seurat_clusters")
dev.off()

## 5. resolution selection
pdf("clutree.pdf")
clustree(scRNA.pro)
dev.off()
scRNA.pro$seurat_clusters <- scRNA.pro$SCT_snn_res.0.4

## 6. visualization with res.0.4
pdf("4.umap&tsne_res.0.4.pdf", height = 6, width = 10)
DimPlot(scRNA.pro, reduction = "umap",label = T,repel = TRUE, split.by = "orig.ident", group.by = "seurat_clusters")
DimPlot(scRNA.pro, reduction = "tsne",label = T,repel = TRUE, split.by = "orig.ident", group.by = "seurat_clusters")
dev.off()

saveRDS(scRNA.pro, file = "scRNA.pro.Tcell.v2.rds")

# ==============================================================================
# Step 5: Cell annotation and differential expression analysis
# ==============================================================================

##cluster preliminary information
DefaultAssay(scRNA.pro) <- "RNA"
pdf("5.cluster.FeaturePlot.pdf", height = 30, width = 10)
FeaturePlot(scRNA.pro, reduction = "umap", cols = c("lightgrey", "red"), split.by = "orig.ident", features = c("CD3D", "CCR7", "CD4", "CD8A", "GZMB", "MKI67"), ncol = 2)
FeaturePlot(scRNA.pro, reduction = "tsne", cols = c("lightgrey", "red"), split.by = "orig.ident", features = c("CD3D", "CCR7", "CD4", "CD8A", "GZMB", "MKI67"), ncol = 2)
dev.off()

## cluster rename
clusters <- plyr::mapvalues(scRNA.pro$seurat_clusters, 
                            from = c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9"),
                            to = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"))
scRNA.pro$cellType <- paste0("C", clusters)
scRNA.pro$cellType <- factor(scRNA.pro$cellType, levels = c("C6", "C3", "C7", "C5", "C10", "C1", "C2", "C4", "C9", "C8"))
scRNA.pro$seurat_clusters <- scRNA.pro$cellType
Idents(scRNA.pro) <- scRNA.pro$cellType

## differential analysis
scRNA.pro <- PrepSCTFindMarkers(scRNA.pro)
Idents(scRNA.pro) <- scRNA.pro$seurat_clusters
DEG.cluster <- FindAllMarkers(scRNA.pro, only.pos = TRUE,
                              group.by = "seurat_clusters",
                              assay = "SCT", min.pct = 0.25)
DEG.cluster.sig <- DEG.cluster[which(DEG.cluster$p_val_adj < 0.05 & DEG.cluster$avg_log2FC > 0.25),]
saveRDS(DEG.cluster.sig, file = "DEG.cluster.sig.rds")
write.table(DEG.cluster.sig, file = "DEG.cluster.sig.txt", quote = F, sep = "\t", row.names = F)

pdf("7.umap&tsne_Final.pdf", height = 6, width = 10)
DimPlot(scRNA.pro, reduction = "umap",label = T,repel = TRUE, split.by = "orig.ident", group.by = "seurat_clusters")
DimPlot(scRNA.pro, reduction = "tsne",label = T,repel = TRUE, split.by = "orig.ident", group.by = "seurat_clusters")
dev.off()

## Dotplot.topmakers

pdf("8.cluster.Dotplot.topmakers.pdf", height = 5, width = 10)
featureMarker <- c("IL7R","NELL2", "TCF7", "SLC35D2", "DTL", "E2F1", "MCM10", "MCM2",
                   "MCM4", "GINS2", "CCNB1", "CDC20", "CCNB2", "KIF14", "UBE2C", "TOP2A","CDK1",
                   "MKI67", "CD40LG", "GPR183", "CD4", "TMEM173", "GNLY", "KLRD1",
                   "ITGA1", "GZMH", "GZMA", "NKG7", "CCL4L2", "CCL4", "CCL3",  "GZMK",
                  "IFNG", "TNFRSF18", "GZMB", "BATF3","TNFSF10","APOE","ACTC1","MEF2C","ZNF90","TRDC","TRGC2","RTKN2")
DotPlot(scRNA.pro, features = featureMarker, assay = "RNA", group.by = "seurat_clusters", cols = c("#1e90ff", "#ff5a36"), dot.scale = 5) + theme(axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5))

featureMarker <- c("CD4","CD8A", "TCF7", "CCR7", "IFNG", "GNLY", "TOP2A", "MKI67")
DotPlot(scRNA.pro, features = featureMarker, assay = "RNA", group.by = "seurat_clusters", cols = c("#1e90ff", "#ff5a36"), dot.scale = 10) + theme(axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5))

dev.off()

# ==============================================================================
# Step 6: Cell proportion statistics and group comparison
# ==============================================================================

#### cell ratio information
cell_percentage <- scRNA.pro@active.ident
write.table(cell_percentage,file = 'merged_cell_percentage.csv',sep = ",")

cell_ratio <- prop.table(table(Idents(scRNA.pro)))
write.table(cell_ratio,file = 'cell_ratio_merged.csv',sep = ",")
Cellratio <- prop.table(table(Idents(scRNA.pro), scRNA.pro$orig.ident), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio)
colnames(Cellratio)<-c("cellType","group","cellratio")

allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")

p1<-ggplot(Cellratio) + geom_bar(aes(x =group, y= cellratio, fill = cellType),stat = "identity",width = 0.7,linewidth = 0.5,colour = '#222222')+ 
  theme_classic() + labs(y = 'Ratio',x='Groups') + scale_fill_manual(values = allcolour)+ theme(panel.border = element_rect(fill=NA,color="black", linewidth=0.5, linetype="solid"))
ggsave(p1,file="9.cell_ratio.pdf",width=3,height=8)

#### cell ratio comparision
cellRatio <- as.data.frame(table(scRNA.pro@meta.data[,c("orig.ident", "cellType")]))
cellNumber <- as.data.frame(table(scRNA.pro@meta.data[,c("orig.ident")]))
cellNumber <- rep(cellNumber$Freq, times = length(levels(scRNA.pro$seurat_clusters)))
cellRatio$cellNumber <- cellNumber
cellRatio$ratio <- round(cellRatio$Freq / cellRatio$cellNumber * 100, 2)
ID4.change <- cellRatio$ratio[seq(2, nrow(cellRatio), by = 2)] / cellRatio$ratio[seq(1, nrow(cellRatio), by = 2)]
ID4.change <- data.frame(cellType = cellRatio$cellType[seq(2, nrow(cellRatio), by = 2)], change = ID4.change)
ID4.change$type <- "Increase"
ID4.change$type[which(ID4.change$change < 1)] <- "Decrease"
ID4.change$type <- factor(ID4.change$type, levels = c("Increase", "Decrease"))
ID4.change$change <- log2(ID4.change$change)
pdf("10.cell_ratio_change.pdf", height = 5, width = 4)
ggbarplot(ID4.change, x = "cellType", y = "change", fill = "type", color = "type", sort.val = "desc", palette = c("#E64B35", "#214DA9"), position = position_dodge(1), ylab = "Log2(fold change (ID4 vs GFP))", xlab = "") + rotate_x_text(90)
dev.off()

saveRDS(scRNA.pro, file = "scRNA.pro.Tcell.v2.rds")