## in this snippet, the last half if sem_two. which combines two seminoma samples.
#' the last half part is sem_two, which combines two seminoma samples.
library(Seurat)
library(SeuratDisk)
library(SeuratObject)
library(clustree)
library(SeuratWrappers)
library(scran)
library(scater)
library(scuttle)
library(edgeR)
library(pheatmap)
library(viridis)
library(RColorBrewer)
library(reticulate)
library(tidyverse)
library(patchwork)
library(ggrepel)
library(cowplot)
## library(future)
## remotes::install_github("mojaveazure/seurat-disk")
plan("multisession",workers = 50)
####################################################################################################
# remove(list=ls())
setwd("/media/cheng/Backup1/GHH/ED_sc/mouse/OutPut_mouse_ED_adult_rep1")
# save.image('ED_mouse.adult_1_20240922.rdata')
load('ED_mouse.adult_1_20231130.rdata')
list.files()
####################################################################################################
## Convert('D:/Penn/seminoma/201203C1/201203C1.h5ad', dest = "h5seurat", overwrite = TRUE, verbose = TRUE,)
##################################################################################################
ED_mouse.adult_1_data <- Read10X(data.dir = '/media/cheng/Backup1/GHH/ED_sc/mouse/OutPut_mouse_ED_adult_rep1/outs/filtered_feature_bc_matrix/')
class(ED_mouse.adult_1_data)
# ED_mouse.adult_1_data <- Read10X_h5("filtered_feature_bc_matrix.h5")
ED_mouse.adult_1 <- CreateSeuratObject(ED_mouse.adult_1_data, project = 'ED_mouse.adult_1', min.cells = 3, min.features = 200)
# ED_mouse.adult_1 <- LoadH5Seurat('D:/Penn/seminoma/201203C1/201203C1.h5seurat')
# ?LoadH5Seurat
####################################################################################################
#### QC
ED_mouse.adult_1_nCount <- colSums(x = ED_mouse.adult_1, slot='counts')
ED_mouse.adult_1_nFeature <- colSums(GetAssayData(object = ED_mouse.adult_1, slot = 'counts') > 0) 
head(ED_mouse.adult_1[[]])
ED_mouse.adult_1[['nCount_RNA']] <- ED_mouse.adult_1_nCount
ED_mouse.adult_1[['nFeature_RNA']] <- ED_mouse.adult_1_nFeature
################################################################################
ED_mouse.adult_1 <- PercentageFeatureSet(ED_mouse.adult_1, pattern = "^mt-", col.name = "percent_mt")
ED_mouse.adult_1 <- PercentageFeatureSet(ED_mouse.adult_1, "^Rp[sl]", col.name = "percent_ribo")
# Percentage hemoglobin genes - includes all genes starting with HB except HBP.
ED_mouse.adult_1 <- PercentageFeatureSet(ED_mouse.adult_1, "^Hb[^(p)]", col.name = "percent_hb")
ED_mouse.adult_1 <- PercentageFeatureSet(ED_mouse.adult_1, "Pecam1|pf4", col.name = "percent_plat")
summary(ED_mouse.adult_1[[]]$percent_mt)
################################################################################
ED_mouse.adult_1.info <- ED_mouse.adult_1@meta.data
head(ED_mouse.adult_1.info)
ED_mouse.adult_1.info$barcode <- rownames(ED_mouse.adult_1.info)
ED_mouse.adult_1.info$sample <- 'ED_mouse.adult_1' ##gsub('\\:.*', '', ED_mouse.adult_1.info$barcode)
table(ED_mouse.adult_1.info$sample, useNA='always')
ED_mouse.adult_1[['sample']] <- ED_mouse.adult_1.info$sample
#
pdf('0_QC_ED_mouse.adult_1.pdf', width = 6, height = 6)
VlnPlot(ED_mouse.adult_1, group.by = 'sample',
        features = c("nFeature_RNA", "nCount_RNA", "percent_mt", "percent_ribo", "percent_hb"), 
        pt.size = 0, ncol = 3) + 
  NoLegend()
dev.off()
################################################################################
## subset
ED_mouse.adult_1 <- subset(ED_mouse.adult_1, subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & percent_mt < 15)
# We filter out cells that have unique gene counts over 2,500 or less than
# 200 Note that low.thresholds and high.thresholds are used to define a
# 'gate'.  -Inf and Inf should be used if you don't want a lower or upper
# threshold.
# ED_mouse.adult_1 <- FilterCells(object = ED_mouse.adult_1, subset.names = c("nGene", "percent.mito"), low.thresholds = c(200, -Inf), high.thresholds = c(7000, 0.05))

## summary genes, and remove low expressed genes.
length(rownames(ED_mouse.adult_1))
length(colnames(ED_mouse.adult_1))
genes_sum <- rowSums(ED_mouse.adult_1)
genes_sum <- genes_sum[genes_sum >= 200]
head(names(genes_sum))
length(genes_sum)
## remove low expressed genes
ED_mouse.adult_1 <- subset(ED_mouse.adult_1, features = names(genes_sum)) #2021/10/30 97685 features across 134545 samples within 5 assays 
####################################################################################################
# ED_mouse.adult_1 <- SCTransform(ED_mouse.adult_1 , method = "glmGamPoi", vars.to.regress = c("nCount_RNA", "percent_mt"), verbose = TRUE)
ED_mouse.adult_1 <- NormalizeData(ED_mouse.adult_1, normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE)
ED_mouse.adult_1 <- FindVariableFeatures(ED_mouse.adult_1, selection.method = "vst", nfeatures = 2000, verbose = TRUE)
# Identify the 10 most highly variable genes
# top10 <- head(VariableFeatures(ED_mouse.adult_1), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(ED_mouse.adult_1)
plot2 <- LabelPoints(plot = plot1, points = head(VariableFeatures(ED_mouse.adult_1), 10), repel = TRUE)
pdf('0_QC_variable.genes_ED_mouse.adult_1.pdf', width = 10, height = 5)
plot1 + plot2
dev.off()
######################################
## convert human cell cycle score genes to mouse genes. Method 1: use biomart, sometimes it's too slow.
## m.s.genes <- convertHumanGeneList(cc.genes.updated.2019$s.genes)
## m.g2m.genes <- convertHumanGeneList(cc.genes.updated.2019$g2m.genes)
## install.packages('gprofiler2')
library(gprofiler2)
mmus_s = gorth(cc.genes.updated.2019$s.genes, source_organism = "hsapiens", target_organism = "mmusculus")$ortholog_name
mmus_g2m = gorth(cc.genes.updated.2019$g2m.genes, source_organism = "hsapiens", target_organism = "mmusculus")$ortholog_name
######################################
ED_mouse.adult_1 <- Seurat::CellCycleScoring(ED_mouse.adult_1, s.features = mmus_s, g2m.features = mmus_g2m, set.ident = TRUE) # g2m.features = cc.genes$g2m.genes, s.features = cc.genes$s.genes
ED_mouse.adult_1 <- ScaleData(object = ED_mouse.adult_1, vars.to.regress = c("nCount_RNA", "percent_mt",  'S.Score', 'G2M.Score'))
ED_mouse.adult_1 <- RunPCA(ED_mouse.adult_1, verbose = TRUE)
ED_mouse.adult_1 <- JackStraw(object = ED_mouse.adult_1, num.replicate = 100)
ED_mouse.adult_1 <- ScoreJackStraw(ED_mouse.adult_1, dims = 1:20)
pdf('0_QC_JackStrawPlot_ED_mouse.adult_1.pdf')
JackStrawPlot(ED_mouse.adult_1, dims = 1:15)
dev.off()
pdf('0_QC_ElbowPlot_ED_mouse.adult_1.pdf')
ElbowPlot(ED_mouse.adult_1)
dev.off()
####################################################################################################
## SCTransfrom!
## ED_mouse.adult_1 <- SCTransform(ED_mouse.adult_1 , method = "glmGamPoi", vars.to.regress = c("percent_mt",  'S.Score', 'G2M.Score'), verbose = TRUE)
## ED_mouse.adult_1 <- RunPCA(ED_mouse.adult_1, verbose = TRUE)
ED_mouse.adult_1 <- RunTSNE(ED_mouse.adult_1, dims = 1:20, check_duplicates = FALSE,verbose = TRUE)
ED_mouse.adult_1 <- RunUMAP(ED_mouse.adult_1, dims = 1:20, umap.method = 'uwot', n.neighbors = 30L, min.dist = 0.05, verbose = TRUE)
##
ED_mouse.adult_1 <- FindNeighbors(ED_mouse.adult_1, dims = 1:20, verbose = TRUE)
ED_mouse.adult_1 <- FindClusters(ED_mouse.adult_1, resolution = c(0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0), verbose = TRUE)
pdf('1_cell.cluster.tree_ED_mouse.adult_1.pdf', width = 15.5, height = 8, useDingbats = FALSE)
clustree(ED_mouse.adult_1, prefix = "RNA_snn_res.")
dev.off()
# ED_mouse.adult_1$SCT_snn_res.0.2 <- as.factor(as.numeric(as.character(ED_mouse.adult_1$SCT_snn_res.0.2)) + 1)
# ED_mouse.adult_1$SCT_snn_res.0.6 <- as.factor(as.numeric(as.character(ED_mouse.adult_1$SCT_snn_res.0.6)) + 1)
# ED_mouse.adult_1$SCT_snn_res.1 <- as.factor(as.numeric(as.character(ED_mouse.adult_1$SCT_snn_res.1)) + 1)
# ED_mouse.adult_1$SCT_snn_res.1.4 <- as.factor(as.numeric(as.character(ED_mouse.adult_1$SCT_snn_res.1.4)) + 1)
# ED_mouse.adult_1$SCT_snn_res.2 <- as.factor(as.numeric(as.character(ED_mouse.adult_1$SCT_snn_res.2)) + 1)

## DEGs
## remove MT- Blood gene?, and RSP RPL genes! 
genes_keep <- rownames(ED_mouse.adult_1)[stringr::str_starts(rownames(ED_mouse.adult_1), "Rps|Rpl|mt-|Malat1|^Hb[^(p)]", negate = TRUE)]
#
Idents(ED_mouse.adult_1) <- 'RNA_snn_res.0.4'
Marker_ED_mouse.adult_1_RNA_snn_res.0.4 <- FindAllMarkers(object = ED_mouse.adult_1, features = genes_keep, test.use = 'MAST', logfc.threshold = 0.25, only.pos = TRUE, verbose = TRUE)
write.csv(Marker_ED_mouse.adult_1_RNA_snn_res.0.4, 'Marker.ED_mouse.adult_1_RNA_snn_res.0.4.csv')

####################################################################################################
###################################################################################################
##
pdf('1_cell.cluster.umap.res.0.1_ED_mouse.adult_1.pdf', width = 5.5, height = 5, useDingbats = FALSE)
Idents(ED_mouse.adult_1) <- 'RNA_snn_res.0.1'
DimPlot(ED_mouse.adult_1, pt.size = 1.5, label = TRUE) + theme_kc() + theme(legend.position = "right") + scale_color_manual(values = colors_godsnot)
dev.off()
##
pdf('1_cell.cluster.tsne.res.0.1_ED_mouse.adult_1.pdf', width = 5.5, height = 5, useDingbats = FALSE)
Idents(ED_mouse.adult_1) <- 'RNA_snn_res.0.1'
DimPlot(ED_mouse.adult_1, pt.size = 1.5, reduction = 'tsne',label = TRUE) + theme_kc() + theme(legend.position = "right") + scale_color_manual(values = colors_godsnot)
dev.off()


"GO_BP_DIRECT"



