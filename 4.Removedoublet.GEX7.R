#  Normalization and regressing out unwanted variation
# options(Seurat.object.assay.version = 'v3')
suppressPackageStartupMessages({
  library(SeuratWrappers)  
  library(Seurat)
  library(tidyverse)
  library(ggsci)
  library(patchwork)
  library(glue)
  library(metap) 
  library(multtest)
  library(GenomeInfoDb)
  library(SingleR)
  library(SingleCellExperiment)
  library(celldex)
  library(scCustomize)
  library(cowplot)
  library(patchwork)
  library(tidyverse)
  library(cowplot)
  library(RCurl)
  library(Nebulosa)
})


# BiocManager::install("batchelor") 
library(batchelor)
library(scDblFinder)
rm(list = ls())
flag = today()
flag = glue("YCC21.GEX7.{flag}")


# v5 <- UpdateSeuratObject(object = obj), update v5 object, otherwise the
# pipelien will not run.



my36colors <-c( '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
                '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
                '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
                '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
                '#712820', '#DCC1DD', '#CCE0F5','#CCC9E6', '#625D9E', '#68A180', '#3A6963',
                '#968175','#E5D2DD', "#e4ff1a","#E11299","#E98764","#cdb4db","#a2d2ff" ,"#FFEAEA", "#0081a7","#f07167","#fed9b7","#80ed99","#e9c46a","#28CECA", "#ffea00", "#c1d3fe", "#faaa8d"
)

my36colors <- unique(my36colors)

##################################### load data and create cluster #######################################

########### lessons learnt: need to update to Version 5 object (on June6,2024)

# BiocManager::install("scdblFinder") 
options(future.globals.maxSize = 8000 * 1024^2)
obj <- readRDS("Three_Lanes_Nov7_2024/data/GEX7-QC.YCC21.GEX7.2025-06-30.Rds")

# An object of class Seurat 
# 33756 features across 39080 samples within 1 assay 
# Active assay: RNA (33756 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap


# Clustering for scdblFinder

 
 # obj = NormalizeData(obj)
 # obj = FindVariableFeatures(obj)
 # obj = ScaleData(obj)
 
 
 obj = NormalizeData(obj)
 obj = FindVariableFeatures(obj)
 obj = ScaleData(obj)
 obj = RunPCA(obj, verbose = T)
 # DimPlot(obj, reduction = "pca")
 ElbowPlot(object = obj)
 obj = FindNeighbors(obj, dims = 1:20)
 obj = FindClusters( obj)
 obj = RunUMAP(obj, dims = 1:20)
 
 
  
 


# objtry <- map(obj_list, seu_processing)
# 
# saveRDS(objtry, glue("data/obj_list_afterUMAP.{flag}.Rds"))

#### Umap visualization
DimPlot_scCustom(obj, label = F, reduction  = "umap")+
  ggtitle("Before doublet removal")

ggsave(glue(glue("Three_Lanes_Nov7_2024/figures/before_dblFinder-umap.{flag}.png")), 
       width = 7, height = 6)



###################################### Remove doublet #####################################

objtry <- list(obj)
finding_doublet <- function(x){
  x = scDblFinder(GetAssayData(x,slot = "counts"), clusters = Idents(x))
}
 
# Assuming the input to be a matrix of counts or expected counts.
# 13 clusters
# Creating ~25000 artificial doublets...
# Dimensional reduction
# Evaluating kNN...
# Training model...
# iter=0, 12609 cells excluded from training.
# iter=1, 12390 cells excluded from training.
# iter=2, 12375 cells excluded from training.
# Threshold found:0.002
# 13436 (25.4%) doublets called
sce_list <- map(objtry, finding_doublet)
objtry


sce_list[[1]]$scDblFinder.class
 



obj$multiplet <- sce_list[[1]]$scDblFinder.class
obj_rmdbl <- subset(obj, subset = multiplet == "singlet")



# save rmDBL objects
saveRDS(obj=obj, glue("Three_Lanes_Nov7_2024/data/Before-rmdbl.{flag}.Rds"))

saveRDS(obj_rmdbl, glue("Three_Lanes_Nov7_2024/data/After-rmdbl.{flag}.Rds"))

# Dimplot to show doublet and guide RNA
DimPlot_scCustom(obj , label = T, 
                 reduction  = "umap", 
                 group.by = "multiplet")+
  ggtitle("Before doublet removal")|DimPlot_scCustom(obj , 
                                                        label = T, 
                                                        reduction  = "umap",
                                                        group.by = "TYPE",
                                                     repel = T
                                                        )+
  ggtitle("Before doublet removal gRNA")
ggsave(glue("Three_Lanes_Nov7_2024/figures/predlb-guideRNA.umap.{flag}.png"), width = 13, height = 6)


DimPlot_scCustom(obj_rmdbl , label = T, 
                 reduction  = "umap", 
                 repel = T,
                 group.by = "multiplet")+
  ggtitle("After doublet removal")|DimPlot_scCustom(obj_rmdbl , 
                                                     label = T, 
                                                     reduction  = "umap",
                                                     group.by = "TYPE",
                                                    repel = T
  )+
  ggtitle("After doublet removal gRNA")
ggsave(glue("Three_Lanes_Nov7_2024/figures/postdlb-guideRNA.umap.{flag}.png"), width = 8, height = 6)

# obj_rmdbl <- subset(obj, subset = multiplet == "singlet")
obj;obj_rmdbl

# An object of class Seurat 
# 33756 features across 39080 samples within 1 assay 
# Active assay: RNA (33756 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca
# An object of class Seurat 
# 33756 features across 33140 samples within 1 assay 
# Active assay: RNA (33756 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca


table(obj$TYPE, obj$multiplet)

# singlet doublet
# Multiple sgRNA      2959     472
# Negative control    2431     466
# Not detected        1661      78
# Positive control     488      96
# sgRNA              25601    4828
table(obj_rmdbl$TYPE, obj_rmdbl$multiplet)
# singlet
# Multiple sgRNA      2959
# Negative control    2431
# Not detected        1661
# Positive control     488
# sgRNA              25601

