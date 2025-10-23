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



# An object of class Seurat 
# 33756 features across 39080 samples within 1 assay 
# Active assay: RNA (33756 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap


# Clustering for scdblFinder

 
 # obj = NormalizeData(obj)
 # obj = FindVariableFeatures(obj)
 # obj = ScaleData(obj)

D7 <- readRDS("YCC21/data/GEX7_filtered-QC.2025-07-02.Rds")
D14 <- readRDS("YCC21/data/GEX14_filtered-QC.2025-07-02.Rds")
D21 <- readRDS("YCC21/data/GEX21_filtered-QC.2025-07-02.Rds")

D7;D14;D21

scRNAlist <- list(D7,D14,D21)
names(scRNAlist) <- c("D7", "D14", "D21")



seu_processing <- function(obj){ obj = NormalizeData(obj)
 obj = FindVariableFeatures(obj)
 obj = ScaleData(obj)
 obj = RunPCA(obj, verbose = T)
 # DimPlot(obj, reduction = "pca")
 ElbowPlot(object = obj)
 obj = FindNeighbors(obj, dims = 1:20)
 obj = FindClusters(obj)
 obj = RunUMAP(obj, dims = 1:20)
 
}
  
scRNAlist <- map(scRNAlist, seu_processing)
 # scRNAlist[[1]]@meta.data %>% head 

# scRNAlist<- map(obj_list, seu_processing)
# 
# saveRDS(objtry, glue("data/obj_list_afterUMAP.{flag}.Rds"))

#### Umap visualization
DimPlot_scCustom(scRNAlist[[1]], label = T, reduction  = "umap",
                 group.by = c("seurat_clusters"))+
  ggtitle("Before doublet removal: D7")|
  DimPlot_scCustom(scRNAlist[[2]], label = T, reduction  = "umap",
                   group.by = c("seurat_clusters"))+
  ggtitle("Before doublet removal: D14")|
  DimPlot_scCustom(scRNAlist[[3]], label = T, reduction  = "umap",
                   group.by = c("seurat_clusters"))+
  ggtitle("Before doublet removal: D21")


ggsave(glue(glue("YCC21/figures/before_dblFinder-umap.allSamples.{flag}.png")), 
       width = 18, height = 5)
saveRDS(scRNAlist, glue("YCC21/data/scRNAlist.before dlbFinder.{flag}.Rds"))



###################################### Remove doublet #####################################

# scRNAlist<- list(obj)
# # finding_doublet <- function(x){
# #   x = scDblFinder(GetAssayData(x,slot = "counts"), 
# #                   clusters = Idents(x),
# #                   dbr = 0.1)
# # }

scRNAlist <- readRDS("YCC21/data/scRNAlist.before dlbFinder.2025-07-02.Rds")


finding_doublet <- function(x){
  x = scDblFinder(GetAssayData(x,slot = "counts"), 
                  clusters = Idents(x),
                  dbr = 0.12,
                  dbr.sd = 0
                  )
}



sce_list <- map(scRNAlist, finding_doublet)



sce_list[[3]]$scDblFinder.class
 

Add_dblmeta_ND_removeDoublets <- function(x,y){
  x$multiplet <- y$scDblFinder.class
  x <- subset(x, subset = multiplet == "singlet")
  return(x)
}

### map2 to add double info to scRNA list
scRNAlist_rmDBL <- map2(scRNAlist, sce_list, Add_dblmeta_ND_removeDoublets)

scRNAlist_rmDBL$D7@meta.data %>% tail

# save rmDBL objects
saveRDS(scRNAlist_rmDBL,glue("YCC21/data/scRNAlist_rmDBL.{flag}.Rds"))

# Dimplot to show doublet and guide RNA

# DimPlot_scCustom(scRNAlist_rmDBL[[1]] , label = T,
#                  reduction  = "umap",
#                  repel = T,
#                  group.by = "multiplet")+
#   ggtitle("After doublet removal")
# 
# DimPlot_scCustom(scRNAlist_rmDBL[[1]] ,
#                                                      label = T,
#                                                      reduction  = "umap",
#                                                      group.by = "TYPE",
#                                                     repel = T
#   )+
#   ggtitle("After doublet removal gRNA")
# ggsave(glue("YCC21/figures/postdlb-guideRNA.umap.{flag}.png"),
#        width = 8, height = 6)
# 




 

scRNAlist[[1]];scRNAlist_rmDBL[[1]]
scRNAlist[[2]];scRNAlist_rmDBL[[2]]
scRNAlist[[3]];scRNAlist_rmDBL[[3]]

scRNAlist[[1]];scRNAlist_rmDBL[[1]]
# An object of class Seurat 
# 33756 features across 39326 samples within 1 assay 
# Active assay: RNA (33756 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca
# An object of class Seurat 
# 33756 features across 35210 samples within 1 assay 
# Active assay: RNA (33756 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca

scRNAlist[[2]];scRNAlist_rmDBL[[2]]
# An object of class Seurat 
# 34089 features across 43039 samples within 1 assay 
# Active assay: RNA (34089 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca
# An object of class Seurat 
# 34089 features across 38507 samples within 1 assay 
# Active assay: RNA (34089 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca
 scRNAlist[[3]];scRNAlist_rmDBL[[3]]
# An object of class Seurat 
# 34214 features across 37304 samples within 1 assay 
# Active assay: RNA (34214 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca
# An object of class Seurat 
# 34214 features across 33385 samples within 1 assay 
# Active assay: RNA (34214 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 3 dimensional reductions calculated: tsne, umap, pca


# table(obj$TYPE, obj$multiplet)
# 
# # singlet doublet
# # Multiple sgRNA      2959     472
# # Negative control    2431     466
# # Not detected        1661      78
# # Positive control     488      96
# # sgRNA              25601    4828
# table(obj_rmdbl$TYPE, obj_rmdbl$multiplet)
# # singlet
# # Multiple sgRNA      2959
# # Negative control    2431
# # Not detected        1661
# # Positive control     488
# # sgRNA              25601

