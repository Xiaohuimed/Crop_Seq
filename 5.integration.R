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

my36colors <-c( '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
                '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
                '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
                '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
                '#712820', '#DCC1DD', '#CCE0F5','#CCC9E6', '#625D9E', '#68A180', '#3A6963',
                '#968175','#E5D2DD', "#e4ff1a","#E11299","#E98764","#cdb4db","#a2d2ff" ,"#FFEAEA",
                "#0081a7","#f07167","#fed9b7","#80ed99"
                ,"#e9c46a","#28CECA", "#ffea00", "#c1d3fe", "#faaa8d"
)

my36colors <- unique(my36colors)

###-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


# flag = glue("{today()}.Int")
scRNAlist_rmDBL <- readRDS("YCC21/data/scRNAlist_rmDBL.2025-07-02.Rds")

scRNAlist_rmDBL

D7    
D14   
D21   



# Merge_Seurat_List(
#   scRNAlist_rmDBL,
#   add.cell.ids = NULL,
#   merge.data = TRUE,
#   project = "YCC21"
# )
merged_dbl_multipleGuide <-  merge(x = scRNAlist_rmDBL[[1]],
                                  y= scRNAlist_rmDBL[2:length(scRNAlist_rmDBL)],
                                  add.cell.ids = c("D7","D14","D21"),
                                  merge.data = T,
                                  merge.dr = T,
                                  project = "YCC21"
                    )

options(future.globals.maxSize = 800000 * 1024^2)

obj <- merged_dbl_multipleGuide
DefaultAssay(obj) <- "RNA"

metadata <- obj@meta.data %>% 
  mutate(ID = factor(ID, levels = c("D7","D14","D21")) )

obj@meta.data <- metadata
         
DimPlot_scCustom(obj, reduction = "umap", 
                 label = T, 
                 split.by = "ID")
DimPlot_scCustom(obj, reduction = "umap", 
                 label = F, 
                 group.by = "ID")|
  DimPlot_scCustom(obj, reduction = "umap", 
                   label = T)+
  labs(title = "Before integration")

ggsave(glue("YCC21/figures/umap.beforeInt.{flag}.png"),
       height = 6,
       width = 14.5,
       )

saveRDS(obj, glue("YCC21/data/D7D14D21.merging.{flag}.Rds"))


### since i choose merge.data = T and merge.dr = T, so maybe there is no need to do PCA? 
### i still choose to do anymore
# obj <- NormalizeData(obj)
# obj <- FindVariableFeatures(obj)
# obj <- ScaleData(obj)
# obj <- RunPCA(obj)
# ElbowPlot(obj)
# obj <- FindNeighbors(obj, dims = 1:20)
# obj <- FindClusters(obj)
# obj <- RunUMAP(obj, dims = 1:20)
# 
# DimPlot_scCustom(obj, reduction = "umap", 
#                  label = T, 
#                  split.by = "ID")
# ggsave(glue("YCC21/figures/umap.beforeInt.afterMerging.splitID.{flag}.png"),
#        height = 6,
#        width = 14.5,
# )
# DimPlot_scCustom(obj, reduction = "umap", 
#                  label = F, 
#                  group.by = "ID")|
#   DimPlot_scCustom(obj, reduction = "umap", 
#                    label = T)+
#   labs(title = "Before integration and after merging")
# 
# ggsave(glue("YCC21/figures/umap.beforeInt.afterMerging.{flag}.png"),
#        height = 6,
#        width = 14.5,
# )
# 
# ### not perform integration since the umaps looks quite okay after merging
# obj[["RNA"]] <- split(obj[["RNA"]], f = obj$ID)
# 
# obj <- IntegrateLayers(
#   object = obj, method = HarmonyIntegration,
#   orig.reduction = "pca", new.reduction = "Harmony",
#   verbose = TRUE
# )
# 
# 
# obj <- FindNeighbors(obj, reduction = "Harmony", dims = 1:20)
# obj <- FindClusters(obj, cluster.name = "harmony_clusters")
# 
# ElbowPlot(obj)
# obj <- RunUMAP(obj, reduction = "Harmony", 
#                dims = 1:20, 
#                reduction.name = "umap.harmony")
# 
# DimPlot_scCustom(obj, group.by = "ID", reduction = "umap.harmony")
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap_all.group.{flag}.png"), width = 8, height = 6)
# 
# DimPlot_scCustom(obj, split.by = "ID", reduction = "umap.harmony")
# 
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap_noInt.{flag}.png"), width = 14, height = 6)
# 
# 
# DimPlot_scCustom(obj, group.by = "ID", reduction = "umap")
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap.group.{flag}.png"), width = 8, height = 6)
# 
# 
# 
# DimPlot_scCustom(obj, split.by = "ID", reduction = "umap")
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap.{flag}.png"), width = 14, height = 6)
# 
# DimPlot_scCustom(obj, reduction = "pca", group.by = "ID")|
# DimPlot_scCustom(obj, reduction = "Harmony", group.by = "ID")
# ggsave(glue("Three_Lanes_Nov7_2024/images/pca.{flag}.png"), width = 14, height = 6)
# 
# 
# 
# saveRDS(obj, glue("Three_Lanes_Nov7_2024/data/D7D14D21.harmony.{flag}.Rds"))
# 
# obj <- JoinLayers(obj)


# gRNA <- str_replace_all(gRNA, "_","-")
negcontrol <- list("NEGCON-sg1", "NEGCON-sg2", "NEGCON-sg3", "NEGCON-sg4", "NEGCON-sg5",
                   "NEGCON-sg6", "NEGCON-sg7", "NEGCON-sg8", "NEGCON-sg9", "NEGCON-sg10",
                   "NEGCON-sg11", "NEGCON-sg12", "NEGCON-sg13", "NEGCON-sg14", "NEGCON-sg15",
                   "NEGCON-sg16", "NEGCON-sg17", "NEGCON-sg18", "NEGCON-sg19", "NEGCON-sg20",
                   "NEGCON-sg21", "NEGCON-sg22", "NEGCON-sg23", "NEGCON-sg24", "NEGCON-sg25",
                   "NEGCON-sg26", "NEGCON-sg27", "NEGCON-sg28", "NEGCON-sg29", "NEGCON-sg30",
                   "NEGCON-sg31", "NEGCON-sg32", "NEGCON-sg33", "NEGCON-sg34", "NEGCON-sg35",
                   "NEGCON-sg36", "NEGCON-sg37", "NEGCON-sg38", "NEGCON-sg39", "NEGCON-sg40",
                   "NEGCON-sg41", "NEGCON-sg42", "NEGCON-sg43", "NEGCON-sg44", "NEGCON-sg45")



poscontrol <- list(c(gRNA[430:450]))
guideRNA <- list(c(gRNA[1:429], gRNA[496:510]))

DefaultAssay(obj) <- "RNA"
obj$ID <- factor(obj$ID, 
                 levels = c("D7", "D14", "D21"))

# obj <- AddModuleScore(obj, features = negcontrol,name = "ID1")
# obj <- AddModuleScore(obj, features = poscontrol,name = "ID1")
# obj <- AddModuleScore(obj, features = guideRNA,name = "ID1")

# 
# DimPlot_scCustom(obj, reduction = "umap.harmony")|
#   DimPlot_scCustom(obj, reduction = "umap")
# 
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap-intPlusMerge.{flag}.png"), 
#        width = 13, height = 6)
# 
# 
# DimPlot_scCustom(obj, reduction = "umap.harmony",
#                  split.by = 'ID')/
# 
# DimPlot_scCustom(obj, reduction = "umap",
#                    split.by = 'ID')
# 
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap-intPlusMerge.{flag}.split.png"), 
#        width = 18, height = 12)
# 
# DimPlot_scCustom(obj, reduction = "umap.harmony",
#                  group.by = 'ID')/
#   
#   DimPlot_scCustom(obj, reduction = "umap",
#                    group.by = 'ID')
# ggsave(glue("Three_Lanes_Nov7_2024/images/umap-intPlusMerge.{flag}.group.png"), 
#        width = 7, height = 12)
# 
# png(glue("Three_Lanes_Nov7_2024/images/sgRNA.all.heatmap.{flag}.png"), 
#     width = 8, height = 20, units = "in",
#     res = 200)
# averageHeatmap(obj,
#                fontsize = 4,
#                markerGene = gRNA)
# dev.off()


obj@meta.data %>% 
  ggplot(aes(x = ID, fill = seurat_clusters))+
  geom_bar(position = position_fill())+
  scale_fill_manual(values = my36colors)+
  coord_cartesian(expand = FALSE)

ggsave(glue("YCC21/figures/cellproportion.{flag}.png"), 
       width = 6, height = 8)


p1 <- FeaturePlot_scCustom(obj, features = c("RUNX1-sg1",
                                       "RUNX1-sg2",
                                       "RUNX1-sg3",
                                       "SMAD4-sg1"   ,   
                                       "SMAD4-sg2"   ,  
                                       "SMAD4-sg3", 
                                       "POSCON-RPA3-sg1" ,
                                       "POSCON-RPA3-sg2"  ,
                                       "POSCON-RPA3-sg3"     ))
ggsave(glue("YCC21/figures/runxsmadpos.features.{flag}.png"), 
       width = 12, height = 9)
# plot_density(obj, features = c("RUNX1-sg1",
#                                "RUNX1-sg2",
#                                "RUNX1-sg3",
#                                "SMAD4-sg1"   ,   
#                                "SMAD4-sg2"   ,  
#                                "SMAD4-sg3", 
#                                "POSCON-RPA3-sg1" ,
#                                "POSCON-RPA3-sg2"  ,
#                                "POSCON-RPA3-sg3"   ,
#                                "NEGCON-sg1",
#                                "NEGCON-sg11",
#                                "NEGCON-sg21"
#                                
#   
# ), raster = T)


# # ggsave(glue("Three_Lanes_Nov7_2024/images/densityplot.{flag}.png"), 
#        width = 20, height = 12)


FeaturePlot_scCustom(obj, features = c("CD44-sg1",
                               "CD44-sg2",
                               "CD44-sg3",
                               "RUNX1-sg1",
                               "RUNX1-sg2",
                               "RUNX1-sg3",
                               "CD44"
))

ggsave(glue("YCC21/figures/featureplot.CD44_runx.{flag}.png"), 
              width = 13, height = 9)

# library(SCpubr)
# 
# do_DimPlot(obj, split.by = "ID")
# ggsave(glue("Three_Lanes_Nov7_2024/images/DoDimplot.split.{flag}.png"), 
#        width = 14, height = 12)
# 
# do_DimPlot(obj, split.by = "TYPE",reduction = "umap.harmony",
#            pt.size = 0.2)
# ggsave(glue("Three_Lanes_Nov7_2024/images/DoDimplot.harmony.split.{flag}.png"), 
#        width = 14, height = 12)
# 
# 
# do_DimPlot(obj, reduction = "umap") /
# do_DimPlot(obj, reduction = "umap.harmony")
# 
# ggsave(glue("Three_Lanes_Nov7_2024/images/DoDimplot.{flag}.png"), 
#        width = 8, height = 12)
# 
# 
# DoHeatmap(obj, features = gRNA)
# 





