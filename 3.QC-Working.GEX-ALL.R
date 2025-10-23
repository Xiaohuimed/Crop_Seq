# Load libraries
suppressPackageStartupMessages({
  library(SeuratWrappers) # for fastMNN integration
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
})

# BiocManager::install("batchelor") 
library(batchelor)
# https://hbctraining.github.io/scRNA-seq/lessons/04_SC_quality_control.html

rm(list = ls())


my36colors <-c( '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
                '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
                '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
                '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
                '#712820', '#DCC1DD', '#CCE0F5','#CCC9E6', '#625D9E', '#68A180', '#3A6963',
                '#968175','#E5D2DD', "#e4ff1a","#E11299","#E98764","#cdb4db","#a2d2ff" ,"#FFEAEA", "#0081a7","#f07167","#fed9b7","#80ed99","#e9c46a","#28CECA", "#ffea00", "#c1d3fe", "#faaa8d"
)

my36colors <- unique(my36colors)



########################################## Load data ###############################################
flag = today()
# flag = glue("YCC21.GEX7.{flag}")
GEX7 <- readRDS("YCC21/data/YCC21.GEXD7.beforeQC.2025-06-30.addGUIDEmeta.RDS")
GEX14 <- readRDS("YCC21/data/YCC21.beforeQC.GEX14.2025-07-02.addGUIDEmeta.RDS")
GEX21 <- readRDS("YCC21/data/YCC21.beforeQC.GEX21.2025-07-02.addGUIDEmeta.RDS")

# Add metadata

GEX7  <- AddMetaData(GEX7, col.name = "ID", metadata = "D7")
GEX14 <- AddMetaData(GEX14, col.name = "ID", metadata = "D14")
GEX21 <- AddMetaData(GEX21, col.name = "ID", metadata = "D21")




GEX7$mitoRatio <- PercentageFeatureSet(object = GEX7, pattern = "^MT.")
GEX7$mitoRatio <- GEX7@meta.data$mitoRatio / 100

GEX14$mitoRatio <- PercentageFeatureSet(object = GEX14, pattern = "^MT.")
GEX14$mitoRatio <- GEX14@meta.data$mitoRatio / 100

GEX21$mitoRatio <- PercentageFeatureSet(object = GEX21, pattern = "^MT.")
GEX21$mitoRatio <- GEX21@meta.data$mitoRatio / 100



head( GEX7@meta.data)
DefaultAssay(GEX7) <- "RNA"
 
## Add number of genes per UMI for each cell to metadata
GEX7$log10GenesPerUMI <- log10(GEX7$nFeature_RNA)/log10(GEX7$nCount_RNA)
GEX14$log10GenesPerUMI <- log10(GEX14$nFeature_RNA)/log10(GEX14$nCount_RNA)
GEX21$log10GenesPerUMI <- log10(GEX21$nFeature_RNA)/log10(GEX21$nCount_RNA)



merged_obj <- merge(x= GEX7, y = c(GEX14, GEX21), add.cell.ids = c("D7", "D14", "D21"))
rownames(merged_obj)

# Create metadata dataframe
metadata <- merged_obj@meta.data
metadata$cells <- rownames(merged_obj@meta.data)



# Rename columns
metadata <- metadata %>%
  dplyr::rename(
                nUMI = nCount_RNA,
                nGene = nFeature_RNA)


# Add metadata back to Seurat object
merged_obj@meta.data <- metadata 

# Create .RData object to load at any time
# save(GEX7, file="data/Before_QC_GEX7.RData") 

VlnPlot_scCustom(merged_obj, features = c("nGene", "nUMI", "mitoRatio"),
                 group.by = "ID")

# ("ID" = factor("ID"), levels = c("D7", "D14","D21"))


ggsave(glue("YCC21/figures/vlnplot.{flag}.allSamples.png"), width = 10, height = 9)


metadata <- metadata %>% 
  mutate(ID = factor(ID, levels = c("D7", "D14","D21")))

######### Qaulity metrics ########
# Cell counts
# UMI counts per cell
# Genes detected per cell
# Complexity (novelty score)
# Mitochondrial counts ratio

# Visualize the number of cell counts per sample
metadata %>% 
  ggplot(aes(x=ID, fill=ID)) + 
  # facet_wrap(~ID)
  geom_bar() +
  scale_fill_manual(values = my36colors)+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("NCells")

ggsave(glue("YCC21/figures/nCells.{flag}.allSamples.png"), width = 5, height = 6)

# Visualize the number UMIs/transcripts per cell
metadata %>% 
  ggplot(aes(color=ID, x=nUMI, fill= ID)) + 
  geom_density(alpha = 0.2) + 
  facet_wrap(~ID)+
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = c(5000, 6000, 6500,7000, 8500),color = "red")
ggsave(glue("YCC21/figures/nUMI.{flag}.allSamples.png"), width = 5, height = 6)

# Visualize the distribution of genes detected per cell via histogram
metadata %>% 
  ggplot(aes(color=ID, x=nGene, fill= ID)) + 
  geom_density(alpha = 0.2) + 
  facet_wrap(~ID)+
  theme_classic() +
  scale_x_log10() + 
  geom_vline(xintercept = c(2600,3000,7500, 8000), color = "black")

ggsave(glue("YCC21/figures/nGene.{flag}.allSamples.png"), width = 5, height = 6)

# Generally, we expect the novelty score to be above 0.80 for good quality cells.

# Visualize the overall complexity of the gene expression by visualizing the genes detected per UMI (novelty score)
metadata %>%
  ggplot(aes(x=log10GenesPerUMI, color = ID, fill= ID)) +
  geom_density(alpha = 0.2) +
  facet_wrap(~ID)+
  theme_classic() +
  geom_vline(xintercept = 0.8)
ggsave(glue("YCC21/figures/NoveltyScore.{flag}.allSamples.png"), width = 15, height = 8)

# Visualize the distribution of mitochondrial gene expression detected per cell
metadata %>% 
  ggplot(aes(color=ID, x=mitoRatio, fill=ID)) + 
  geom_density(alpha = 0.2) + 
  facet_wrap(~ID)+
  scale_x_log10() + 
  theme_classic() +
  geom_vline(xintercept = c( 0.19, 0.25)
  )

ggsave(glue("YCC21/figures/mitoRatio.{flag}.allSamples.png"), width = 16, height = 9)


########## Visualization to choose Filtering parameters #############

# Visualize the correlation between genes detected and number of UMIs and determine whether 
# strong presence of cells with low numbers of genes/UMIs


metadata %>% 
  ggplot(aes(x=nUMI, y=nGene, color=mitoRatio)) + 
  facet_wrap(~ID)+
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 8000) +
  geom_hline(yintercept = c(2500,6000,7000, 8000)) +
  facet_wrap(~ID)

ggsave(glue("YCC21/figures/nGene_nUMI_mito.{flag}.allSamples.png"), width = 15, height = 16)

# Mito 20
metadata %>% 
  ggplot(aes(x=nUMI, y=nGene, color = mitoRatio > 0.20)) + 
  geom_point(alpha = 0.5) + 
  # scale_colour_gradient(low = "gray90", high = "black") +
  # stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 1000) +
  geom_hline(yintercept = 600) +
  facet_wrap(~ID)

ggsave(glue("YCC21/figures/nGene_nUMI_mito-20.{flag}.allSamples.png"), width = 15, height = 16)
 
# Mito 25
metadata %>% 
  ggplot(aes(x=nUMI, y=nGene, color = mitoRatio > 0.25)) + 
  geom_point() + 
  # scale_colour_gradient(low = "gray90", high = "black") +
  # stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 1000) +
  geom_hline(yintercept = c(2500,7250,7500)) +
  facet_wrap(~ID)

ggsave(glue("YCC21/figures/nGene_nUMI_mito-25.{flag}.allSamples.png"), width = 15, height = 16)

GEX7
GEX7_filtered <- subset(GEX7, subset=mitoRatio<0.25 & nFeature_RNA < 7250)


GEX14
GEX14_filtered <- subset(GEX14, subset=mitoRatio<0.25 & nFeature_RNA < 7250)


GEX21
GEX21_filtered <- subset(GEX21, subset=mitoRatio<0.25 & nFeature_RNA < 7500)

saveRDS(GEX7_filtered,  file=glue("YCC21/data/GEX7_filtered-QC.{flag}.Rds"))
saveRDS(GEX14_filtered, file=glue("YCC21/data/GEX14_filtered-QC.{flag}.Rds"))
saveRDS(GEX21_filtered, file=glue("YCC21/data/GEX21_filtered-QC.{flag}.Rds"))



# > merged_obj
# An object of class Seurat 
# 33756 features across 39575 samples within 1 assay 
# Active assay: RNA (33756 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap
 

# readRDS("data/merged_filtered.Rds")

