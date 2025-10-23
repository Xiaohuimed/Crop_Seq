rm(list = ls())
flag = today()
flag = glue("GEX14.{flag}")
library(tidyverse)
library(dplyr)

# input_dir <- args[1]
# sample_name <- args[2]


GEXD14.seurat <- readRDS("Three_Lanes_Nov7_2024/raw_data/YCC21-D14-BDref-cropseq-gRNA-scaffold_Seurat.rds")


# GEXD14.seurat: 43154 cells


D14GEX.assignment.meta <- readRDS("YCC21/results/YCC21.D14GEX.assignment.meta.GEX14.2025-07-02.Rds")
dim(D14GEX.assignment.meta)


################################# Incorporate gRNA metadata into Seurat Object ########################################

GEXD14.seurat 
# An object of class Seurat 
# 34089 features across 43154 samples within 1 assay 
# Active assay: RNA (34089 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap

Multiplet_Cell_ID <- D14GEX.assignment.meta %>% 
  group_by(cell_barcode) %>% 
  dplyr::count() %>% 
  ungroup() %>% 
  mutate(multi_guide_cell = n) %>% 
  arrange(-n) %>% 
  filter(multi_guide_cell >1) %>% 
  select(cell_barcode, multi_guide_cell)  

multi_gRNA_ID <- Multiplet_Cell_ID$cell_barcode
length(multi_gRNA_ID)

### 3567 with multiple guide RNA with equal values
D14GEX.assignment.meta %>% head

singleGuide_Cell_ID <- D14GEX.assignment.meta %>% 
  group_by(cell_barcode) %>% 
  dplyr::count() %>% 
  ungroup() %>% 
  mutate(multi_guide_cell = n) %>% 
  arrange(-n) %>% 
  filter(multi_guide_cell == 1) %>% 
  select(cell_barcode, multi_guide_cell)

single_gRNACell <- singleGuide_Cell_ID$cell_barcode
length(single_gRNACell)  # 39112

D14GEX.final.assignment <- D14GEX.assignment.meta %>% 
  mutate(cell_assignment = case_when(
    cell_barcode %in% single_gRNACell~ "Cell with a single guide",
    TRUE ~ "Cell with multiple guide"
  )
  )

D14GEX.final.FINAL.assignment <- D14GEX.final.assignment %>% 
  dplyr::rename(TYPE = guide) %>% 
  mutate(TARGET = str_split(gRNA, "-", simplify = T)[,1]) %>% 
  dplyr::rename(CELL_TYPE = cell_assignment) %>% 
  mutate(Sample = "D14")

Single_guide_NA_cell <- D14GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE == "Cell with a single guide") %>% 
  select(cell_barcode)

dim(Single_guide_NA_cell)

Multiple_guide_cell <- D14GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE != "Cell with a single guide") %>% 
  select(cell_barcode) %>% 
  unique()
dim(Multiple_guide_cell) #404

 
meta_single_guide_cell <- D14GEX.final.FINAL.assignment %>% 
  filter(cell_barcode %in% Single_guide_NA_cell$cell_barcode)


meta_single_guide_cell %>% head
 Multiple_guide_cell$TYPE <- "Multiple sgRNA"
 Multiple_guide_cell$gRNA <- "More than 2 sgRNA"
 Multiple_guide_cell$CELL_TYPE <- "Cell with multiple guide"
 Multiple_guide_cell$TARGET <- "Multiple genes"
 Multiple_guide_cell$Sample <- "D14"

 Multiple_guide_cell <- Multiple_guide_cell %>% 
   select(cell_barcode, gRNA,TYPE,CELL_TYPE,TARGET,Sample)
 
 
 meta_multiple_guide_cell <- Multiple_guide_cell

dim(meta_multiple_guide_cell) #4042
dim(meta_single_guide_cell) #39112

meta_guideRNA <- bind_rows(meta_single_guide_cell,meta_multiple_guide_cell)

 meta_guideRNA %>% tail


metadata <- GEXD14.seurat@meta.data %>% 
  mutate(cell_barcode = rownames(.)) 

join_guideRNA_seuratMeta <- left_join(metadata, 
                                      meta_guideRNA, by = c("cell_barcode" = "cell_barcode"))


################################## Add guide RNA metadata into Seurat object########################################

library(glue)
flag = glue("{flag}.addGUIDEmeta")
GEXD14.seurat@meta.data <- join_guideRNA_seuratMeta

rownames(GEXD14.seurat@meta.data) <- GEXD14.seurat@meta.data$cell_barcode
saveRDS(GEXD14.seurat ,glue("YCC21/data/YCC21.beforeQC.{flag}.RDS"))


  

  