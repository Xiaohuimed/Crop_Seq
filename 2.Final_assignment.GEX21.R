rm(list = ls())
flag = today()
flag = glue("GEX21.{flag}")
library(tidyverse)
library(dplyr)

# input_dir <- args[1]
# sample_name <- args[2]


GEXD21.seurat <- readRDS("Three_Lanes_Nov7_2024/raw_data/YCC21-D21-BDref-cropseq-gRNA-scaffold_Seurat.rds")


# GEXD21.seurat: 37455 cells


D21GEX.assignment.meta <- readRDS("YCC21/results/YCC21.D21GEX.assignment.meta.GEX21.2025-07-02.Rds")
dim(D21GEX.assignment.meta)


################################# Incorporate gRNA metadata into Seurat Object ########################################

GEXD21.seurat 

# An object of class Seurat 
# 34214 features across 37455 samples within 1 assay 
# Active assay: RNA (34214 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap

Multiplet_Cell_ID <- D21GEX.assignment.meta %>% 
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
D21GEX.assignment.meta %>% head

singleGuide_Cell_ID <- D21GEX.assignment.meta %>% 
  group_by(cell_barcode) %>% 
  dplyr::count() %>% 
  ungroup() %>% 
  mutate(multi_guide_cell = n) %>% 
  arrange(-n) %>% 
  filter(multi_guide_cell == 1) %>% 
  select(cell_barcode, multi_guide_cell)

single_gRNACell <- singleGuide_Cell_ID$cell_barcode
length(single_gRNACell)  # 39112

D21GEX.final.assignment <- D21GEX.assignment.meta %>% 
  mutate(cell_assignment = case_when(
    cell_barcode %in% single_gRNACell~ "Cell with a single guide",
    TRUE ~ "Cell with multiple guide"
  )
  )

D21GEX.final.FINAL.assignment <- D21GEX.final.assignment %>% 
  dplyr::rename(TYPE = guide) %>% 
  mutate(TARGET = str_split(gRNA, "-", simplify = T)[,1]) %>% 
  dplyr::rename(CELL_TYPE = cell_assignment) %>% 
  mutate(Sample = "D21")

Single_guide_NA_cell <- D21GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE == "Cell with a single guide") %>% 
  select(cell_barcode)

dim(Single_guide_NA_cell)

Multiple_guide_cell <- D21GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE != "Cell with a single guide") %>% 
  select(cell_barcode) %>% 
  unique()
dim(Multiple_guide_cell) #404

 
meta_single_guide_cell <- D21GEX.final.FINAL.assignment %>% 
  filter(cell_barcode %in% Single_guide_NA_cell$cell_barcode)


meta_single_guide_cell %>% head
 Multiple_guide_cell$TYPE <- "Multiple sgRNA"
 Multiple_guide_cell$gRNA <- "More than 2 sgRNA"
 Multiple_guide_cell$CELL_TYPE <- "Cell with multiple guide"
 Multiple_guide_cell$TARGET <- "Multiple genes"
 Multiple_guide_cell$Sample <- "D21"

 Multiple_guide_cell <- Multiple_guide_cell %>% 
   select(cell_barcode, gRNA,TYPE,CELL_TYPE,TARGET,Sample)
 
 
 meta_multiple_guide_cell <- Multiple_guide_cell

dim(meta_multiple_guide_cell) #4042
dim(meta_single_guide_cell) #39112

meta_guideRNA <- bind_rows(meta_single_guide_cell,meta_multiple_guide_cell)

 meta_guideRNA %>% tail


metadata <- GEXD21.seurat@meta.data %>% 
  mutate(cell_barcode = rownames(.)) 

join_guideRNA_seuratMeta <- left_join(metadata, 
                                      meta_guideRNA, by = c("cell_barcode" = "cell_barcode"))


################################## Add guide RNA metadata into Seurat object########################################

library(glue)
flag = glue("{flag}.addGUIDEmeta")
GEXD21.seurat@meta.data <- join_guideRNA_seuratMeta

rownames(GEXD21.seurat@meta.data) <- GEXD21.seurat@meta.data$cell_barcode
saveRDS(GEXD21.seurat ,glue("YCC21/data/YCC21.beforeQC.{flag}.RDS"))


  

  