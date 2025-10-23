rm(list = ls())
flag = today()

GEXD7.seurat <- readRDS("~/Downloads/_5_3-lanes-GEXd21-BDref-cropseq-gRNA-scaffold_Seurat.rds")


# GEXD7.seurat: 39575 cells


D7GEX.assignment.meta <- readRDS("Three_Lanes_Nov7_2024/results/YCC21.D7GEX.assignment.meta.2025-06-30.Rds")
dim(D7GEX.assignment.meta)


################################# Incorporate gRNA metadata into Seurat Object ########################################

GEXD7.seurat 
# An object of class Seurat 
# 33756 features across 39575 samples within 1 assay 
# Active assay: RNA (33756 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap

Multiplet_Cell_ID <- D7GEX.assignment.meta %>% 
  group_by(cell_barcode) %>% 
  count() %>% 
  ungroup() %>% 
  mutate(multi_guide_cell = n) %>% 
  arrange(-n) %>% 
  filter(multi_guide_cell >1) %>% 
  select(cell_barcode, multi_guide_cell)  

multi_gRNA_ID <- Multiplet_Cell_ID$cell_barcode
length(multi_gRNA_ID)

### 3567 with multiple guide RNA with equal values
D7GEX.assignment.meta %>% head

singleGuide_Cell_ID <- D7GEX.assignment.meta %>% 
  group_by(cell_barcode) %>% 
  count() %>% 
  ungroup() %>% 
  mutate(multi_guide_cell = n) %>% 
  arrange(-n) %>% 
  filter(multi_guide_cell == 1) %>% 
  select(cell_barcode, multi_guide_cell)

single_gRNACell <- singleGuide_Cell_ID$cell_barcode
length(single_gRNACell)  # 36008

D7GEX.final.assignment <- D7GEX.assignment.meta %>% 
  mutate(cell_assignment = case_when(
    cell_barcode %in% single_gRNACell~ "Cell with a single guide",
    TRUE ~ "Cell with multiple guide"
  )
  )

D7GEX.final.FINAL.assignment <- D7GEX.final.assignment %>% 
  rename(TYPE = guide) %>% 
  mutate(TARGET = str_split(gRNA, "-", simplify = T)[,1]) %>% 
  rename(CELL_TYPE = cell_assignment) %>% 
  mutate(Sample = "D7")

Single_guide_NA_cell <- D7GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE == "Cell with a single guide") %>% 
  select(cell_barcode)

dim(Single_guide_NA_cell)

Multiple_guide_cell <- D7GEX.final.FINAL.assignment %>% 
  filter(CELL_TYPE != "Cell with a single guide") %>% 
  select(cell_barcode) %>% 
  unique()
dim(Multiple_guide_cell)

 
meta_single_guide_cell <- D7GEX.final.FINAL.assignment %>% 
  filter(cell_barcode %in% Single_guide_NA_cell$cell_barcode)


meta_single_guide_cell %>% head
 Multiple_guide_cell$TYPE <- "Multiple sgRNA"
 Multiple_guide_cell$gRNA <- "More than 2 sgRNA"
 Multiple_guide_cell$CELL_TYPE <- "Cell with multiple guide"
 Multiple_guide_cell$TARGET <- "Multiple genes"
 Multiple_guide_cell$Sample <- "D7"

 Multiple_guide_cell <- Multiple_guide_cell %>% 
   select(cell_barcode, gRNA,TYPE,CELL_TYPE,TARGET,Sample)
 
 
 meta_multiple_guide_cell <- Multiple_guide_cell

dim(meta_multiple_guide_cell)
dim(meta_single_guide_cell)

meta_guideRNA <- bind_rows(meta_single_guide_cell,meta_multiple_guide_cell)

 meta_guideRNA %>% tail


metadata <- GEXD7.seurat@meta.data %>% 
  mutate(cell_barcode = rownames(.)) 

join_guideRNA_seuratMeta <- left_join(metadata, 
                                      meta_guideRNA, by = c("cell_barcode" = "cell_barcode"))


################################## Add guide RNA metadata into Seurat object########################################

library(glue)
flag = today()
flag = glue("{flag}.addGUIDEmeta")
GEXD7.seurat@meta.data <- join_guideRNA_seuratMeta

rownames(GEXD7.seurat@meta.data) <- GEXD7.seurat@meta.data$cell_barcode
saveRDS(GEXD7.seurat ,glue("Three_Lanes_Nov7_2024/data/YCC21.GEXD7.beforeQC.{flag}.RDS"))


  

  