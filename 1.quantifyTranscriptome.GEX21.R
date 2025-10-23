#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
library(Matrix)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(Seurat)
library(readr)
library(data.table)
library(glue)
library(tidyverse)
library(dplyr)
rm(list = ls())
flag = today()
flag = glue("GEX21.{flag}")

# input_dir <- args[1]
# sample_name <- args[2]

 
seurat_obj <- readRDS("Three_Lanes_Nov7_2024/raw_data/YCC21-D21-BDref-cropseq-gRNA-scaffold_Seurat.rds")

 
# Grab list of gRNAs
grna_list <- grep("-sg", rownames(seurat_obj), value = TRUE)
counts <- seurat_obj@assays$RNA$counts
grna_matrix <- counts[grna_list, ]
View(data.frame(grna_matrix))

aa= data.frame(grna_matrix)
# write.csv(aa, glue("~/Desktop/aa.{flag}.csv"))

# For each cell, identify most abundant guide, discard if there are other molecules
transcriptome_assignments <- apply(grna_matrix, 2, function(x){
  if(any(x > 0)){
    max_val <- max(x)
    max_guide <- names(x)[which(x == max_val)]
    return(max_guide)
  } else{
    return(NA)
    }
})

# try_df <- do.call(cbind,transcriptome_assignments)

transcriptome_df <- reshape2::melt(transcriptome_assignments) 

transcriptome_df <- transcriptome_df %>% 
  mutate("cell_barcode" = L1, "gRNA" = value) %>% 
  select(cell_barcode, gRNA)

 
rownames(transcriptome_df) <-  NULL


# transcriptome_df <-  as.data.frame(unlist(transcriptome_assignments, use.names = F))
# transcriptome_df$cell_barcode <- rownames(transcriptome_df)
# rownames(transcriptome_df) <- NULL
# colnames(transcriptome_df) <- c("gRNA", "cell_barcode")
# transcriptome_df <- transcriptome_df[, c("cell_barcode", "gRNA")]
# write_tsv(transcriptome_df, sprintf("%s_TranscriptAssignments.tsv", sample_name))
write_tsv(transcriptome_df, glue("YCC21/results/YCC21.D21GEX.assignment.{flag}.tsv"))



gRNA_assignment <- transcriptome_df %>% 
   #drop_na() %>% 
  mutate(guide = case_when
         (grepl("NEGCON",gRNA) ~ "Negative control",
          grepl("POSCON",gRNA) ~ "Positive control",
          is.na(gRNA) ~ "Not detected",
          duplicated(cell_barcode) ~ "multiple sgRNA",
          TRUE ~ "sgRNA")
)

saveRDS(gRNA_assignment, glue("YCC21/results/YCC21.D21GEX.assignment.meta.{flag}.Rds"))
               
# some cells have more than 2 guide RNAs


seurat_obj
# An object of class Seurat 
# 34214 features across 37455 samples within 1 assay 
# Active assay: RNA (34214 features, 0 variable features)
# 2 layers present: counts, data
# 2 dimensional reductions calculated: tsne, umap

dim(transcriptome_df)
dim(gRNA_assignment)

gRNA_assignment %>% 
  filter(guide == "sgRNA") %>% 
  dplyr::count() # 32466


gRNA_assignment %>% 
  filter(guide == "Positive control") %>% 
  dplyr::count() # 81


gRNA_assignment %>% 
  filter(guide == "Negative control") %>% 
  dplyr::count() # 4281


gRNA_assignment %>% 
  filter(guide == "Not detected") %>% 
  dplyr::count() # 1180


gRNA_assignment %>% 
  filter(guide == "multiple sgRNA") %>% 
  dplyr::count() # 4371












                           
  












   


