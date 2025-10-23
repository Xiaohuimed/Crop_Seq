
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
rm(list =ls())
flag = today()

obj <- readRDS("YCC21/data/D7D14D21.merging.2025-07-03.Rds")

obj
D21 <- subset(obj, ID == "D21")
D14 <- subset(obj, ID == "D14")
D7 <-  subset(obj, ID == "D7")
# 
# Nebulosa::plot_density(object = D7, features = c("MKI67", 
#                                                  "NOTCH1",
#                                                  "NOTCH2", 
#                                                  "JUN",
#                                                  "JUN-sg1",
#                                                  "JUN-sg2",
#                                                  "JUN-sg3"),
#                        reduction = "umap"
#                        )/
# 
# Nebulosa::plot_density(object = D14, features = c("MKI67", 
#                                                  "NOTCH1",
#                                                  "NOTCH2", 
#                                                  "JUN",
#                                                  "JUN-sg1",
#                                                  "JUN-sg2",
#                                                  "JUN-sg3"),
#                        reduction = "umap"
# )/
#   Nebulosa::plot_density(object = D21, features = c("MKI67", 
#                                                    "NOTCH1",
#                                                    "NOTCH2", 
#                                                    "JUN",
#                                                    "JUN-sg1",
#                                                    "JUN-sg2",
#                                                    "JUN-sg3"),
#                          reduction = "umap"
#   )
# 
# 
# ggsave(glue("YCC21/images/plotmarkers.{flag}.png"), width = 12, height = 27)
# 
# 
#   Nebulosa::plot_density(object = D14, features = c("MKI67", "NOTCH1", "NOTCH2"),
#                          reduction = "umap"
#   )|
#   Nebulosa::plot_density(object = D21, features = c("MKI67", "NOTCH1", "NOTCH2"),
#                          reduction = "umap"
#   )
# 


  # Waterfall plots creations
  
  
  # D7_assign <-  readRDS("YCC21/results/D7GEX.final.guide.cell.assignment.Rds")
  # D14_assign <- readRDS("YCC21/results/D14GEX.final.guide.cell.assignment.Rds")
  # D21_assign <- readRDS("YCC21/results/D21GEX.final.guide.cell.assignment.Rds")
  # 
  
library(tidyverse)
library(dplyr)
  D7_wf <- D7@meta.data %>% 
    drop_na( )%>% 
    select(cell_barcode, gRNA) %>% 
    group_by(gRNA) %>% 
    select(gRNA, cell_barcode) %>% 
    dplyr::count(cell_barcode) %>% 
    summarise(n = sum(n)) %>% 
    mutate(cellcount_d7 = n) %>% 
    ungroup() %>% 
    filter(gRNA != "More than 2 sgRNA")
  
  D14_wf <- D14@meta.data %>% 
    drop_na( )%>% 
    select(cell_barcode, gRNA) %>% 
    group_by(gRNA) %>% 
    select(gRNA, cell_barcode) %>% 
    dplyr::count(cell_barcode) %>% 
    summarise(n = sum(n)) %>% 
    mutate(cellcount_d14 = n) %>% 
    # add_row(.,)
    ungroup()%>% 
    filter(gRNA != "More than 2 sgRNA")
  
  D21_wf <- D21@meta.data %>% 
    drop_na( )%>% 
    select(cell_barcode, gRNA) %>% 
    group_by(gRNA) %>% 
    select(gRNA, cell_barcode) %>% 
    dplyr::count(cell_barcode) %>% 
    summarise(n = sum(n)) %>% 
    mutate(cellcount_d21 = n ) %>% 
    add_row(#.,guideRNA = "POSCON-RPL36-sg3", 
            cellcount_d21 = 0 ,
            n =0, 
            gRNA = "POSCON-RPL36-sg3") %>%  
    ungroup()%>% 
    filter(gRNA != "More than 2 sgRNA")
  
D7;D14;D21
rownames(D7)[str_detect(rownames(D7), "POSCON")]
length(rownames(D7)[str_detect(rownames(D7), "POSCON")])
# "POSCON-DBR1-sg1"  "POSCON-DBR1-sg2"  "POSCON-DBR1-sg3" 
# [313] "POSCON-PCNA-sg1"  "POSCON-PCNA-sg2"  "POSCON-PCNA-sg3"  "POSCON-PLK1-sg1" 
# [317] "POSCON-PLK1-sg2"  "POSCON-PLK1-sg3"  "POSCON-RPA3-sg1"  "POSCON-RPA3-sg2" 
# [321] "POSCON-RPA3-sg3"  "POSCON-RPL11-sg1" "POSCON-RPL11-sg2" "POSCON-RPL11-sg3"
# [325] "POSCON-RPL18-sg1" "POSCON-RPL18-sg2" "POSCON-RPL18-sg3" "POSCON-RPL36-sg1"
# [329] "POSCON-RPL36-sg2" "POSCON-RPL36-sg3"
rownames(D14)[str_detect(rownames(D14), "POSCON")]
length(rownames(D14)[str_detect(rownames(D14), "POSCON")])

rownames(D21)[str_detect(rownames(D21), "POSCON")]
length(rownames(D21)[str_detect(rownames(D21), "POSCON")])




### total number of cells after removing NA guide or cells without guide RNA incorporated
totalcell_D7 <- D7_wf  %>% 
  summarise(sum = sum(n))
totalcell_D14 <- D14_wf  %>% 
  summarise(sum = sum(n))
totalcell_D21 <- D21_wf  %>% 
  summarise(sum = sum(n))

D7_D14 <- left_join(
  D7_wf,
  D14_wf,
  by= c("gRNA" = "gRNA") 
) 

D7_D14_D21_wf <- D7_D14 %>% 
  left_join(.,
            D21_wf,
            by= c("gRNA" = "gRNA") ) %>% 
  select(gRNA, cellcount_d7,cellcount_d14,cellcount_d21) %>% 
    
    mutate(GENE = str_split(gRNA, "-",simplify = T)[,1],
           cellcount_d7 = if_else(is.na(cellcount_d7),0,cellcount_d7),
           cellcount_d14 = if_else(is.na(cellcount_d14),0,cellcount_d14),
           cellcount_d21 = if_else(is.na(cellcount_d21),0,cellcount_d21)) %>% 
    group_by(GENE) %>% 
    summarise(sumd7 = sum(cellcount_d7),
              sumd14 = sum(cellcount_d14),
              sumd21 = sum(cellcount_d21)
    ) 

TRY <- D7_D14_D21_wf %>% 
  # mutate(sumd21 = if_else(is.na(sumd21), 0, sumd21),
  #        sumd14 = if_else(is.na(sumd14), 0, sumd14),
  #        sumd7 = if_else(is.na(sumd7), 0, sumd7)
  #        
  #        ) %>%
  # 
  mutate(d14log = log2((sumd14/sum(sumd14))/(sumd7/sum(sumd7))),
         d21log = log2((sumd21/sum(sumd21))/(sumd7/sum(sumd7)))
  ) 
  
View(TRY)
  ## waterfall plto for D21
  D21new <- TRY %>%  
    select(GENE, d21log, sumd21) %>%
    arrange(d21log)  %>% 
    drop_na(GENE)
  
  
  
  D21new %>% 
    mutate(colorpaint = if_else(d21log > 0, "Enrich", "DeEnrich")) %>% 
    mutate(type = case_when( GENE %in% "POSCON" ~ "Positive control",
                             GENE %in% "NEGCON" ~ "Negative control",
                             TRUE ~ "sgRNA"
                             
      
    )) %>% 
    ggplot(aes(x = fct_reorder(GENE, d21log), y = d21log, fill = type,
               color = type))+ 
    geom_col(color = "black") + 
    scale_fill_manual(name = "Type of guide RNA", values = c("darkred", "gold","dodgerblue"))+
    scale_color_manual(guide = "none", values = c("darkred", "gold","dodgerblue"))+
    
    
    # theme_minimal() + 
    coord_cartesian(expand = F)+
    expand_limits(y=c(-3,3)) +  
    theme(
      axis.text.y = element_text(size = 2)
    )+
    labs(y = "Day 21 vs Day 7(log2foldchange)",
         x = "Target gene") +
    theme_classic()+
    theme(
      axis.text.x = element_text(size = 5,  vjust = 0.5, angle = 90)
    )
  
  ggsave(glue("YCC21/images/waterplot_d21.{flag}.png"), width = 20, height = 6)
  
  ## waterfall plto for D14
  D14new <- TRY %>%  
    
    select(GENE, d14log, sumd14) %>%
    arrange(d14log)  %>% 
    drop_na(GENE)  
  
  
  
  D14new %>% 
    mutate(colorpaint = if_else(d14log > 0, "Enrich", "DeEnrich")) %>% 
    mutate(type = case_when( GENE %in% "POSCON" ~ "Positive control",
                             GENE %in% "NEGCON" ~ "Negative control",
                             TRUE ~ "sgRNA"
                             
                             
    )) %>% 
    ggplot(aes(x = fct_reorder(GENE, d14log), y = d14log, fill = type, color = type))+ 
    geom_col(color = "black") + 
    # scale_fill_manual(name = "Enrichment")+
    scale_fill_manual(name = "Type of guide RNA", values = c("darkred", "gold","dodgerblue"))+
    scale_color_manual(guide = "none", values = c("darkred", "gold","dodgerblue"))+
    
    theme_minimal() + 
    coord_cartesian(expand = F)+
    expand_limits(y=c(-3,3)) +  
    theme(
      axis.text.y = element_text(size = 2)
    )+
    labs(y = "Day 14 vs Day 7(log2foldchange)",
         x = "Target gene") +
    theme_classic()+
    theme(
      axis.text.x = element_text(size = 5,  vjust = 0.5, angle = 90)
    )
  
  ggsave(glue("YCC21/images/waterplot_d14.{flag}.png"), width = 20, height = 6)
  
  saveRDS(TRY,glue("YCC21/results/D7_D14_D21_wf.{flag}.Rds") )
  
  