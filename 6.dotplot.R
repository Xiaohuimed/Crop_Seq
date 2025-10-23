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


obj <- readRDS("YCC21/data/D7D14D21.merging.2025-07-03.Rds")

############################ G21 ############################
G21 <- subset(obj, ID == "D21")

table(G21$TYPE)
# Multiple sgRNA Negative control     Not detected Positive control            sgRNA 
# 3194             3006             1136               56            25993 
G21@meta.data %>% head
cell_perguide_1 <- table(G21$gRNA,G21$TYPE,G21$CELL_TYPE) 

cell_perguide <- table(G21$gRNA,G21$TYPE) 

write.csv(cell_perguide, glue("YCC21/results/G21-cell_perguide.{flag}.csv"))

FeaturePlot_scCustom(G21, features = c("RUNX2-sg1",
                                       "RUNX2-sg2",
                                       "RUNX2-sg3",
                                       "POSCON-RPA3-sg1" ,
                                       "POSCON-RPA3-sg2"  ,
                                       "POSCON-RPA3-sg3",
                                       "POSCON-PLK1-sg1",
                                       "POSCON-PLK1-sg2",
                                       "POSCON-PLK1-sg3",
                                       "NEGCON-sg31",
                                       "NEGCON-sg32",
                                       "NEGCON-sg33"),
                     num_columns = 3)
ggsave(glue("YCC21/figures/featureplot-D21-posRPA3-PLK1-RUNX2.negcon.{flag}.png"),
       width = 14,
       height = 12)



## dot plot for No. cell per guide 

guide_d21 <- read.csv("YCC21/results/G21-cell_perguide.2025-07-03.csv") %>% 
  dplyr::rename(guideRNA = X) %>% 
  dplyr::rename(CellPerGuide = sgRNA)

guide_d21 <- as.data.frame(guide_d21)
guide_d21 %>% tail
guide_d21 %>% 
  # select(guideRNA, CellPerGuide) %>% 
  filter(guideRNA != "More than 2 sgRNA") %>% 
  mutate(CellPerGuide = case_when(
    str_detect(guideRNA, "NEGCON") ~ Negative.control,
    str_detect(guideRNA, "POSCON") ~ Positive.control,
    TRUE ~ CellPerGuide)
  ) %>% 
  ggplot(aes(y = guideRNA, x = CellPerGuide))+
  geom_point()+
  geom_vline(xintercept = c(20,50, 100), linetype =21, color = "darkred")+
  scale_x_continuous(breaks = c(0, 50,100, 200,300,400,500,600,700),
                     labels = c(0, 50,100, 200,300,400,500,600,700))+
  labs(x = "No. cells per guide")+
  theme(axis.text.y = element_text(size = 0.5, angle = 90),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  theme_classic() 


ggsave(glue("YCC21/figures/d21_after_rmMultipleGuide-doublet-cellPerguide.dot.plot.{flag}.png"),
       width = 10, height = 40)

guide_d21 %>% 
  mutate(sumcells = sum(CellPerGuide))

############################ G14 ############################
G14 <- subset(obj, ID == "D14")

table(G14$TYPE)
# Multiple sgRNA Negative control     Not detected Positive control            sgRNA 
#      3600             3292             1733               95                 29787 
cell_perguide <- table(G14$gRNA,G14$TYPE) 

write.csv(cell_perguide, glue("YCC21/results/G14-cell_perguide.{flag}.csv"))

FeaturePlot_scCustom(G14, features = c("RUNX2-sg1", "RUNX2-sg2","RUNX2-sg3"))


## dot plot for No. cell per guide 

guide_d14 <- read.csv("YCC21/results/G14-cell_perguide.2025-07-03.csv") %>% 
  dplyr::rename(guideRNA = X) %>% 
  dplyr::rename(CellPerGuide = sgRNA)

guide_d14 <- as.data.frame(guide_d14)
guide_d14 %>% tail
guide_d14 %>% 
  # select(guideRNA, CellPerGuide) %>% 
  filter(guideRNA != "More than 2 sgRNA") %>% 
  mutate(CellPerGuide = case_when(
    str_detect(guideRNA, "NEGCON") ~ Negative.control,
    str_detect(guideRNA, "POSCON") ~ Positive.control,
    TRUE ~ CellPerGuide)
  ) %>% 
  ggplot(aes(y = guideRNA, x = CellPerGuide))+
  geom_point()+
  geom_vline(xintercept = c(20,50, 100), linetype =21, color = "darkred")+
  labs(x = "No. cells per guide")+
  theme(axis.text.y = element_text(size = 0.5, angle = 45))+
  theme_classic()


ggsave(glue("YCC21/figures/d14_after_rmMultipleGuide-doublet-cellPerguide.dot.plot.{flag}.png"),
       width = 10, height = 35)


### G7
G7 <- subset(obj, ID == "D7")

table(G7$TYPE)
# Multiple sgRNA Negative control     Not detected Positive control            sgRNA 
# 3157             2590             1708              513            27242 
cell_perguide <- table(G7$gRNA,G7$TYPE) 

write.csv(cell_perguide, glue("YCC21/results/G7-cell_perguide.{flag}.csv"))

FeaturePlot_scCustom(G7, features = c("RUNX2-sg1", "RUNX2-sg2","RUNX2-sg3"))


## dot plot for No. cell per guide 

guide_d7 <- read.csv("YCC21/results/G7-cell_perguide.2025-07-03.csv") %>% 
  dplyr::rename(guideRNA = X) %>% 
  dplyr::rename(CellPerGuide = sgRNA)

guide_d7 <- as.data.frame(guide_d7)
guide_d7 %>% tail
guide_d7 %>% 
  # select(guideRNA, CellPerGuide) %>% 
  filter(guideRNA != "More than 2 sgRNA") %>% 
  mutate(CellPerGuide = case_when(
    str_detect(guideRNA, "NEGCON") ~ Negative.control,
    str_detect(guideRNA, "POSCON") ~ Positive.control,
    TRUE ~ CellPerGuide)
  ) %>% 
  ggplot(aes(y = guideRNA, x = CellPerGuide))+
  geom_point()+
  geom_vline(xintercept = c(20,50, 100), linetype =21, color = "darkred")+
  labs(x = "No. cells per guide")+
  theme(axis.text.y = element_text(size = 0.5))+
  theme_classic()


ggsave(glue("YCC21/figures/d7_after_rmMultipleGuide-doublet-cellPerguide.dot.plot.{flag}.png"),
       width = 10, height = 35)

