rm(list=ls())
scRNAlist_rmDBL <- readRDS("YCC21/data/scRNAlist_rmDBL.2025-07-02.Rds")
table(scRNAlist_rmDBL$D7$TYPE, scRNAlist_rmDBL$D7$multiplet )

table(scRNAlist_rmDBL$D14$TYPE, scRNAlist_rmDBL$D14$multiplet )

table(scRNAlist_rmDBL$D21$TYPE, scRNAlist_rmDBL$D21$multiplet )

length(rownames(scRNAlist_rmDBL$D7)[str_detect(rownames(scRNAlist_rmDBL$D7), "-sg")])
length(rownames(scRNAlist_rmDBL$D14)[str_detect(rownames(scRNAlist_rmDBL$D14), "-sg")])
length(rownames(scRNAlist_rmDBL$D21)[str_detect(rownames(scRNAlist_rmDBL$D21), "-sg")])




