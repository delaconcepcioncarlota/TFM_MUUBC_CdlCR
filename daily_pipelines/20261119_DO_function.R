#' Trying DO analysis of clusterProfiler
#' 
#' In order to know how other clusterProfiler function works, i'm going to follow 
#' the vignetes with my own data.
#' 

library(DOSE)
library(org.Hs.eg.db)

# Loading data

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv")
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

# Create the geneList

logFC <- spectronaut_DEPs$data$logFC
logFC <- sort(logFC, decreasing = TRUE)

names(logFC) <- spectronaut_DEPs$data$EntrezID

# Calling Disease Ontology function

de <- names(logFC)[abs(logFC) > 2]
edo <- enrichDO(de,
                universe = names(logFC))
edo2 <- gseDO(logFC)
