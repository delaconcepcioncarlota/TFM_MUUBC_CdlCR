# Checking searching_PPIs.R functions

source("./R/add_SE.R")
source("./R/loading_data/proteingroup_manage.R")
source("./R/loading_data/loading_common.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_nadia.R")
source("./R/processing_DEPs.R")
source("./R/functional_analysis/analysis_common.R")
source("./R/functional_analysis/GSEA_analysis.R")
source("./R/plots/pathways_graphs.R")
source("./R/plots/kegg_pathway_db.R")
#NEW ONE
source("R/searching_PPIs.R")

library(SummarizedExperiment)
library(UniProt.ws)
library(clusterProfiler)
library(orthogene)
library(enrichR)
#library(showtextdb, sysfonts)
library(NADIA)

# Loading data
spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC = 0.26, # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue = 0.05)
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

comp <- "C.48H.50MTA-48H.0MTA"

ora_all <- ORA_analysis(data          = spectronaut_DEPs,
                        comparison    = comp,
                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                        subontology   = c("BP", "MF", "CC"),       # used only for GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

# Checking relevance_significant_proteins()
rel_prots <- relevance_significant_proteins(spectronaut_DEPs, ora_all, comp)
nrow(rel_prots)
head(rel_prots[, c("Protein.IDs", "Gene.Names", "logFC", "adj.P.Val", "Relevance")])

# Checking significant_proteins metadata

se_track_relev<- attr(rel_prots, "se_track")
names(metadata(se_track_relev))   #  OK

# The data is overwitten without any problem 
rel_prots <- relevance_significant_proteins(spectronaut_DEPs, ora_all, comp) 

# Checking protein_interactors()
res <- protein_interactors(rel_prots, "Homo sapiens") # List with interactors searched. 
res[[1]] # Table with GOs, descriptions, scores...

se_track_ppis <- attr(res, "se_track")
names(metadata(se_track_ppis)$significant_proteins) # OK