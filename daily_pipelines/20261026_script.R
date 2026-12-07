# 20261026 script
# First run every functions

#setwd("C:/Users/Proteomica/Desktop/TFM_Carlota/TFM_MUUBC_CdlCR")
setwd("C:/Users/Administrador/Desktop/Master/UAM_MUBBC/CNB/Practicas/tfm_cdlcr/TFM_MUUBC_CdlCR")
# Loading data functions
source("./R/add_SE.R")
source("./R/loading_data/proteingroup_manage.R")
source("./R/loading_data/loading_common.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_nadia.R")
source("./R/loading_data/loading_generic_DEPs.R")
source("./R/processing_DEPs.R")
# Functional analysis
source("./R/functional_analysis/analysis_common.R")
source("./R/functional_analysis/GSEA_analysis.R")
source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
source("./R/functional_analysis/get_annotation.R")
# Ploting sources
source("./R/plots/pathways_graphs.R")
source("./R/plots/kegg_pathway_db.R")
source("./R/plots/plotting_results.R")
source("./R/enrichment_tables.R")
source("./R/searching_PPIs.R")
source("./R/parse_enrichment_names.R")
source("./R/ppi_networks.R")
# Functional analysis
source("./R/functional_analysis.R")

# Libraries needed
library(SummarizedExperiment)
library(UniProt.ws)
library(clusterProfiler)
library(orthogene)
library(enrichR)
#library(showtextdb, sysfonts)
library(NADIA)

# Loading Spectronaut

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC = 0.26, # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue = 0.05)
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

# Loading NADIA

nadia_raw <- loading_nadia("../pattern_profiler_MTA.nadia") # FIX Me: try in lab
#CHECK ON MONDAY
DEPs_data <- assay(se_track, nadia_raw)

se_track <- add_assays(se = se_track, from = data_type, 
                       to = "DEPs", new_matrix = DEPs_data, 
                       params = list("data_type" = data_type,
                                     "pattern_profiler" = pattern_profiler))

if (pattern_profiler == TRUE){
  
  raw <- S4Vectors::metadata(se_track)$raw_data
  names(raw)
  if (is.null(raw$pattern_profiler)){
    stop("The loaded data has not the pattern profile carried out")
  }
}

nadia_DEPs <- processing_DEPs(nadia_raw, data_type="NADIA") 


##############################
#Hasta aqui, SE implementado
##############################

# Getting orderer DEPs for C.48H 50MTA / 48H 0MTA Comparison

spectronaut_orderer <- get_gene_ranking(spectronaut_DEPs, 
                                        ranking_method = "logFC", 
                                        comparison = "C.48H.50MTA-48H.0MTA", 
                                        multi_gene = "first", 
                                        repeated_genes = "MAX")

# KEGGs TERM2GENE and TERM2NAME
human_KEGG <- get_kegg_geneset(organism_code = "hsa", 
                               kegg_link = "KEGGs_totry/hsa_link.txt", 
                               kegg_list = "KEGGs_totry/hsa_list.txt", 
                               id_type="both", #Protein and simbols
                               conv_method="uniprot_ws") # No se puede usar bitr aun

TERM2NAME <- read.table("KEGGs_totry/hsa_list.txt", 
                        sep = "\t", quote = "", 
                        comment.char = "", header = FALSE, 
                        stringsAsFactors = FALSE)

TERM2NAME <- data.frame(term = TERM2NAME$V1,
                        name = TERM2NAME$V2)

# Obtain GSEA results

GSEA_MTA <- GSEA_analysis(spectronaut_orderer, TERM2GENE = human_KEGG, TERM2NAME = TERM2NAME, by = "symbol")

# Date: 27/10/2026
# To visualize the enrichment KEGG pathways

tabla <- as.data.frame(GSEA_MTA$data)[, c("ID", "Description", "NES", "p.adjust")]
tabla <- tabla[order(tabla$NES, decreasing = TRUE), ]
knitr::kable(tabla, digits = 3, row.names = FALSE, caption = "GSEA MTA")

# Plotting results
kegg_db_for_plot <- kegg_pathway_db(c("hsa05205","hsa03010"), TERM2NAME = TERM2NAME)
plots <- pathways_graphs(c("hsa05205","hsa03010"), 
                         kegg_db_for_plot,
                         spectronaut_DEPs$data,
                         id_map = human_KEGG,
                         data_id = "protein", 
                         alpha = 0.05, 
                         logFC_threshold = 0.5,
                         output_dir = "out")
plots


# ORA analysis

source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")