# 20261026 script
# First run every functions

setwd("C:/Users/Proteomica/Desktop/TFM_Carlota/TFM_MUUBC_CdlCR")

#Loading spectronaut

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv")

# Obtainig DEPs

spectronaut_DEPs <- preprocesing_DEPs(spect_raw, data_type="Spectronaut")

# Getting orderer DEPs for C.48H 50MTA / 48H 0MTA Comparison

spectronaut_orderer <- get_gene_ranking(spectronaut_DEPs, 
                                        ranking_method = "logFC", 
                                        comparison = "C.48H 50MTA / 48H 0MTA", 
                                        multi_gene = "first", 
                                        repeated_genes = "MAX")

# KEGGs TERM2GENE and TERM2NAME
human_KEGG <- get_kegg_geneset(organism_code = "hsa", 
                               kegg_link = "KEGGs_totry/hsa_link.txt", 
                               kegg_list = "KEGGs_totry/hsa_list.txt", 
                               id_type="uniprot", 
                               conv_method="uniprot_ws") # No se puede usar bitr aun

TERM2NAME <- read.table("KEGGs_totry/hsa_list.txt", 
                        sep = "\t", quote = "", 
                        comment.char = "", header = FALSE, 
                        stringsAsFactors = FALSE)

TERM2NAME <- data.frame(TERM = TERM2NAME$V1,
                        NAME = TERM2NAME$V2)

# Obtain GSEA results

GSEA_MTA <- GSEA_analysis(spectronaut_orderer, TERM2GENE = human_KEGG, TERM2NAME = TERM2NAME)

gene_naming <- intersect(human_KEGG$gene, 
                         names(spectronaut_orderer$`C.48H 50MTA / 48H 0MTA`$ranking))
                         # Dentro del ordenado, está la comparación y dentro de la comparación el ranking
gene_naming
# > character(0)

