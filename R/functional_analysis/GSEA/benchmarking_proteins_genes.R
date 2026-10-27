#' In order to decide if the common name is going to be the gene name or the 
#' protein name, im going to make a benchmarking, i would like to know how much 
#' proteins has not the gene associated. 
#' 
#' I assume that every gene on some pathway is associated to a protein due to 
#' the pathways are composed by proteins but some proteins can not be associated 
#' to a gene.
#' 
#' Other problem is that a protein can be associated to more than one gene 
#' (although this is contorled on getting .gs_from_prots internal function)
#' 
#' If we work with proteins, we are going to be able to fixed better to the 
#' reality of which proteins appear on the samples, without gene cross-correlation.
#' 
#' I want ot see how much genes are not associated to proteins and how much 
#' proteins are not associated with genes. Se podría meter una funcion que 
#' compare esto y que sea el usuario quien decida si se trabaja con proteinas 
#' o con genes.
#' 
#' In order to make this benchmarking, a KEGG TERM2GENE df is going to be 
#' protein-inferred and a human protein-set is going to be gene-inferred. The 
#' NAs and more-than-one gene or protein association will be count. A table will 
#' show if working with proteins is enought to make a good GSEA or any other 
#' analysis were we have to compare pathways or ontologies. 
#' 
#' Also, the common percentage comparing genes and comparing proteins is going to be chosen.
#' 
#' Comparisons:
#' - Proteins
#' - Genes chosing just the first one on sample
#' - Genes chosing all on the sample

############################
# GETTING PROTEINS FOR KEGG
############################

# Local downloaded link path
KEGG_link_path <- "C:/Users/Proteomica/Desktop/TFM_Carlota/TFM_MUUBC_CdlCR/KEGGs_totry/hsa_link.txt"

# Reading the KEGG term2gene table
KEGG_link_raw <- utils::read.table(KEGG_link_path, sep = "\t", quote = "", comment.char = "",
                               stringsAsFactors = FALSE, header = FALSE, fill = TRUE)

head(KEGG_link_raw)

# Getting Uniprot protein codes
KEGG_link_proteins <- get_kegg_geneset(organism = "Homo sapiens", kegg_link = KEGG_link_path, id_type = "both")

head(KEGG_link_proteins)

##############################
# GETTING GENES FROM PROTEINS
##############################

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv")

# Obtainig gene names

spectronaut_DEPs <- preprocesing_DEPs(spect_raw, data_type="Spectronaut")
spectronaut_DEPs

ordered_first_genes <- get_gene_ranking(spectronaut_DEPs, 
                                        ranking_method = "logFC", 
                                        comparison = "C.48H 50MTA / 48H 0MTA", 
                                        multi_gene = "first", 
                                        repeated_genes = "MAX")

ordered_split_genes <- get_gene_ranking(spectronaut_DEPs, 
                                        ranking_method = "logFC", 
                                        comparison = "C.48H 50MTA / 48H 0MTA", 
                                        multi_gene = "split" , 
                                        repeated_genes = "MAX")



