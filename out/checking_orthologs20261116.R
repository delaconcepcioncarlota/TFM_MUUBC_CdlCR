#' Building up orthologs function
#' 
#' SOURCES
source("./R/add_SE.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_data_generic_functions.R")
source("./R/processing_DEPs.R")
source("./R/functional_analysis/genesets/get_kegg_geneset.R")
source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
#' LIBRARIES
library(SummarizedExperiment, UniProt.ws)
library(clusterProfiler, orthogene)
#library(showtextdb, sysfonts)
library(NADIA)
#' TO CHECK HOW TO ORDER BASED ON % OF ORTHOLOGENES

species = "Homo sapiens"

# 0. Loading data
spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv")
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

#' 1. Get human rings
species_lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', species, '"'),
                                                     fields = c("accession", "organism_id", "lineage_ids"),
                                                     n = 1),
                            error = function(e) NULL
)

species_taxIDs <- .get_taxIDs(species_lineage)

ranks <- c("species", "genus", "family", "order", "class", "phylum")

ranks_supported <- data.frame(species_taxIDs[species_taxIDs$rank %in% ranks,])
ranks_supported <- ranks_supported[nrow(ranks_supported):1,] # Re-orderer

rings <- ranks_supported[ranks_supported$rank != "species", , drop = FALSE]

#' 2. Get candidates for human

# For GO annotation
candidates_GO <- c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", 
                     "Caenorhabditis elegans", "Canis familiaris", 
                     "Drosophila melanogaster", "Danio rerio",
                     "Escherichia coli", "Escherichia coli", "Gallus gallus",
                     "Heterorhabditis bacteriophora", "Homo sapiens", 
                     "Mus musculus", "Macaca mulatta", "Myxococcus xanthus", 
                     "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                     "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis")
  
go_orths <- .get_closest_orgs(rings, candidates_GO, species, "GO")

# For KEGG and MKEGG annotation

orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
n <- length(orgs_kegg)
candidates_KEGG <- .get_KEGG_species(orgs_kegg, n)

kegg_orths <- .get_closest_orgs(rings, candidates_KEGG$species, species, "KEGG")


# For WP annotation

candidates_WP <- clusterProfiler::get_wp_organisms()

wp_orths <- .get_closest_orgs(rings, candidates_WP, species, "WP")


#' 3. GO orthologs

orth_list_GO <- list()
conserved_GO <- numeric(0)
failed_GO  <- character(0)
n_genes <- length(unique(spectronaut_DEPs$data[["Protein.IDs"]]))

for (orth_candidate in go_orths){
  
  orth_df <- tryCatch(orthogene::convert_orthologs(gene_df = spectronaut_DEPs$data, 
                                                   gene_input = "Protein.IDs", 
                                                   gene_output = "columns",
                                                   output_col = "Orth.Gene.Names", 
                                                   input_species = species, 
                                                   output_species = orth_candidate, 
                                                   non121_strategy = "drop_both_species", 
                                                   method = "gprofiler"),
                      error = function (e) NULL)
  
  if (is.null(orth_df) || nrow(orth_df) == 0){
    failed_GO <- c(failed_GO, orth_candidate)
    next
  }
  
  orth_list_GO[[orth_candidate]] <- orth_df
  
  # FIX ME: Orth.Gene.Names is not created, so, input_gene is used to calculate conserved percentage
  conserved_GO[orth_candidate] <- length(unique(orth_df[["input_gene"]])) / n_genes
}

#' KEGG orthologs

orth_list_KEGG <- list()
conserved_KEGG <- numeric(0)
failed_KEGG <- character(0)

for (orth_candidate in kegg_orths){
  
  orth_df <- tryCatch(orthogene::convert_orthologs(gene_df = spectronaut_DEPs$data, 
                                                   gene_input = "Protein.IDs", 
                                                   gene_output = "columns",
                                                   output_col = "Orth.Gene.Names", 
                                                   input_species = species, 
                                                   output_species = orth_candidate, 
                                                   non121_strategy = "drop_both_species", 
                                                   method = "gprofiler"),
                      error = function (e) NULL)
  
  if (is.null(orth_df) || nrow(orth_df) == 0){
    failed_KEGG <- c(failed_KEGG, orth_candidate)
    next
  }
  
  orth_list_KEGG[[orth_candidate]] <- orth_df
  
  # FIX ME: check with names(orth_df) that Gene.Names is kept next to Orth.Gene.Names
  conserved_KEGG[orth_candidate] <- length(unique(orth_df[["input_gene"]])) / n_genes
}

#' WP orthologs
 
orth_list_WP <- list()
conserved_WP<- numeric(0)
failed_WP <- character(0)

for (orth_candidate in kegg_orths){
  
  orth_df <- tryCatch(orthogene::convert_orthologs(gene_df = spectronaut_DEPs$data, 
                                                   gene_input = "Protein.IDs", 
                                                   gene_output = "columns",
                                                   output_col = "Orth.Gene.Names", 
                                                   input_species = species, 
                                                   output_species = orth_candidate, 
                                                   non121_strategy = "drop_both_species", 
                                                   method = "gprofiler"),
                      error = function (e) NULL)
  
  if (is.null(orth_df) || nrow(orth_df) == 0){
    failed_WP <- c(failed_WP, orth_candidate)
    next
  }
  
  orth_list_WP[[orth_candidate]] <- orth_df
  
  # FIX ME: check with names(orth_df) that Gene.Names is kept next to Orth.Gene.Names
  conserved_WP[orth_candidate] <- length(unique(orth_df[["input_gene"]])) / n_genes
}
 
#' 4. Trying with MO proteins
proteins <- c("Atg13", "Atg18", "Atg26/Pth8", "Atg4", "Atg1", "Atg7", "Atg17", "Atg17",
"Atg5", "Atg9", "Dun1", "Claspin", "Ssn6/Cyc8", "Ctr", "Cds1", "Tup1",
"Rad9", "Dbf2", "MGG_00134", "Cdc28", "MGG_01549", "Dun1", "MGG_01595",
"MGG_01816", "Dbf2", "Ssn6/Cyc8", "MGG_03204", "MGG_03485", "MGG_04100")