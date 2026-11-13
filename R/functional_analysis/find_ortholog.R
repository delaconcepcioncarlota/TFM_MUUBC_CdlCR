# find_ortholog.R
#' File where the function to find orthologs where developed
#' 
#' @param specie
#' @param annotation_db
#'
#' @export
find_ortholog <- function (data, specie, annotation_db){
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(!is.character(specie), length(specie)!=1)
  stopifnot(!(annotation_db %in% c("GO", "KEGG", "MKEGG", "WP")))
  
  ###########################
  # OBTAINING SPECIE LINEAGE
  ###########################
  
  specie_lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', specie, '"'),
                           fields = c("accession", "organism_id", "lineage_ids"),
                           n = 1),
                           error = function(e) NULL
                           )
  
  ################################
  # OBTAINING CANDIDATES LINEAGES
  ################################
  
  # For GO annotation
  if (annotation_db == "GO"){
    candidates <- c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", 
                    "Caenorhabditis elegans", "Canis familiaris", 
                    "Drosophila melanogaster", "Danio rerio",
                    "Escherichia coli", "Escherichia coli", "Gallus gallus",
                    "Heterorhabditis bacteriophora", "Homo sapiens", 
                    "Mus musculus", "Macaca mulatta", "Myxococcus xanthus", 
                    "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                    "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis")
    
    lineage_candidates <- lapply(candidates, function (cnd){
      tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', cnd, '"'),
                                        fields = c("accession", "organism_id", "lineage_ids"),
                                        n = 1),
               error = function(e) NULL)})
    names(lineage_candidates) <- candidates
  }
  
  # For KEGG and MKEGG annotation
  
  if (annotation_db == "KEGG" | annotation_db == "KEGG"){
    # Obtaining KEGG and MKEGG candidates
    orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
    n <- length(orgs_kegg)
    orgs_df <- .get_KEGG_species(orgs_kegg, n)
    

    
    
    
    
    # Obtaning lineages
    
    message("There exist high number of species with KEGG annotations. This will be take time.")
    
    lineage_candidates <- lapply(orgs_df$specie, function (cnd){
      tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', cnd, '"'),
                                        fields = c("accession", "organism_id", "lineage_ids"),
                                        n = 1),
               error = function(e) NULL)})
    names(lineage_candidates) <- candidates
  }
  
  # org_orth = the_closest
  
  while (candidate == NULL){
    # Search in annotDB
    # The next closest organism
  }
  
  #Search the closest with the higher proteins conserved
  
  ######################
  # MAKING ASSOCIATIONS
  ######################
  
  orth_df <- orthogene::convert_orthologs(gene_df = data$data, 
                                          gene_input = “Gene.Names”, 
                                          gene_output = “columns”,
                                          output_col = “Orth.Gene.Names”, 
                                          input_species = specie, 
                                          output_species = orth_candidate, 
                                          non121_strategy = "drop_both_species", 
                                          method = “gprofiler”) 
  
  
  #########
  # RETURN
  #########
  
  
  
}


# Internal function -> to obtain TaxonomyIDs per level

.get_taxIDs <- function(lineage){
  
  taxs_lin <- lineage["Taxonomic.lineage..Ids."][[1]] # To get it as character
  
  levels <- strsplit(taxs_lin, ",\\s*")[[1]] # To get it as character

  taxid_rank <- data.frame(taxid = sub(" \\(.*", "", parts[[1]]),
                             rank  = regmatches(parts[[1]], regexec(".*\\((.*)\\)", parts[[1]]))[[1]][2])

}









