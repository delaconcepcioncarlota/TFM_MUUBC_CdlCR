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
  
  ####################
  # RANKING CANDIDATES
  ####################
  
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
