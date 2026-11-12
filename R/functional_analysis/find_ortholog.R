# find_ortholog.R
#' File where the function to find orthologs where developed
#' 
#' @param specie
#' @param annotation_db
#'
#' @export
find_ortholog <- function (specie, annotation_db){
  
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
  

  
  #########
  # RETURN
  #########
  
  
  
}
