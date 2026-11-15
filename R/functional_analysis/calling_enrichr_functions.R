# calling_enrichr_functions.R

#' This file will manage different enrichr functions and the needs for each one
#' 
#' @export
kegg_enricher <- function(data, organism, keyType, ...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_available <- kegg_species(organism)

  if (is.null(specie_available)){
    
    ortholog <- find_ortholog (gene, organism, "KEGG")
    
    if (is.null(ortholog)){
    stop("KEGG analysis can not be carry out.
         There not exist annotation data for the species neither orholog")
      }
    }
  
  organism_kegg_info <- clusterProfiler::search_kegg_organism(organism, 
                                                         by = "scientific_name", 
                                                         ignore.case = TRUE)
  organism_kegg_code <- organism_kegg_info$kegg_code
  
  
  ####################
  # CALLING enrichKEGG
  ####################
  
  enrichKEGG(
    data$data$Gene.Names,
    organism = organism_code,
    keyType = keyType, 
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    universe = #FIX ME, poner el universe,
    minGSSize = 10,
    maxGSSize = 500,
    qvalueCutoff = 0.2,
    use_internal_data = FALSE
  )

  
}