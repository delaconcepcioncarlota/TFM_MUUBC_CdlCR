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
         There not exist annotation data for the species neither ortholog.")
    }
    else {
      organism <- ortholog
    }
    }
  
  organism_kegg_info <- clusterProfiler::search_kegg_organism(organism, 
                                                         by = "scientific_name", 
                                                         ignore.case = TRUE)
  organism_kegg_code <- organism_kegg_info$kegg_code
  
  
  ####################
  # CALLING enrichKEGG
  ####################
  
  KEGG_res <- enrichKEGG(
    data$data$Gene.Names,
    organism = organism_code,
    keyType = keyType, 
    universe = #FIX ME, poner el universe,
    ...
  )
  
  res_name <- .res_names(method, annot, specification, 
                        comparison, 
                        ortholog, ortholog_sp)
  
  add_results(data$se_track, KEGG_res, "KEGG", from = "DEPs", params = c(ortholog_sp, tax_level, coverage, lost),
              record_step = TRUE)

}

# calling_enrichr_functions.R

#' This file will manage different enrichr functions and the needs for each one
#' 
#' @export
go_enricher <- function(data, organism, keyType, ont, ...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_db <- go_species(organism)
  
  if (is.null(specie_available)){
    
    orth_sp <- find_ortholog (gene, organism, "GO")
    specie_db <- go_species(orth_sp)
    
    if (is.null(orth_sp)){
      stop("GO analysis can not be carry out.
         There not exist annotation data for the species neither ortholog.")
    }
    else {
      specie_db <- orth_sp
    }
  }
  
  ####################
  # CALLING enrichGO
  ####################
  
  GO_res <- enrichGO(
    gene = data$data$Gene.Names,
    OrgDb = specie_db,
    keyType = keyType, 
    ont = ont, 
    universe,
    ...
  )
  
  #################
  # SAVING RESULTS
  #################
  
  res_name <- .res_names(method, annot, specification, 
                         comparison, 
                         ortholog, ortholog_sp)
  
  add_results(data$se_track, GO_res, "GO", from = "DEPs", params = c(ortholog_sp, coverage, lost),
              record_step = TRUE)
  
}
