# calling_enrichr_functions.R

#' This file will manage different enrichr functions and the needs for each one
#' 
#' KEGG and MKEGG enrichment analysis function
#'
#' @param data data to analyze
#' @param organism organism fro the data were get (listed in https://www.genome.jp/kegg/catalog/org_list.html)
#' @param keyType gene / protein symbol ('kegg', 'ncbi-geneid', 'ncbi-proteinid' or 'uniprot')
#' @param comp comparision to be tested
#' 
#' @export
kegg_enricher <- function(data, organism, keyType = "uniprot", comp...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))

  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_available <- kegg_species(organism)

  if (is.null(specie_available)){
    
    ortholog_res <- find_ortholog (data$data$Protein.IDs['Comparison' == comp,], organism, "KEGG")
    
    if (is.null(ortholog)){
    stop("KEGG analysis can not be carry out.
         There not exist annotation data for the species neither ortholog.")
    }
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- ortholog_res$orth_candidate
      organism <- ortholog_sp # If ortholog is needed
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      anyDuplicated(pairs$input_gene)
      
      combined_df <- merge(data$data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To conserve non associated proteins
    }
  }
  
  organism_kegg_info <- clusterProfiler::search_kegg_organism(organism, 
                                                              by = "scientific_name", 
                                                              ignore.case = TRUE)
  organism_kegg_code <- organism_kegg_info$kegg_code
  
  ####################
  # CALLING enrichKEGG
  ####################
  
  data_to_analyze <- if (is.null(specie_available)){
                      # NAs will be ommited
                      unique(na.omit(combined_df$ortholog_gene))
                    } else {
                      # Original data will be use
                      data$data$Protein.IDs['Comparison' == comp,]
                    }
  if (method = "KEGG"){
    
    KEGG_res <- enrichKEGG(
      data_to_analyze,
      organism = organism_code,
      keyType = keyType, 
      universe = data$data$Protein.IDs,
      ...
    )
    
    res_name <- .res_names(method, annot, specification, 
                           comparison, 
                           ortholog, ortholog_sp)
    
    res_track <- add_results(data$se_track, KEGG_res, "KEGG", from = "DEPs", 
                             params = c(ortholog_sp, tax_level, coverage, lost),
                             record_step = TRUE)
    
    return(list(data = KEGG_res,
                se_track = res_track))
  }
  
  else if (method == "MKEGG"){
    
    MKEGG_res <- enrichMKEGG(
      data_to_analyze,
      organism = organism_code,
      keyType = keyType, 
      universe = data$data$Protein.IDs,
      ...
    )
    
    res_name <- .res_names(method, annot, specification, 
                           comparison, 
                           ortholog, ortholog_sp)
    
    res_track <- add_results(data$se_track, MKEGG_res, "MKEGG", from = "DEPs", 
                             params = c(ortholog_sp, tax_level, coverage, lost),
                             record_step = TRUE)
    
    return(list(data = MKEGG_res,
                se_track = res_track))
  }

}


#' GO enrichment analysis function
#'
#' @param data data to analyze
#' @param organism organism fro the data were get
#' @param ont subontology for GO (CC, CP, MP)
#' @param comp comparision to be tested

#' @export
go_enricher <- function(data, organism, keyType, ont, comp,  ...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_db <- go_species(organism)
  
  if (is.null(specie_available)){
    
    ortholog_res <- find_ortholog (gene, organism, "GO")

    if (is.null(orth_sp)){
      stop("GO analysis can not be carry out.
         There not exist annotation data for the species neither ortholog.")
    }
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- (ortholog_res$orth_candidate)
      specie_db <- go_species(ortholog_sp)
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      anyDuplicated(pairs$input_gene)
      
      combined_df <- merge(data$data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To conserve non associated proteins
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


#' @param data data to analyze
#' @param organism organism fro the data were get (listed in get_wp_organisms())
#' @param comp comparision to be tested
#' 
#' @export
wp_enricher <- function(data, organism, comp...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_available <- wp_species(organism)
  
  if (is.null(specie_available)){
    
    ortholog_res <- find_ortholog (data$data$Protein.IDs['Comparison' == comp,], organism, "WP")
    
    if (is.null(ortholog)){
      stop("WP analysis can not be carry out.
         There not exist annotation data for the species neither ortholog.")
    }
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- ortholog_res$orth_candidate
      organism <- ortholog_sp # If ortholog is needed
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      anyDuplicated(pairs$input_gene)
      
      combined_df <- merge(data$data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To conserve non associated proteins
    }
  }
  
  
  ####################
  # CALLING enrichWP
  ####################
  
  data_to_analyze <- if (is.null(specie_available)){
    # NAs will be ommited
    unique(na.omit(combined_df$ortholog_gene))
  } else {
    # Original data will be use
    data$data$Protein.IDs['Comparison' == comp,]
  }
  
  WP_res <- enrichWP(
    data_to_analyze,
    organism = organism_code,
    keyType = keyType, 
    universe = data$data$Protein.IDs,
    ...
  )
  
  res_name <- .res_names(method, annot, specification, 
                         comparison, 
                         ortholog, ortholog_sp)
  
  res_track <- add_results(data$se_track, WP_res, "WP", from = "DEPs", 
                           params = c(ortholog_sp, tax_level, coverage, lost),
                           record_step = TRUE)
  
  return(list(data = WP_res,
              se_track = res_track))
}
