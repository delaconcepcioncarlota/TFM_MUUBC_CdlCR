# searching_PPIs.R

#

#' @export

unknown_name <-  function(DEPs_data, analyzed_data, comparison, specie){
  #########
  # Checks
  #########
  
  # Analyzed data could be a vector with different annotations
  
  # Check specie
  
  ###########
  # Obtaining non annotated genes
  ###########
  
  is_list <- if (class(analyzed_data) == "list") TRUE
             else FALSE
  
  # Return the complete list (Protein.IDs, EntrezID, Gene.Names)
  significant_genes <- select_significants(DEPs_data, comparison)
  
  # Each function return genes list, without associated data (as logFC)
  annotated_genes <- select_annotated(analyzed_data)
  
  if (c("BP", "MF","CC") %in% analyzed_data@ontology)
  
  
  # EntrezIDs list
  non_annotated_genes <- setdiff(significant_genes, annotated_genes)
  
  ################################################
  # Searching non annotated prpoteins interactors
  ################################################
  
  # Computing AdjPval * logFC
  
  genes_relevance <- DEPs_data[DEPs_data$Comparison == comp,]
  genes_relevance["Significance"] <- 
  
  if (length(non_annotated_genes) >= 1){
    
    
    
    log2FC_adjpval_significance <- adj.P.Val * logFC
    
    interactors <- list()
    for (gene in not_annotated_genes){
      gene_interactor <- search_PPI(gene, specie)
      interactors$gene <- gene_interactor
    }
  }
  

  
}

#' @keywords internal

select_significants <- function(DEPs_data, comp){
  ###
  # Checks
  ####
  
  if (!("Change" %in% names(DEPs_data))){
    stop("Change should be computed to select the significant proteins.")
  }
  
  ######
  # Selecting it
  ######
  
  significant_positions <- DEPs_data$Comparison == comp &
                          DEPs_data$Change %in% c("Up", "Down") &
                          !is.na(DEPs_data)
  significant_proteins <- DEPs_data[significant_positions, ]

  return (significant_proteins)
}

#' @keywords internal

select_annotated <- function(analysed_data){
  ###
  # Checks
  ####
  
  # CHeck that is a clusterProfiler object
  
  ######
  # Selecting it
  ######
  
  # $geneID -> The name is the same regardless of the annotation
  annotated_genes <- lapply(analysed_data$geneID, 
                             function(x) strsplit(x, "/", fixed = TRUE)[[1]])
  
  annotated_genes <- unique(unlist(annotated_genes))
  
  return (annotated_genes)
}

search_PPI <- function(protein, specie){
  protein_interactors <- get_string_partners(protein, species = specie,
                                             required_score = 700, limit = 20, 
                                             network_type = "functional")
  return(protein_interactors)
}
