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

  # Return the complete list (with Protein.IDs, EntrezID, Gene.Names)
  significant_proteins <- select_significants(DEPs_data, comparison)
  
  if (nrow(significant_proteins) == 0){
    stop("There are no significant proteins in the comparison '", comparison, "'")
  }
  
  non_annotated_analysis <- list()
  for (analysis in names(analyzed_data)){
    
    # Each annotation has different identificators
    keytype <- get_annotation_keytype(analyzed_data[[analysis]])
    annotated_genes <- select_annotated(analyzed_data[[analysis]])
    
    # If one row has more than one ID, if one appear as annotated, the combo will be consider annotated 
    key_list <- strsplit(as.character(significant_proteins[[keytype]]), ";", fixed = TRUE)
    is_annotated <- vapply(key_list,
                           function(ids) any(trimws(ids) %in% annotated_genes),
                           logical(1))
    
    non_annotated_analysis[[analysis]] <- unique(significant_proteins$Protein.IDs[!is_annotated])
  }
  
  ################################################
  # Searching non annotated proteins interactors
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
  keytype <- switch(analysed_data@ontology,
                    c("MF", "BP", "CC") = "EntrezID",
                    "KEGG" = "Protein.IDs",
                    "MKEGG" = "Protein.IDs",
                    "WikiPathways" = "EntrezID",
                    "Pathway Commons" = "Gene.Names")
  
  # $geneID -> The name is the same regardless of the annotation
  annotated_genes <- lapply(analysed_data$keytype, 
                             function(x) strsplit(x, "/", fixed = TRUE)[[1]])
  
  annotated_genes <- unique(unlist(annotated_genes))
  
  return (annotated_genes)
}

search_PPI <- function(protein, specie){
  
  # FIX ME, change specie to taxa
  taxa <- #function to get the taxa
    
  protein_interactors <- get_string_partners(protein, species = taxa,
                                             required_score = 700, limit = 20, 
                                             network_type = "functional")
  return(protein_interactors)
}
