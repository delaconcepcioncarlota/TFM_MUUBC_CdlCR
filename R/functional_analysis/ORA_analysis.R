# ORA_analysis.R

#' @param 
#' 
#' @export
ORA_analysis <- function(data, ontology, subontology, specie, gene_key,){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  
  
  ######################
  # SPECIE
  ######################
  
  if (!(specie %in% ){
    warning("The specie", specie, "has not OrgDb package. The ortholog is going to be searched")
    # FIX ME: Orthologs by taxonomy
  }
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  if (ontology == "GO"){
    result <- enrichGO(data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  else if (ontology == "KEGG"){
    result <- enrichGO(data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  else if (ontology == "DAVID"){
    result <- enrichGO(data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  else if (ontology == "WikiPathways"){
    
    if(!(specie %in% get_wp_organisms())){
      stop("Specie", specie, "is not in WikiPathways")
    }
    
      result <- enrichGO(data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  
  
  
}