# ORA_analysis.R

#' @param 
#' 
#' @export
ORA_analysis <- function(data, ontology, subontology, specie){
  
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
  
  
}