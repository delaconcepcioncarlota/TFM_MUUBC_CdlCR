# ORA_analysis.R

#' @param 
#' 
#' @export
ORA_analysis <- function(data, comparison, ontology, subontology, specie, keyType,PvalCutOff, adjPvalMethod, qvalCutOff, TERM2GENE, TERM2NAME, ... ){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  # Data should have $data and $se_track
  # Also $data should have all proteins which are identified, 
  # reagardless of the significance and the FC
  
  # Comparision should appear on metadata(data$se_track)$Comparisons
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "WikiPathways", "CP", "PathwayCommons")
  
  # Subontology will be checked just if ontology == "GO" and should be %in% c("BP","MF","CC")
  
  # keyType depends on the ontology so, it will be checked on the enrichment function 
  
  # PvalCutOff and QvalCutOff should be positives
  
  # adjPvalMethod is controled by each function, so, does not be checked here
  
  # TERM2GENE should have at least two columns
  
  # TERM2NAME should have just 2 columns
  
  # The other params will not be checked because they will pass to enrichr function and it manages it
  
  
  
  ######################
  # SPECIE
  ######################
  
  # If specie does not appear on each annotation DBs lists, 
  # an ortholog should be searched and notificated with a message
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  data = data$data
  
  if (ontology == "GO"){
    result <- enrichGO(data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  else if (ontology == "KEGG"){
    result <- enrichKEGG(data[["Gene.Names"]], organism = organism)
  }
  
  else if (ontology == "MKEGG"){
    result <- enrichMKEGG(data[["Gene.Names"]], organism = organism)
  }
  
  else if (ontology == "WikiPathways" || ontology == "WP"){
    
    if(!(specie %in% get_wp_organisms())){
      stop("Specie", specie, "is not in WikiPathways")
    }
      result <- enrichWP(data[["Gene.Names"]], organism = organism, ...)
  }
  else if (ontology == "PathwayCommons" || ontology == "PC"){
    result <- enrichPC(data[["Gene.Names"]], ...)
  }

}