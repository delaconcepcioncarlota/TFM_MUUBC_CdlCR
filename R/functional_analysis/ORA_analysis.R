# ORA_analysis.R

#' @param 
#' 
#' @export
ORA_analysis <- function(data, comparison, ontology, subontology, specie, keyType,PvalCutOff, adjPvalMethod, qvalCutOff, TERM2GENE, TERM2NAME, ... ){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  # Data should have $data and $se_track
  if (!(names(data) %in% c("data","se_track"))){
    stop("Object has not a list with data and se_track objects")
    if(!(class(data$se_track) == "SummarizedExperiment")){
      stop(data, "$se_track have to be an object of SummarizedExperiment class")
    }
    if(!(class(data$data)== "data.frame")){
      stop(data, "$data have to be a data.frame. It is a", class(data$data))
    }
  }
  
  # Also $data should have all proteins which are identified
  # reagardless of the significance and the FC
  
  for (comp in comparison){
    
    original_data <- assayNames(data$se_track)[1]
    original_df <- assay(data$se_track, original_data)
    
    if (!(nrow(original_df[original_df$Comparison == comp,]) == nrow(data$data[data$data$Comparison == comp, ]) )){
      stop("Loaded data should have same dimensions as the original data (ideally all identified proteins).")
    }
  }
  
  # Comparision should appear on metadata(data$se_track)$Comparisons
  
  comparisons <- data$data$Comparison
  if (!(comparison %in% comparisons)){
    stop(comparison, "is not valid.")
  }
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "WikiPathways", "CP", "PathwayCommons")
  
  if (!(ontology %in% c("GO", "KEGG", "MKEGG", "WP", "WikiPathways", "CP", "PathwayCommons"))){
    stop("Ontology", ontology, "is not valid. One of GO, KEGG, MKEGG, WP, WikiPathways, CP and PathwayCommons is supported.")
  }
  
  # Subontology will be checked just if ontology == "GO" and should be %in% c("BP","MF","CC")
  else if (ontology == "GO"){
    if(!(subontology %in% c("BP","MF","CC"))){
      stop("Subontology", subontology, "for GO annotation is not supported.")
    }
  }

  
  # keyType depends on the ontology so, it will be checked on the enrichment function 
  
  # PvalCutOff and QvalCutOff should be positives
  
  if (PvalCutOff < 0 | qvalCutOff < 0){
    stop("CutOffs should be positives")
  }
  
  # adjPvalMethod is controled by each function, so, does not be checked here
  
  # TERM2GENE should have at least two columns
  
  if (!(TERM2GENE == NULL) & !(ncol(TERM2GENE) >= 2)){
    stop("TERM2GENE should have at least 2 columns")
  }
  
  # TERM2NAME should have just 2 columns
  
  if (!(TERM2NAME == NULL) & !(ncol(TERM2NAME) == 2)){
    stop("TERM2NAME should have just 2 columns")
  }
  #FIX ME: control the names of the columns¿?
  
  # The other params will not be checked because they will pass to enrichr function and it manages it
  
  
  
  #########
  # SPECIE
  #########
  
  # If specie does not appear on each annotation DBs lists, 
  # an ortholog should be searched and notificated with a message
  
  # For GO -> ... are for strain
  
  in_GO <- go_species(specie, ...)
  
  # For KEGG
    
  in_kegg <- kegg_species(specie)
  if (is.null(in_kegg)){
    warning("The specie", specie, "was not founded on KEGG organism dataset.
            An ortholog will be searched")
  }
  
  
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