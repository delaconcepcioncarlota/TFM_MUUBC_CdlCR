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
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "PC")
  
  if (!(ontology %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))){
    stop("Ontology", ontology, "is not valid. One of GO, KEGG, MKEGG, WP and PC is supported.")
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
  if ("GO" %in% ontology){
    in_GO <- go_species(specie, ...)
    if (is.null(in_GO)){
      warning("The specie", specie, "was not founded on GO annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For KEGG and MKEGG
  if ("KEGG" %in% ontology | "MKEGG" %in% ontology){
    in_kegg <- kegg_species(specie)
    if (is.null(in_kegg)){
      warning("The specie", specie, "was not founded on KEGG or MKEGG annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For WP
  if ("WP" %in% ontology){
    in_WP <- WP_species(specie)
    if (is.null(in_WP)){
      warning("The specie", specie, "was not founded on WikiPathways annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For PC (only Homo sapiens data)
  
  if ("PC" %in% ontology & specie == "Homo sapiens"){
    in_PC <- TRUE
  }
  
  else if (specie != "Homo sapiens" & length(ontology)==1){ 
    # If just PC annotation is given, the analysis can not be carry out
    stop("PC annotation analysis just can be carry out with Homo sapiens")
  
  }
  else {
    # If there are more annotations, a warning is shown and other annotations will be analyzed
    warning("The specie", specie, "is not valid for Pathway Commons annotation db. 
            Only Homo sapiens is supported.")
    in_PC <- NULL
  }
    
  #####################
  # SEARCHING ORTHOLOG
  #####################
    
  if ("GO" %in% ontology & in_GO == NULL){
    searched_GO_ortholog <- find_ortholog(data, specie, "GO")
  }
    
  if (("KEGG" %in% ontology | "MKEGG" %in% ontology) & in_KEGG == NULL){
    searched_KEGG_ortholog <- find_ortholog(data, specie, "GO")
  }
    
  if ("WP" %in% ontology & in_WP == NULL){
    searched_WP_ortholog <- find_ortholog(data, specie, "WP")
  }
    
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  DEPs_data = data$data
  
  if (ontology == "GO"){
    result <- enrichGO(DEPs_data[["Gene.Names"]], OrgDb = OrgDb)
  }
  
  else if (ontology == "KEGG"){
    result <- enrichKEGG(DEPs_data[["Gene.Names"]], organism = organism)
  }
  
  else if (ontology == "MKEGG"){
    result <- enrichMKEGG(DEPs_data[["Gene.Names"]], organism = organism)
  }
  
  else if (ontology == "WikiPathways" || ontology == "WP"){
    
    if(!(specie %in% get_wp_organisms())){
      stop("Specie", specie, "is not in WikiPathways")
    }
      result <- enrichWP(DEPs_data[["Gene.Names"]], organism = organism, ...)
  }
  else if (ontology == "PathwayCommons" || ontology == "PC"){
    result <- enrichPC(DEPs_data[["Gene.Names"]], ...)
  }

}