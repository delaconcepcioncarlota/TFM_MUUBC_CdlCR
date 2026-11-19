# ORA_analysis.R

#' @param 
#' 
#' @export
ORA_analysis <- function(data, comparison, ontology, subontology = c("BP","MF","CC"), 
                         specie, keyType_GO = "ENTREZID",keyType_KEGG = "uniprot",
                         PvalCutOff, adjPvalMethod, qvalCutOff, 
                         TERM2GENE = NULL, TERM2NAME = NULL, ... ){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  
  # Data should have $data and $se_track
  if (!is.list(data) || !all(c("data", "se_track") %in% names(data))){
    stop("Object has not a list with data and se_track objects")
  }
  if (!inherits(data$se_track, "SummarizedExperiment")){
    stop(data_name, "$se_track have to be an object of SummarizedExperiment class")
  }
  if (!is.data.frame(data$data)){
    stop(data_name, "$data have to be a data.frame. It is a ", class(data$data)[1])
  }
  
  # Also $data should have all proteins which are identified
  # reagardless of the significance and the FC
  
  original_df <- assay(data$se_track, assayNames(data$se_track)[1])
  
  for (comp in comparison){
    if (!(nrow(original_df[original_df$Comparison == comp,]) == nrow(data$data[data$data$Comparison == comp, ]) )){
      stop("Loaded data should have same dimensions as the original 
           data (ideally all identified proteins).")
    }
  }
  
  # Comparision should appear on metadata(data$se_track)$Comparisons
  
  comparisons <- data$data$Comparison
  # All() because comparison can have several values
  if (!all(comparison %in% comparisons)){
    stop("Not valid comparison(s): ", paste(setdiff(comparison, comparisons), 
                                            collapse = ", "))
  }
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "PC")
  
  if (!all(ontology %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))){
    stop("Ontology ", paste(ontology, collapse = ", "), " is not valid. 
         One of GO, KEGG, MKEGG, WP and PC is supported.")
  }
   
  if ("GO" %in% ontology){
    if (!all(subontology %in% c("BP", "MF", "CC"))){
      stop("Subontology ", paste(subontology, collapse = ", "), " for GO annotation is not supported.")
    }
  }

  # keyType depends on the ontology so, it will be checked on the enrichment function 
  
  # PvalCutOff and QvalCutOff should be positives
  
  if (PvalCutOff < 0 || qvalCutOff < 0){
    stop("CutOffs should be positives")
  }
  
  # adjPvalMethod is controled by each function, so, does not be checked here
  
  # TERM2GENE should have at least two columns
  
  if (!is.null(TERM2GENE) && ncol(TERM2GENE) < 2){
    stop("TERM2GENE should have at least 2 columns")
  }
  
  # TERM2NAME should have just 2 columns
  
  if (!is.null(TERM2NAME) && ncol(TERM2NAME) != 2){
    stop("TERM2NAME should have just 2 columns")
  }
  
  # The other params will not be checked because they will pass to enrichr function and it manages it
  
  #########
  # SPECIE
  #########
  
  # If specie does not appear on each annotation DBs lists, 
  # an ortholog should be searched and notificated with a message
  
  # For GO -> ... are for strain
  if ("GO" %in% ontology){
    in_go <- go_species(specie)
    if (is.null(in_go)){
      warning("The specie", specie, " was not founded on GO annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For KEGG and MKEGG
  if ("KEGG" %in% ontology | "MKEGG" %in% ontology){
    in_kegg <- kegg_species(specie)
    if (is.null(in_kegg)){
      warning("The specie", specie, " was not founded on KEGG or MKEGG annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For WP
  if ("WP" %in% ontology){
    in_wp <- wp_species(specie)
    if (is.null(in_wp)){
      warning("The specie", specie, " was not founded on WikiPathways annotation dataset.
              An ortholog will be searched")
    }
  }
  
  # For PC (only Homo sapiens data)
  
  in_pc <- NULL
  if ("PC" %in% ontology){
    if (specie == "Homo sapiens"){
      in_pc <- TRUE
    } 
    else if (length(ontology) == 1){
      # If just PC annotation is given, the analysis can not be carry out
      stop("PC annotation analysis just can be carry out with Homo sapiens")
    } 
    else {
      # If there are more annotations, a warning is shown and other annotations will be analyzed
      warning("The specie ", specie, " is not valid for Pathway Commons 
              annotation db. Only Homo sapiens is supported.")
      # FIX ME: new, PC is removed so the loop does not try it
      ontology <- setdiff(ontology, "PC")
    }
  }

    
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  results <- list()
  
  # Ortholog search and conversion is realized on find_ortholog function (inside each enricher function)
  
  # If there are more than one comparision to analyze
  
  pc_data = FALSE
  
  for (onto in ontology){
    
    subs <- if (onto == "GO") subontology 
            else NA_character_
    
    for (subont in subs){
      for (comp in comparison){
        
        # The enrichers receive the data filtered by comparison and the se_track accumulated so far
        data_comp      <- data
        data_comp$data <- data$data[data$data$Comparison == comp, ]
        
        if (onto == "GO"){
          result <- go_enricher(data_comp, organism = specie, keyType = keyType_GO, 
                                ont = subont, comp = comp, pvalueCutoff = PvalCutOff, 
                                pAdjustMethod = adjPvalMethod, qvalueCutoff = qvalCutOff, ...)
        }
        else if (onto %in% c("KEGG", "MKEGG")){
          result <- kegg_enricher(data_comp, organism = specie, method = onto, 
                                  keyType = keyType_KEGG, comp = comp,
                                  pvalueCutoff = PvalCutOff, 
                                  pAdjustMethod = adjPvalMethod, 
                                  qvalueCutoff = qvalCutOff, ...)
        }
        else if (onto == "WP"){
          # FIX ME: changed, the stop() of L161-163 is removed (an ortholog is searched when the species is not in WP)
          result <- wp_enricher(data_comp, organism = specie, comp = comp,
                                pvalueCutoff = PvalCutOff, 
                                pAdjustMethod = adjPvalMethod, 
                                qvalueCutoff = qvalCutOff, ...)
        }
        else if (onto == "PC"){
          result  <- pc_enricher(data_comp, keyType = "hgnc", comp = comp, pc_data = pc_data,
                                 save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL, ...)
          pc_data <- result$pc_data
        }
        
        # The se_track is updated each iteration to avoid lost the previous results 
        data$se_track <- result$se_track
        
        results[[paste(c(onto, if (!is.na(subont)) subont, comp), collapse = "_")]] <- result$data

      }
    }
  }
  
  attr(results, "se_track") <- data$se_track
  return(results)
}