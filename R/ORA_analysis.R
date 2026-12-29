# ORA_analysis.R

#' Over-representation analysis (ORA) of the differential proteins
#'
#' @param data data.frame with the loaded data (all the comparisons, with a Comparison column, all the proteins identified and a Change 
#'   column). 
#' @param comparison comparison(s) to analyze (as written in the Comparison column).
#' @param ontology one or more of `"GO"`, `"KEGG"`, `"MKEGG"`, `"WP"` and `"PC"`.
#' @param subontology for GO, one or more of `"BP"`, `"MF"` and `"CC"`.
#' @param specie scientific name of the species, e.g. `"Homo sapiens"`.
#' @param keyType_GO,keyType_KEGG type of identifier for GO (`"ENTREZID"` by default) and for KEGG and MKEGG (`"uniprot"`).
#' @param PvalCutOff,qvalCutOff cut-offs of the p-value and the q-value (positives).
#' @param adjPvalMethod method to adjust the p-values (see `p.adjust`).
#' @param TERM2GENE,TERM2NAME annotation given by the user.
#' @param pc_options only for `"PC"`, a list with:
#'  * `save_pc_version` (download the latest version of Pathway Commons and save it in
#'   `file_path`)
#'  * `fixed_pc_version` (use the version saved in `file_path`) 
#'  * `file_path` (path of the .rds file WITHOUT the extension).
#'   By default the latest version is downloaded.
#' 
#' @param strain strain of the species, only for GO and for the species that have several (e.g. `"K12"` or `"Sakai"` for *Escherichia coli*, see 
#'   [go_species()]). `NA` (default) if it has none. If it is not indicated and the species has several, GO is skipped, with a warning with the strains.
#' @param ortholog_search how to search an ortholog if the species does not have annotation in all the databases asked (GO, KEGG and/or WP) at the same time (see
#'   `get_available_species()`). `"sameSpecies"` (default) searches ONE species that has all of them, in the lowest level of the lineage
#'   of the species of the data, and the analysis of all the annotations is made with it (if there are several candidates, the one that keeps more
#'   proteins is chosen). `"closestSpecies"` (the closest species of each annotation) is not implemented yet. `NULL`: no ortholog is searched, 
#'   the annotations that the species has are analysed and the other ones are skipped, with a warning. The search is saved in the step `finded_ortholog` of the se_track.
#' @param ... other arguments passed to the enrichment functions.
#'
#' @return A list with the results (one per ontology, subontology and comparison, named `<ontology>_<subontology>_<comparison>`).
#'   The ontologies with no annotation for the species are skipped, with a warning. It stops if none of them has annotation.
#'
#' @export
ORA_analysis <- function(data, comparison, ontology, subontology = c("BP","MF","CC"), 
                         specie, keyType_GO = "ENTREZID", keyType_KEGG = "uniprot",
                         PvalCutOff = 0.05, adjPvalMethod = "BH", qvalCutOff = 0.2, 
                         TERM2GENE = NULL, TERM2NAME = NULL,
                         pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL), 
                         ortholog_search = "sameSpecies", strain = NA, ... ){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  # ontology has no default: without this check, the error is the one of a missing argument inside .check_analysis_args()
  if (missing(ontology)){
    stop("ontology was not indicated. Use one or more of GO, KEGG, MKEGG, WP and PC", call. = FALSE)
  }
  
  # What the user asked, before PC is removed for the species that are not Homo sapiens
  ontology_asked <- ontology
  
  ontology  <- .check_analysis_args(data, data_name, comparison, ontology, subontology, specie, TERM2GENE, TERM2NAME)
  
  # NULL, "sameSpecies" or "closestSpecies"
  ortholog_search <- .check_ortholog_search(ortholog_search)
  
  # Getting SE associated object
  se_track <- .get_se(data, data_name)
  
  # PvalCutOff and QvalCutOff should be positives
  
  if (PvalCutOff < 0 || qvalCutOff < 0){
    stop("CutOffs should be positives")
  }
  
  # adjPvalMethod is controled by each function, so, does not be checked here
  
  # The other params will not be checked because they will pass to enrichr function and it manages it
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  results <- list()
  
  ###########
  # ORTHOLOG
  ###########
  
  # NULL if the species has annotation in GO, KEGG and WP at the same time or if no ortholog is searched.
  # Otherwise, the same ortholog for all the annotations
  orth <- .get_shared_ortholog(data, se_track, specie, ontology, keyType_GO, ortholog_search, TERM2GENE)
  
  # The table of the data with the genes of the ortholog is saved once in the steps of the se_track
  se_track <- .add_ortholog_step(se_track, data, orth)
  
  ###########################
  # RECORDING THE PARAMETERS
  ###########################
  
  # What was asked, before running any enrichment (so it is recorded even if no annotation gives results). The cut-offs 
  # of clusterProfiler are not here: they are saved with each result
  se_track <- .add_enrichment_step(se_track, "ORA",
                                   params = list(data_name       = data_name,
                                                 species_input   = specie,
                                                 comparison      = comparison,
                                                 ontology_asked  = ontology_asked,
                                                 ontology        = ontology,
                                                 subontology     = if ("GO" %in% ontology) subontology,
                                                 keyType_GO      = keyType_GO,
                                                 keyType_KEGG    = keyType_KEGG,
                                                 strain          = strain,
                                                 ortholog_search = ortholog_search,
                                                 user_annotation = !is.null(TERM2GENE),
                                                 pc_options      = pc_options,
                                                 accessed        = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
  
  # The species is searched once for each annotation
  sp_shared   <- list()
  
  # Annotations found for the species. If there is none, the analysis stops 
  n_annot     <- 0
  
  for (onto in ontology){
    
    subs    <- if (onto == "GO") subontology 
    else NA_character_
    keyType <- switch(onto, GO = keyType_GO, KEGG = , MKEGG = keyType_KEGG, NULL)
    
    db_group <- if (onto == "MKEGG") "KEGG" else onto
    sp_res   <- sp_shared[[db_group]]
    
    for (subont in subs){
      
      # Getting annotation for each annotation 
      annot <- get_annotation(data, specie, onto, subont, keyType, TERM2GENE, TERM2NAME, pc_options = pc_options, orth = orth, sp_res = sp_res, strain = strain)
      
      # get_annotation() returns NULL, with a warning, if the species is not in this annotation.
      # That annotation is skipped
      if (is.null(annot)){
        break
      }
      n_annot <- n_annot + 1
      
      sp_res                <- annot$sp_res
      sp_shared[[db_group]] <- sp_res
      
      # If there are more than one comparision to analyze
      for (comp in comparison){
        
        # The table of one comparison (it does not keep the attribute se_track)
        data_comp <- data[data$Comparison == comp, ]
        
        result <- .run_ora(data_comp, se_track, annot, pvalueCutoff = PvalCutOff, pAdjustMethod = adjPvalMethod, 
                           qvalueCutoff = qvalCutOff, ...)
        
        # No enrichment: NULL, and nothing was added to the se_track
        if (is.null(result)){
          next
        }
        
        # The se_track is updated each iteration to avoid lost the previous results 
        se_track <- attr(result, "se_track", exact = TRUE)
        
        # Each result is saved without the SE (the final list carries the se_track)
        attr(result, "se_track") <- NULL
        
        results[[paste(c(onto, if (!is.na(subont)) subont, comp), collapse = "_")]] <- result
        
      }
    }
  }
  
  # If the species has no annotation in any of the databases asked, there is nothing to analyze
  if (n_annot == 0){
    stop("There is no annotation for the species '", specie, "' in any of the databases asked (", paste(ontology, collapse = ", "), ")", call. = FALSE)
  }
  
  attr(results, "se_track") <- se_track
  return(results) # List with results and se_track as attribute
}
