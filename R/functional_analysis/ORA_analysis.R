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
                         pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL), ... ){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  # ontology has no default: without this check, the error is the one of a missing argument inside .check_analysis_args()
  if (missing(ontology)){
    stop("ontology was not indicated. Use one or more of GO, KEGG, MKEGG, WP and PC", call. = FALSE)
  }
  
  ontology  <- .check_analysis_args(data, data_name, comparison, ontology, subontology, specie, TERM2GENE, TERM2NAME)
  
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
  
  # The species and the ortholog are searched once for each annotation.
  sp_shared   <- list()
  orth_shared <- list()
  
  # Annotations found for the species. If there is none, the analysis stops 
  n_annot     <- 0
  
  for (onto in ontology){
    
    subs    <- if (onto == "GO") subontology 
    else NA_character_
    keyType <- switch(onto, GO = keyType_GO, KEGG = , MKEGG = keyType_KEGG, NULL)
    
    db_group <- if (onto == "MKEGG") "KEGG" else onto
    sp_res   <- sp_shared[[db_group]]
    orth     <- orth_shared[[db_group]]
    
    for (subont in subs){
      
      # Getting annotation for each annotation 
      annot <- get_annotation(data, specie, onto, subont, keyType, TERM2GENE, TERM2NAME, pc_options = pc_options, orth = orth, sp_res = sp_res)
      
      # get_annotation() returns NULL, with a warning, if the species is not in this annotation.
      # That annotation is skipped
      if (is.null(annot)){
        break
      }
      n_annot <- n_annot + 1
      
      # With an ortholog, the table of the data with the gene of the ortholog is saved once in the steps of the se_track
      se_track <- .add_ortholog_step(se_track, data, annot)
      sp_res   <- annot$sp_res
      if (!is.null(annot$ortholog)){
        orth <- list(result = annot$ortholog, pairs = annot$pairs)
      }
      sp_shared[[db_group]]   <- sp_res
      orth_shared[[db_group]] <- orth
      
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
        
        # FIX ME: the copy of the result saved in the se_track does not have it yet: put the same line
        # in .run_ora() before .save_result() (as it is in .run_gsea()). I have not seen .run_ora()
        result <- .set_result_keytype(result, annot)
        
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