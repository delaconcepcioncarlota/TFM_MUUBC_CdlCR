# GSEA_analysis.R

#' Gene set enrichment analysis (GSEA)
#'
#' Runs GSEA on the ranking of the proteins of one or several comparisons, for one or several annotations.
#' The annotation is obtained once for each ontology (and subontology) and shared by all the comparisons.
#'
#' @param data Table with the differential results of all the proteins, as returned by `processing_DEPs()`,
#'   with the SummarizedExperiment object in its attribute `se_track`. It must have all the identified proteins, 
#'   regardless of their significance and fold change, because GSEA needs the ranking of all of them.
#' @param comparison Comparison(s) on which the GSEA will be carried out
#' @param ontology One or more of "GO", "KEGG", "MKEGG", "WP" and "PC"
#' @param subontology Subontologies of GO: "BP", "MF" and/or "CC"
#' @param specie Species of the data
#' @param keyType_GO Identifier used to match the ranking with the GO annotation: "ENTREZID" (default), "SYMBOL" or "UNIPROT"
#' @param keyType_KEGG Identifier used to match the ranking with KEGG and MKEGG: "uniprot" (default).
#' @param PvalCutOff Cut-off of the adjusted p-value (`pvalueCutoff` of `clusterProfiler::GSEA`)
#' @param adjPvalMethod Method to adjust the p-values (`pAdjustMethod` of `clusterProfiler::GSEA`)
#' @param ranking_method Column used to rank the proteins: "logFC" (default), "P.Value", "adj.P.Val" or "signed_Pval".
#'   The ranking only depends on it. 
#' @param repeated_genes What is done with the identifiers that appear several times (in the ranking and when the
#'   proteins are translated to the identifiers of the annotation): 
#'   * "drop" (default): all their entries are excluded.
#'   * "MAX": the highest score is kept.
#'   * "MIN": the lowest score is kept.
#' @param TERM2GENE Dataset of genes associated to terms. NULL as default, it is obtained from the annotation.
#'   It can only be given with one ontology (and one subontology)
#' @param TERM2NAME Dataset of names associated to the terms. NULL as default
#' @param pc_options only for `"PC"`, a list with:
#'  * `save_pc_version` (download the latest version of Pathway Commons and save it in
#'   `file_path`)
#'  * `fixed_pc_version` (use the version saved in `file_path`) 
#'  * `file_path` (path of the .rds file WITHOUT the extension).
#'   By default the latest version is downloaded.
#' @param ... Other parameters passed to `clusterProfiler::GSEA` (minGSSize, maxGSSize, eps, by, seed...)
#'
#' @return A list with one result of `clusterProfiler::GSEA` for each ontology (and subontology) and comparison, named
#'   `<ontology>_<subontology>_<comparison>`. The attribute `se_track` has the SummarizedExperiment object with all
#'   the results (named `GSEA_<annotation>_<subontology>_<comparison>`), their steps and the rankings
#'   (`geneRank_<comparison>`).
#'
#' @export
GSEA_analysis <- function(data, comparison, ontology, subontology = c("BP", "MF", "CC"), 
                          specie, keyType_GO = "ENTREZID", keyType_KEGG = "uniprot",
                          PvalCutOff, adjPvalMethod, 
                          ranking_method = "logFC", repeated_genes = "drop",
                          TERM2GENE = NULL, TERM2NAME = NULL, 
                          pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL), ...){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  
  # Checks common to ORA and GSEA: It returns the ontologies (PC detected if Species is not Homo sapiens)
  ontology <- .check_analysis_args(data, data_name, comparison, ontology, subontology, specie, TERM2GENE, TERM2NAME)
  
  # PvalCutOff should be positive
  if (PvalCutOff < 0){
    stop("CutOff should be positive", call. = FALSE)
  }
  
  # The ranking method and the repeated identifiers
  if (!(ranking_method %in% c("logFC", "P.Value", "adj.P.Val", "signed_Pval"))){
    stop(ranking_method, " not in logFC, P.Value, adj.P.Val, signed_Pval", call. = FALSE)
  }
  if (!(tolower(repeated_genes[1]) %in% c("drop", "max", "min"))){
    stop("repeated_genes should be drop, MAX or MIN", call. = FALSE)
  }
  repeated_genes <- if (tolower(repeated_genes[1]) == "drop") "drop" else toupper(repeated_genes[1])
  
  # adjPvalMethod is controled by clusterProfiler::GSEA, so, does not be checked here
  
  # The other params will not be checked because they will pass to GSEA function and it manages it
  
  # The SE object is read now and kept in a variable, because filtering the table removes its attributes
  se_track <- .get_se(data, data_name)
  
  ##########
  # RANKING
  ##########
  
  # It returns the rankings (one per comparison) with the se_track in its attribute, where each
  # ranking is saved as the result geneRank_<comparison>
  from     <- if ("DEPs" %in% SummarizedExperiment::assayNames(se_track)) "DEPs" else SummarizedExperiment::assayNames(se_track)[1]
  rankings <- get_gene_ranking(data, ranking_method = ranking_method, comparison = comparison, 
                               repeated_genes = repeated_genes, from = from)
  
  # The ranking is computed once, the se_track of this step is the one that carries on
  se_track <- attr(rankings, "se_track", exact = TRUE)
  attr(rankings, "se_track") <- NULL
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  results <- list()
  
  for (onto in ontology){
    
    subs    <- if (onto == "GO") subontology 
    else NA_character_
    keyType <- switch(onto, GO = keyType_GO, KEGG = , MKEGG = keyType_KEGG, NULL)
    
    for (subont in subs){
      
      # The annotation does not depend on the comparison, it is obtained once (need_gson: GSEA works with the GSON object)
      annot <- get_annotation(data, specie, onto, subont, keyType, TERM2GENE, TERM2NAME, need_gson = TRUE, pc_options = pc_options)
      
      # If there are more than one comparison to analyze
      for (comp in comparison){
        
        result <- .run_gsea(rankings[[comp]], se_track, annot, comp, pvalueCutoff = PvalCutOff, 
                            pAdjustMethod = adjPvalMethod, repeated_genes = repeated_genes, ...)
        
        # No GSEA result: NULL, and nothing was added to the se_track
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
  
  # The list of results, with the se_track (rankings and results) in its attribute
  attr(results, "se_track") <- se_track
  return(results)
}


#' GSEA of one comparison with any annotation
#'
#' The ranking of the proteins is translated to the identifiers of the annotation with `annot$id_map`, 
#' so it does not depend on whether the annotation uses symbols, UniProt accessions or Entrez IDs, nor on
#' whether an ortholog was used. `id_map` already has the identifiers of the ortholog. Then `clusterProfiler::GSEA` is
#' run and the result is saved in the se_track.
#'
#' @param ranking_comp Element of the output of `get_gene_ranking()` for this comparison (`ranking_protein` is used).
#' @param se_track SummarizedExperiment object where the result is saved.
#' @param annot Annotation, as returned by `get_annotation()`.
#' @param comp Name of the comparison.
#' @param pvalueCutoff,pAdjustMethod Arguments of `clusterProfiler::GSEA`.
#' @param repeated_genes `"drop"`, `"MAX"` or `"MIN"`. What is done with an identifier of the annotation that comes from
#'   several proteins.
#' @param ... Other arguments of `clusterProfiler::GSEA`.
#'
#' @return The result of `GSEA` with the attribute `se_track` (updated SE object).`NULL` (with a warning) if
#'   there is no result.
#' @keywords internal
#' @noRd
.run_gsea <- function(ranking_comp, se_track, annot, comp, pvalueCutoff, pAdjustMethod, repeated_genes = "drop", ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.list(ranking_comp), is.list(annot), is.data.frame(annot$id_map), 
            annot$onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"),
            is.character(comp), length(comp) == 1)
  
  ranking <- ranking_comp$ranking_protein
  if (is.null(ranking)){
    stop("The ranking of ", comp, " has not protein identifiers. ",
         "Check that the data have the column Protein.IDs and run get_gene_ranking again", call. = FALSE)
  }
  # FIX ME checking all
  ###############################
  # IDENTIFIERS OF THE ANNOTATION
  ###############################
  
  # A protein can have several identifiers (several Entrez IDs) and several proteins can share one: the repeated 
  # ones are solved as in get_gene_ranking (repeated_genes: "drop", "MAX" or "MIN")
  ids_by_protein <- split(annot$id_map$id, annot$id_map$Protein.IDs)
  parts          <- unname(ids_by_protein[names(ranking)])
  parts[vapply(parts, is.null, logical(1))] <- list(character(0))
  
  # The same identifier twice for ONE protein is not a repeated identifier (with "drop" it would be excluded wrongly)
  parts          <- lapply(parts, unique)
  
  # The proteins without an identifier in this annotation are not in the ranking
  n_without_id <- sum(lengths(parts) == 0)
  
  ranked  <- .rank_ids(unname(ranking), parts, repeated_genes)
  ranking <- ranked$ranking
  
  # FIX ME: con ortologos el ranking se traduce con annot$id_map (que ya tiene los identificadores del ortologo), no hace falta
  # orth_df. Sin probar con una especie sin anotacion.
  annotated_genes <- if (!is.null(annot$gson)) annot$gson@gsid2gene$gene else annot$TERM2GENE[[2]]
  
  if (length(intersect(names(ranking), annotated_genes)) == 0){
    stop("No identifier of the ranking matches the annotation (", annot$id_type, ")", call. = FALSE)
  }
  
  ######
  # GSEA
  ######
  
  if (!is.null(annot$gson)){
    res <- clusterProfiler::GSEA(geneList = ranking, gson = annot$gson,
                                 pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod, ...)
  } else {
    res <- clusterProfiler::GSEA(geneList = ranking, 
                                 TERM2GENE = annot$TERM2GENE, 
                                 TERM2NAME = if (is.null(annot$TERM2NAME)) NA else annot$TERM2NAME,
                                 pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod, ...)
  }
  
  #####################
  # SAVING IN SE OBJECT
  #####################
  
  # The same function as ORA: the name of the result (.res_names), the ortholog and the version of Pathway Commons
  # FIX ME: from es el ranking de ESTA comparacion (geneRank_<comparacion>), que es un resultado, no un assay
  # (add_steps solo guarda el nombre). En params queda la informacion del ranking.
  return(.save_result(se_track, res, annot, comp, annot$onto, 
                      specification = if (annot$onto == "GO") annot$subont,
                      method = "GSEA",
                      extra_params = list(ranking_method = ranking_comp$ranking_info$ranking_method,
                                          repeated_genes = repeated_genes,
                                          identifier = annot$id_type,
                                          n_ranked = length(ranking),
                                          n_proteins_without_id = n_without_id,
                                          n_dropped_repeated = ranked$n_dropped,
                                          pvalueCutoff = pvalueCutoff,
                                          pAdjustMethod = pAdjustMethod),
                      from = paste0("geneRank_", comp)))
}
