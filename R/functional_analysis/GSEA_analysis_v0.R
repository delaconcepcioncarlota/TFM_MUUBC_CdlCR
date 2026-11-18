# GSEA_analysis.R

#' @param DEPs_list Diferentially expressed proteins. If ranked = TRUE, it is the ranking itself: a named numeric vector sorted in decreasing order
#' @param TERM2GENE Dataset of genes associated to specific terms (KEGG, GO...) 
#' @param TERM2NAME Dataset of names associated to the terms. NULL as default
#' @param comparison comparison on whch the GSEA will be carry out 
#' @param by Identifier used to match the ranking with TERM2GENE: "gene" (kegg_id), "symbol" or "protein"
#' @param ranked Specify if DEPs_results is already ranked or not. TRUE as default
#' @param ranking_method Column values used to rank the data if ranked is false

# GSEA_analysis <- clusterProfiler::GSEA()
#' @export
GSEA_analysis <- function (data_list,
                           TERM2GENE = NULL,
                           TERM2NAME = NULL, 
                           comparison = NULL,
                           by = c("gene", "symbol", "protein"),
                           ranked = TRUE,
                           ranking_method = "logFC"){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #Checking TERM2GENE and TERM2NAME are given
  by = match.arg(by)
  if (is.null(TERM2GENE)){stop("TERM2GENE is needed")}
  if (is.null(TERM2NAME)){TERM2NAME <- NA}
  
  # Checking that data_list has the data and the SE object
  if (!is.list(data_list) || !all(c("data", "se_track") %in% names(data_list))){
    stop(deparse(substitute(data_list)), "must be a list with the elements data and se_track")
  }
  if (!inherits(data_list$se_track, "SummarizedExperiment")){
    stop(deparse(substitute(data_list)), "$se_track must be a SummarizedExperiment object")
  }
  
  ####################
  # GETTING COMPARISON
  ####################
  
  DEPs_data <- data_list$data
  
  # If the data is already ranked, the first comparison is used by default
  if (is.null(comparison) && ranked == TRUE){
    comparison <- DEPs_data[[1]]$ranking_info$comparison
    }
  
  # Checking that the GSEA of this comparison is not already saved in the SE object
  if (!is.null(comparison) && paste0("GSEA_", comparison) %in% names(metadata(data_list$se_track)$results)){
    stop("The GSEA of ", comparison, " is already saved in", deparse(substitute(data_list)), "$se_track")
  }
  
  ###########
  # RANKING
  ###########
  
  
  if(ranked!=TRUE){
    
    if (!(ranking_method %in% c("logFC", "P.Value", "adj.P.Val", "signed_Pval"))){
      stop(ranking_method, " not in logFC, P.Value, adj.P.Val, signed_Pval")
    }
    if (is.null(comparison) || length(comparison) != 1){
      stop("Give one comparison on which the GSEA will be carry out")}
    
    gene_col <- if (by == "protein") "Protein.IDs" else "Gene.Names"
    
    # Ranking the data (the ranking is also saved in the SE object)
    tmp_ranking <- get_gene_ranking(data_list, comparison = comparison, ranking_method = ranking_method, gene_col = gene_col)
    ranking <- tmp_ranking$data[[comparison]]$ranking
    se_new <- tmp_ranking$se_track
  }
  else {
    if (is.null(DEPs_data[[comparison]])){
      stop(comparison, " is not in", deparse(substitute(data_list)))}
    
    # Getting the ranking, the ranking method used and the SE object
    ranking <- DEPs_data[[comparison]]$ranking
    ranking_method <- DEPs_data[[comparison]]$ranking_info$ranking_method
    se_new <- data_list$se_track
  }  

  ###########################
  # COMPARING PROTEIN OR GENE
  ###########################
  
  #For TERM2GENE and DEPs
  if (by =="gene"){
    t2g = data.frame(term = TERM2GENE$term,
                     gene = TERM2GENE$kegg_id)
    if (length(intersect(TERM2GENE$kegg_id, names(ranking))) == 0){
      stop("The ranking given has not kegg identificators")}
  }
  
  else if (!(by %in% names(TERM2GENE))){
    stop(by, " is not in TERM2GENE object. ", paste(names(TERM2GENE), collapse = ", "), " are available")}
  else if (by == "symbol"){
    t2g = data.frame(term = TERM2GENE$term,
                     gene = TERM2GENE$symbol)
    if (length(intersect(TERM2GENE$symbol, names(ranking))) == 0){
      stop("The ranking given has not symbols as identificators")}
  }
  else if (by == "protein"){
    t2g = data.frame(term = TERM2GENE$term,
                     gene = TERM2GENE$protein)
    if (length(intersect(TERM2GENE$protein, names(ranking))) == 0){
      stop("No one protein match between TERM2GENE and proteins given")}
  }
  
  t2g <- unique(t2g[!is.na(t2g$gene), ])
  
  analysis <-clusterProfiler::GSEA(
    geneList = ranking,
    TERM2GENE = t2g,
    TERM2NAME = TERM2NAME
  )
  
  #####################
  # SAVING IN SE OBJECT
  #####################
  
  # Adding GSEA result to SE object metadata (the step is recorded with the same name)
  se_new <- add_results(se = se_new,
                        new_result = analysis,
                        transformation = paste0("GSEA_", comparison),
                        from = "gene_ranking",
                        params = list(comparison = comparison,
                                      by = by,
                                      ranked = ranked,
                                      ranking_method = ranking_method,
                                      n_genes_ranked = length(ranking),
                                      n_terms = length(unique(t2g$term))))
  
  # Returning GSEA result and SE object
  list(data = analysis, 
       se_track = se_new)
}