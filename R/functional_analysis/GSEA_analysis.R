#' GSEA_analysis.R


#' @param DEPs_list Diferentially expressed proteins
#' @param TERM2GENE Dataset of genes associated to specific terms (KEGG, GO...) 
#' @param TERM2NAME Dataset of genes associated t 
#' @param comparison comparison on whch the GSEA will be carry out 
#' @param ranked Specify if DEPs_results is already ranked or not. TRUE as default
#' @param ranking_method Column values used to rank the data if ranked is false



# GSEA_analysis <- clusterProfiler::GSEA()
#' @export
GSEA_analysis <- function (DEPs_list,
                           TERM2GENE = NULL,
                           TERM2NAME = NULL, 
                           comparison = NULL,
                           ranked = TRUE,
                           ranking_method = "logFC"){
  
  if(ranked!=TRUE){
    
    if (!(ranking_method %in% c("logFC", "P.Value", "adj.P.Val", "signed_Pval"))){
      stop(ranking_method, "not in logFC, P.Value, adj.P.Val, signed_Pval")
    }
    
    tmp_ranking <- get_gene_ranking(DEPs_list, comparison = comparison, ranking_method = ranking_method)
    DEPs_list <- tmp_ranking$raking
  }
  analysis <-clusterProfiler::GSEA(
    geneList = DEPs_list$Gene.Name,
    TERM2GENE = TERM2GENE,
    TERM2NAME = TERM2NAME,
    
  )
  analysis
}

