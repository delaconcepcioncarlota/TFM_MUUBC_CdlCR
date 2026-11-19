#' plotting_results.R
#' 
#' plotting all clusterProfiler enrichplot plots
#' 
#' @param res object from GSEA or ORA analysis
#' @param logFC named numeric vector use to colour genes
#' @param n_terms number of terms to show in each plot
#' @param n_sets number of gene sets for gsea
#' @param dir directory to save the plots as png (NULL as default, not saved)
#' @param plots to select some plots (FALSE as default)
#' 
#' @export

plot_all_enrichment <- function(res, logFC, n_terms, n_sets, 
                                dir = NULL, plots = FALSE){
  #########
  # CHECKS
  #########
  
  ###############
  # MANAGE RES¿?
  ###############
  
  ############
  # ALL plots
  ############
  
  
  
  #############
  # SOME PLOTS 
  #############
  
  if (plots){ # FALSE as default
    if (plot_name){
      plot_name <- plot_function(res)
    }
  }
}