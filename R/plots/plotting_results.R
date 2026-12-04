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

plot_all_enrichment <- function(res, logFC, n_terms = 5 , n_sets = 5, 
                                dir = NULL, plots = FALSE){
  #########
  # CHECKS
  #########
  
  is_ora  <- methods::is(res, "enrichResult")
  is_gsea <- methods::is(res, "gseaResult")
  
  if (!is_ora && !is_gsea){
    stop("'res' must be an 'enrichResult' or a 'gseaResult' object, but it is: ",
         paste(class(res), collapse = ", "))
  }
  
  if (nrow(as.data.frame(res)) == 0){
    stop("'res' has no enriched terms: nothing to plot")
  }
  
  if (!is.null(fold_change) && is.null(names(fold_change))){
    stop("'fold_change' must be a named vector")
  }
  
  if (!is.null(save_dir) && !dir.exists(save_dir)){
    dir.create(save_dir, recursive = TRUE)
  }
  
  ###############
  # MANAGE PLOTS
  ###############
  
  plots <- list()
  
  #Runs the expression, keeps the plot if it works and warns if it fails
  add_plot <- function(name, expr){
    p <- tryCatch(expr, error = function(e){
      warning("Plot '", name, "' could not be generated: ", conditionMessage(e),
              call. = FALSE)
      NULL
    })
    if (!is.null(p)) plots[[name]] <<- p
  }
  
  #################
  # NEEDED OBJECTS
  #################
  
  #Number of categories actually available
  n_terms <- nrow(as.data.frame(res))
  n_cat   <- min(show_category, n_terms)
  n_sets  <- min(n_sets, n_terms)
  
  #Similarity matrix needed by emapplot, treeplot and ssplot
  res_sim <- tryCatch(enrichplot::pairwise_termsim(res), error = function(e){
    warning("pairwise_termsim() failed: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  
  ############
  # ALL plots
  ############
  
  add_plot("dotplot", enrichplot::dotplot(res, showCategory = n_cat))
  add_plot("manhattanplot", enrichplot::manhattanplot(res, showCategory = n_cat))
  add_plot("upsetplot", enrichplot::upsetplot(res, n = n_cat))
  
  if (is_ora && !is.null(fold_change)){
    add_plot("cnetplot", enrichplot::cnetplot(res, showCategory = n_cat,
                                              foldChange = fold_change))
  } else {
    add_plot("cnetplot", enrichplot::cnetplot(res, showCategory = n_cat))
  }
  
  if (!is.null(res_sim)){
    add_plot("emapplot", enrichplot::emapplot(res_sim, showCategory = n_cat))
    add_plot("treeplot", enrichplot::treeplot(res_sim, showCategory = n_cat))
  }
  
  # ORA plots
  
  if (is_ora){
    
    add_plot("barplot", graphics::barplot(res, showCategory = n_cat))
    add_plot("volplot", enrichplot::volplot(res))
    
    if (is.null(fold_change)){
      add_plot("heatplot", enrichplot::heatplot(res, showCategory = n_cat))
    } else {
      add_plot("heatplot", enrichplot::heatplot(res, showCategory = n_cat,
                                                foldChange = fold_change))
    }
    
    if (!is.null(res_sim)){
      add_plot("ssplot", enrichplot::ssplot(res_sim))
    }
    
    #goplot only makes sense for GO results
    if (isTRUE(res@ontology %in% c("BP", "MF", "CC"))){
      add_plot("goplot", enrichplot::goplot(res))
    }
  }
  
  # GSEA plots
  
  if (is_gsea){
    
    add_plot("ridgeplot", enrichplot::ridgeplot(res, showCategory = n_cat))
    add_plot("gseaplot_top", enrichplot::gseaplot(res, geneSetID = 1,
                                                  title = res$Description[1]))
    add_plot("gseaplot2_top", enrichplot::gseaplot2(res, geneSetID = 1,
                                                    title = res$Description[1]))
    add_plot("gseaplot2_multi", enrichplot::gseaplot2(res, geneSetID = seq_len(n_sets),
                                                      pvalue_table = TRUE))
    
    #One gsearank per gene set
    for (i in seq_len(n_sets)){
      add_plot(paste0("gsearank_", i),
               enrichplot::gsearank(res, i, title = res$Description[i]))
    }
    
    #Top NES positive and negative sets for hplot
    df  <- as.data.frame(res)
    pos <- head(df$ID[order(-df$NES)][df$NES[order(-df$NES)] > 0], 10)
    neg <- head(df$ID[order(df$NES)][df$NES[order(df$NES)] < 0], 10)
    add_plot("hplot", enrichplot::hplot(res, geneSetID = c(pos, neg)))
    
    # FIX ME: barplot/heatplot/ssplot are not documented for gseaResult, so they
    # are tried here without guarantees (a failure only gives a warning)
    add_plot("barplot", graphics::barplot(res, showCategory = n_cat))
    if (!is.null(res_sim)){
      add_plot("ssplot", enrichplot::ssplot(res_sim))
    }
  }
  
  #############
  # RETURN
  #############
  
  if (!is.null(save_dir)){
    for (nm in names(plots)){
      tryCatch(
        ggplot2::ggsave(file.path(save_dir, paste0(nm, ".png")), plots[[nm]],
                        width = 10, height = 8, dpi = 300),
        error = function(e) warning("Plot '", nm, "' could not be saved: ",
                                    conditionMessage(e), call. = FALSE)
      )
    }
  }
  
  message(length(plots), " plots generated: ", paste(names(plots), collapse = ", "))
  
  return(plots)
}