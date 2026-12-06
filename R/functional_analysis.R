# functional_analysis.R

#' The input will be a GSEA/ORA analysis or the DEPs data, also a path to save the result and include_tracking = FALSE
#' to include the se_TRack information. If DEPs data is given, comparison param is needed and could be a vector. 
#' The ORA or GSEA analysis will be carry out only for these comparisons. If DEPs_df is given, also data_type 
#' should be indicated, Nadia, spectronaut or any other.
#' 
#' If ortholog, it should be warning at the begining of the html report on orange (also in R console with warning).
#' The tissue quality control with PaGenBase: 10.1371/journal.pone.0080747n will be included at the beginig taking DEPs in count.
#' The ORA or GSEA analysis will show STRING GO plots, Dotplot2 of clusterProfiler and KEGG coloured pathways.
#' 
#' The significant proteins which are not associated to any enriched term are going to be analyzed individually
#' The PPIs will be searched and if they are involved in some enriched term, this term will be shown with the cnetplot clusterProfiler function
#' Also, HPP information will be given
#' Finally, if include_traking is TRUE, the track parameters will be displayed.
#' 
#' Review: Publication-ready and specialized views (34) and Reproducibility record (35)
#' 
#' Add a button to download pics from the HTML
#' 
functional_analysis <- function(DEPs_df = NULL, enrichment = "ORA", ORA_results = NULL, 
                                GSEA_result = NULL, export_dir = getwd(), 
                                include_tracking = FALSE, comparison = "ALL", 
                                specie = NULL, #data_type = NULL, 
                                # This params are defined as default
                                #logFC = 1, adj.Pval = 0.05,
                                ontology = NULL, subontology = NULL){
  
  show_ora <- FALSE
  show_gsea<- FALSE
  
  #########
  # CHECKS
  #########
  
  if (DEPs_df == NULL){
  
    if (ORA_analysis == NULL && GSEA_analysis == NULL){
      stop("Some data should given to make the functional analysis :)")
    }
    else if (ORA_analysis != NULL && GSEA_analysis != NULL){
      stop("Unti the moment, just one analysis can be carry out at the same time.")
    }
    else if(ORA_analysis != NULL){
      enrichment_data <- ORA_analysis
      enrichment <- NULL
      show_ora <- TRUE
      se_track <- attr(ORA_analysis, "se_track")
      DEPs_df <- assay(se_track, "DEPs")
    }
    else if(GSEA_analysis != NULL){
      enrichment_data <- GSEA_analysis
      enrichment <- NULL
      show_GSEA <- TRUE
      se_track <- attr(GSEA_analysis, "se_track")
      DEPs_df <- assay(se_track, "DEPs")
    }
  }
  
  if (!(toupper(enrichment) %in% c("ORA", "GSEA")) || enrichment != NULL){
    stop("Enrichment should be indicated (ORA or GSEA)")
  }
  
  if (comparison == "ALL"){
    comparison <- DEPs_df$Comparison
    comparison <- unique(comparison)
  }
  
  ###################
  # TISSUE SPECIFITY
  ###################
  
  de <- DEPs_df$Gene.Names[DEPs_df$Change %in% c("Up", "Down")]  
  edo <- enrichDO(de)
  
  mutate(edo, qscore = -log(p.adjust, base=10)) |> 
    barplot(x="qscore")
  
  ###############
  # ORA ANALYSIS
  ###############
  
  if (enrichment == "ORA"){
    enrichment_data <- ORA_analysis(data = DEPS_df,
                                    comparison = comparison,
                                    specie = specie, ... )
    show_ora = TRUE
  }
  
  ################
  # GSEA ANALYSIS
  ################
  
  if (enrichment == "GSEA"){
    enrichment_data <- GSEA_analysis(data = DEPS_df,
                                    comparison = comparison,
                                    specie = specie, ... )
    show_gsea <- TRUE
  }
  
  ################
  # GETTING PLOTS
  ################
  
  # Plotting function
  
  all_plots <- plot_all_enrichment(enrichment_data, logFC = 0.05)
  
  ################
  # SEARCHING PPIs
  ################
  
  DEPs <- assays(ORA_analysis, "DEPs")
  
  # FIX ME : manage comparisons
  
  rel_sign_prots <- relevance_significant_proteins(DEPs_data = DEPs,
                                                   analyzed_data = enrichment_data,
                                                   copmarison = comparison)
  
  PPIs <- protein_interactors(relevance_proteins = rel_sign_prots, 
                              specie = species)
  
  ###################
  # REPORTING RESULT
  ###################
  
  message("The result will be called functional_analysis.html")
  output_path <- paste(export_dir, "/functional_analysis.html")
  
  se <- attr(PPIs_result, "se_track")
  
  rmarkdown::render(tmp_template,
                    output_file = output_path,
                    params = list(se = se,
                                  show_ora = show_ora,
                                  show_gsea = show_gsea,
                                  tracking = include_tracking),
                    envir = new.env() # New enviroment to run the Rmd R chunks
                    )
}