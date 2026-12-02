# get_full_analysis.R

#' The input will be a GSEA/ORA analysis or the DEPs data, also a path to save the result and include_tracking = FALSE
#' to include the se_TRack information. If DEPs data is given, comparison param is needed and could be a vector. 
#' The ORA or GSEA analysis will be carry out only for these comparisons.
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