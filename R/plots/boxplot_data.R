# boxplot_data.R

#' Parameters
#' @param deps_data Differentially expressed proteins associated to pathways
#' @param abundance_data Normalized abundances data (check that the values of logFC are from this data with t-test, check the logFC not the pval. 
#' If it does not concuerda, poner un warning de que quizá no son los datos normalizados e imputados)
#' @param comparison comparison to be 
#' @param genes To select gene names
#' @param genes_no If genes is ALL, the number of genesindicated with higher logFC and significance will be displayed
#' @param genes_logFC logFC to filter if genes_no != NULL
#' @param genes_adjpval pval adjusted to select the number of genes (lower p-val) if genes_no != NULL
#' @param pathways To select pathways, ALL as default
#' @param pathways_no If pathways is all and pathways_no!=NULL, se seleccionan el numero de pathways en funcion del NES  del p.val
#' @param pathways_NES Can be choosen positives or negatives (nothing is all)
#' @param pathways_adjpval pval adjuested to filter the pathways when pathways = ALL and pathways_no!=NULL

#' @export
boxplot_data <- function(deps_data,
                         abundance_data,
                         comparison = "ALL",
                         genes = "ALL",
                         genes_no = NULL,
                         genes_logFC = 1
                         pathways = "ALL",
                         pathways_no = NULL
                         pathways_NES = c("ALL", P,N),
                         pathways_pval
                         )