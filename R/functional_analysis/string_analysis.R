# string_analysis.R
#' 
#' Parameters
#' @param data matrix with data of ORA or GSEA analysis as result
#' @param data_type ORA or GSEA
#' @param functional_analysis
#' 
#' @export
string_analysis <- function(data,
                            data_type = "ORA",
                            functional_analysis = ALL){
  
  # CHECK data_type in metadata(data$se_track)$results
  if (!(data_type %in% metadata(data$se_track)$results)){
    stop(data_type, "analysis not in", data)
  }
}