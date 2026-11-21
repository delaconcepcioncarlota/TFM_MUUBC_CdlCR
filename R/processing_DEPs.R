# processing_DEPs.R

#' @param loaded_data Differentially expressed proteins to be loaded in order to make a functional analysis
#' @param data_type Where the protein quantification data was obtained (pe. "NADIA" or "Spectronaut")
#' @param pattern_profiler If pattern profiler is already done (FALSE as default)
#' @param multi_gene What to do with the rows of ONE protein with several genes: `"drop"` (default) removes them, `"similar_name"` 
#'   keeps them only if all the gene names are similar, `"first"` keeps the first gene and `"split"` keeps all of them. The protein
#'   groups (several accessions) and the rows without gene name are always removed (see `.manage_identification()`).
#' 
#' @return A data.frame with the differentially expressed proteins. The SummarizedExperiment is in its attribute `se_track`, with the
#'   new assay `DEPs` and the report of the removed rows in `metadata(se_track)$identification`.
#' 
#' @export
processing_DEPs <- function (loaded_data,
                             data_type = NULL,
                             pattern_profiler = FALSE,
                             multi_gene = c("drop", "similar_name", "first", "split")
){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  # Check that data type is given and is correct
  if (is.null(data_type) || !data_type %in% c("NADIA", "spectronaut")) {
    stop("Data type must be indicated: 'NADIA' or 'spectronaut'")
  }
  
  multi_gene <- match.arg(multi_gene)

  if (!is.data.frame(loaded_data)){
    stop("loaded_data must be the table given by a loading function, with the SummarizedExperiment in its attribute se_track")
  }
  se_track <- .get_se(loaded_data, "loaded_data")
  
  #####################
  # EXTRACTING DEPs
  #####################
  
  # For any loading method DEPs
  if (data_type %in% assayNames(se_track)){
    
    DEPs_data <- assay(se_track, data_type)
    
    se_track <- add_assays(se = se_track, from = data_type, 
                           to = "DEPs", new_matrix = DEPs_data, 
                           params = list("data_type" = data_type,
                                         "pattern_profiler" = pattern_profiler))
    
    if (pattern_profiler == TRUE){
      # FIX ME: Check on monday
      raw <- S4Vectors::metadata(se_track)$raw_data
      
      if (is.null(raw$pattern_profiler)){
        stop("The loaded data has not the pattern profile carried out")
      }
      
      se_track <- add_results(se = se_track, 
                              new_result = raw$pattern_profiler, 
                              transformation = "pattern_profiler", 
                              from = "NADIA", 
                              params = if (is.null(raw$parameters)) NULL 
                              else raw$parameters[raw$parameters$step == "pattern_profiler", ])
    }
  }
  
  else {
    stop("Loaded data is neither NADIA nor Spectronaut.")
  }
  
  #####################
  # IDENTIFICATION
  #####################
  
  # Protein groups without gene are removed (also other rows which doesnt pass the manage_identification requirements)
  DEPs_result <- .manage_identification(.set_se(DEPs_data, se_track), multi_gene = multi_gene)
  
  # Returning diferentially expressed proteins (the table, with the SE object in its attribute se_track)
  return(DEPs_result)
  
}
