################################################
#Processing DEPs for functional analysis
################################################

#' @param loaded_data Differentially expressed proteins to be loaded in order to make a functional analysis
#' @param data_type Where the protein quantification data was obtained (pe. "NADIA" or "Spectronaut")
#' @param pattern_profiler If pattern profiler is already done (FALSE as default)
#' 
#' @export
processing_DEPs <- function (loaded_data,
                            data_type = NULL,
                            pattern_profiler = FALSE
  ){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  # Check that data type is given and is correct
  if (is.null(data_type) || !data_type %in% c("NADIA", "Spectronaut")) {
    stop("Data type must be indicated: 'NADIA' or 'Spectronaut'")
  }
  
  #####################
  # EXTRACTING DEPs
  #####################
  
  # For NADIA DEPs, it will be extracted from DEPs
  if (data_type == "NADIA"){
    DEPs_result = loaded_data$DEPs_results
    if (pattern_profiler == TRUE && pattern_profiler %in% names(loaded_data)){
      DEPs_result$PatternProfiler <- loaded_data$pattern_profiler
    }
    else if (pattern_profiler == TRUE && !(pattern_profiler %in% names(loaded_data))){
      stop("The loaded data has not the pattern profile carried out")
    }
  }
  
  # For Spectronaut DEPs
  else if (data_type == "Spectronaut"){
    DEPs_result = loaded_data
  }
  
  # Returning diferentially expressed proteins
  return(DEPs_result)
  
}
