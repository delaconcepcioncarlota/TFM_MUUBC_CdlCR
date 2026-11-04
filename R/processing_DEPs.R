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
  if (is.null(data_type) || !data_type %in% c("NADIA", "spectronaut")) {
    stop("Data type must be indicated: 'NADIA' or 'spectronaut'")
  }
  
  #####################
  # EXTRACTING DEPs
  #####################
  
  DEPs_result <- list()
  
  # For NADIA DEPs
  if (data_type == "NADIA"  && "NADIA" %in% assayNames(loaded_data$se_track)){
    DEPs_result$data <- loaded_data$DEPs_results
    DEPs_result$se_track <- add_assays(se = loaded_data$se_track, from = "NADIA", 
                                       to = "DEPs", new_matrix = DEPs_result$data, 
                                       params = list("data_type" = data_type,
                                                     "pattern_profiler" = pattern_profiler))
    
    if (pattern_profiler == TRUE && "pattern_profiler" %in% names(loaded_data)){
      DEPs_result$se_track <- add_results(se = loaded_data$se_track, 
                                          new_result = loaded_data$pattern_profiler, 
                                          transformation = "pattern_profiler", 
                                          from = "NADIA", 
                                          params = loaded_data$parameters[loaded_data$parameters$step == "pattern_profiler", ])
    }
    else if (pattern_profiler == TRUE && !("pattern_profiler" %in% names(loaded_data))){
      stop("The loaded data has not the pattern profile carried out")
    }
  }
  
  # For Spectronaut DEPs
  else if (data_type %in% assayNames(loaded_data$se_track)){
    warning("HA ENTRADO EN EL GENERAL")
    DEPs_result$data <- assay(loaded_data$se_track, data_type)
    DEPs_result$se_track <- add_assays(se = loaded_data$se_track, from = data_type, 
                                       to = "DEPs", new_matrix = DEPs_result$data, 
                                       params = list("data_type" = data_type,
                                                     "pattern_profiler" = pattern_profiler))
  }
  
  else if(isEmpty(DEPs_result)){
    stop("Loaded data is not NADIA neither Spectronaut.")
  }
  # Returning diferentially expressed proteins
  return(DEPs_result)
  
}
