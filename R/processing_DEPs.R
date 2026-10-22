################################################
#Preprocesing DEPs for functional analysis
################################################

preprocesing_DEPs <- function (loaded_data,
                               data_type = NULL,
                               pattern_profiler = FALSE
  ){
  
  # Check that data type is given and is correct
  if (is.null(data_type) || !data_type %in% c("NADIA", "Spectronaut")) {
    stop("Data type must be indicated: 'NADIA' or 'Spectronaut'")
  }
  
  # For NADIA DEPs, it will be extracted from DEPs
  if (data_type == "NADIA"){
    DEPs_result = loaded_data$DEPs_results
    if (pattern_profiler == TRUE){
      DEPs_result$PatternProfiler <- loaded_data$DEPs_results
    }
  }
  
  # For Spectronaut DEPs
  else if (data_type == "Spectronaut"){
    DEPs_result = loaded_data
  }
  
  # Returning diferentially expressed proteins
  return(DEPs_result)
  
}
