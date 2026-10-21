################################################
#Preprocesing DEPs for functional analysiss
################################################

preprocesing_DEPs <- function (loaded_data,
                               data_type = NULL,
                               pattern_profiler = FALSE)
                               
                               
){
  # Check that data type is given
  if (data_type == NULL || data_type != c("NADIA", "Spectronaut")){
    stop("Data type must be indicated")
  }
  
  # For NADIA DEPs, it will be extracted from DEPs
  if (data_type == "NADIA"){
    DEPs_result = loaded_data$DEPs
  }
  # For Spectronaut DEPs
  if else (data_type == "Spectronaut"){
    DEPs_result = loaded_data
  }

  
  
}