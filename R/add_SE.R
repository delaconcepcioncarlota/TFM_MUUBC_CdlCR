# add_assays.R
#' 
#' Parameters
#' @param se se object
#' @param from matrix to work with
#' @param to matrix to create
#' @param fun function to create the new matrix
#' 
add_assays <- function(se, from, to, new_matrix, params){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If from does not exist
  if (!(from %in% assayNames(se))){
    stop("Assay '", from, "' not found in '", deparse(substitute(spectronaut_DEPs)), "'")
  }
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  assay(se_new, to) <- new_matrix
  
  metadata(se_new) <- add_steps(se = se_new, step = to, from = from, params = params)
  
  return(se_new)
  
}

# add_results.R
#' 
#' Parameters
#' @param se se object
#' @param new_result matrix to save as result 
#' @param tranformation function applied to obtain the result

add_results <- function(se, new_result, transformation, from, params){
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If results does not exist yet
  if (!("results" %in% names(se$metadata))){
    warning("Adding results to '", deparse(substitute(spectronaut_DEPs)), "' metadata'")
    se_new_metadata$results <- list()
  }
  
  #If transformation is already carried out
  if (!(transformation %in% names(se$metadata$results))){
    stop("The '", transformation, "' is already carried out. It will be overwritten")
  }
  
  #If step is already carried out
  if (!(transformation %in% names(se$metadata$steps))){
    warning("The '", transformation, "' already ")
  }
  #If step is not carried out
  else {
    se_new_metadata <- add_steps(se, transformation, from, params)
  }
  
  se_new_metadata$result[[transformation]] <- new_result
  
  return(se_new_metadata)
  
}

# add_steps.R
#' 
#' Parameters
#' @param se se object
#' @param step matrix to save as result 
#' @param from matrix on which the transformation was applied
#' @param params params used to when function was applied

add_steps <- function(se, step, from, params){
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If steps list does not exist
  
  if (!("steps" %in% names(se_new_metadata))){
    se_new_metadata$steps <- list()
    
    
    se_new_metadata$steps[[step]] <- list(assay = from,
                                          params = params)
  }
  
  return(se_new_metadata)
}