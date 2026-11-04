# add_assays.R
#' 
#' Parameters
#' @param se se object
#' @param from matrix to work with
#' @param to matrix to create
#' @param fun function to create the new matrix
#' 
add_assays <- function(se, from, to, fun, ...){
  #If from does not exist
  if (!(from %in% assayNames(se))){
    stop("Assay '", from, "' not found in '", se, "'")
  }
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  assay(se_new, to) <- fun(assay(se, from), ...)
  
  metadata(se_new) <- add_steps(se = se_new, step = fun, from = from, ...)
  
  return(se_new)
  
}

# add_results.R
#' 
#' Parameters
#' @param se se object
#' @param new_result matrix to save as result 
#' @param tranformation function applied to obtain the result

add_results <- function(se, new_result, tranformation){
  
  se_new <- se
  se_new_metadata <- metadata(se_new)

  if (!(results %in% names(se$metadata))){
    warning("Adding results to '", se, "' metadata'")
    se_new_metadata$results <- list()
  }
  
  #If tranformation is not carried out
  if (!(tranformation %in% names(se$metadata$results))){
    stop("Result '", tranformation, "' already founded on'", se, "'")
  }
  
  se_new_metadata$result[[transformation]] <- new_result
  
  return(se_new_metadata)
  
}

# add_steps.R
#' 
#' Parameters
#' @param se se object
#' @param step matrix to save as result 
#' @param from matrix whose the transfomation was applied
#' @param params function applied to obtain the result

add_steps <- function(se, step, from, params, ...){
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If steps list does not exist
  
  if (!("steps" %in% names(se_new_metadata))){
    se_new_metadata$steps <- list
    
    
    se_new_metadata$steps[[step]] <- list(assay = from,
                                          params = list(...))
    
    return(se_new_metadata)
  }
}