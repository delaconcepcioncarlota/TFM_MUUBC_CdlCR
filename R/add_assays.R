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
  if (!("steps" %in% names(se_new_metadata))){
    se_new_metadata$steps <- list()
  }
  
  assay(se_new, to) <- fun(assay(se, from), ...)
  
  se_new_metadata$steps[[fun]] <- list(assay = from,
                                       params = list(...))
  metadata(se_new) <- se_new_metadata
  
  return(se_new)
  
}