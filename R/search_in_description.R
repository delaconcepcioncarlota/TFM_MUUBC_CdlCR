#' search_in_description.R
#' 
#' For search, before made any analysis, if some functions or proteins are present on the data
#' 
#' @param data data to make de search. List with a `data` data.frame that contains 
#'   the `ProteinDescriptions` column
#' @param query word or words to search
#' @param joined if the words should be in the same protein description or not (FALSE as default).
#'   FALSE: rows matching at least one word. TRUE: rows matching all the words
#' @param ignore_case if the search should ignore upper/lower case (TRUE as default)
#' 
#' @return data.frame with the complete rows whose description matches the query
#' 
#' @export
search_in_description <- function(data, query, joined = FALSE, ignore_case = TRUE){
  
  ##################
  # CHECKING INPUTS
  ##################
  
  #If data does not have the expected structure
  if (!is.list(data) || !("data" %in% names(data))){
    stop("'data' must be a list with a 'data' element")
  }
  
  #If the description column does not exist
  if (!("ProteinDescriptions" %in% colnames(data$data))){
    stop("Column 'ProteinDescriptions' not found in '", deparse(substitute(data))[1], "$data'")
  }
  
  #If query is empty or not valid
  if (!is.character(query) || length(query) == 0 || any(is.na(query)) || any(query == "")){
    stop("'query' must be a character vector with at least one non-empty word")
  }
  
  #If joined is not a single logical
  if (!is.logical(joined) || length(joined) != 1 || is.na(joined)){
    stop("'joined' must be TRUE or FALSE")
  }
  
  ##################
  # ANALYZING DATA
  ##################
  
  df <- data$data
  
  matches <- do.call(cbind,
                     lapply(query, function(word){
                       grepl(word, df$ProteinDescriptions, ignore.case = ignore_case)
                     }))
  
  # All queried words
  if (joined){
    keep <- apply(matches, 1, all)
  }
  # At least one of the query words
  else {
    keep <- apply(matches, 1, any)
  }
  
  res <- df[keep, , drop = FALSE]
  
  ##################
  # RETURNING RESULT
  ##################
  
  if (nrow(res) == 0){
    message("No protein description matches the query: ", paste(query, collapse = ", "))
    return()
  }
  
  return(res)
}

#search_in_description(spectronaut_DEPs, c("RNA", "Olfactory", "ribosomal"))