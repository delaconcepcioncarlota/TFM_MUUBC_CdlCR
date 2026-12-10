# add_assays.R
#'
#' Parameters
#' @param se se object
#' @param from matrix to work with
#' @param to matrix to create
#' @param new_matrix matrix (or table) to save as the new assay. It must have the
#'   same dimensions as `se`.
#' @param params params used to obtain the new matrix
#'
add_assays <- function(se, from, to, new_matrix, params){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  # To avoid overwrite the original data
  if (to == from){
    stop("'to' and 'from' are the same assay: '", to, "'")
  }
  
  #If from does not exist
  if (!(from %in% assayNames(se))){
    stop("Assay '", from, "' not found in '", deparse(substitute(se))[1], "'")
  }
  
  #If to already exists
  if (to %in% assayNames(se)){
    warning("Assay '", to, "' already exists in '", deparse(substitute(se))[1], "'")
  }
  
  #If there is nothing to add, or it does not fit in se
  if (is.null(new_matrix)){
    stop("'new_matrix' is NULL: nothing to add as assay '", to, "'")
  }
  if (!identical(dim(new_matrix), dim(se))){
    stop("'new_matrix' must be ", paste(dim(se), collapse = " x "),
         " (like 'se'), but it is ",
         if (is.null(dim(new_matrix))) "not a matrix/table" else paste(dim(new_matrix), collapse = " x "))
  }
  
  #####################
  # ADDING ASSAY
  #####################
  
  se_new <- se
  assay(se_new, to) <- new_matrix
  
  metadata(se_new) <- add_steps(se = se_new, step = to, from = from, params = params)
  
  return(se_new)
  
}

# add_results.R
#'
#' Parameters
#' @param se se object
#' @param new_result result to save (any object)
#' @param transformation name of the result, and of the step recorded for it when
#'   `record_step = TRUE`
#' @param from assay on which the transformation was applied (only used when
#'   `record_step = TRUE`)
#' @param params params used when the transformation was applied (only used when
#'   `record_step = TRUE`)
#' @param record_step if `TRUE` (default) a step named `transformation` is also
#'   recorded. Use `FALSE` to save only the result and record the steps afterwards
#'   with [add_steps()].

add_results <- function(se, new_result, transformation, from = NULL, params = NULL,
                        record_step = TRUE){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If there is nothing to save (assigning NULL would delete the element)
  if (is.null(new_result)){
    stop("'new_result' is NULL: nothing to save as result '", transformation, "'")
  }
  
  #If the result is already carried out
  if (transformation %in% names(metadata(se)$results)){
    warning("The '", transformation, "' result already exists in '", deparse(substitute(se))[1], "'")
  }
  
  #####################
  # ADDING RESULT
  #####################
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #If results does not exist yet
  if (!("results" %in% names(se_new_metadata))){
    se_new_metadata$results <- list()
  }
  
  se_new_metadata$results[[transformation]] <- new_result
  metadata(se_new) <- se_new_metadata
  
  #####################
  # RECORDING STEP
  #####################
  
  if (record_step){
    metadata(se_new) <- add_steps(se = se_new, step = transformation, from = from, params = params)
  }
  
  return(se_new)
  
}

# add_plots.R
#'
#' Parameters
#' @param se se object
#' @param new_plot plot to save (any object)
#' @param plot name of the plot, and of the step recorded for it when
#'   `record_step = TRUE`
#' @param from assay on which the plot was applied (only used when
#'   `record_step = TRUE`)
#' @param params params used to generate the data (only used when
#'   `record_step = TRUE`)
#' @param record_step if `TRUE` (default) a step named `plot` is also
#'   recorded. Use `FALSE` to save only the plot and record the steps afterwards
#'   with [add_steps()].

add_plots <- function(se, new_plot, plot, from = NULL, params = NULL,
                        record_step = TRUE){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If there is nothing to save (assigning NULL would delete the element)
  if (is.null(new_plot)){
    stop("'new_plot' is NULL: nothing to save as plot '", plot, "'")
  }
  
  #If the plot is already carried out
  if (plot %in% names(metadata(se)$plots)){
    warning("The '", plot, "' plot already exists in '", deparse(substitute(se))[1], "'")
  }
  
  #####################
  # ADDING plot
  #####################
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #If plots does not exist yet
  if (!("plots" %in% names(se_new_metadata))){
    se_new_metadata$plots <- list()
  }
  
  se_new_metadata$plots[[plot]] <- new_plot
  metadata(se_new) <- se_new_metadata
  
  #####################
  # RECORDING STEP
  #####################
  
  if (record_step){
    metadata(se_new) <- add_steps(se = se_new, step = plot, from = from, params = params)
  }
  
  return(se_new)
  
}


# add_steps.R
#'
#' Parameters
#' @param se se object
#' @param step name of the step to save
#' @param from matrix on which the transformation was applied
#' @param params params used to when function was applied
#'
#' @return The metadata list of `se` with the new step added (not the SE object).

add_steps <- function(se, step, from, params){
  
  se_new <- se
  se_new_metadata <- metadata(se_new)
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  #If steps list does not exist
  if (!("steps" %in% names(se_new_metadata))){
    se_new_metadata$steps <- list()
  }
  
  #If the step is already recorded
  if (step %in% names(se_new_metadata$steps)){
    warning("The step '", step, "' is already recorded")
  }
  
  #####################
  # RECORDING STEP
  #####################
  
  se_new_metadata$steps[[step]] <- list(assay = from,
                                        params = params)
  
  return(se_new_metadata)
}

# Internal function to get results name and avoid overwrite results
.res_names <- function (# BASIS
                        method, annot, specification = NULL, 
                        # COMPARISONS ANALYZED
                        comparison, 
                        # IF ORTHOLOGS ARE USED
                        ortholog = FALSE, ortholog_sp = NULL){
  
  # Simple checks
  
  is_string <- function (x) is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
  
  stopifnot("method, annot and comparison must be single non-empty strings" =
              is_string(method) && is_string(annot) && is_string(comparison),
            "ortholog must be TRUE or FALSE" = is.logical(ortholog) && length(ortholog) == 1 && !is.na(ortholog),
            "ortholog_sp must be a single string when ortholog = TRUE" = !ortholog || is_string(ortholog_sp))
  
  if (ortholog) ortholog_sp <- gsub("\\s+", "_", ortholog_sp)
  
  if (ortholog == FALSE){
    if (is.null(specification)){
      res_name <- paste(method, annot, comparison, sep = "_")
    }
    else {
      res_name <- paste(method, annot, specification, comparison, sep = "_")
    }
  }
  if (ortholog == TRUE){
    if (is.null(specification)){
      res_name <- paste(method, annot, comparison, ortholog_sp, sep = "_")
    }
    else {
      res_name <- paste(method, annot, specification, comparison, ortholog_sp, sep = "_")
    }
  }
  return(res_name)
}
