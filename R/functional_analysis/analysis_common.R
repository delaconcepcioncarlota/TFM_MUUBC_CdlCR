# analysis_common.R

# Checks shared by ORA_analysis and GSEA_analysis.

#' Check the arguments that ORA_analysis and GSEA_analysis have in common
#'
#' @param data data.frame with the loaded data (all the comparisons)
#' @param data_name name of the object, to write it in the messages
#' @param comparison comparison(s) to analyze
#' @param ontology one or more of "GO", "KEGG", "MKEGG", "WP" and "PC"
#' @param subontology subontologies of GO ("BP", "MF" and/or "CC")
#' @param specie species of the data
#' @param TERM2GENE annotation given by the user (or NULL as default)
#' @param TERM2NAME annotation given by the user (or NULL as default)
#' @return the ontologies to analyze (Pathway Commons is removed if the species is not Homo sapiens and there are
#'   other ontologies)
#' @keywords internal
#' @noRd
.check_analysis_args <- function(data, data_name, comparison, ontology, subontology, specie, 
                                 TERM2GENE = NULL, TERM2NAME = NULL){
  
  ######
  # DATA
  ######
  
  if (!is.data.frame(data)){
    stop(data_name, " must be a data.frame (the output of a loading function)", call. = FALSE)
  }
  se_track <- .get_se(data, data_name)
  
  stopifnot("specie has to be a single string" = is.character(specie) && length(specie) == 1 && !is.na(specie))
  
  # Comparison should appear on data$Comparison
  comparisons <- data$Comparison
  # All() because comparison can have several values
  if (!all(comparison %in% comparisons)){
    stop("Not valid comparison(s): ", paste(setdiff(comparison, comparisons), collapse = ", "), call. = FALSE)
  }
  
  # The table should have all proteins which are identified, regardless of the significance and the FC
  original_df <- SummarizedExperiment::assay(se_track, SummarizedExperiment::assayNames(se_track)[1])
  
  for (comp in comparison){
    if (!(nrow(original_df[original_df$Comparison == comp, ]) == nrow(data[data$Comparison == comp, ]))){
      stop("Loaded data should have same dimensions as the original data (ideally all identified proteins).", 
           call. = FALSE)
    }
  }
  
  ############
  # ONTOLOGIES
  ############
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "PC")
  if (!all(ontology %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))){
    stop("Ontology ", paste(ontology, collapse = ", "), " is not valid. ",
         "One of GO, KEGG, MKEGG, WP and PC is supported.", call. = FALSE)
  }
  
  # Subontology should be %in% c("BP", "MF", "CC")
  if ("GO" %in% ontology){
    if (!all(subontology %in% c("BP", "MF", "CC"))){
      stop("Subontology ", paste(subontology, collapse = ", "), " for GO annotation is not supported.", call. = FALSE)
    }
  }
  
  # keyType depends on the ontology so, it will be checked on get_annotation
  
  # TERM2GENE should have at least two columns
  if (!is.null(TERM2GENE) && ncol(TERM2GENE) < 2){
    stop("TERM2GENE should have at least 2 columns", call. = FALSE)
  }
  
  # TERM2NAME should have just 2 columns
  if (!is.null(TERM2NAME) && ncol(TERM2NAME) != 2){
    stop("TERM2NAME should have just 2 columns", call. = FALSE)
  }
  
  # A TERM2GENE given directly belongs to one annotation
  if (!is.null(TERM2GENE) && (length(ontology) != 1 || ("GO" %in% ontology && length(subontology) != 1))){
    stop("TERM2GENE given directly can only be used with one ontology (and one subontology)", call. = FALSE)
  }
  
  ####################################
  # PATHWAY COMMONS (only Homo sapiens)
  ####################################
  
  if ("PC" %in% ontology && tolower(specie) != "homo sapiens"){
    if (length(ontology) == 1){
      # If just PC annotation is given, the analysis can not be carry out
      stop("PC annotation analysis just can be carry out with Homo sapiens", call. = FALSE)
    }
    # If there are more annotations, a warning is shown and other annotations will be analyzed
    warning("The specie ", specie, " is not valid for Pathway Commons annotation db. ",
            "Only Homo sapiens is supported.", call. = FALSE)
    ontology <- setdiff(ontology, "PC")
  }
  
  return(ontology)
}


#' SummarizedExperiment of a table
#'
#' Reads the attribute `se_track` with `exact = TRUE`: `attr()` accepts partial names, so without it another attribute with a
#' similar name could be taken for this one.
#'
#' @param x object that carries the attribute `se_track`.
#' @param name name of the object, to write it in the error message.
#' @return The SummarizedExperiment. It stops if the attribute does not exist or is not a SummarizedExperiment. The usual cause is
#'   that the table was filtered (`x[rows, ]`), merged, sorted or de-duplicated, which removes the attributes: read the
#'   `se_track` at the beginning of the function, keep it in a variable and put it back with `.set_se()`.
#' @keywords internal
#' @noRd
.get_se <- function(x, name = "data"){
  
  se_track <- attr(x, "se_track", exact = TRUE) # TRUE because attr allows partial similarities in names
  
  if (!inherits(se_track, "SummarizedExperiment")){
    stop(name, " has not the attribute se_track with an object of SummarizedExperiment class. ",
         "Filtering a table (x[rows, ]), merging it or sorting it removes the attribute: use .set_se() to put it back", 
         call. = FALSE)
  }
  
  return(se_track)
}
#' Put the SummarizedExperiment in the attribute `se_track`
#'
#' @param x object that will carry the se_track (a table, or a list of results).
#' @param se_track SummarizedExperiment object.
#' @return `x` with the attribute `se_track`.
#' @keywords internal
#' @noRd
.set_se <- function(x, se_track){
  # Stops if `se_track` is not a SummarizedExperiment
  stopifnot(inherits(se_track, "SummarizedExperiment"))
  attr(x, "se_track") <- se_track
  return(x)
}
