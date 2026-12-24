# loading_nadia.R

#' Function to manage NADIA data through SE objects
#' 
#' It loads the differential abundance results of NADIA (one row per protein group and comparison), obtains the Entrez IDs of 
#' the protein groups from UniProt (NADIA already gives the gene symbols, and the missing ones are searched too) and keeps the tracking in a SummarizedExperiment object.
#' 
#' @param nadia_path file path of the NADIA results
#' @param annotation annotation of the input identifiers: "UniProt" (default), "EntrezID" or "Symbol". It decides which column is
#'   compulsory (Protein.IDs, EntrezID or Gene.Names, respectively). With "UniProt", Gene.Names is also compulsory (NADIA gives it) 
#'   and the Entrez IDs are obtained. With another annotation, the UniProt IDs column is not required, and the two missing annotations are 
#'   obtained through UniProt only if their columns are not in the table.
#' @param taxId taxonomy ID of the species (9606, human, by default). It is only used with `annotation = "Symbol"`, because a gene name is 
#'   not unique among species.
#' @param logFC_th numeric. Absolute log2 fold-change threshold. If both `logFC_th` and `adj.Pvalue` are given, Change is calculated again
#'   (Up or Down when |logFC| >= `logFC_th` and adj.P.Val <= `adj.Pvalue`, No change otherwise). If not, the Change of NADIA is kept.
#' @param adj.Pvalue numeric between 0 and 1. Adjusted p-value threshold, used together with `logFC_th`.
#' @param ... further arguments passed to `.annotate_groups()` (and from it to `.query_uniprot()`), e.g. `chunk_size`.
#' @param file_format supported formats are "nadia" and "tsv". NULL (default) uses the one detected from the extension. If it is
#'   given, it has to match the extension of the file
#' 
#' @return A data.frame with the columns Protein.IDs,
#'   Comparison, Gene.Names, EntrezID, logFC,
#'   P.Value, adj.P.Val, ProteinDescriptions (when is present)
#'    and Change.
#'
#'   The attribute se_track contains a SummarizedExperiment object
#'   with the returned table as the assay "nadia". Its metadata store:
#'   \itemize{
#'     \item data_type: "nadia".
#'     \item raw_data: the whole DEPs_results table of NADIA, as it was read.
#'     \item nadia_info: the complete NADIA object that was read from the file.
#'     \item protein_annotations: data.frame with one row per unique group of input
#'       identifiers and the columns Protein.IDs, Gene.Names and EntrezID.
#'     \item annotation_summary: data.frame with the coverage of the
#'       annotation: <input>.Total, Both, Only.<annotation> for each
#'       annotation that was searched and No.Match, each one with its count and percentage.
#'       If the three annotations were in the file, it counts the ones given by the user.
#'     \item params: the parameters used (path, `annotation`, `taxId`, logFC, `adj.Pvalue` (NA if Change was not recalculated), 
#'       `file_format` and comparison_name, always NULL because the comparison names are not modified).
#'   }
#' 
#' @examples
#' \dontrun{
#' nadia_data <- loading_nadia("path/to/nadia_candidates.nadia")
#' attr(nadia_data, "se_track")
#' }
#' 
#' @export

loading_nadia <- function(nadia_path, annotation = "UniProt", taxId = 9606, logFC_th = NULL, adj.Pvalue = NULL, file_format = NULL, ...){
  
  valid_formats <- c("nadia", "tsv") # Valid formats for loading NADIA function
  
  #############################
  # CHECKING PATH AND EXTENSION
  #############################
  
  # Check that the path exists
  if (!file.exists(nadia_path)) {
    stop("The path does not exist: ", nadia_path, call. = FALSE)
  }
  
  # Check that the path is a file, not a directory
  if (dir.exists(nadia_path)) {
    stop("The path must be a file, not a directory: ", nadia_path, call. = FALSE)
  }
  
  # Check that there is read permission (mode = 4 -> read)
  if (file.access(nadia_path, mode = 4) != 0) {
    stop("No read permission for: ", nadia_path, call. = FALSE)
  }
  
  # Detect the real extension of the file and check that it is a valid one
  file_ext <- tolower(tools::file_ext(nadia_path))
  if (!file_ext %in% valid_formats) {
    stop("The file extension (.", file_ext, ") is not supported. ",
         "Expected one of: .", paste(valid_formats, collapse = ", ."), call. = FALSE)
  }
  
  if (is.null(file_format)) {
    # No format declared - use the one detected from the file extension
    file_format <- file_ext
  } else {
    # Format declared - must be a single valid value
    if (length(file_format) != 1) {
      stop("`file_format` must be a single value: 'nadia' or 'tsv'.", call. = FALSE)
    }
    file_format <- match.arg(file_format, choices = valid_formats)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }
  
  # annotation must be a single valid value
  if (length(annotation) != 1) {
    stop("`annotation` must be a single value: 'UniProt', 'EntrezID' or 'Symbol'.", call. = FALSE)
  }
  annotation <- match.arg(annotation, choices = c("UniProt", "EntrezID", "Symbol"))
  
  # The thresholds have to be given together (or none)
  if (xor(is.null(logFC_th), is.null(adj.Pvalue))) {
    stop("`logFC_th` and `adj.Pvalue` must be given together (or none, to keep the Change of NADIA).", call. = FALSE)
  }
  recompute <- !is.null(logFC_th)
  if (recompute) {
    if (!is.numeric(logFC_th) || length(logFC_th) != 1 || is.na(logFC_th)) {
      stop("`logFC_th` must be a single number.", call. = FALSE)
    }
    if (!is.numeric(adj.Pvalue) || length(adj.Pvalue) != 1 || is.na(adj.Pvalue) || adj.Pvalue < 0 || adj.Pvalue > 1) {
      stop("`adj.Pvalue` must be a single number between 0 and 1.", call. = FALSE)
    }
  }
  
  ###############
  # READING DATA
  ###############
  
  db <- NADIA::read_nadia(nadia_path)
  nadia_table <- db$DEPs_results
  nadia_raw   <- nadia_table   # untouched copy, stored as raw_data
  
  # NADIA checks (the identifier columns are checked in .resolve_annotations(), as they depend on `annotation`)
  required_cols <- c("Comparison", "logFC", "P.Value", "adj.P.Val")
  if (!recompute) required_cols <- c(required_cols, "Change")   # NADIA's Change is only needed if it is not calculated here
  missing_cols  <- setdiff(required_cols, names(nadia_table))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s): ", paste(missing_cols, collapse = ", "),
         ". Columns found in the table: ", paste(names(nadia_table), collapse = ", "), call. = FALSE)
  }
  
  #############################
  # INPUT ANNOTATION AND OTHERS
  #############################
  
  # NADIA already gives the symbols (Gene.Names) when the input is UniProt, so they are read from the table
  annotation_cols <- c(UniProt = "Protein.IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")
  
  resolved <- .resolve_annotations(nadia_table, annotation = annotation, cols = annotation_cols, 
                                   taxId = taxId, symbol_required = TRUE, ...)
  
  nadia_table$Protein.IDs <- resolved$values$Protein.IDs
  nadia_table$Gene.Names  <- resolved$values$Gene.Names
  nadia_table$EntrezID    <- resolved$values$EntrezID
  
  #####################
  # CALCULATING CHANGE
  #####################
  
  # Only if both thresholds were given; if not, the Change of NADIA is kept
  if (recompute) {
    nadia_table <- .get_change(nadia_table, logFC_th, adj.Pvalue)
  }
  
  ######################
  # CREATING THE OUTPUT
  ######################
  
  se_track <- SummarizedExperiment(assays = list("NADIA" = nadia_table),
                                   metadata = list(data_type = "NADIA",
                                                   raw_data = nadia_raw,
                                                   nadia_info = db,
                                                   annotation_summary = resolved$summary,
                                                   protein_annotations = resolved$table,
                                                   params = list(
                                                     "path" = nadia_path,
                                                     "annotation" = annotation,
                                                     "annotations_obtained" = resolved$derived,
                                                     "annotations_filled" = resolved$filled,
                                                     "taxId" = if (annotation == "Symbol") taxId else NA,
                                                     "logFC" = if (recompute) abs(logFC_th) else NA,
                                                     "adj.Pvalue" = if (recompute) adj.Pvalue else NA,
                                                     "file_format" = file_format,
                                                     # FIX ME: NADIA comparison names are not modified, so there is nothing to save
                                                     "comparison_name" = NULL
                                                   )))
  
  attr(nadia_table, "se_track") <- se_track
  return(nadia_table)
}
