# loading_nadia.R

#' Function to manage NADIA data through SE objects
#' 
#' It loads the differential abundance results of NADIA (one row per protein group and comparison), obtains the Entrez IDs of 
#' the protein groups from UniProt (NADIA already gives the gene symbols) and keeps the tracking in a SummarizedExperiment object.
#' 
#' @param nadia_path file path of the NADIA results
#' @param file_format supported formats are `"nadia"` and `"tsv"`. `NULL` (default) uses the one detected from the extension. If it is
#'   given, it has to match the extension of the file
#' 
#' @return A data.frame with the differential results (columns `Protein.IDs`, `Comparison`, `Gene.Names`, `logFC`, `P.Value`, 
#'   `adj.P.Val`, the other columns of NADIA and `EntrezID`), one row per protein group and comparison. The SummarizedExperiment 
#'   object is in its attribute `se_track` (`attr(x, "se_track")`): its assay `NADIA` is the same table, and its metadata have 
#'   `data_type`, `raw_data` (readed NADIA data), `annotation_summary` (coverage of the Entrez IDs), 
#'   `protein_annotations` (the Entrez IDs of each protein group) and `params` (`path` and `file_format`).
#' 
#' @export

loading_nadia <- function(nadia_path, file_format = NULL){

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
  
  ###############
  # READING DATA
  ###############
  
  db <- NADIA::read_nadia(nadia_path)
  nadia_table <- db$data$DEPs_results
  
  # NADIA checks
  required_cols <- c("Protein.IDs", "Comparison", "Gene.Names", "logFC", "P.Value", "adj.P.Val", "Change")
  missing_cols  <- setdiff(required_cols, names(nadia_table))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s): ", paste(missing_cols, collapse = ", "),
         ". Columns found in the table: ", paste(names(nadia_table), collapse = ", "), call. = FALSE)
  }
  
  ###################
  # OBTAINING ENTREZ
  ###################
  
  # NADIA already has symbols in Gene.Names column
  annotation <- .annotate_groups(nadia_table$Protein.IDs, symbol = FALSE, entrez = TRUE)
  
  nadia_table$EntrezID <- annotation$table$EntrezID[match(nadia_table$Protein.IDs, 
                                                          annotation$table$ProteinGroups)]
  
  ######################
  # CREATING THE OUTPUT
  ######################
  
  se_track <- SummarizedExperiment(assays = list("NADIA" = nadia_table),
                                   metadata = list(data_type = "NADIA",
                                                   raw_data = db$data,
                                                   annotation_summary = annotation$summary,
                                                   protein_annotations = annotation$table,
                                                   params = list(
                                                     "path" = nadia_path,
                                                     "file_format" = file_format
                                                   )))
  
  attr(nadia_table, "se_track") <- se_track
  return(nadia_table)
}

