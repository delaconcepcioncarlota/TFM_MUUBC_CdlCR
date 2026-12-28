# loading_generic_DEPs.R

#' Load a generic table of differentially abundant proteins
#'
#' Reads any tsv or csv table whose column names are already the ones used in PROA, so tables
#' from any software (edited by hand) can be loaded. One row per protein (or gene) and comparison.
#'
#' @details
#' Required columns: Comparison, logFC, P.Value and the one with the input identifiers
#' (Protein.IDs, Gene.Names or EntrezID.
#' Optional columns: adj.P.Val (calculated with Benjamini-Hochberg within each comparison if it is missing, with a warning),
#' ProteinDescriptions, UniquePeptides and Change. Other columns are only kept in raw_data.
#' Column names have to be the already indicated. Then it should be well written in the file if they are different.
#'
#' The annotations that are not the input one are obtained through UniProt (internet needed) only if their columns are not in the file. Missing values (NA or empty) in the columns of the file are also searched, the values of the file are not changed and the ones not found stay NA.
#'
#' @param generic_path Path to the file.
#' @param annotation Annotation of the input identifiers: "UniProt" (default), "EntrezID" or "Symbol".
#' @param taxId Taxonomy ID of the species (9606, human, by default). Only used with `annotation = "Symbol"`.
#' @param filtered Logical (FALSE as default). TRUE if it already contains only the differentially abundant proteins.
#' @param logFC_th Absolute log2 fold-change threshold. Numeric (1 as default). 
#' @param adj.Pvalue Adjusted p-value threshold. Numeric between 0 and 1, or NULL (0.05 as default). A, used with `logFC_th`.
#' @param file_format File extension. "tsv" or "csv". 
#' @param ... Further arguments passed to `.annotate_groups()`.
#'
#' @return A data.frame with the columns Protein.IDs, Comparison, Gene.Names, EntrezID,
#'   logFC, P.Value, adj.P.Val, ProteinDescriptions and UniquePeptides (when present) and
#'   Change.
#'
#'   The attribute se_track contains a SummarizedExperiment object with the returned table as the assay
#'   "generic". Its metadata store data_type ("generic"), raw_data (the table as read, with the
#'   comparison names already modified and adj.P.Val if it was calculated), protein_annotations,
#'   annotation_summary and loading_params (path, `annotation`, `taxId`, `filtered`,
#'   logFC, `adj.Pvalue`, `file_format` and comparison_name).
#'
#' @examples
#' \dontrun{
#' generic_data <- loading_generic_DEPs("path/to/my_DEPs.csv", annotation = "Symbol",
#'                                      logFC_th = 1, adj.Pvalue = 0.05)
#' attr(generic_data, "se_track")
#' }
#'
#' @export
loading_generic_DEPs <- function(generic_path,
                                 annotation = "UniProt",
                                 taxId = 9606,
                                 filtered = FALSE,
                                 logFC_th = 1,
                                 adj.Pvalue = 0.05,
                                 file_format = NULL,
                                 ...){
  
  valid_formats <- c("tsv", "csv")
  
  #############################
  # CHECKING PATH AND EXTENSION
  #############################
  
  # Check that the path exists
  if (!file.exists(generic_path)) {
    stop("The path does not exist: ", generic_path, call. = FALSE)
  }
  
  # Check that the path is a file, not a directory
  if (dir.exists(generic_path)) {
    stop("The path must be a file, not a directory: ", generic_path, call. = FALSE)
  }
  
  # Check that there is read permission (mode = 4 -> read)
  if (file.access(generic_path, mode = 4) != 0) {
    stop("No read permission for: ", generic_path, call. = FALSE)
  }
  
  # Detect the real extension of the file and check that it is a valid one
  file_ext <- tolower(tools::file_ext(generic_path))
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
      stop("`file_format` must be a single value: 'tsv' or 'csv'.", call. = FALSE)
    }
    file_format <- match.arg(file_format, choices = valid_formats)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }
  
  ###################
  # CHECKING PARAMS
  ###################
  
  # Filtered must be TRUE or FALSE
  if (!is.logical(filtered) || length(filtered) != 1 || is.na(filtered)) {
    stop("`filtered` must be TRUE or FALSE.", call. = FALSE)
  }
  
  # annotation must be a single valid value
  if (length(annotation) != 1) {
    stop("`annotation` must be a single value: 'UniProt', 'EntrezID' or 'Symbol'.", call. = FALSE)
  }
  annotation <- match.arg(annotation, choices = c("UniProt", "EntrezID", "Symbol"))
  
  # The thresholds have to be given together (or none)
  if (xor(is.null(logFC_th), is.null(adj.Pvalue))) {
    stop("`logFC_th` and `adj.Pvalue` must be given together (or none).", call. = FALSE)
  }
  recompute <- !filtered && !is.null(logFC_th)
  if (!is.null(logFC_th)) {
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
  
  generic_raw <- if (file_format == "tsv") utils::read.delim(generic_path) else utils::read.csv(generic_path)
  
  # Check that the file has at least one row
  if (nrow(generic_raw) == 0) {
    stop("The file contains no rows: ", generic_path, call. = FALSE)
  }
  
  # Check that the compulsory columns are present (the one of the input annotation is checked later,
  # in .resolve_annotations())
  required_cols <- c("Comparison", "logFC", "P.Value")
  
  # Without thresholds and without filtered, the Change of the file is needed
  if (!filtered && !recompute) required_cols <- c(required_cols, "Change")
  
  missing_cols <- setdiff(required_cols, names(generic_raw))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s): ", paste(missing_cols, collapse = ", "),
         ". Columns found in the file: ", paste(names(generic_raw), collapse = ", "),
         if ("Change" %in% missing_cols) ". `Change` is needed when `logFC_th` and `adj.Pvalue` are not given (or give them to calculate it)" else "",
         call. = FALSE)
  }
  
  # Check that the numeric columns were read as numeric
  numeric_cols <- intersect(c("logFC", "P.Value", "adj.P.Val", "UniquePeptides"), names(generic_raw))
  not_numeric  <- numeric_cols[!vapply(generic_raw[numeric_cols], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    stop("Column(s) not read as numeric: ", paste(not_numeric, collapse = ", "),
         ". Check the decimal separator and non-numeric values in the file.", call. = FALSE)
  }
  
  # P-values have to be between 0 and 1
  p_cols <- intersect(c("P.Value", "adj.P.Val"), names(generic_raw))
  bad_p  <- p_cols[vapply(generic_raw[p_cols], function(p) any(p < 0 | p > 1, na.rm = TRUE), logical(1))]
  if (length(bad_p) > 0) {
    stop("Column(s) with values outside 0-1: ", paste(bad_p, collapse = ", "), call. = FALSE)
  }
  
  # Change has to be Up, Down or No change
  if ("Change" %in% names(generic_raw) && !recompute) {
    bad_change <- setdiff(unique(as.character(generic_raw$Change)), c("Up", "Down", "No change"))
    if (length(bad_change) > 0) {
      stop("`Change` can only be 'Up', 'Down' or 'No change'. Found: ", paste(bad_change, collapse = ", "), call. = FALSE)
    }
  }
  
  #############################
  # INPUT ANNOTATION AND OTHERS
  #############################
  
  annotation_cols <- c(UniProt = "Protein.IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")
  
  resolved <- .resolve_annotations(generic_raw, annotation = annotation, cols = annotation_cols, taxId = taxId, ...)
  
  annotation_tbl     <- resolved$table
  annotation_summary <- resolved$summary
  
  #####################
  # P-VALUE ADJUSTMENT
  #####################
  
  comparisons <- as.character(generic_raw$Comparison)
  
  # Check that there are no missing or empty comparison names (needed to adjust within each comparison)
  if (anyNA(comparisons) || any(!nzchar(comparisons))) {
    stop("The comparison column contains missing or empty values.", call. = FALSE)
  }
  
  # BH adjustment done separately within each comparison, only if the file does not have it
  if (!"adj.P.Val" %in% names(generic_raw)) {
    warning("`adj.P.Val` is not in the file: P value is being adjusted (BH within each comparison)", call. = FALSE)
    generic_raw$adj.P.Val <- ave(generic_raw$P.Value, comparisons, FUN = function(p) p.adjust(p, method = "BH"))
  }
  
  ###############################
  # COMPARISONS FORMAT
  ###############################
  
  original <- unique(comparisons)
  
  # Valid R names (see .fix_comparison_names())
  fixed <- .fix_comparison_names(original)
  
  # Warn about the names that have been modified. The table Old / New is saved in the loading_params (NULL if no name was modified)
  changed         <- original != fixed
  comparison_name <- NULL
  if (any(changed)) {
    changes     <- unique(data.frame(Old = original[changed], New = fixed[changed], stringsAsFactors = FALSE))
    rownames(changes) <- NULL
    comparison_name   <- changes
    changes_txt <- paste(utils::capture.output(print(changes, row.names = FALSE, right = FALSE)), collapse = "\n")
    
    # A warning is cut at 1000 characters by default: a longer limit is used here, so the table is not cut
    op <- options(warning.length = 8170)
    warning(sum(changed), " comparison name(s) modified (only letters, numbers, '.', '_' and '-' are kept, and 'C.' is added if the name does not start with a letter):\n", changes_txt, call. = FALSE)
    options(op)
  }
  
  # Apply the new names to every row
  generic_raw$Comparison <- fixed[match(comparisons, original)]
  
  ######################
  # CREATING THE OUTPUT
  ######################
  
  generic_output <- data.frame(
    Protein.IDs = resolved$values$Protein.IDs,
    Comparison  = generic_raw$Comparison,
    Gene.Names  = resolved$values$Gene.Names,
    EntrezID    = resolved$values$EntrezID,
    logFC       = generic_raw$logFC,
    P.Value     = generic_raw$P.Value,
    adj.P.Val   = generic_raw$adj.P.Val,
    stringsAsFactors = FALSE
  )
  
  # Optional columns, only if the file has them
  for (opt in intersect(c("ProteinDescriptions", "UniquePeptides"), names(generic_raw))) {
    generic_output[[opt]] <- generic_raw[[opt]]
  }
  
  # Change: calculated with the thresholds, or the one of the file
  if (recompute) {
    generic_output <- .get_change(generic_output, logFC_th, adj.Pvalue)
  } else if ("Change" %in% names(generic_raw)) {
    generic_output$Change <- as.character(generic_raw$Change)
  }
  
  se_track <- SummarizedExperiment(assays = list("generic" = generic_output),
                                   metadata = list(data_type = "generic",
                                                   raw_data = generic_raw,
                                                   annotation_summary = annotation_summary,
                                                   protein_annotations = annotation_tbl,
                                                   loading_params = list(
                                                     "path"        = generic_path,
                                                     "annotation"  = annotation,
                                                     "annotations_obtained" = resolved$derived,
                                                     "annotations_filled" = resolved$filled,
                                                     "taxId"       = if (annotation == "Symbol") taxId else NA,
                                                     "filtered"    = filtered,
                                                     "logFC"       = if (recompute) abs(logFC_th) else NA,
                                                     "adj.Pvalue"  = if (recompute) adj.Pvalue else NA,
                                                     "file_format" = file_format,
                                                     "comparison_name" = comparison_name
                                                   )))
  
  # Adding se_track as object attribute
  attr(generic_output, "se_track") <- se_track
  return(generic_output)
}
