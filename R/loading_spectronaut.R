# FIX ME: ask Fernando why they use Qvalue and not the adjusted p-value

#' Load Spectronaut differential abundance results
#'
#' Reads a Spectronaut candidates table and converts it into the unified format. 
#' One row per protein group and comparison, with gene symbols, Entrez IDs, 
#' adjusted p-values and, optionally, the Up / Down / No change classification.
#'
#' @details
#' Required columns: Comparison..group1.group2., AVG.Log2.Ratio, Pvalue and the one with the input
#' identifiers (ProteinGroups, Gene.Names or EntrezID, depending on `annotation`).
#' Column names are not changed.
#'
#' The other annotations are obtained through UniProt (internet needed) only if their columns are not in the file. Missing values (NA or empty) in the columns of the file are also searched, the values of the file are not changed and the ones not found stay NA.
#' P-values are adjusted with Benjamini-Hochberg within each comparison (the Qvalue is not used) and a warning
#' is always issued. Comparison names are cleaned (letters, numbers, ".", "_" and "-"; "C." is added if they do not start with a letter) and each change is reported in a warning.
#' If `filtered = FALSE`, Change is Up or Down when |logFC| >= `logFC_th` and
#' adj.P.Val <= `adj.Pvalue`, and No change otherwise.
#'
#' @param spectronaut_path Path to the Spectronaut file.
#' @param filtered Logical. FALSE (default) if the table is not filtered. 
#'   Then Change is obtained using `logFC_th` and `adj.Pvalue`.
#'   TRUE if the table already contains only the differentially abundant 
#'   proteins (no Change column is added). 
#' @param logFC_th Numeric (1 as default). Absolute log2 fold-change threshold used to classify
#'   proteins as Up or Down. Only used when `filtered = FALSE`.
#' @param adj.Pvalue Numeric between 0 and 1. Adjusted p-value threshold. Only used
#'   when `filtered = FALSE` (0.05 as default).
#' @param annotation Annotation of the input identifiers: "UniProt" (default),
#'   "EntrezID" or "Symbol". It decides which column is compulsory
#'   (ProteinGroups, EntrezID or Gene.Names, respectively). The UniProt IDs
#'   column is not required when it is not "UniProt".
#' @param taxId Taxonomy ID of the species (9606, human, by default). Only used with
#'   `annotation = "Symbol"`, because a gene name is not unique among species.
#' @param ... Further arguments passed to `.annotate_groups()` (and from it to `.query_uniprot()`), e.g. `chunk_size`.
#' @param file_format Format of the file. Currently only "tsv" is supported. 
#'   If NULL (default), the format is taken from the file extension; if it is 
#'   given, it must match the extension.
#'
#' @return A data.frame with the columns Protein.IDs,
#'   Comparison, Gene.Names, EntrezID, logFC,
#'   P.Value, adj.P.Val, ProteinDescriptions (when present), 
#'   and, if `filtered = FALSE`, Change.
#'
#'   The attribute se_track contains a SummarizedExperiment object
#'   with the returned table as the assay "spectronaut". Its metadata store:
#'   \itemize{
#'     \item data_type: "spectronaut".
#'     \item raw_data: the original table, with the comparison names already
#'       modified and the adjusted p-values (pValAdj).
#'     \item protein_annotations: data.frame with one row per unique group of input
#'       identifiers and the columns Protein.IDs, Gene.Names and EntrezID.
#'     \item annotation_summary: data.frame with the coverage of the
#'       annotation: <input>.Total, Both, Only.<annotation> for each
#'       annotation that was searched and No.Match, each one with its count and percentage.
#'       If the three annotations were in the file, it counts the ones given by the user.
#'     \item loading_params: the parameters used (logFC, the threshold used
#'       for Change; `adj.Pvalue`, `filtered`, `annotation`, 
#'       `taxId`, `file_format` and comparison_name).
#'       comparison_name is a data.frame with the columns Old and New for the comparison names that were modified, 
#'       or NULL if none was.
#'   }
#'
#'
#' @examples
#' \dontrun{
#' spectronaut_data <- loading_spectronaut("path/to/Spectronaut_candidates.tsv",
#'                                         logFC_th = 2, adj.Pvalue = 0.01)
#' attr(spectronaut_data, "se_track")
#' }
#'
#' @export
loading_spectronaut <- function(spectronaut_path, 
                                filtered = FALSE,
                                # To filter data when filtered is FALSE
                                logFC_th = 1,
                                adj.Pvalue = 0.05,
                                annotation = "UniProt",
                                taxId = 9606,
                                file_format = NULL,
                                ...){
  
  valid_format="tsv" # FIX ME: si se ponen más -> valid_formats
  
  #############################
  # CHECKING PATH AND EXTENSION
  #############################
  
  # Check that the path exists
  if (!file.exists(spectronaut_path)) {
    stop("The path does not exist: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that the path is a file, not a directory
  if (dir.exists(spectronaut_path)) {
    stop("The path must be a file, not a directory: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that there is read permission (mode = 4 -> read)
  if (file.access(spectronaut_path, mode = 4) != 0) {
    stop("No read permission for: ", spectronaut_path, call. = FALSE)
  }
  
  # Detect the real extension of the file and check that it is a valid one
  file_ext <- tolower(tools::file_ext(spectronaut_path))
  if (!file_ext %in% valid_format) {
    stop("The file extension (.", file_ext, ") is not supported. ",
         "Expected one of: .", paste(valid_format, collapse = ", ."), call. = FALSE)
  }
  
  if (is.null(file_format)) {
    # No format declared - use the one detected from the file extension
    file_format <- file_ext
  } else {
    # Format declared - must be a single valid value
    if (length(file_format) != 1) {
      stop("`file_format` must be a single value: 'tsv'.", call. = FALSE)
    }
    file_format <- match.arg(file_format, choices = valid_format)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }   
  
  # Filtered must be TRUE or FALSE
  if (!is.logical(filtered) || length(filtered) != 1 || is.na(filtered)) {
    stop("`filtered` must be TRUE or FALSE.", call. = FALSE)
  }
  
  # annotation must be a single valid value
  if (length(annotation) != 1) {
    stop("`annotation` must be a single value: 'UniProt', 'EntrezID' or 'Symbol'.", call. = FALSE)
  }
  annotation <- match.arg(annotation, choices = c("UniProt", "EntrezID", "Symbol"))
  
  ###############
  # READING DATA
  ###############
  
  spectronaut_raw <- read.delim(spectronaut_path)
  
  # Check that the file has at least one row
  if (nrow(spectronaut_raw) == 0) {
    stop("The file contains no rows: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that the compulsory columns are present (the one of the input annotation is checked later, 
  # in .resolve_annotations())
  required_cols <- c("Comparison..group1.group2.", "AVG.Log2.Ratio", "Pvalue")
  missing_cols <- setdiff(required_cols, names(spectronaut_raw))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s): ", paste(missing_cols, collapse = ", "),
         ". Columns found in the file: ", paste(names(spectronaut_raw), collapse = ", "),
         call. = FALSE)
  }
  
  # Check that the numeric columns were read as numeric
  numeric_cols <- c("AVG.Log2.Ratio", "Pvalue")
  not_numeric <- numeric_cols[!vapply(spectronaut_raw[numeric_cols],
                                      is.numeric, logical(1))]
  if (length(not_numeric) > 0) { # If any column is not numeric
    stop("Column(s) not read as numeric: ", paste(not_numeric, collapse = ", "),
         ". Check the decimal separator and non-numeric values in the file.",
         call. = FALSE)
  }
  
  
  ###########################
  # INPUT ANNOTATION AND OTHERS
  ###########################
  
  # Names of the columns with each annotation in the Spectronaut file ("ProteinGroups" is how Spectronaut exports the UniProt IDs)
  annotation_cols <- c(UniProt = "ProteinGroups", Symbol = "Gene.Names", EntrezID = "EntrezID")
  
  # With annotation = "Symbol" the column with the gene names has to be called exactly Gene.Names to be read
  if (annotation == "Symbol" && !"Gene.Names" %in% names(spectronaut_raw)) {
    stop("With annotation = 'Symbol' the column with the gene names must be called 'Gene.Names' to be read correctly. ",
         "Rename it in the file. Columns found in the file: ", paste(names(spectronaut_raw), collapse = ", "), call. = FALSE)
  }
  
  resolved <- .resolve_annotations(spectronaut_raw, annotation = annotation, cols = annotation_cols, taxId = taxId, ...)
  
  annotation_tbl     <- resolved$table
  annotation_summary <- resolved$summary
  protein_ids        <- resolved$values$Protein.IDs
  gene_names         <- resolved$values$Gene.Names
  entrez_ids         <- resolved$values$EntrezID
  
  #####################
  # P-VALUE ADJUSTMENT
  #####################
  
  # BH adjustment done separately within each comparison
  warning("P value is being adjusted", call. = FALSE)
  spectronaut_raw$pValAdj <- ave(spectronaut_raw$Pvalue,
                                 spectronaut_raw$Comparison..group1.group2.,
                                 FUN = function(p) p.adjust(p, method = "BH"))
  
  #############################
  # COMPARISONS FORMAT
  ############################
  
  comparisons <- as.character(spectronaut_raw$Comparison..group1.group2.)
  
  # Check that there are no missing or empty comparison names
  if (anyNA(comparisons) || any(!nzchar(comparisons))) {
    stop("The comparison column contains missing or empty values.", call. = FALSE)
  }
  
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
  spectronaut_raw$Comparison..group1.group2. <- fixed[match(comparisons, original)]
  
  ######################
  # CREATING THE OUTPUT
  ######################
  
  spectronaut_output <- data.frame(
    Protein.IDs = protein_ids,
    Comparison  = spectronaut_raw$Comparison..group1.group2.,
    Gene.Names  = gene_names,
    EntrezID    = entrez_ids,
    logFC       = spectronaut_raw$AVG.Log2.Ratio,
    P.Value     = spectronaut_raw$Pvalue,
    adj.P.Val   = spectronaut_raw$pValAdj,
    ProteinDescriptions = spectronaut_raw$ProteinDescriptions
  )
  
  # Adding the Change column (Up / Down / No change) when data is not filtered
  if (!filtered) {
    spectronaut_output <- .get_change(spectronaut_output, logFC_th, adj.Pvalue)
  }
  
  se_track <- SummarizedExperiment(assays = list("spectronaut" = spectronaut_output),
                                   metadata = list(data_type = "spectronaut",
                                                   raw_data = spectronaut_raw,
                                                   annotation_summary = annotation_summary,
                                                   protein_annotations = annotation_tbl,
                                                   loading_params = list(
                                                     "logFC"       = if (filtered) NA 
                                                     else abs(logFC_th),
                                                     "adj.Pvalue"  = if (filtered) NA 
                                                     else adj.Pvalue,
                                                     "filtered"    = filtered,
                                                     "annotation"  = annotation,
                                                     "annotations_obtained" = resolved$derived,
                                                     "annotations_filled" = resolved$filled,
                                                     "taxId"       = if (annotation == "Symbol") taxId else NA,
                                                     "file_format" = file_format,
                                                     "comparison_name" = comparison_name
                                                   )))
  # Adding se_track as object attribute
  attr(spectronaut_output, "se_track") <- se_track
  return(spectronaut_output)
  
}
