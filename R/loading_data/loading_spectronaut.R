# FIX ME: ask Fernando why they use Qvalue and not the adjusted p-value

#' Load Spectronaut differential abundance results
#'
#' Reads a Spectronaut candidates table and converts it into the unified format. 
#' One row per protein group and comparison, with gene symbols, Entrez IDs, 
#' adjusted p-values and, optionally, the Up / Down / No change classification.
#'
#' @details
#' The file must contain, at least, the columns \code{ProteinGroups},
#' \code{Comparison..group1.group2.}, \code{AVG.Log2.Ratio}, \code{Pvalue} and
#' \code{# Unique Total Peptides}. The file is loaded directly as Spectronaut
#' exports it, without renaming any column.
#'
#' The data are processed as follows:
#' \enumerate{
#'   \item Gene names and Entrez IDs are obtained using the UniProt accessions of the
#'     protein groups. An internet connection is required. Each protein group is 
#'     queried only once, even if it appears in several comparisons. 
#' 
#'     All the accessions of a protein group (separated by \code{;}) are queried, and the
#'     identifiers found for all of them are kept, without repetitions and
#'     separated by \code{;} (e.g. \code{"CT45A8;CT45A9;CT45A2"}). A group with no
#'     identifier gets \code{NA}.
#'   \item P-values are adjusted with the Benjamini-Hochberg method separately
#'     within each comparison. The result is stored in \code{adj.P.Val}; the
#'     \code{Qvalue} of Spectronaut is not used. A warning is always issued to
#'     notify it.
#' 
#'   \item Comparison names are modified: whitespace around \code{/} is replaced by 
#'    \code{-}, any other whitespace by \code{.} and the prefix \code{C.} is added to 
#'    names starting with a number, a dot followed by a number, or an underscore.
#'    A warning lists every modified name.
#'   \item If \code{filtered = FALSE}, the column \code{Change} is added. A protein
#'     is \code{"Up"} if \code{logFC >= logFC_th} and \code{"Down"} if
#'     \code{logFC <= -logFC_th}, in both cases with \code{adj.P.Val <= adj.Pvalue}
#'     (both limits included). Otherwise it is \code{"No change"}, also when
#'     \code{logFC} or \code{adj.P.Val} is \code{NA}.
#' }
#' 
#' The annotation issues warnings when UniProt accessions could not be mapped,
#' when protein groups have no gene name nor Entrez ID, and when some groups are
#' mapped to only one of the two identifiers (with the percentage).
#'
#' @param spectronaut_path Path to the Spectronaut file.
#' @param filtered Logical. \code{FALSE} (default) if the table is not filtered. 
#'   Then \code{Change} is obtained using \code{logFC_th} and \code{adj.Pvalue}.
#'   \code{TRUE} if the table already contains only the differentially abundant 
#'   proteins (no \code{Change} column is added). 
#' @param logFC_th Numeric (1 as default). Absolute log2 fold-change threshold used to classify
#'   proteins as Up or Down. Only used when \code{filtered = FALSE}.
#' @param adj.Pvalue Numeric between 0 and 1. Adjusted p-value threshold. Only used
#'   when \code{filtered = FALSE} (0.05 as default).
#' @param file_format Format of the file. Currently only \code{"tsv"} is supported. 
#'   If \code{NULL} (default), the format is taken from the file extension; if it is 
#'   given, it must match the extension.
#'
#' @return A \code{data.frame} with the columns \code{Protein.IDs},
#'   \code{Comparison}, \code{Gene.Names}, \code{EntrezID}, \code{logFC},
#'   \code{P.Value}, \code{adj.P.Val}, \code{ProteinDescriptions} (when present), 
#'   \code{UniquePeptides} and, if \code{filtered = FALSE}, \code{Change}.
#'
#'   The attribute \code{se_track} contains a \code{SummarizedExperiment} object
#'   with the returned table as the assay \code{"spectronaut"}. Its metadata store:
#'   \itemize{
#'     \item \code{data_type}: \code{"spectronaut"}.
#'     \item \code{raw_data}: the original table, with the comparison names already
#'       modified and the adjusted p-values (\code{pValAdj}).
#'     \item \code{protein_annotations}: data.frame with one row per unique protein
#'       group and the columns \code{ProteinGroups}, \code{Gene.Names} and
#'       \code{EntrezID}.
#'     \item \code{annotation_summary}: data.frame with the coverage of the
#'       annotation: \code{Proteins.Total}, \code{Both.Names},
#'       \code{Only.Symbol}, \code{Only.Entrez} and \code{No.Match}, each one with
#'       its count and percentage.
#'     \item \code{params}: the parameters used (\code{logFC}, the threshold used
#'       for \code{Change}; \code{adj.Pvalue}, \code{filtered} and
#'       \code{file_format}).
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
                                file_format = NULL){
  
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
  
  ###############
  # READING DATA
  ###############
  
  spectronaut_raw <- read.delim(spectronaut_path)
  
  # Check that the file has at least one row
  if (nrow(spectronaut_raw) == 0) {
    stop("The file contains no rows: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that the compulsory columns are present
  # (read.delim() turns "# Unique Total Peptides" into "X..Unique.Total.Peptides")
  required_cols <- c("ProteinGroups", "Comparison..group1.group2.",
                     "AVG.Log2.Ratio", "Pvalue", "X..Unique.Total.Peptides")
  missing_cols <- setdiff(required_cols, names(spectronaut_raw))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s): ", paste(missing_cols, collapse = ", "),
         ". Columns found in the file: ", paste(names(spectronaut_raw), collapse = ", "),
         call. = FALSE)
  }
  
  # Check that the numeric columns were read as numeric
  numeric_cols <- c("AVG.Log2.Ratio", "Pvalue", "X..Unique.Total.Peptides")
  not_numeric <- numeric_cols[!vapply(spectronaut_raw[numeric_cols],
                                      is.numeric, logical(1))]
  if (length(not_numeric) > 0) { # If any column is not numeric
    stop("Column(s) not read as numeric: ", paste(not_numeric, collapse = ", "),
         ". Check the decimal separator and non-numeric values in the file.",
         call. = FALSE)
  }
  
  
  #############################
  # OBTAINING SYMBOLS & ENTREZ
  #############################
  
  annotation_data <- .annotate_groups(spectronaut_raw$ProteinGroups, symbol = TRUE, entrez = TRUE)
  annotation_tbl     <- annotation_data$table
  annotation_summary <- annotation_data$summary
  
  idx        <- match(spectronaut_raw$ProteinGroups, annotation_tbl$ProteinGroups)
  gene_names <- annotation_tbl$Gene.Names[idx]
  entrez_ids <- annotation_tbl$EntrezID[idx]
  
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
  
  # Names starting with a number, a dot followed by a number, or an underscore
  # get the prefix "C."
  fixed <- gsub("\\s*/\\s*", "-", original)
  fixed <- gsub("\\s+", ".", fixed)
  fixed <- ifelse(grepl("^(\\.[0-9]|[0-9]|_)", fixed),
                  paste0("C.", fixed),
                  fixed)
  
  # Warn about the names that have been modified
  changed <- original != fixed
  if (any(changed)) {
    changes     <- unique(data.frame(Old = original[changed], New = fixed[changed], stringsAsFactors = FALSE))
    changes_txt <- paste(utils::capture.output(print(changes, row.names = FALSE, right = FALSE)), collapse = "\n")
    
    # A warning is cut at 1000 characters by default: a longer limit is used here, so the table is not cut
    op <- options(warning.length = 8170)
    warning(sum(changed), " comparison name(s) modified to be valid R names:\n", changes_txt, call. = FALSE)
    options(op)
  }
  
  # Apply the new names to every row
  spectronaut_raw$Comparison..group1.group2. <- fixed[match(comparisons, original)]
  
  ######################
  # CREATING THE OUTPUT
  ######################
  
  spectronaut_output <- data.frame(
    Protein.IDs = spectronaut_raw$ProteinGroups,
    Comparison  = spectronaut_raw$Comparison..group1.group2.,
    Gene.Names  = gene_names,
    EntrezID    = entrez_ids,
    logFC       = spectronaut_raw$AVG.Log2.Ratio,
    P.Value     = spectronaut_raw$Pvalue,
    adj.P.Val   = spectronaut_raw$pValAdj,
    ProteinDescriptions = spectronaut_raw$ProteinDescriptions,
    UniquePeptides = spectronaut_raw$X..Unique.Total.Peptides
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
                                                   params = list(
                                                     "logFC"       = if (filtered) NA 
                                                     else abs(logFC_th),
                                                     "adj.Pvalue"  = if (filtered) NA 
                                                     else adj.Pvalue,
                                                     "filtered"    = filtered,
                                                     "file_format" = file_format
                                                   )))
  # Adding se_track as object attribute
  attr(spectronaut_output, "se_track") <- se_track
  return(spectronaut_output)
  
}