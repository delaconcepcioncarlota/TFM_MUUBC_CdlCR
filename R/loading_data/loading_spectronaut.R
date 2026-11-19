# loading_spectronaut.R

#' Function to manage spectronaut data throught SE objects
#' The function loading_spectornaut will be the base
#' The name is temp. This will be the final function
#' 
#' @param spectronaut_path file path
#' 
#' 
#' @export
 loading_spectronaut <- function(spectronaut_path, 
                                  filtered = FALSE,
                                  # To filter data when filtered is FALSE
                                  logFC = 1,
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
   
   #############################
   # CHECKING PATH AND EXTENSION
   #############################
   
   # Filtered must be TRUE or FALSE
   if (!is.logical(filtered) || length(filtered) != 1 || is.na(filtered)) {
     stop("`filtered` must be TRUE or FALSE.", call. = FALSE)
   }
   
   #############################
   # READING DATA
   #############################
   
   spectronaut_raw <- read.delim(spectronaut_path)
   
   # Check that the file has at least one row
   if (nrow(spectronaut_raw) == 0) {
     stop("The file contains no rows: ", spectronaut_path, call. = FALSE)
   }
   
   # Check that the compulsory columns are present
   required_cols <- c("ProteinGroups", "Comparison..group1.group2.",
                      "AVG.Log2.Ratio", "Pvalue")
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
   if (length(not_numeric) > 0) { # If all are FALSE
     stop("Column(s) not read as numeric: ", paste(not_numeric, collapse = ", "),
          ". Check the decimal separator and non-numeric values in the file.",
          call. = FALSE)
   }
   
   
   #############################
   # OBTAINING SYMBOLS & ENTREZ
   #############################
   
   # Unique protein groups (avoid repeating work 15 times)
   unique_groups <- unique(spectronaut_raw$ProteinGroups)
   
   # Unique UniProt IDs
   ids <- unique(unlist(strsplit(unique_groups, ";")))
   
   # SYMBOL mapping
   symbol_map <- withCallingHandlers(
     UniProt.ws::mapUniProt(
       from = "UniProtKB_AC-ID",
       to = "Gene_Name",
       query = ids
     ),
     warning = function(w) invokeRestart("muffleWarning")
   )
   
   # ENTREZ mapping
   entrez_map <- withCallingHandlers(
     UniProt.ws::mapUniProt(
       from = "UniProtKB_AC-ID",
       to = "GeneID",
       query = ids
     ),
     warning = function(w) invokeRestart("muffleWarning")
   )
   
   # IDs not mapped by either method
   mapped_ids <- union(symbol_map$From, entrez_map$From)
   
   unmapped_ids <- setdiff(ids, mapped_ids)
   
   if (length(unmapped_ids) > 0) {
     warning(
       length(unmapped_ids),
       " UniProt ID(s) could not be mapped to either Symbol or Entrez: ",
       show_ids(unmapped_ids),
       call. = FALSE
     )
   }
   
   # Lookups
   symbol_lookup <- split(symbol_map$To, symbol_map$From)
   entrez_lookup <- split(entrez_map$To, entrez_map$From)
   
   # Annotation table for UNIQUE protein groups
   annotation_tbl <- data.frame(
     ProteinGroups = unique_groups,
     Gene.Names = NA_character_,
     EntrezID = NA_character_,
     stringsAsFactors = FALSE
   )
   
   for (i in seq_along(unique_groups)) {
     
     pg_ids <- strsplit(unique_groups[i], ";", fixed = TRUE)[[1]]
     
     symbols <- unique(unlist(symbol_lookup[pg_ids]))
     symbols <- symbols[!is.na(symbols) & nzchar(symbols)]
     
     entrez <- unique(unlist(entrez_lookup[pg_ids]))
     entrez <- entrez[!is.na(entrez) & nzchar(entrez)]
     
     annotation_tbl$Gene.Names[i] <-
       if (length(symbols))
         paste(symbols, collapse = ";")
     else
       NA_character_
     
     annotation_tbl$EntrezID[i] <-
       if (length(entrez))
         paste(entrez, collapse = ";")
     else
       NA_character_
   }
   
   # Coverage statistics
   has_symbol <- !is.na(annotation_tbl$Gene.Names)
   has_entrez <- !is.na(annotation_tbl$EntrezID)
   
   both <- has_symbol & has_entrez
   only_symbol <- has_symbol & !has_entrez
   only_entrez <- !has_symbol & has_entrez
   none <- !has_symbol & !has_entrez
   
   # Warnings
   if (any(none)) {
     warning(
       sum(none),
       " protein group(s) without Symbol nor Entrez: ",
       show_ids(annotation_tbl$ProteinGroups[none]),
       call. = FALSE
     )
   }
   
   if (any(only_symbol)) {
     warning(
       sum(only_symbol),
       " protein group(s) mapped only to Symbol (",
       round(100 * mean(only_symbol), 2),
       "%).",
       call. = FALSE
     )
   }
   
   if (any(only_entrez)) {
     warning(
       sum(only_entrez),
       " protein group(s) mapped only to EntrezID (",
       round(100 * mean(only_entrez), 2),
       "%).",
       call. = FALSE
     )
   }
   
   # Summary table
   annotation_summary <- data.frame(
     Proteins.Total = nrow(annotation_tbl),
     Both.Names = sprintf(
       "%d (%.2f%%)",
       sum(both),
       100 * sum(both) / nrow(annotation_tbl)
     ),
     Only.Symbol = sprintf(
       "%d (%.2f%%)",
       sum(only_symbol),
       100 * sum(only_symbol) / nrow(annotation_tbl)
     ),
     Only.Entrez = sprintf(
       "%d (%.2f%%)",
       sum(only_entrez),
       100 * sum(only_entrez) / nrow(annotation_tbl)
     ),
     No.Match = sprintf(
       "%d (%.2f%%)",
       sum(none),
       100 * sum(none) / nrow(annotation_tbl)
     ),
     check.names = FALSE
   )
   
   # Attach back to full dataset
   idx <- match(spectronaut_raw$ProteinGroups, annotation_tbl$ProteinGroups)
   
   gene_names <- annotation_tbl$Gene.Names[idx]
   entrez_ids <- annotation_tbl$EntrezID[idx]

   #############################
   # P-VALUE ADJUSTMENT
   #############################
   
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
     warning(sum(changed), " comparison name(s) modified to be valid R names:\n",
             show_ids(paste0(original[changed], " -> ", fixed[changed])),
             call. = FALSE)
   }
   
   # Apply the new names to every row
   spectronaut_raw$Comparison..group1.group2. <- fixed[match(comparisons, original)]
   
   #############################
   # CREATING THE OUTPUT
   #############################
   
   spectronaut_output <- data.frame(
     Protein.IDs = spectronaut_raw$ProteinGroups,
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
     spectronaut_output <- get_change(spectronaut_output, logFC, adj.Pvalue)
   }
   
   se_spectronaut <- list()
   se_spectronaut$data <- spectronaut_output
   se_spectronaut$se_track <- SummarizedExperiment(assays = list("spectronaut" = spectronaut_output),
                                                  metadata = list(data_type = "spectronaut",
                                                                  raw_data = spectronaut_raw,
                                                                  params = list(
                                                                    "logFC" = logFC,
                                                                    "adj.Pvalue" = adj.Pvalue,
                                                                    "filtered" = filtered,
                                                                    "file_format" = file_format
                                                                  )))
   se_spectronaut$annotation_summary <- annotation_summary
   se_spectronaut$protein_annotations <- annotation_tbl
   return(se_spectronaut)
   
 }
 
 ###################
 # Internal functions
 ###################

 show_ids <- function(x, n = 20) { # Shows just 20 and indicates how much more
   if (length(x) > n) {
     paste0(paste(x[seq_len(n)], collapse = ", "), ", ... (+", length(x) - n, " more)")
   } else {
     paste(x, collapse = ", ")
   }
 }

