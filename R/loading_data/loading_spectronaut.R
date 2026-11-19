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
   # OBTAINING GENE NAMES
   #############################
   
   ids <- unique(unlist(strsplit(spectronaut_raw$ProteinGroups, ";")))
   
   # Map IDs to gene names and muffling the mapUniProt warnings
   map <- withCallingHandlers(
     UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = "Gene_Name", query = ids),
     warning = function(w) invokeRestart("muffleWarning")
   )
   
   # Individual IDs that could not be mapped
   unmapped_ids <- setdiff(ids, map$From)
   if (length(unmapped_ids) > 0) {
     warning(length(unmapped_ids), " ID(s) not mapped: ", show_ids(unmapped_ids),
             call. = FALSE)
   }
   
   
   # Saving all gene names of each protein group
   
   gene_lookup <- split(map$To, map$From)
   # Collapsed with a ;
   group_ids   <- strsplit(spectronaut_raw$ProteinGroups, ";") 
   gene_names  <- vapply(group_ids, function(g) {
     genes <- unique(unlist(gene_lookup[g]))
     genes <- genes[!is.na(genes) & nzchar(genes)]
     if (length(genes) == 0) NA_character_ else paste(genes, collapse = ";")
   }, character(1))
   
   # Protein groups that could not be identified (none of the IDs has a gene name)
   no_gene <- is.na(gene_names)
   if (any(no_gene)) {
     warning(sum(no_gene), " protein group(s) could not be identified (no gene name ",
             "for any of their IDs): ",
             show_ids(unique(spectronaut_raw$ProteinGroups[no_gene])),
             call. = FALSE)
   }
   
   #############################
   # OBTAINING ENTREZ IDS
   #############################
   
   ids <- unique(unlist(strsplit(spectronaut_raw$ProteinGroups, ";")))
   
   # Map UniProt -> Entrez
   map <- withCallingHandlers(
     UniProt.ws::mapUniProt(
       from = "UniProtKB_AC-ID",
       to = "GeneID",
       query = ids
     ),
     warning = function(w) invokeRestart("muffleWarning")
   )
   
   # IDs that could not be mapped
   unmapped_ids <- setdiff(ids, map$From)
   if (length(unmapped_ids) > 0) {
     warning(length(unmapped_ids), " ID(s) not mapped: ",
             show_ids(unmapped_ids),
             call. = FALSE)
   }
   
   # Save all Entrez IDs of each protein group
   entrez_lookup <- split(map$To, map$From)
   
   group_ids <- strsplit(spectronaut_raw$ProteinGroups, ";")
   
   entrez_ids <- vapply(group_ids, function(g) {
     entrez <- unique(unlist(entrez_lookup[g]))
     entrez <- entrez[!is.na(entrez) & nzchar(entrez)]
     
     if (length(entrez) == 0)
       NA_character_
     else
       paste(entrez, collapse = ";")
   }, character(1))
   
   # Protein groups without Entrez ID
   no_entrez <- is.na(entrez_ids)
   if (any(no_entrez)) {
     warning(sum(no_entrez),
             " protein group(s) could not be mapped to Entrez IDs: ",
             show_ids(unique(spectronaut_raw$ProteinGroups[no_entrez])),
             call. = FALSE)
   }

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

