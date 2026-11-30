# ser.R
#
#' Search the relevant proteins that are not associated to any enriched term
#'
#' @param DEPs_data data.frame with the differential expression results. It must
#'   contain the columns `Protein.IDs`, `Comparison`, `Gene.Names`, `EntrezID`,
#'   `logFC`, `P.Value`, `adj.P.Val`, `ProteinDescriptions`, `UniquePeptides` and
#'   `Change`.
#' @param analyzed_data named list of functional analysis results (`enrichResult`
#'   objects, one per annotation).
#' @param comparison name of the comparison to analyse.
#' @param specie species of the data (e.g. "Homo sapiens"). 
#'
#' @return data.frame with the data of the significant proteins that are not
#'   annotated in any analysis (all the columns of `DEPs_data` plus `Relevance`),
#'   ordered from the highest to the lowest relevance.
#'
#' @export

relevance_significant_proteins <- function(DEPs_data, analyzed_data, comparison, specie){
  
  ###############
  # CHECKING ARGS
  ###############

  if (!is.list(analyzed_data) || length(analyzed_data) == 0 ||
      is.null(names(analyzed_data)) || any(names(analyzed_data) == "")){
    stop("'analyzed_data' must be a non-empty named list of enrichResult objects")
  }
  
  not_enrich <- !vapply(analyzed_data, methods::is, logical(1), "enrichResult")
  if (any(not_enrich)){
    stop("These elements of 'analyzed_data' are not enrichResult objects: ",
         paste(names(analyzed_data)[not_enrich], collapse = ", "))
  }
  
  if (!is.data.frame(DEPs_data)){
    stop("'DEPs_data' must be a data.frame")
  }
  required_cols <- c("Protein.IDs", "Comparison", "Gene.Names", "EntrezID",
                     "logFC", "P.Value", "adj.P.Val", "ProteinDescriptions",
                     "UniquePeptides", "Change")
  missing_cols <- setdiff(required_cols, names(DEPs_data))
  if (length(missing_cols) > 0){
    stop("'DEPs_data' lacks these columns: ", paste(missing_cols, collapse = ", "))
  }
  
  if (!is.character(comparison) || length(comparison) != 1 ||
      !(comparison %in% DEPs_data$Comparison)){
    stop("'comparison' must be a single name present in 'DEPs_data$Comparison'")
  }
  
  #################################
  # SELECTING SIGNIFICANT PROTEINS
  #################################
  
  significant_proteins <- select_significants(DEPs_data, comparison)
  
  # If there are not significant proteins
  if (nrow(significant_proteins) == 0){
    stop("There are no significant proteins in the comparison '", comparison, "'")
  }
  
  ###################################
  # OBTAINING NON ANNOTATED PROTEINS
  ###################################
  
  non_annotated_analysis <- list()
  
  for (analysis in names(analyzed_data)){
    
    annotated <- select_annotated(analyzed_data[[analysis]])
    keytype <- annotated$keytype
    annotated_genes <- annotated$genes
    
    # If there are any protein with ;
    key_list <- strsplit(as.character(significant_proteins[[keytype]]), ";", fixed = TRUE)
    
    # Proteins without an identifier for this annotation (NA or empty) have no ids left
    # after cleaning, so they are not annotated and are kept
    is_annotated <- vapply(key_list,
                           function(ids){
                             ids <- trimws(ids)
                             ids <- ids[!is.na(ids) & nzchar(ids)]
                             length(ids) > 0 && any(ids %in% annotated_genes)
                           },
                           logical(1))
    
    # Always Protein.IDs column is returned
    non_annotated_analysis[[analysis]] <- unique(significant_proteins$Protein.IDs[!is_annotated])
  }
  
  ###############
  # PROTEINS NOT ANNOTATED IN ANY ANALYSIS
  ###############
  
  if (length(analyzed_data) > 1){
    shared <- Reduce(intersect, non_annotated_analysis)
    
    if (length(shared) == 0){
      shared <- NULL # If every ID has any annotation, shared will be null
    }
    
    non_annotated_analysis["shared"] <- list(shared)
  }

  # Recovering not annotated proteins information
  
  if (length(analyzed_data) > 1){
    not_annotated_ids <- non_annotated_analysis[["shared"]]
  } else {
    not_annotated_ids <- non_annotated_analysis[[1]]
  }
  
  non_annotated_df <- significant_proteins[significant_proteins$Protein.IDs %in% not_annotated_ids, ]
  
  # Relevance of each protein, combining |logFC| and adj.P.Val
  non_annotated_df$Relevance <- calculate_pi_score(non_annotated_df$logFC,
                                                   non_annotated_df$adj.P.Val)
  # https://doi.org/10.1093/bioinformatics/btr671
  non_annotated_df <- non_annotated_df[order(non_annotated_df$Relevance, decreasing = TRUE), ]
  
  ###############
  # RETURNING RESULT
  ###############

  return(non_annotated_df)
}


#' Select the significant proteins of a comparison
#'
#' @param DEPs_data data.frame with the differential expression results. It must
#'   contain the columns `Comparison` and `Change`.
#' @param comp name of the comparison.
#'
#' @return The rows of `DEPs_data` that are `Up` or `Down` in `comp`, with all
#'   their columns.
#'
#' @keywords internal

select_significants <- function(DEPs_data, comp){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (!("Change" %in% names(DEPs_data))){
    stop("Change should be computed to select the significant proteins.")
  }
  if (!("Comparison" %in% names(DEPs_data))){
    stop("'DEPs_data' must contain the column 'Comparison'")
  }
  
  ###############
  # SELECTING SIGNIFICANT PROTEINS
  ###############
  
  significant_positions <- DEPs_data$Comparison %in% comp &
    DEPs_data$Change %in% c("Up", "Down")
  
  significant_proteins <- DEPs_data[significant_positions, ]
  
  return(significant_proteins)
}


#' Select the genes that belong to at least one enriched term
#'
#' @param analysed_data an `enrichResult` object.
#'
#' @return A list with two elements: `keytype`, the name of the column of
#'   `DEPs_data` that contains the same identifiers as the `geneID` column of
#'   `analysed_data` (depends on its `@ontology`), and `genes`, a character vector
#'   with the unique ids found in the `geneID` column.
#'
#' @keywords internal

select_annotated <- function(analysed_data){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (!methods::is(analysed_data, "enrichResult")){
    stop("'analysed_data' must be an enrichResult object")
  }
  
  ###############
  # SELECTING ANNOTATED GENES
  ###############
  
  keytype <- switch(analysed_data@ontology,
                    "MF" = "EntrezID",
                    "BP" = "EntrezID",
                    "CC" = "EntrezID",
                    "KEGG" = "Protein.IDs",
                    "MKEGG" = "Protein.IDs",
                    "WikiPathways" = "EntrezID",
                    "Pathway Commons" = "Gene.Names")
  
  gene_ids <- as.data.frame(analysed_data)$geneID
  
  annotated_genes <- as.character(unique(unlist(strsplit(gene_ids, "/", fixed = TRUE))))
  
  return(list(keytype = keytype, genes = annotated_genes))
}

#' Ranking score combining logFC and adjusted p-value
#'
#' @param logFC numeric vector of log fold changes
#' @param adj_p numeric vector of adjusted p-values
#' @param signed if TRUE the sign of logFC is kept (useful to rank for GSEA)
calculate_pi_score <- function(logFC, adj_p, signed = FALSE){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (length(logFC) != length(adj_p)){
    stop("'logFC' and 'adj_p' must have the same length")
  }
  if (any(adj_p < 0 | adj_p > 1, na.rm = TRUE)){
    stop("'adj_p' must be between 0 and 1")
  }
  
  ###############
  # COMPUTING SCORE
  ###############
  
  score <- abs(logFC) * (-log10(adj_p))
  
  if (signed){
    score <- score * sign(logFC)
  }
  
  return(score)
}

#' Get the NCBI taxonomy id of a species from its name
#'
#' The name is searched in the taxonomy service of UniProt and only an exact match
#' with the scientific or the common name is accepted.
#'
#' @param specie name of the species (e.g. "Homo sapiens" or "human").
#' @param size maximum number of candidates requested to UniProt.
#'
#' @return Numeric NCBI taxonomy id (e.g. 9606).
#'
#' @keywords internal

get_taxa <- function(specie, size = 25){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (!is.character(specie) || length(specie) != 1 || is.na(specie) ||
      !nzchar(trimws(specie))){
    stop("'specie' must be a single non-empty character")
  }
  if (!is.numeric(size) || length(size) != 1 || size < 1){
    stop("'size' must be a positive number")
  }
  
  specie <- trimws(specie)
  
  #If the specie is already a taxID
  if (grepl("^[0-9]+$", specie)){
    return(as.numeric(specie))
  }
  
  ###############
  # SEARCHING THE TAXONOMY IN UNIPROT
  ###############
  
  response <- httr::GET("https://rest.uniprot.org/taxonomy/search",
                        query = list(query = paste0("\"", specie, "\""),
                                     size = size),
                        httr::accept_json())
  
  if (httr::http_error(response)){
    stop("UniProt taxonomy error (", httr::status_code(response), ") searching '", specie, "'")
  }
  
  parsed <- jsonlite::fromJSON(httr::content(response, as = "text", encoding = "UTF-8"),
                               simplifyVector = FALSE)
  results <- parsed$results
  
  if (length(results) == 0){
    stop("No taxonomy found in UniProt for '", specie, "'")
  }
  
  ###############
  # SELECTING THE EXACT MATCH
  ###############
  
  get_text <- function(item, field){
    value <- item[[field]]
    if (is.null(value)) NA_character_ else as.character(value)
  }
  
  taxa_ids <- vapply(results, function(x) as.numeric(x$taxonId), numeric(1))
  scientific <- vapply(results, get_text, character(1), field = "scientificName")
  common <- vapply(results, get_text, character(1), field = "commonName")
  rank <- vapply(results, get_text, character(1), field = "rank")
  
  is_exact <- tolower(scientific) %in% tolower(specie) |
    tolower(common) %in% tolower(specie)
  
  # If there are not exact coincidence taxID
  if (!any(is_exact)){
    candidates <- head(paste0(scientific, " (", taxa_ids, ")"), 5)
    stop("No exact match for '", specie, "'. Candidates: ",
         paste(candidates, collapse = ", "))
  }
  
  taxa_ids <- taxa_ids[is_exact]
  rank <- rank[is_exact]
  
  # If there are more than one taxID, species will be selected
  if (length(taxa_ids) > 1 && any(toupper(rank) %in% "SPECIES")){
    taxa_ids <- taxa_ids[toupper(rank) %in% "SPECIES"]
  }
  
  return(taxa_ids[1])
}


#' Search the STRING interactors of one or more proteins
#'
#' @param protein UniProt accession(s), gene symbol(s) or STRING id(s).
#' @param specie species of the proteins (e.g. "Homo sapiens"). It is converted
#'   inside the function to the NCBI taxonomy id required by STRING.
#'
#' @return The table returned by [get_string_partners()].
#'
#' @keywords internal

search_PPI <- function(protein, specie, ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (!is.character(protein) || length(protein) == 0 || anyNA(protein)){
    stop("'protein' must be a non-empty character vector without NA")
  }
  if (length(specie) != 1 || is.na(specie)){
    stop("'specie' must be a single value")
  }
  
  ###############
  # CONVERTING SPECIE TO TAXA
  ###############
  
  # move it and call it just once
  taxa <- get_taxa(specie)
  
  ###############
  # SEARCHING INTERACTORS
  ###############
  
  protein_interactors <- get_string_partners(protein, species = taxa,
                                             required_score = 700, limit = 20,
                                             network_type = "functional")
  
  return(protein_interactors)
}