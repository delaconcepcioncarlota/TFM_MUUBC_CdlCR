# searching_PPIs.R
#
#' Search the relevant proteins that are not associated to any enriched term
#'
#' @param DEPs_data data.frame with the differential expression results.
#' @param analyzed_data named list of functional analysis results.
#' @param comparison name of the comparison to analyse.
#'
#' @return data.frame with the data of the significant proteins that are not
#'   annotated in any analysis ordered from the highest to the lowest relevance. 
#'   It carries the `se_track` attribute (with `metadata$significant_proteins`
#'   and the step `computing_relevance`).
#'
#' @export

relevance_significant_proteins <- function(DEPs_data, analyzed_data, comparison){
  
  ###############
  # CHECKING ARGS
  ###############
  
  se_track <- attr(analyzed_data, "se_track")
  
  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'analyzed_data' must have an 'se_track' attribute (SummarizedExperiment)")
  }
  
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
  
  significant_proteins <- .select_significants(DEPs_data, comparison)
  
  # If there are not significant proteins
  if (nrow(significant_proteins) == 0){
    stop("There are no significant proteins in the comparison '", comparison, "'")
  }
  
  ###################################
  # OBTAINING NON ANNOTATED PROTEINS
  ###################################
  
  annotated_proteins <- list()
  non_annotated_proteins <- list()
  
  for (analysis in names(analyzed_data)){
    
    annotated <- .select_annotated(analyzed_data[[analysis]])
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
    annotated_proteins[[analysis]] <- unique(significant_proteins$Protein.IDs[is_annotated])
    non_annotated_proteins[[analysis]] <- unique(significant_proteins$Protein.IDs[!is_annotated])
  }
  
  ###############
  # PROTEINS NOT ANNOTATED IN ANY ANALYSIS
  ###############
  
  if (length(analyzed_data) > 1){
    shared <- Reduce(intersect, non_annotated_proteins)
    
    if (length(shared) == 0){
      shared <- NULL # If every ID has any annotation, shared will be null
    }
    
    non_annotated_proteins["shared"] <- list(shared)
  }
  
  # Recovering not annotated proteins information
  
  if (length(analyzed_data) > 1){
    not_annotated_ids <- non_annotated_proteins[["shared"]]
  } else {
    not_annotated_ids <- non_annotated_proteins[[1]]
  }
  
  non_annotated_df <- significant_proteins[significant_proteins$Protein.IDs %in% not_annotated_ids, ]
  
  # Relevance of each protein, combining |logFC| and adj.P.Val
  non_annotated_df$Relevance <- .calculate_pi_score(non_annotated_df$logFC,
                                                    non_annotated_df$adj.P.Val)
  # https://doi.org/10.1093/bioinformatics/btr671
  non_annotated_df <- non_annotated_df[order(non_annotated_df$Relevance, decreasing = TRUE), ]
  
  ##################
  # RETURNING RESULT
  ##################
  
  se_metadata <- S4Vectors::metadata(se_track)
  se_metadata$significant_proteins <- list(annotated_proteins = annotated_proteins,
                                           non_annotated_proteins = non_annotated_proteins)
  
  # If the step already exists it is overwritten
  if ("computing_relevance" %in% names(se_metadata$steps)){
    se_metadata$steps[["computing_relevance"]] <- NULL
  }
  S4Vectors::metadata(se_track) <- se_metadata
  
  S4Vectors::metadata(se_track) <- add_steps(se = se_track,
                                             step = "computing_relevance",
                                             from = "enrichment_analysis",
                                             params = "pi_score")
  
  attr(non_annotated_df, "se_track") <- se_track
  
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

.select_significants <- function(DEPs_data, comp){
  
  ###############
  # CHECKING ARGS
  ###############
  
  if (!("Change" %in% names(DEPs_data))){
    stop("Change should be computed to select the significant proteins.")
  }
  if (!("Comparison" %in% names(DEPs_data))){
    stop("'DEPs_data' must contain the column 'Comparison'")
  }
  
  #################################
  # SELECTING SIGNIFICANT PROTEINS
  #################################
  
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

.select_annotated <- function(analysed_data){
  
  ################
  # CHECKING ARGS
  ################
  
  if (!methods::is(analysed_data, "enrichResult")){
    stop("'analysed_data' must be an enrichResult object")
  }
  
  ############################
  # SELECTING ANNOTATED GENES
  ############################
  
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
#'
#' @return Numeric vector with `|logFC| * -log10(adj_p)`.
#'
#' @keywords internal

.calculate_pi_score <- function(logFC, adj_p){
  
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
  
  return(score)
}


#' Search protein-protein interactions of no-enriched-term associated proteins
#'
#' @param relevance_proteins data.frame with the `se_track` attribute.
#' @param specie species of the data (e.g. "Homo sapiens").
#' @param n_peptides number of top peptides to get the interactors.
#' @param peptide_codes UniProt ID for peptides which should be analyzed
#'
#' @return A list with one element per searched protein, named with its UniProt id.
#'   Each element is a data.frame with the interactors that are annotated in some
#'   analysis and the enriched terms (or `NULL` if there are none). It carries the
#'   `se_track` attribute (with `significant_proteins$interactors` 
#'   and the step `PPIs` in metadata).
#'
#' @export

protein_interactors <- function (relevance_proteins, specie, n_peptides=5, 
                                 peptide_codes = NULL){
  
  ###############
  # CHECKING ARGS
  ###############
  
  se_track <- attr(relevance_proteins, "se_track")
  
  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'relevance_proteins' must have an 'se_track' attribute (SummarizedExperiment)")
  }
  
  if (!is.data.frame(relevance_proteins) ||
      !("Protein.IDs" %in% names(relevance_proteins))){
    stop("'relevance_proteins' must be a data.frame with the column 'Protein.IDs'")
  }
  
  if (!is.numeric(n_peptides) || length(n_peptides) != 1 || is.na(n_peptides) || n_peptides < 1){
    stop("'n_peptides' must be a single positive number")
  }
  
  if (!is.null(peptide_codes) && (!is.character(peptide_codes) || anyNA(peptide_codes))){
    stop("'peptide_codes' must be NULL or a character vector without NA")
  }
  
  protein_annotations <- S4Vectors::metadata(se_track)$protein_annotations
  if (is.null(protein_annotations)){
    stop("'se_track' has no 'protein_annotations' in its metadata")
  }
  
  protein_annotations <- as.data.frame(protein_annotations)
  
  if (!all(c("ProteinGroups", "Gene.Names", "EntrezID") %in% names(protein_annotations))){
    stop("'protein_annotations' must have the columns 'ProteinGroups', 'Gene.Names' and 'EntrezID'")
  }
  
  significant_metadata <- S4Vectors::metadata(se_track)$significant_proteins
  if (is.null(significant_metadata)){
    stop("'se_track' has no 'significant_proteins' in its metadata; run relevance_significant_proteins() first")
  }
  annotated_proteins <- significant_metadata$annotated_proteins
  non_annotated_proteins <- significant_metadata$non_annotated_proteins
  
  # ORA / GSEA analysis results are stored on metadata$results
  enriched_terms <- S4Vectors::metadata(se_track)$results
  if (is.null(enriched_terms)){
    stop("'se_track' has no 'results' in its metadata")
  }
  
  # Has shared is created when there is more than one analysis
  has_shared <- "shared" %in% names(non_annotated_proteins)
  
  if (has_shared){
    not_annotated_ids <- non_annotated_proteins[["shared"]]
  } else {
    not_annotated_ids <- non_annotated_proteins[[1]]
  }
  
  if (!all(relevance_proteins$Protein.IDs %in% not_annotated_ids)){
    warning("Some proteins of 'relevance_proteins' are not in the not annotated proteins of 'se_track'")
  }
  
  ###############################
  # SELECTING PROTEINS TO SEARCH
  ###############################
  
  if (is.null(peptide_codes)){
    candidates <- head(relevance_proteins, n_peptides)
    proteins_to_search <- unique(as.character(candidates$Protein.IDs))
  } else {
    # If peptide_codes is not null, this peptides are selected (could be Protein.IDs, Gene.Names or EntrezID)
    proteins_to_search <- unique(peptide_codes)
  }
  
  
  if (length(proteins_to_search) == 0){
    message("There are no proteins to search")
    return(NULL)
  }
  
  ############################
  # CONVERTING SPECIE TO TAXA
  ############################
  
  # moved from search PPI to here
  taxa <- .get_taxa(specie)
  
  ############################
  # SEARCHING THE INTERACTORS
  ############################
  
  # Parameters used in the STRING search (they are saved in se_track)
  ppi_params <- list(required_score = 700, limit = 20, network_type = "functional")
  
  interactors <- list()
  string_ids <- list()
  
  for (prot in proteins_to_search){
    #tryCatch if some protein is not recognised by STRING returns NULL
    partners <- tryCatch(search_PPI(prot, taxa,
                                    required_score = ppi_params$required_score,
                                    limit = ppi_params$limit,
                                    network_type = ppi_params$network_type),
                         error = function(e){
                           warning("No interactors obtained for '", prot, "': ",
                                   conditionMessage(e))
                           NULL
                         })
    
    interactors[prot] <- list(partners)
    # STRING IDs used for this protein (NULL if STRING did not recognise it)
    string_ids[prot] <- list(attr(partners, "mapping"))
  }
  
  ##########################################################
  # SEARCHING THE ENRICHED TERMS OF THE ANNOTATED INTERACTORS
  ##########################################################
  
  protein_terms <- .interactors_in_terms(interactors, protein_annotations,
                                         annotated_proteins, enriched_terms)
  
  ###############
  # RETURNING RESULT
  ###############
  
  se_metadata <- S4Vectors::metadata(se_track)
  se_metadata$significant_proteins$interactors <- protein_terms
  
  # If the step already exists it is overwritten
  if ("PPIs" %in% names(se_metadata$steps)){
    se_metadata$steps[["PPIs"]] <- NULL
  }
  S4Vectors::metadata(se_track) <- se_metadata
  
  S4Vectors::metadata(se_track) <- add_steps(se = se_track,
                                             step = "PPIs",
                                             from = "non_annotated_proteins",
                                             params = list(specie = specie,
                                                           taxa = taxa,
                                                           n_peptides = n_peptides,
                                                           peptide_codes = peptide_codes,
                                                           proteins_searched = proteins_to_search,
                                                           required_score = ppi_params$required_score,
                                                           limit = ppi_params$limit,
                                                           network_type = ppi_params$network_type,
                                                           string_api_url = .string_api_url,
                                                           string_ids = string_ids))
  
  attr(protein_terms, "se_track") <- se_track
  
  return(protein_terms)
}


#' Get the NCBI taxonomy id of a species from its scientific name
#'
#' The name is searched in the taxonomy service of UniProt and only an exact match
#' with the scientific name is accepted.
#'
#' @param specie scientific name of the species (e.g. "Homo sapiens").
#' @param size maximum number of candidates requested to UniProt.
#'
#' @return Numeric NCBI taxonomy id (e.g. 9606).
#'
#' @keywords internal

.get_taxa <- function(specie, size = 25){
  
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
  
  ####################################
  # SEARCHING THE TAXONOMY IN UNIPROT
  ####################################
  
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
  
  ############################
  # SELECTING THE EXACT MATCH
  ############################
  
  scientific <- vapply(results,
                       function(x) if (is.null(x$scientificName)) NA_character_ else as.character(x$scientificName),
                       character(1))
  
  is_exact <- tolower(scientific) %in% tolower(specie)
  
  # If there are not exact coincidence taxID
  if (!any(is_exact)){
    taxa_ids <- vapply(results, function(x) as.numeric(x$taxonId), numeric(1))
    candidates <- head(paste0(scientific, " (", taxa_ids, ")"), 5)
    stop("No exact match for '", specie, "'. Candidates: ",
         paste(candidates, collapse = ", "),
         ". Please, give the exact scientific name of the species.")
  }
  
  # If there is more than one result with the same name, the first one is used
  return(as.numeric(results[[which(is_exact)[1]]]$taxonId))
}


###############
# STRING API URL
###############

# Stable address of the current (2026/12/01) STRING version (https://string-db.org/api/json/version) 
.string_api_url <- "https://version-12-5.string-db.org/api"


#' Search the STRING interactors of one protein
#'
#' @param protein UniProt accession, gene symbol or STRING id of a single protein.
#' @param taxa NCBI taxonomy id of the species (e.g. 9606).
#' @param required_score minimum combined score of STRING, from 0 to 1000.
#' @param limit maximum number of interactors returned.
#' @param network_type "functional" or "physical".
#'
#' @return A data.frame with one row per interaction, with the columns returned
#'   by STRING (`stringId_A`, `stringId_B`, `preferredName_A`, `preferredName_B`,
#'   `score`...). The mapping used to get the STRING id is saved in
#'   `attr(x, "mapping")`.
#'
#' @export

search_PPI <- function(protein, taxa, required_score = 700, limit = 20,
                       network_type = "functional"){
  
  ################
  # CHECKING ARGS
  ################
  
  if (!is.character(protein) || length(protein) != 1 || is.na(protein) || protein == ""){
    stop("'protein' must be a single non-empty character")
  }
  if (!is.numeric(taxa) || length(taxa) != 1 || is.na(taxa)){
    stop("'taxa' must be a single NCBI taxonomy id")
  }
  if (!is.numeric(required_score) || length(required_score) != 1 ||
      required_score < 0 || required_score > 1000){
    stop("'required_score' must be a number between 0 and 1000")
  }
  if (!is.numeric(limit) || length(limit) != 1 || limit < 1){
    stop("'limit' must be a positive number")
  }
  if (!(network_type %in% c("functional", "physical"))){
    stop("'network_type' must be 'functional' or 'physical'")
  }
  
  #############
  # PARAMETERS
  #############
  
  caller_identity <- "PROA"
  wait <- 1 # STRING asks to wait at least one second between calls
  
  ##################
  # STRING API CALL
  ##################
  
  # One POST to the STRING API, waiting afterwards
  call_string <- function(method, params){
    
    url <- paste(.string_api_url, "tsv", method, sep = "/")
    
    response <- httr::POST(url, body = params, encode = "form")
    Sys.sleep(wait)
    
    # STRING returns 404 when none of the identifiers can be resolved
    if (httr::status_code(response) == 404){
      return(data.frame())
    }
    if (httr::http_error(response)){
      stop("STRING API error (", httr::status_code(response), ") in '", method, "'")
    }
    
    text <- httr::content(response, as = "text", encoding = "UTF-8")
    if (!nzchar(trimws(text))){
      return(data.frame())
    }
    
    utils::read.delim(text = text, quote = "", stringsAsFactors = FALSE)
  }
  
  #############
  # MAPPING ID
  #############
  
  mapping <- call_string("get_string_ids",
                         list(identifiers = protein,
                              species = taxa,
                              echo_query = 1,
                              caller_identity = caller_identity))
  
  if (nrow(mapping) == 0){
    stop("The identifier could not be mapped to a STRING id")
  }
  
  # Best match first
  mapping <- mapping[1, , drop = FALSE]
  
  ###################
  # GETTING PARTNERS
  ###################
  
  protein_interactors <- call_string("interaction_partners",
                                     list(identifiers = mapping$stringId,
                                          species = taxa,
                                          required_score = required_score,
                                          limit = limit,
                                          network_type = network_type,
                                          caller_identity = caller_identity))
  
  # FIX ME: if ascore and escore are zeros, dont take in count this interactors.
  # if the score of ascore or escore is lower than... search something to determine the threshold.

  ###################
  # RETURNING RESULT
  ###################
  
  attr(protein_interactors, "mapping") <- mapping
  
  return(protein_interactors)
}

#' Search the enriched terms of the interactors of each protein
#'
#' @param interactors named list with the STRING interactors of each searched
#'   protein (`NULL` if none were obtained).
#' @param protein_annotations data.frame with the columns `ProteinGroups`,
#'   `Gene.Names` and `EntrezID` (`metadata(se_track)$protein_annotations`).
#' @param annotated_proteins named list with the UniProt ids of the significant
#'   proteins annotated in each analysis (`metadata(se_track)$significant_proteins`).
#' @param enriched_terms list with the ORA / GSEA results (`metadata(se_track)$results`).
#'
#' @return A named list with one element per protein of `interactors`: a data.frame
#'   with the interactors annotated in some analysis and the enriched terms where
#'   they appear (`interactor`, `score`, `analysis`, `ID`, `Description` and
#'   `p.adjust`), or `NULL` if there are none.
#'
#' @keywords internal

.interactors_in_terms <- function(interactors, protein_annotations,
                                  annotated_proteins, enriched_terms){
  
  ################
  # CHECKING ARGS
  ################
  
  if (!is.list(interactors)){
    stop("'interactors' must be a list")
  }
  if (!is.data.frame(protein_annotations) ||
      !all(c("ProteinGroups", "Gene.Names", "EntrezID") %in% names(protein_annotations))){
    stop("'protein_annotations' must be a data.frame with the columns 'ProteinGroups', 'Gene.Names' and 'EntrezID'")
  }
  if (!is.list(annotated_proteins) || is.null(names(annotated_proteins))){
    stop("'annotated_proteins' must be a named list")
  }
  if (!is.list(enriched_terms) || is.null(names(enriched_terms))){
    stop("'enriched_terms' must be a named list")
  }
  
  ############################################################
  # SEARCHING THE ENRICHED TERMS OF THE ANNOTATED INTERACTORS
  ############################################################
  
  # Getting mapping names
  mapping <- data.frame(Protein.IDs = as.character(protein_annotations$ProteinGroups),
                        Gene.Names = as.character(protein_annotations$Gene.Names),
                        EntrezID = as.character(protein_annotations$EntrezID),
                        stringsAsFactors = FALSE)
  mapping <- unique(mapping)
  symbols_list <- strsplit(mapping$Gene.Names, ";", fixed = TRUE)
  
  # UniProt ids annotated in each analysis
  annotated_ids_list <- lapply(annotated_proteins, function(x){
    unique(as.character(x))
  })
  
  # FIX ME:  manage if there are more than one enrichment analysis (ORA or GSEA, now it select the first one)
  term_suffix <- sub("^[^_]+_", "", names(enriched_terms))
  terms_position <- match(names(annotated_proteins), term_suffix)
  names(terms_position) <- names(annotated_proteins)
  
  if (anyNA(terms_position)){
    warning("No result found in the results of 'se_track' for: ",
            paste(names(annotated_proteins)[is.na(terms_position)], collapse = ", "))
  }
  
  protein_terms <- list()
  
  for (prot in names(interactors)){
    
    partners <- interactors[[prot]]
    
    # If there are no interactors
    if (is.null(partners) || nrow(partners) == 0){
      protein_terms[prot] <- list(NULL)
      next
    }
    
    # preferredName_B is the symbol (Gene.Names)
    partner_symbols <- unique(as.character(partners$preferredName_B))
    
    result <- list()
    
    for (symbol in partner_symbols){
      
      rows <- vapply(symbols_list, function(x) symbol %in% trimws(x), logical(1))
      mapped <- mapping[rows, , drop = FALSE]
      
      # If the interactor is not in protein_annotations
      if (nrow(mapped) == 0){
        next
      }
      
      score <- partners$score[match(symbol, partners$preferredName_B)]
      
      for (analysis in names(annotated_proteins)){
        
        # Only interactors annotated in this analysis
        in_analysis <- vapply(strsplit(mapped$Protein.IDs, ";", fixed = TRUE),
                              function(ids) any(trimws(ids) %in% annotated_ids_list[[analysis]]),
                              logical(1))
        mapped_annotated <- mapped[in_analysis, , drop = FALSE]
        if (nrow(mapped_annotated) == 0){
          next
        }
        
        # If there is no result for this analysis (warned before)
        if (is.na(terms_position[[analysis]])){
          next
        }
        
        terms <- .search_terms(mapped_annotated, enriched_terms[[terms_position[[analysis]]]])
        
        if (nrow(terms) > 0){
          result[[length(result) + 1]] <- data.frame(interactor = symbol,
                                                     score = score,
                                                     analysis = analysis,
                                                     terms,
                                                     stringsAsFactors = FALSE,
                                                     row.names = NULL)
        }
      }
    }
    
    if (length(result) > 0){
      protein_terms[prot] <- list(do.call(rbind, result))
    } else {
      protein_terms[prot] <- list(NULL)
    }
  }
  
  return(protein_terms)
}

#' Search the enriched terms that contain some of the given proteins
#'
#' @param mapped data.frame with the identifiers of the proteins (columns
#'   `Protein.IDs`, `Gene.Names` and `EntrezID`).
#' @param enriched_result an `enrichResult` object.
#'
#' @return data.frame with the columns `ID`, `Description` and `p.adjust` of the
#'   terms where at least one of the proteins appears.
#'
#' @keywords internal

.search_terms <- function(mapped, enriched_result){
  
  ########################
  # SELECTING IDENTIFIERS
  ########################
  
  # Column of mapped with the same gene identifiers used by this functional annotation
  gene_column <- switch(enriched_result@ontology,
                        "MF" = "EntrezID",
                        "BP" = "EntrezID",
                        "CC" = "EntrezID",
                        "KEGG" = "Protein.IDs",
                        "MKEGG" = "Protein.IDs",
                        "WikiPathways" = "EntrezID",
                        "Pathway Commons" = "Gene.Names")
  
  ##################
  # SEARCHING TERMS
  ##################
  
  ids <- unique(trimws(unlist(strsplit(as.character(mapped[[gene_column]]), ";", fixed = TRUE))))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  
  terms <- as.data.frame(enriched_result)
  
  in_term <- vapply(strsplit(terms$geneID, "/", fixed = TRUE),
                    function(g) any(ids %in% g),
                    logical(1))
  
  return(terms[in_term, c("ID", "Description", "p.adjust")])
}