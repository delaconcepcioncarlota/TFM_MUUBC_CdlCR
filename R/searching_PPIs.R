# searching_PPIs.R
#
#' Search the relevant proteins that are not associated to any enriched term
#'
#' The DEPs (assay "DEPs") and the ORA / GSEA results (`metadata(se_track)$results`) of `comparison` are used to find the
#' significant proteins (Up or Down) that are not in any enriched term, ordered by relevance (see below). It does not need
#' any other function of the package to be run before.
#'
#' The relevance of a protein is `|logFC| * -log10(adj.P.Val)` (https://doi.org/10.1093/bioinformatics/btr671).
#'
#' @param se_track SummarizedExperiment with the assay "DEPs" and the enrichment results in its metadata.
#' @param comparison name of the comparison to analyse.
#' @param analyses names of the results of `metadata(se_track)$results` to use (`NULL`, all of them).
#'
#' @return The updated `se_track`. The table of the relevant proteins is saved in
#'   `metadata(se_track)$results[["relevance_<comparison>"]]` (data.frame with the significant proteins that are not annotated
#'   in any analysis, ordered from the highest to the lowest relevance). The lists of annotated and non annotated proteins of
#'   each analysis are its attributes `annotated_proteins` and `non_annotated_proteins`, and its attribute `se_track` is the
#'   `se_track` of the ORA / GSEA analysis where it comes from. The step
#'   `computing_relevance_<comparison>` records the analyses and the proteins used.
#'
#' @export

relevance_significant_proteins <- function(se_track, comparison, analyses = NULL){

  ###############
  # CHECKING ARGS
  ###############

  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment")
  }

  # ORA / GSEA analysis results are stored on metadata$results
  analyzed_data <- S4Vectors::metadata(se_track)$results
  if (is.null(analyzed_data) || length(analyzed_data) == 0 ||
      is.null(names(analyzed_data)) || any(names(analyzed_data) == "")){
    stop("'se_track' has no named 'results' in its metadata")
  }

  # Only the enrichResult and gseaResult objects of the results are used (their genes are the core_enrichment ones in gseaResult)
  is_enrich <- vapply(analyzed_data,
                      function(x) methods::is(x, "enrichResult") || methods::is(x, "gseaResult"),
                      logical(1))
  analyzed_data <- analyzed_data[is_enrich]
  if (!is.null(analyses)){
    analyzed_data <- analyzed_data[intersect(names(analyzed_data), analyses)]
  }
  if (length(analyzed_data) == 0){
    stop("'se_track' has no enrichResult or gseaResult objects in its results")
  }

  DEPs_data <- .get_DEPs(se_track)
  required_cols <- c("Protein.IDs", "Comparison", "Gene.Names", "EntrezID",
                     "logFC", "adj.P.Val", "Change")
  missing_cols <- setdiff(required_cols, names(DEPs_data))
  if (length(missing_cols) > 0){
    stop("'DEPs' lacks these columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!is.character(comparison) || length(comparison) != 1 ||
      !(comparison %in% DEPs_data$Comparison)){
    stop("'comparison' must be a single name present in 'DEPs$Comparison'")
  }

  ##########################################
  # SELECTING THE ANALYSES OF THE COMPARISON
  ##########################################

  analyses_index <- parse_enrichment_names(names(analyzed_data))
  analyses_comp  <- analyses_index$name[analyses_index$comparison == comparison]

  if (length(analyses_comp) == 0){
    stop("There are no functional analyses of the comparison '", comparison, "' in 'analyzed_data'")
  }
  analyzed_data <- analyzed_data[analyses_comp]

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

  annotated              <- .annotated_lists(significant_proteins, analyzed_data)
  annotated_proteins     <- annotated$annotated
  non_annotated_proteins <- annotated$non_annotated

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
  rownames(non_annotated_df) <- NULL

  # The lists of annotated proteins of each analysis are kept with the table
  attr(non_annotated_df, "annotated_proteins")     <- annotated_proteins
  attr(non_annotated_df, "non_annotated_proteins") <- non_annotated_proteins
  # The se_track of the ORA / GSEA analysis where the table comes from (the first analysis that has it;
  # if none has it, the se_track received)
  origin <- NULL
  for (x in analyzed_data){
    origin <- attr(x, "se_track")
    if (!is.null(origin)) break
  }
  attr(non_annotated_df, "se_track") <- if (is.null(origin)) se_track else origin

  ##################
  # RETURNING RESULT
  ##################

  # The table is the result of this function (one per comparison, it is overwritten if it already exists)
  se_metadata <- S4Vectors::metadata(se_track)
  if (is.null(se_metadata$results)){
    se_metadata$results <- list()
  }
  se_metadata$results[[paste0("relevance_", comparison)]] <- non_annotated_df
  S4Vectors::metadata(se_track) <- se_metadata

  # The step records which analyses (type of enrichment and comparison) and which proteins were used
  se_track <- .record_step(se_track,
                           step = paste0("computing_relevance_", comparison),
                           from = "enrichment_analysis",
                           params = list(score = "pi_score",
                                         comparison = comparison,
                                         analyses = names(analyzed_data),
                                         n_significant = length(unique(significant_proteins$Protein.IDs)),
                                         proteins = as.character(non_annotated_df$Protein.IDs)))

  return(se_track)
}


#' Annotated and non annotated significant proteins of each analysis
#'
#' @param significant_proteins data.frame with the significant proteins (see `.select_significants()`).
#' @param analyzed_data named list of `enrichResult` / `gseaResult` objects.
#'
#' @return A list with `annotated` and `non_annotated`: named lists (one element per analysis) with the `Protein.IDs`
#'   of the significant proteins that are, or are not, in some enriched term of the analysis.
#'
#' @keywords internal

.annotated_lists <- function(significant_proteins, analyzed_data){

  annotated_proteins     <- list()
  non_annotated_proteins <- list()

  for (analysis in names(analyzed_data)){

    annotated       <- .select_annotated(analyzed_data[[analysis]])
    keytype         <- annotated$keytype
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
    annotated_proteins[[analysis]]     <- unique(significant_proteins$Protein.IDs[is_annotated])
    non_annotated_proteins[[analysis]] <- unique(significant_proteins$Protein.IDs[!is_annotated])
  }

  list(annotated = annotated_proteins, non_annotated = non_annotated_proteins)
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


#' Ontology (or database) of an enrichment result
#'
#' @param x an `enrichResult` or `gseaResult` object.
#'
#' @return Character, the `@ontology` of an enrichResult or the `@setType` of a gseaResult.
#'
#' @keywords internal

.res_ontology <- function(x){
  if (methods::is(x, "gseaResult")) as.character(x@setType) else as.character(x@ontology)
}


#' Column of the table of results with the genes of each term
#'
#' @param x an `enrichResult` or `gseaResult` object.
#'
#' @return `"geneID"` for an enrichResult and `"core_enrichment"` for a gseaResult.
#'
#' @keywords internal

.res_gene_column <- function(x){
  if (methods::is(x, "gseaResult")) "core_enrichment" else "geneID"
}


#' Column of the DEPs table with the identifiers used by a functional annotation
#'
#' @param ontology `@ontology` of the result (see `.res_ontology()`).
#'
#' @return Name of the column (`EntrezID`, `Protein.IDs` or `Gene.Names`).
#'
#' @keywords internal

.ontology_id_column <- function(ontology){

  id_column <- switch(ontology,
                      "MF" = "EntrezID",
                      "BP" = "EntrezID",
                      "CC" = "EntrezID",
                      "KEGG" = "Protein.IDs",
                      "MKEGG" = "Protein.IDs",
                      "WikiPathways" = "EntrezID",
                      "Pathway Commons" = "Gene.Names",
                      NULL)

  if (is.null(id_column)){
    stop("Unknown ontology '", ontology, "': the column with its identifiers is not defined")
  }

  return(id_column)
}


#' Select the genes that belong to at least one enriched term
#'
#' @param analysed_data an `enrichResult` (or `gseaResult`) object.
#'
#' @return A list with two elements: `keytype`, the name of the column of
#'   `DEPs_data` that contains the same identifiers as the `geneID` column of
#'   `analysed_data` (depends on its `@ontology`), and `genes`, a character vector
#'   with the unique ids found in the `geneID` column (`core_enrichment` for a gseaResult).
#'
#' @keywords internal

.select_annotated <- function(analysed_data){

  ################
  # CHECKING ARGS
  ################

  if (!methods::is(analysed_data, "enrichResult") && !methods::is(analysed_data, "gseaResult")){
    stop("'analysed_data' must be an enrichResult or a gseaResult object")
  }

  ############################
  # SELECTING ANNOTATED GENES
  ############################

  keytype <- .ontology_id_column(.res_ontology(analysed_data))

  gene_ids <- as.data.frame(analysed_data)[[.res_gene_column(analysed_data)]]

  annotated_genes <- as.character(unique(unlist(strsplit(gene_ids, "/", fixed = TRUE))))

  return(list(keytype = keytype, genes = annotated_genes))
}



#' DEPs table stored in se_track
#'
#' @param se_track SummarizedExperiment with the assay "DEPs".
#'
#' @return data.frame with the DEPs.
#'
#' @keywords internal

.get_DEPs <- function(se_track){
  
  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment")
  }
  if (!("DEPs" %in% SummarizedExperiment::assayNames(se_track))){
    stop("'se_track' has no assay named 'DEPs'")
  }
  
  as.data.frame(SummarizedExperiment::assay(se_track, "DEPs"))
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


#' Search protein-protein interactions of the most relevant proteins
#'
#' It only needs `se_track` (the DEPs, the enrichment results of the comparison and `protein_annotations`). The candidate
#' proteins are the `peptide_codes` given or, if they are not given, the proteins of the table
#' `metadata(se_track)$results[["relevance_<comparison>"]]` ([relevance_significant_proteins()]; if the table does not exist
#' it is computed).
#'
#' The candidates are searched in STRING one by one, following their relevance (from the highest to the lowest), until `n_proteins`
#' of them have PPIs (at most `max_candidates` proteins are searched; the next protein is only searched if it is needed). A protein
#' has PPIs when some of its interactors belongs to an enriched GO term (any GO analysis of the comparison). If the protein has no
#' interactors, or none of them is in an enriched GO term, it has no PPIs (`PPIs` is `NULL` and the reason is in `no_PPI_reason`).
#' The proteins without PPIs are kept in order of relevance. If there are less than `n_proteins`
#' proteins with PPIs, the result has the proteins with PPIs and, until `n_proteins`, the most relevant proteins without PPIs.
#' If `peptide_codes` is given, only those proteins are searched and all of them are returned.
#'
#' The result of each protein is saved in `metadata(se_track)$results[["<comparison>_<GeneName>"]]`: the element `PPIs` is the
#' table of interactors (`NULL` if the protein has no PPIs; the reason is in `no_PPI_reason`). The table is the one used to know which interactors belong
#' to an enriched term. Its attributes have the rest of the information: `string_id`, `PPI_criterion`, `interactors_GO`,
#' `interactions` and `network` (downloaded from STRING). The elements `protein`,
#' `gene` and `comparison` identify the protein. The GO terms, the HPP information and AlphaFun are added to the same element by
#' [protein_GO_terms()], [protein_HPP_info()] and [protein_AlphaFun()], which are independent of this function.
#'
#' For each protein a step `PPIs_<comparison>_<GeneName>` records the protein, the comparison, the enrichment analyses used and
#' the parameters.
#'
#' @param se_track SummarizedExperiment with the assay "DEPs", the enrichment results and `protein_annotations`.
#' @param comparison name of the comparison.
#' @param specie scientific name of the species (`NULL`, it is taken from the steps of `se_track`: `species_used`).
#' @param n_proteins number of proteins that are returned (the proteins with PPIs and, if there are not enough, the most
#'   relevant ones without PPIs).
#' @param peptide_codes UniProt IDs (`Protein.IDs` of the DEPs) of the proteins that should be analysed. If it is
#'   not `NULL`, only these proteins are searched (all of them are returned).
#' @param required_score minimum combined score of STRING, from 0 to 1000.
#' @param limit maximum number of interactors of each protein.
#' @param network_type "functional" or "physical".
#' @param OrgDb OrgDb package used to search the GO terms of the interactors (`NULL`, it is chosen from `specie`).
#' @param max_candidates maximum number of proteins searched in STRING.
#' @param verbose if `TRUE` a progress bar is shown.
#'
#' @return The updated `se_track`. Use [get_PPIs()] to read the results.
#'
#' @export

protein_interactors <- function(se_track, comparison, specie = NULL,
                                n_proteins = 5, peptide_codes = NULL,
                                required_score = 700, limit = 20,
                                network_type = "functional",
                                OrgDb = NULL,
                                max_candidates = 50, verbose = TRUE){

  ################
  # CHECKING ARGS
  ################

  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment")
  }

  DEPs_data <- .get_DEPs(se_track)
  if (!all(c("Protein.IDs", "Gene.Names", "Comparison", "logFC", "Change") %in% names(DEPs_data))){
    stop("'DEPs' must have the columns 'Protein.IDs', 'Gene.Names', 'Comparison', 'logFC' and 'Change'")
  }

  if (!is.character(comparison) || length(comparison) != 1 ||
      !(comparison %in% DEPs_data$Comparison)){
    stop("'comparison' must be a single name present in 'DEPs$Comparison'")
  }

  specie <- .species_of(se_track, specie)
  if (is.null(specie)){
    stop("'specie' is needed and it was not found in the steps of 'se_track'")
  }

  if (!is.numeric(n_proteins) || length(n_proteins) != 1 || is.na(n_proteins) || n_proteins < 1){
    stop("'n_proteins' must be a single positive number")
  }
  if (!is.numeric(max_candidates) || length(max_candidates) != 1 || max_candidates < 1){
    stop("'max_candidates' must be a single positive number")
  }

  if (!is.null(peptide_codes) && (!is.character(peptide_codes) || anyNA(peptide_codes))){
    stop("'peptide_codes' must be NULL or a character vector without NA")
  }

  protein_annotations <- S4Vectors::metadata(se_track)$protein_annotations
  if (is.null(protein_annotations)){
    stop("'se_track' has no 'protein_annotations' in its metadata")
  }
  protein_annotations <- as.data.frame(protein_annotations)
  if (!all(c("Protein.IDs", "Gene.Names", "EntrezID") %in% names(protein_annotations))){
    stop("'protein_annotations' must have the columns 'Protein.IDs', 'Gene.Names' and 'EntrezID'")
  }

  ###################################
  # ENRICHMENT RESULTS OF THE COMPARISON
  ###################################

  # ORA / GSEA analysis results are stored on metadata$results
  stored <- S4Vectors::metadata(se_track)$results
  if (is.null(stored) || length(stored) == 0){
    stop("'se_track' has no 'results' in its metadata")
  }

  is_enrich <- vapply(stored,
                      function(x) methods::is(x, "enrichResult") || methods::is(x, "gseaResult"),
                      logical(1))
  enriched_terms <- stored[is_enrich]

  analyses_index <- if (length(enriched_terms) > 0) parse_enrichment_names(names(enriched_terms)) else NULL
  analyses_comp  <- if (is.null(analyses_index)) character(0) else analyses_index$name[analyses_index$comparison == comparison]
  if (length(analyses_comp) == 0){
    stop("There are no functional analyses (enrichResult or gseaResult) of the comparison '", comparison, "' in 'se_track'")
  }
  enriched_terms <- enriched_terms[analyses_comp]

  # Proteins annotated in each analysis (the interactors are compared with the enriched terms of these analyses)
  annotated_proteins <- .annotated_lists(.select_significants(DEPs_data, comparison), enriched_terms)$annotated

  ###############################
  # SELECTING PROTEINS TO SEARCH
  ###############################

  if (is.null(peptide_codes)){
    # The relevant proteins are taken from the results, or computed if they were not
    relevance_name <- paste0("relevance_", comparison)
    if (is.null(stored[[relevance_name]])){
      se_track <- relevance_significant_proteins(se_track, comparison, analyses = analyses_comp)
    }
    relevance_proteins <- S4Vectors::metadata(se_track)$results[[relevance_name]]
    if (!is.data.frame(relevance_proteins) || !("Protein.IDs" %in% names(relevance_proteins))){
      stop("The result '", relevance_name, "' of 'se_track' is not a table with the column 'Protein.IDs'")
    }
    proteins_to_search <- utils::head(unique(as.character(relevance_proteins$Protein.IDs)), max_candidates)
    fill_up <- TRUE
  } else {
    proteins_to_search <- unique(peptide_codes)
    fill_up <- FALSE
  }

  if (length(proteins_to_search) == 0){
    warning("There are no proteins to search in '", comparison, "'", call. = FALSE)
    return(se_track)
  }

  taxa <- .get_taxa(specie)
  DEPs_comp <- DEPs_data[DEPs_data$Comparison == comparison, , drop = FALSE]

  ################################################
  # SEARCHING PPIs (until n_proteins have them)
  ################################################

  # A protein has PPIs if some interactor is in an enriched GO term

  with_ppi    <- list()       # proteins with PPIs: some interactor in an enriched GO term)
  without_ppi <- list()       # proteins without PPIs: protein id -> reason
  # The bar counts the proteins with PPIs found, not the candidates
  # The number of proteins searched so far is shown next to the bar
  tick <- .ppi_bar(if (fill_up) n_proteins 
                   else length(proteins_to_search), verbose)

  for (prot in proteins_to_search){

    if (fill_up && length(with_ppi) >= n_proteins){
      break # The search stops when the target is reached. 
    }

    tick(prot, advance = !fill_up)

    # A protein group could have several accessions (P1;P2) -> the first one is searched
    accession <- trimws(strsplit(prot, ";", fixed = TRUE)[[1]][1])

    partners <- tryCatch(search_PPI(accession, taxa,
                                    required_score = required_score,
                                    limit = limit,
                                    network_type = network_type),
                         error = function(e){
                           without_ppi[[prot]] <<- conditionMessage(e)
                           NULL
                         })

    if (is.null(partners)){
      next
    }
    if (nrow(partners) == 0){
      without_ppi[[prot]] <- "STRING returned no interactors"
      next
    }

    mapping <- attr(partners, "mapping")

    # Enriched terms of the interactors (all the analyses of the comparison)
    protein_terms <- .interactors_in_terms(stats::setNames(list(partners), prot),
                                           protein_annotations, annotated_proteins, enriched_terms)[[prot]]

    # The protein has PPIs only if some interactor is in an enriched GO term
    go_rows <- if (is.null(protein_terms)) NULL else protein_terms[grepl("^(ORA|GSEA)_GO_", protein_terms$analysis), , drop = FALSE]
    enriched_go <- !is.null(go_rows) && nrow(go_rows) > 0

    # No interactor in an enriched GO term -> no PPIs (the GO term and the HPP information of the protein itself
    # are searched afterwards, only for the selected proteins). The interactors are not searched in the data or in GO any more
    if (!enriched_go){
      without_ppi[[prot]] <- "no interactor is enriched in a GO term"
      next
    }

    in_data <- .symbols_in_data(unique(as.character(partners$preferredName_B)), DEPs_comp)

    # Interactions between the protein and its interactors (extra STRING call)
    network <- tryCatch(.string_network(c(mapping$stringId, as.character(partners$stringId_B)),
                                        taxa, required_score, network_type),
                        error = function(e){
                          warning("No interactions between the interactors of '", prot, "': ",
                                  conditionMessage(e), call. = FALSE)
                          data.frame()
                        })

    ppi_table <- .ppi_table(prot, mapping, partners, in_data, protein_terms)

    # KEGG pathways and modules where the protein and some interactor of the data are together.
    # The membership is downloaded just once (see .kegg_membership())
    row_prot    <- DEPs_comp[DEPs_comp$Protein.IDs == prot, , drop = FALSE]
    shared_kegg <- .shared_kegg(if (nrow(row_prot) > 0 && "EntrezID" %in% names(row_prot)) as.character(row_prot$EntrezID[1]) else NA_character_,
                                as.character(mapping$preferredName), in_data, specie, verbose)

    with_ppi[[prot]] <- list(string_id = as.character(mapping$stringId),
                             gene = as.character(mapping$preferredName),
                             interactions = partners,
                             network = network,
                             interactors_GO = NULL,
                             PPI_criterion = "enriched_GO",
                             interactors_table = ppi_table,
                             shared_KEGG = shared_kegg)
    if (fill_up) tick(advance = TRUE)
  }
  tick(finish = TRUE)

  ###############################################
  # COMPLETING WITH THE MOST RELEVANT WITHOUT PPIs
  ###############################################

  # The proteins without PPIs are in order of relevance. Only the 'n_proteins - n' first ones are kept
  # (all of them if peptide_codes is given)
  selected_without <- names(without_ppi)
  if (fill_up){
    selected_without <- utils::head(selected_without, max(n_proteins - length(with_ppi), 0))
  }

  if (length(with_ppi) == 0){
    warning("No protein with PPIs was found for '", comparison, "'", call. = FALSE)
  } else if (fill_up && length(with_ppi) < n_proteins){
    warning("Only ", length(with_ppi), " proteins with PPIs were found for '",
            comparison, "' (", n_proteins, " requested): the rest are the most relevant proteins without PPIs",
            call. = FALSE)
  }

  ###################
  # SAVING RESULTS
  ###################

  selected <- c(names(with_ppi), selected_without)

  # A new automatic selection replaces the previous one (the proteins of an old selection are removed)
  if (fill_up){
    se_metadata <- S4Vectors::metadata(se_track)
    old <- names(.selected_entries(se_track, comparison))
    se_metadata$results[old] <- NULL
    S4Vectors::metadata(se_track) <- se_metadata
  }

  for (prot in selected){

    accession <- trimws(strsplit(prot, ";", fixed = TRUE)[[1]][1])
    row <- DEPs_comp[DEPs_comp$Protein.IDs == prot, , drop = FALSE]
    has_ppi <- prot %in% names(with_ppi)

    gene <- if (has_ppi) with_ppi[[prot]]$gene else if (nrow(row) > 0) trimws(strsplit(as.character(row$Gene.Names[1]), ";")[[1]][1]) else NA_character_
    key  <- .gene_key(gene, prot)

    # The table of interactors is the result (NULL if the protein has no PPIs, then the reason is saved apart);
    # the rest of the information is kept in its attributes
    ppi_df <- NULL
    if (has_ppi){
      ppi_df <- with_ppi[[prot]]$interactors_table
      attr(ppi_df, "string_id")      <- with_ppi[[prot]]$string_id
      attr(ppi_df, "PPI_criterion")  <- with_ppi[[prot]]$PPI_criterion
      attr(ppi_df, "interactors_GO") <- with_ppi[[prot]]$interactors_GO
      attr(ppi_df, "interactions")   <- with_ppi[[prot]]$interactions
      attr(ppi_df, "network")        <- with_ppi[[prot]]$network
      attr(ppi_df, "shared_KEGG")    <- with_ppi[[prot]]$shared_KEGG
    }
    
    se_track <- .set_protein_result(se_track, .result_name(comparison, key), field = "PPIs", value = ppi_df,
                                    protein = prot, gene = gene, comparison = comparison)
    se_track <- .set_protein_result(se_track, .result_name(comparison, key), field = "no_PPI_reason",
                                    value = if (has_ppi) NULL else without_ppi[[prot]],
                                    protein = prot, gene = gene, comparison = comparison)
    
    se_track <- .record_step(se_track,
                             step = paste0("PPIs_", comparison, "_", key),
                             from = "DEPs",
                             params = list(protein = prot,
                                           gene = gene,
                                           comparison = comparison,
                                           analyses = analyses_comp,
                                           specie = specie,
                                           taxa = taxa,
                                           has_PPI = has_ppi,
                                           PPI_criterion = if (has_ppi) with_ppi[[prot]]$PPI_criterion else NA_character_,
                                           n_proteins = n_proteins,
                                           peptide_codes = peptide_codes,
                                           max_candidates = max_candidates,
                                           required_score = required_score,
                                           limit = limit,
                                           network_type = network_type,
                                           string_api_url = .string_api_url,
                                           string_id = if (has_ppi) with_ppi[[prot]]$string_id else NA_character_,
                                           OrgDb = OrgDb))
  }

  return(se_track)
}


#' Progress bar of the PPIs search
#'
#' @param total number of ticks.
#' @param verbose if `FALSE` nothing is shown.
#'
#' @return A function with one argument (the protein) that advances the bar.
#'
#' @keywords internal

.ppi_bar <- function(total, verbose){

  if (!verbose){
    return(function(protein = NULL, advance = FALSE, finish = FALSE) invisible(NULL))
  }

  if (!requireNamespace("progress", quietly = TRUE) || !requireNamespace("crayon", quietly = TRUE)){
    warning("Packages 'progress' and 'crayon' are needed to show the progress bar. ",
            "Install them with: install.packages(c('progress', 'crayon'))", call. = FALSE)
    return(function(protein = NULL, advance = FALSE, finish = FALSE) invisible(NULL))
  }

  # FIX ME: the bar advances only when 'advance' is TRUE; every call with a protein counts it as searched
  pb <- progress::progress_bar$new(
    format = paste0(crayon::cyan("STRING PPIs"), " [:bar] ", crayon::bold(":current/:total"), " ",
                    crayon::silver("(:searched searched) :protein")),
    total = max(total, 1), width = 70, clear = FALSE)

  searched <- 0
  last     <- ""

  function(protein = NULL, advance = FALSE, finish = FALSE){
    # finish = TRUE closes the bar even if it did not reach the total. 
    # Fewer proteins with PPIs than requested.
    if (finish){
      if (!pb$finished) pb$terminate()
      return(invisible(NULL))
    }
    if (!is.null(protein)){
      searched <<- searched + 1
      last     <<- protein
    }
    if (!pb$finished) pb$tick(len = as.numeric(advance), tokens = list(searched = searched, protein = last))
    invisible(NULL)
  }
}


#' Look for symbols in the DEPs table of a comparison
#'
#' @param symbols character vector of gene symbols.
#' @param DEPs_comp rows of the DEPs table of one comparison.
#'
#' @return data.frame with `Interactor`, `In_data`, `logFC` and `Change`.
#'
#' @keywords internal

.symbols_in_data <- function(symbols, DEPs_comp){

  symbols_list <- strsplit(as.character(DEPs_comp$Gene.Names), ";", fixed = TRUE)

  position <- vapply(symbols,
                     function(s){
                       hit <- which(vapply(symbols_list, function(x) s %in% trimws(x), logical(1)))
                       if (length(hit) == 0) NA_integer_ else hit[1]
                     },
                     integer(1))

  data.frame(Interactor = symbols,
             In_data = !is.na(position),
             logFC = DEPs_comp$logFC[position],
             Change = as.character(DEPs_comp$Change[position]),
             EntrezID = if ("EntrezID" %in% names(DEPs_comp)) as.character(DEPs_comp$EntrezID[position]) else NA_character_,
             stringsAsFactors = FALSE,
             row.names = NULL)
}


#' Table of the interactors of one protein
#'
#' @param prot UniProt id (or protein group) of the searched protein.
#' @param mapping STRING mapping of the protein (`attr(partners, "mapping")`).
#' @param partners interactors returned by [search_PPI()].
#' @param in_data output of `.symbols_in_data()`.
#' @param protein_terms output of `.interactors_in_terms()` for this protein (or `NULL`).
#' @param interactors_GO output of `.interactors_GO_terms()` (or `NULL`).
#'
#' @return data.frame with one row per interactor.
#'
#' @keywords internal

.ppi_table <- function(prot, mapping, partners, in_data, protein_terms, interactors_GO = NULL){

  score <- partners$score[match(in_data$Interactor, partners$preferredName_B)]

  terms <- rep(NA_character_, nrow(in_data))
  if (!is.null(protein_terms) && nrow(protein_terms) > 0){
    collapsed <- tapply(paste0(protein_terms$Description, " (", protein_terms$ID, ")"),
                        protein_terms$interactor,
                        function(x) paste(unique(x), collapse = ";"))
    terms <- as.character(collapsed[in_data$Interactor])
  }

  # The most specific enriched term of each interactor (the one with the fewest genes; if there is a tie, the one with the smallest
  # p.adjust): its name and its ID in two columns.
  # 'Enriched_terms' keeps all the terms
  specific_term    <- rep(NA_character_, nrow(in_data))
  specific_term_id <- rep(NA_character_, nrow(in_data))
  if (!is.null(protein_terms) && nrow(protein_terms) > 0){
    n_genes <- if ("n_genes" %in% names(protein_terms)) protein_terms$n_genes else rep(NA_real_, nrow(protein_terms))
    for (i in seq_len(nrow(in_data))){
      rows <- which(protein_terms$interactor == in_data$Interactor[i])
      if (length(rows) == 0) next
      best <- rows[order(ifelse(is.na(n_genes[rows]), Inf, n_genes[rows]), protein_terms$p.adjust[rows])][1]
      specific_term[i]    <- as.character(protein_terms$Description[best])
      specific_term_id[i] <- as.character(protein_terms$ID[best])
    }
  }

  # Specific GO terms of the significant interactors (only searched if no interactor is enriched in GO)
  specific_go <- rep(NA_character_, nrow(in_data))
  if (!is.null(interactors_GO) && nrow(interactors_GO) > 0){
    collapsed <- tapply(paste0(interactors_GO$Description, " (", interactors_GO$ID, ")"),
                        interactors_GO$Interactor,
                        function(x) paste(unique(x), collapse = ";"))
    specific_go <- as.character(collapsed[in_data$Interactor])
  }
  
  out <- data.frame(Protein = prot,
                    Gene = as.character(mapping$preferredName),
                    Interactor = in_data$Interactor,
                    Score = score,
                    In_data = in_data$In_data,
                    logFC = in_data$logFC,
                    Change = in_data$Change,
                    Specific_term = specific_term,
                    Specific_term_ID = specific_term_id,
                    Enriched_terms = terms,
                    Specific_GO = specific_go,
                    stringsAsFactors = FALSE,
                    row.names = NULL)

  out[order(-out$Score), , drop = FALSE]
}



#' GO terms of the significant interactors of a protein
#'
#' @param significant output of `.symbols_in_data()` filtered to the significant interactors.
#' @param specie scientific name of the species.
#' @param OrgDb OrgDb package (`NULL`, it is chosen from `specie`).
#'
#' @return data.frame with `Interactor`, `ONTOLOGY`, `ID`, `Description` and `n_genes` (`NULL` if there are none).
#'
#' @keywords internal

.interactors_GO_terms <- function(significant, specie, OrgDb = NULL){
  
  terms <- lapply(seq_len(nrow(significant)), function(i){
    go <- tryCatch(specific_GO_terms(significant$EntrezID[i], specie, OrgDb = OrgDb),
                   error = function(e){
                     warning("GO terms of '", significant$Interactor[i], "' could not be obtained: ",
                             conditionMessage(e), call. = FALSE)
                     NULL
                   })
    if (is.null(go) || nrow(go) == 0) return(NULL)
    cbind(Interactor = significant$Interactor[i], go)
  })
  
  terms <- do.call(rbind, terms)
  if (is.null(terms)) NULL else terms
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
  
  ################################################
  # COMMON SPECIES (no internet connection needed)
  ################################################
  
  # (rest.uniprot.org can be blocked in some networks). Check them if you add more species.
  common_taxa <- c("homo sapiens" = 9606, "mus musculus" = 10090, "rattus norvegicus" = 10116,
                   "bos taurus" = 9913, "sus scrofa" = 9823, "gallus gallus" = 9031,
                   "danio rerio" = 7955, "drosophila melanogaster" = 7227,
                   "caenorhabditis elegans" = 6239, "saccharomyces cerevisiae" = 4932,
                   "arabidopsis thaliana" = 3702)
  if (tolower(specie) %in% names(common_taxa)){
    return(unname(common_taxa[tolower(specie)]))
  }
  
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


#' One call to the STRING API
#'
#' @param method STRING method (`get_string_ids`, `interaction_partners`, `network`...).
#' @param params named list with the parameters of the call.
#' @param wait seconds to wait after the call (STRING asks at least one second).
#'
#' @return data.frame with the TSV returned by STRING (empty if nothing was found).
#'
#' @keywords internal

.call_string <- function(method, params, wait = 1){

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
  # MAPPING ID
  #############

  mapping <- .call_string("get_string_ids",
                          list(identifiers = protein,
                               species = taxa,
                               echo_query = 1,
                               caller_identity = "PROA"))

  if (nrow(mapping) == 0){
    stop("The identifier could not be mapped to a STRING id")
  }

  # Best match first
  mapping <- mapping[1, , drop = FALSE]

  ###################
  # GETTING PARTNERS
  ###################

  protein_interactors <- .call_string("interaction_partners",
                                      list(identifiers = mapping$stringId,
                                           species = taxa,
                                           required_score = required_score,
                                           limit = limit,
                                           network_type = network_type,
                                           caller_identity = "PROA"))

  # if the score of ascore or escore is lower than... search something to determine the threshold.

  ###################
  # RETURNING RESULT
  ###################

  attr(protein_interactors, "mapping") <- mapping

  return(protein_interactors)
}


#' Search the interactions among a set of STRING proteins
#'
#' Used to draw the full network: besides the interactions of the searched protein, the
#' interactions between its interactors are needed.
#'
#' @param string_ids STRING ids of the proteins.
#' @param taxa NCBI taxonomy id of the species.
#' @param required_score minimum combined score of STRING, from 0 to 1000.
#' @param network_type "functional" or "physical".
#'
#' @return data.frame with one row per interaction (columns of the STRING `network`
#'   method), empty if there are none.
#'
#' @keywords internal

.string_network <- function(string_ids, taxa, required_score = 700, network_type = "functional"){

  string_ids <- unique(string_ids[!is.na(string_ids) & nzchar(string_ids)])

  if (length(string_ids) < 2){
    return(data.frame())
  }

  edges <- .call_string("network",
                        list(identifiers = paste(string_ids, collapse = "\r"),
                             species = taxa,
                             required_score = required_score,
                             network_type = network_type,
                             caller_identity = "PROA"))

  if (nrow(edges) > 0){
    # STRING gives each pair in both directions in some versions: only one is kept
    key <- paste(pmin(edges$stringId_A, edges$stringId_B), pmax(edges$stringId_A, edges$stringId_B))
    edges <- edges[!duplicated(key), , drop = FALSE]
  }

  return(edges)
}



#' Search the enriched terms of the interactors of each protein
#'
#' @param interactors named list with the STRING interactors of each searched
#'   protein (`NULL` if none were obtained).
#' @param protein_annotations data.frame with the columns `Protein.IDs`,
#'   `Gene.Names` and `EntrezID` (`metadata(se_track)$protein_annotations`).
#' @param annotated_proteins named list with the UniProt ids of the significant
#'   proteins annotated in each analysis (see `.annotated_lists()`).
#'   Its names are the names of the analyses of `enriched_terms`.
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
      !all(c("Protein.IDs", "Gene.Names", "EntrezID") %in% names(protein_annotations))){
    stop("'protein_annotations' must be a data.frame with the columns 'Protein.IDs', 'Gene.Names' and 'EntrezID'")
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
  mapping <- data.frame(Protein.IDs = as.character(protein_annotations$Protein.IDs),
                        Gene.Names = as.character(protein_annotations$Gene.Names),
                        EntrezID = as.character(protein_annotations$EntrezID),
                        stringsAsFactors = FALSE)
  mapping <- unique(mapping)
  symbols_list <- strsplit(mapping$Gene.Names, ";", fixed = TRUE)

  # UniProt ids annotated in each analysis
  annotated_ids_list <- lapply(annotated_proteins, function(x){
    unique(as.character(x))
  })

  # The names of annotated_proteins are the full names of the analyses (e.g. ORA_GO_BP_<comparison>), the same
  # as names(metadata(se_track)$results), so they are matched directly. ORA and GSEA analyses are both taken in count
  analyses <- names(annotated_proteins)[names(annotated_proteins) != "shared"]
  missing_results <- setdiff(analyses, names(enriched_terms))

  if (length(missing_results) > 0){
    warning("No result found in the results of 'se_track' for: ",
            paste(missing_results, collapse = ", "), call. = FALSE)
  }
  analyses <- setdiff(analyses, missing_results)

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

      for (analysis in analyses){

        # Only interactors annotated in this analysis
        in_analysis <- vapply(strsplit(mapped$Protein.IDs, ";", fixed = TRUE),
                              function(ids) any(trimws(ids) %in% annotated_ids_list[[analysis]]),
                              logical(1))
        mapped_annotated <- mapped[in_analysis, , drop = FALSE]
        if (nrow(mapped_annotated) == 0){
          next
        }

        terms <- .search_terms(mapped_annotated, enriched_terms[[analysis]])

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
#' @param enriched_result an `enrichResult` or `gseaResult` object.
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
  gene_column <- .ontology_id_column(.res_ontology(enriched_result))

  ##################
  # SEARCHING TERMS
  ##################

  ids <- unique(trimws(unlist(strsplit(as.character(mapped[[gene_column]]), ";", fixed = TRUE))))
  ids <- ids[!is.na(ids) & nzchar(ids)]

  terms <- as.data.frame(enriched_result)

  in_term <- vapply(strsplit(terms[[.res_gene_column(enriched_result)]], "/", fixed = TRUE),
                    function(g) any(ids %in% g),
                    logical(1))

  out <- terms[in_term, c("ID", "Description", "p.adjust"), drop = FALSE]

  # Number of genes of each term, to choose the most specific one of an interactor: the size
  # of the set in GSEA (setSize) or the k of the BgRatio (k/N) in ORA.
  out$n_genes <- if ("setSize" %in% names(terms)){
    as.numeric(terms$setSize[in_term])
  } else if ("BgRatio" %in% names(terms)){
    suppressWarnings(as.numeric(sub("/.*$", "", terms$BgRatio[in_term])))
  } else {
    rep(NA_real_, nrow(out))
  }

  return(out)
}



#' PPIs saved in se_track
#'
#' It reads the results of the proteins saved in `metadata(se_track)$results` (elements `<comparison>_<GeneName>`) by
#' [protein_interactors()], and adds the GO terms ([protein_GO_terms()]), the HPP information ([protein_HPP_info()]) and
#' AlphaFun ([protein_AlphaFun()]) if they were obtained.
#'
#' @param se_track SummarizedExperiment where [protein_interactors()] was run.
#' @param comparison comparison(s) to read (`NULL`, all of them).
#'
#' @return Named list (`PPIs_<comparison>_<UniProtID>`) with the result of each protein: `protein`, `gene`, `comparison`,
#'   `has_PPI`, `no_PPI_reason`, `string_id`, `PPI_criterion`, `interactors_GO`, `interactors_table`, `GO_term`,
#'   `HPP_portal_info`, `AlphaFun`, `interactions`, `network` (empty list if there are none) and `shared_KEGG` (KEGG pathways and
#'   modules shared by the protein and its interactors in the data, `NULL` if there are none).
#'
#' @export

get_PPIs <- function(se_track, comparison = NULL){

  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment")
  }

  entries <- .selected_entries(se_track, NULL)
  if (!is.null(comparison)){
    entries <- entries[vapply(entries, function(e) as.character(e$comparison) %in% comparison, logical(1))]
  }

  # Only the proteins whose PPIs were searched
  entries <- entries[vapply(entries, function(e) "PPIs" %in% names(e), logical(1))]

  out <- list()
  for (e in entries){

    ppi     <- e$PPIs
    has_ppi <- is.data.frame(ppi) && nrow(ppi) > 0
    
    interactors_table <- NULL
    if (has_ppi){
      interactors_table <- ppi
      for (a in c("string_id", "PPI_criterion", "interactors_GO", "interactions", "network", "shared_KEGG")){
        attr(interactors_table, a) <- NULL
      }
    }
    
    accession <- trimws(strsplit(as.character(e$protein), ";", fixed = TRUE)[[1]][1])
    name      <- paste0("PPIs_", e$comparison, "_", accession)

    out[[name]] <- list(protein = e$protein,
                        gene = e$gene,
                        comparison = e$comparison,
                        has_PPI = has_ppi,
                        no_PPI_reason = if (has_ppi) NULL else e$no_PPI_reason,
                        string_id = if (has_ppi) attr(ppi, "string_id") else NA_character_,
                        PPI_criterion = if (has_ppi) attr(ppi, "PPI_criterion") else NA_character_,
                        interactors_GO = attr(ppi, "interactors_GO"),
                        interactors_table = interactors_table,
                        GO_term = e$GO,
                        HPP_portal_info = e$HPP$HPP_info,
                        AlphaFun = e$HPP$AlphaFun,
                        interactions = attr(ppi, "interactions"),
                        network = attr(ppi, "network"),
                        shared_KEGG = attr(ppi, "shared_KEGG"))
  }

  out
}



# Memory of .kegg_membership(): the KEGG tables of an organism are downloaded once per session
.kegg_cache <- new.env(parent = emptyenv())


#' KEGG pathways and modules of every gene of an organism
#'
#' Downloads (once per session and organism) which genes belong to each KEGG pathway and module, with
#' `clusterProfiler::download_KEGG()` (it makes about two calls to the KEGG API for each of the two types, with a pause between
#' them: the KEGG limit is 3 calls per second).
#'
#' @param organism KEGG code of the organism (`"hsa"`).
#' @param verbose if `TRUE`, a message is given when it is downloaded.
#'
#' @return list with `KEGG` and `MKEGG`, each one a data.frame with the columns `ID`, `Name` and `EntrezID` (one row per gene of
#'   each term), or `NULL` if it could not be downloaded.
#'
#' @keywords internal

.kegg_membership <- function(organism = "hsa", verbose = TRUE){

  if (!is.null(.kegg_cache[[organism]])){
    return(if (isFALSE(.kegg_cache[[organism]])) NULL else .kegg_cache[[organism]])
  }

  if (!requireNamespace("clusterProfiler", quietly = TRUE)){
    warning("Package 'clusterProfiler' is not installed: the KEGG pathways shared by the interactors are not searched. ",
            "Install it with: BiocManager::install(\"clusterProfiler\")", call. = FALSE)
    .kegg_cache[[organism]] <- FALSE
    return(NULL)
  }

  if (verbose) message("Downloading the KEGG pathways and modules of '", organism, "' (to search the ones shared by the interactors)")

  one_type <- function(type, id_pattern){
    d <- clusterProfiler::download_KEGG(organism, keggType = type)
    links <- as.data.frame(d[[1]], stringsAsFactors = FALSE)
    names_df <- as.data.frame(d[[2]], stringsAsFactors = FALSE)
    # The first column is the term and the second one the gene (or the name)
    id   <- regmatches(links[[1]], regexpr(id_pattern, links[[1]]))
    keep <- grepl(id_pattern, links[[1]])
    out  <- data.frame(ID = id, EntrezID = sub("^[A-Za-z]+:", "", as.character(links[[2]][keep])), stringsAsFactors = FALSE)
    nm_id <- regmatches(names_df[[1]], regexpr(id_pattern, names_df[[1]]))
    nm_ok <- grepl(id_pattern, names_df[[1]])
    out$Name <- as.character(names_df[[2]][nm_ok])[match(out$ID, nm_id)]
    out
  }

  membership <- tryCatch({
    kegg <- one_type("KEGG", "[a-z]{3,4}[0-9]{5}")
    Sys.sleep(1)    # the KEGG API accepts up to 3 calls per second
    mkegg <- one_type("MKEGG", "M[0-9]{5}")
    list(KEGG = kegg, MKEGG = mkegg)
  }, error = function(e){
    warning("The KEGG pathways and modules could not be downloaded, so the ones shared by the interactors are not shown: ",
            conditionMessage(e), call. = FALSE)
    NULL
  })

  .kegg_cache[[organism]] <- if (is.null(membership)) FALSE else membership
  membership
}


#' KEGG pathways and modules shared by a protein and its interactors in the data
#'
#' @param protein_entrez EntrezID(s) of the protein (separated by `;`).
#' @param protein_gene gene name of the protein.
#' @param in_data output of `.symbols_in_data()` (columns `Interactor`, `In_data` and `EntrezID`).
#' @param specie scientific name of the species.
#' @param verbose passed to `.kegg_membership()`.
#'
#' @return data.frame with `Type` ("KEGG" or "MKEGG"), `ID`, `Name`, `Genes` (the protein and the interactors of the data that
#'   are in the term) and `n_interactors`, or `NULL` if there are none.
#'
#' @keywords internal

.shared_kegg <- function(protein_entrez, protein_gene, in_data, specie, verbose = TRUE){

  if (is.na(protein_entrez) || !nzchar(protein_entrez)) return(NULL)
  in_data <- in_data[in_data$In_data & !is.na(in_data$EntrezID), , drop = FALSE]
  if (nrow(in_data) == 0) return(NULL)

  organism <- if (identical(specie, "Homo sapiens")) "hsa" else {
    # Other species: the KEGG code is searched by scientific name -> if it is not found nothing is shown
    code <- tryCatch(clusterProfiler::search_kegg_organism(specie, by = "scientific_name")$kegg_code, error = function(e) NULL)
    if (length(code) > 0) code[1] else NULL
  }
  if (is.null(organism)) return(NULL)

  membership <- .kegg_membership(organism, verbose)
  if (is.null(membership)) return(NULL)

  ids <- function(x) unique(trimws(unlist(strsplit(as.character(x), ";", fixed = TRUE))))
  prot_ids <- ids(protein_entrez)
  rows <- list()

  for (type in c("KEGG", "MKEGG")){
    m <- membership[[type]]
    terms_prot <- unique(m$ID[m$EntrezID %in% prot_ids])
    for (id in terms_prot){
      genes_term <- m$EntrezID[m$ID == id]
      together <- in_data$Interactor[vapply(in_data$EntrezID, function(e) any(ids(e) %in% genes_term), logical(1))]
      if (length(together) == 0) next
      rows[[length(rows) + 1]] <- data.frame(Type = type, ID = id, Name = m$Name[m$ID == id][1],
                                             Genes = paste(c(protein_gene, together), collapse = ", "),
                                             n_interactors = length(together), stringsAsFactors = FALSE)
    }
  }

  if (length(rows) == 0) return(NULL)
  out <- do.call(rbind, rows)
  out[order(-out$n_interactors), , drop = FALSE]
}
