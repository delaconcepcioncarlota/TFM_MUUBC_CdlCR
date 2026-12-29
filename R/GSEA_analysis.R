# GSEA_analysis.R

#' Gene set enrichment analysis (GSEA)
#'
#' Runs GSEA on the ranking of the proteins of one or several comparisons, for one or several annotations.
#' The annotation is obtained once for each ontology (and subontology) and shared by all the comparisons.
#'
#' @param data Table with the differential results of all the proteins, as returned by `processing_DEPs()`,
#'   with the SummarizedExperiment object in its attribute `se_track`. It must have all the identified proteins, 
#'   regardless of their significance and fold change, because GSEA needs the ranking of all of them.
#' @param comparison Comparison(s) on which the GSEA will be carried out
#' @param ontology One or more of "GO", "KEGG", "MKEGG", "WP" and "PC"
#' @param subontology Subontologies of GO: "BP", "MF" and/or "CC"
#' @param specie Species of the data
#' @param keyType_GO Identifier used to match the ranking with the GO annotation: "ENTREZID" (default), "SYMBOL" or "UNIPROT"
#' @param keyType_KEGG Identifier used to match the ranking with KEGG and MKEGG: "uniprot" (default).
#' @param PvalCutOff Cut-off of the adjusted p-value (`pvalueCutoff` of `clusterProfiler::GSEA`)
#' @param adjPvalMethod Method to adjust the p-values (`pAdjustMethod` of `clusterProfiler::GSEA`)
#' @param ranking_method Column used to rank the proteins: "logFC" (default), "P.Value", "adj.P.Val" or "signed_Pval".
#'   The ranking only depends on it. 
#' @param repeated_genes What is done with the identifiers that appear several times (in the ranking and when the
#'   proteins are translated to the identifiers of the annotation): 
#'   * "drop" (default): all their entries are excluded.
#'   * "MAX": the highest score is kept.
#'   * "MIN": the lowest score is kept.
#' @param TERM2GENE Dataset of genes associated to terms. NULL as default, it is obtained from the annotation.
#'   It can only be given with one ontology (and one subontology)
#' @param TERM2NAME Dataset of names associated to the terms. NULL as default
#' @param pc_options only for `"PC"`, a list with:
#'  * `save_pc_version` (download the latest version of Pathway Commons and save it in
#'   `file_path`)
#'  * `fixed_pc_version` (use the version saved in `file_path`) 
#'  * `file_path` (path of the .rds file WITHOUT the extension).
#'   By default the latest version is downloaded.
#' @param strain strain of the species, only for GO and for the species that have several (e.g. `"K12"` or `"Sakai"` for *Escherichia coli*, see 
#'   [go_species()]). `NA` (default) if it has none. If it is not indicated and the species has several, it stops with an error with the strains.
#' @param ortholog_search how to search an ortholog if the species does not have annotation in all the databases asked (GO, KEGG and/or WP) at the same time (see
#'   `get_available_species()`). `"sameSpecies"` (default) searches ONE species that has all of them, in the lowest level of the lineage
#'   of the species of the data, and the analysis of all the annotations is made with it (if there are several candidates, the one that keeps more
#'   proteins is chosen). `"closestSpecies"` (the closest species of each annotation) is not implemented yet. `NULL`: no ortholog is searched, 
#'   the annotations that the species has are analysed and the other ones are skipped, with a warning. The search is saved in the step `finded_ortholog` of the se_track.
#' @param ... Other parameters passed to `clusterProfiler::GSEA` (minGSSize, maxGSSize, eps, by, seed...)
#'
#' @return A list with one result of `clusterProfiler::GSEA` for each ontology (and subontology) and comparison, named
#'   `<ontology>_<subontology>_<comparison>`. The attribute `se_track` has the SummarizedExperiment object with all
#'   the results (named `GSEA_<annotation>_<subontology>_<comparison>`), their steps and the rankings
#'   (`geneRank_<comparison>`). The ontologies with no annotation for the species are skipped, with a warning. It stops if
#'   none of them has annotation.
#'
#' @export
GSEA_analysis <- function(data, comparison, ontology, subontology = c("BP", "MF", "CC"), 
                          specie, keyType_GO = "ENTREZID", keyType_KEGG = "uniprot",
                          PvalCutOff = 0.05, adjPvalMethod = "BH", 
                          ranking_method = "logFC", repeated_genes = "drop",
                          TERM2GENE = NULL, TERM2NAME = NULL, 
                          pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL), 
                          ortholog_search = "sameSpecies", strain = NA, ...){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  
  # ontology has no default: without this check, the error is the one of a missing argument inside .check_analysis_args()
  if (missing(ontology)){
    stop("ontology was not indicated. Use one or more of GO, KEGG, MKEGG, WP and PC", call. = FALSE)
  }
  
  # Checks common to ORA and GSEA: It returns the ontologies (PC detected if Species is not Homo sapiens)
  # What the user asked, before PC is removed for the species that are not Homo sapiens
  ontology_asked <- ontology
  
  ontology <- .check_analysis_args(data, data_name, comparison, ontology, subontology, specie, TERM2GENE, TERM2NAME)
  
  # NULL, "sameSpecies" or "closestSpecies"
  ortholog_search <- .check_ortholog_search(ortholog_search)
  
  # PvalCutOff should be positive
  if (PvalCutOff < 0){
    stop("CutOff should be positive", call. = FALSE)
  }
  
  # The ranking method and the repeated identifiers
  if (!(ranking_method %in% c("logFC", "P.Value", "adj.P.Val", "signed_Pval"))){
    stop(ranking_method, " not in logFC, P.Value, adj.P.Val, signed_Pval", call. = FALSE)
  }
  # The same check as get_gene_ranking(), in one function (it returns "drop", "MAX" or "MIN")
  repeated_genes <- .check_repeated_genes(repeated_genes)
  
  # adjPvalMethod is controled by clusterProfiler::GSEA, so, does not be checked here
  
  # The other params will not be checked because they will pass to GSEA function and it manages it
  
  # The SE object is read now and kept in a variable, because filtering the table removes its attributes
  se_track <- .get_se(data, data_name)
  
  ##########
  # RANKING
  ##########
  
  # It returns the rankings (one per comparison) with the se_track in its attribute, where each
  # ranking is saved as the result geneRank_<comparison>
  from     <- if ("DEPs" %in% SummarizedExperiment::assayNames(se_track)) "DEPs" else SummarizedExperiment::assayNames(se_track)[1]
  rankings <- get_gene_ranking(data, ranking_method = ranking_method, comparison = comparison, 
                               repeated_genes = repeated_genes, from = from)
  
  # The ranking is computed once, the se_track of this step is the one that carries on
  se_track <- attr(rankings, "se_track", exact = TRUE)
  attr(rankings, "se_track") <- NULL
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  results <- list()
  
  ###########
  # ORTHOLOG
  ###########
  
  # NULL if the species has annotation in GO, KEGG and WP at the same time or if no ortholog is searched. 
  # Otherwise, the same ortholog for all the annotations
  orth <- .get_shared_ortholog(data, se_track, specie, ontology, keyType_GO, ortholog_search, TERM2GENE)
  
  # The table of the data with the genes of the ortholog is saved once in the steps of the se_track
  se_track <- .add_ortholog_step(se_track, data, orth)
  
  ###########################
  # RECORDING THE PARAMETERS
  ###########################
  
  # What was asked, before running any enrichment (so it is recorded even if no annotation gives results). The cut-offs 
  # of clusterProfiler are not here: they are saved with each result
  se_track <- .add_enrichment_step(se_track, "GSEA",
                                   params = list(data_name       = data_name,
                                                 species_input   = specie,
                                                 comparison      = comparison,
                                                 ontology_asked  = ontology_asked,
                                                 ontology        = ontology,
                                                 subontology     = if ("GO" %in% ontology) subontology,
                                                 keyType_GO      = keyType_GO,
                                                 keyType_KEGG    = keyType_KEGG,
                                                 ranking_method  = ranking_method,
                                                 repeated_genes  = repeated_genes,
                                                 strain          = strain,
                                                 ortholog_search = ortholog_search,
                                                 user_annotation = !is.null(TERM2GENE),
                                                 pc_options      = pc_options,
                                                 accessed        = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
  
  # The species is searched once for each annotation
  sp_shared   <- list()
  
  # Annotations found for the species. If there is none, the analysis stops 
  n_annot     <- 0
  
  for (onto in ontology){
    
    subs    <- if (onto == "GO") subontology 
    else NA_character_
    keyType <- switch(onto, GO = keyType_GO, KEGG = , MKEGG = keyType_KEGG, NULL)
    
    db_group <- if (onto == "MKEGG") "KEGG" else onto
    sp_res   <- sp_shared[[db_group]]
    
    for (subont in subs){
      
      # The annotation does not depend on the comparison, it is obtained once (need_gson: GSEA works with the GSON object)
      annot <- get_annotation(data, specie, onto, subont, keyType, TERM2GENE, TERM2NAME, need_gson = TRUE, pc_options = pc_options, orth = orth, sp_res = sp_res, strain = strain)
      
      # get_annotation() returns NULL, with a warning, if the species is not in this annotation.
      # That annotation is skipped
      if (is.null(annot)){
        break
      }
      n_annot <- n_annot + 1
      
      sp_res                <- annot$sp_res
      sp_shared[[db_group]] <- sp_res
      
      # If there are more than one comparison to analyze
      for (comp in comparison){
        
        result <- .run_gsea(rankings[[comp]], se_track, annot, comp, pvalueCutoff = PvalCutOff, 
                            pAdjustMethod = adjPvalMethod, repeated_genes = repeated_genes, ...)
        
        # No GSEA result: NULL, and nothing was added to the se_track
        if (is.null(result)){
          next
        }
        
        # The se_track is updated each iteration to avoid lost the previous results
        se_track <- attr(result, "se_track", exact = TRUE)
        
        # Each result is saved without the SE (the final list carries the se_track)
        attr(result, "se_track") <- NULL
        
        results[[paste(c(onto, if (!is.na(subont)) subont, comp), collapse = "_")]] <- result
      }
    }
  }
  
  # If the species has no annotation in any of the databases asked, there is nothing to analyze
  if (n_annot == 0){
    stop("There is no annotation for the species '", specie, "' in any of the databases asked (", paste(ontology, collapse = ", "), ")", call. = FALSE)
  }
  # The list of results, with the se_track (rankings and results) in its attribute
  attr(results, "se_track") <- se_track
  return(results)
}


#' GSEA of one comparison with any annotation
#'
#' The ranking of the proteins is translated to the identifiers of the annotation with `annot$id_map`, 
#' so it does not depend on whether the annotation uses symbols, UniProt accessions or Entrez IDs, nor on
#' whether an ortholog was used. `id_map` already has the identifiers of the ortholog. Then `clusterProfiler::GSEA` is
#' run and the result is saved in the se_track.
#'
#' @param ranking_comp Element of the output of `get_gene_ranking()` for this comparison (`ranking_protein` is used).
#' @param se_track SummarizedExperiment object where the result is saved.
#' @param annot Annotation, as returned by `get_annotation()`.
#' @param comp Name of the comparison.
#' @param pvalueCutoff,pAdjustMethod Arguments of `clusterProfiler::GSEA`.
#' @param repeated_genes `"drop"`, `"MAX"` or `"MIN"`. What is done with an identifier of the annotation that comes from
#'   several proteins.
#' @param ... Other arguments of `clusterProfiler::GSEA`.
#'
#' @return The result of `GSEA` with the attribute `se_track` (updated SE object).`NULL` (with a warning) if
#'   there is no result.
#' @keywords internal
#' @noRd
.run_gsea <- function(ranking_comp, se_track, annot, comp, pvalueCutoff, pAdjustMethod, repeated_genes = "drop", ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.list(ranking_comp), is.list(annot), is.data.frame(annot$id_map), 
            annot$onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"),
            is.character(comp), length(comp) == 1)
  
  ranking <- ranking_comp$ranking_protein
  if (is.null(ranking)){
    stop("The ranking of ", comp, " has not protein identifiers. ",
         "Check that the data have the column Protein.IDs and run get_gene_ranking again", call. = FALSE)
  }
  
  ###############################
  # IDENTIFIERS OF THE ANNOTATION
  ###############################
  
  # A protein can have several identifiers (several Entrez IDs) and several proteins can share one: the repeated 
  # ones are solved as in get_gene_ranking (repeated_genes: "drop", "MAX" or "MIN")
  ids_by_protein <- split(annot$id_map$id, annot$id_map$Protein.IDs)
  parts          <- unname(ids_by_protein[names(ranking)])
  parts[vapply(parts, is.null, logical(1))] <- list(character(0))
  
  
  # The proteins without an identifier in this annotation are not in the ranking
  n_without_id <- sum(lengths(parts) == 0)
  
  ranked  <- .rank_ids(unname(ranking), parts, repeated_genes)
  ranking <- ranked$ranking
  
  # With orthologs, the ranking is translated with annot$id_map
  annotated_genes <- if (!is.null(annot$gson)) annot$gson@gsid2gene$gene else annot$TERM2GENE[[2]]
  
  if (length(intersect(names(ranking), annotated_genes)) == 0){
    stop("No identifier of the ranking matches the annotation (", annot$id_type, ")", call. = FALSE)
  }
  
  ######
  # GSEA
  ######
  
  if (!is.null(annot$gson)){
    res <- clusterProfiler::GSEA(geneList = ranking, gson = annot$gson,
                                 pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod, ...)
  } else {
    res <- clusterProfiler::GSEA(geneList = ranking, 
                                 TERM2GENE = annot$TERM2GENE, 
                                 TERM2NAME = if (is.null(annot$TERM2NAME)) NA else annot$TERM2NAME,
                                 pvalueCutoff = pvalueCutoff, pAdjustMethod = pAdjustMethod, ...)
  }
  
  #####################
  # SAVING IN SE OBJECT
  #####################
  
  res <- .set_result_keytype(res, annot)
  
  return(.save_result(se_track, res, annot, comp, annot$onto, 
                      specification = if (annot$onto == "GO") annot$subont,
                      method = "GSEA",
                      extra_params = list(ranking_method = ranking_comp$ranking_info$ranking_method,
                                          repeated_genes = repeated_genes,
                                          identifier = annot$id_type,
                                          n_ranked = length(ranking),
                                          n_proteins_without_id = n_without_id,
                                          n_dropped_repeated = ranked$n_dropped,
                                          pvalueCutoff = pvalueCutoff,
                                          pAdjustMethod = pAdjustMethod),
                      from = paste0("geneRank_", comp)))
}


# get_gene_ranking.R

#' Ranked gene vectors for each comparison
#'
#' Builds, for each comparison of the table of differential results, the named
#' and sorted vector that GSEA needs (`geneList`). The proteins are ordered
#' **only by the values of the column given in `ranking_method`**, from the
#' highest to the lowest value (descending order).
#'
#' @details
#' The function works in these steps:
#' \enumerate{
#'   \item The table is split by comparison (column `Comparison`). By default
#'     all comparisons are ranked; use `comparison` to rank only some of them.
#'   \item In each comparison, rows without a gene name (or without a protein accession), or whose
#'     score is `NA`, `NaN` or infinite, are excluded.
#'   \item Repeated identifiers are not expected within a comparison. If any is found
#'     a warning is issued and they are solved as set in `repeated_genes`: all their entries are
#'     excluded (`"drop"`, the default) or the highest (`"MAX"`) or the lowest (`"MIN"`) score is kept.
#'   \item The identifiers are sorted in decreasing order of their score, as GSEA
#'     requires.
#' }
#' The rows have only one accession and one gene name because the identification of the proteins is
#' managed in `processing_DEPs()` (protein groups and proteins with several genes). If a row
#' with several identifiers is found, the function stops: run `processing_DEPs()` first.
#'
#' The scores are used as they are. The only computed option is
#' `ranking_method = "signed_Pval"`, for which a new column is created with
#' `-log10(adj.P.Val) * logFC` and used as the score.
#'
#' GSEA expects a statistic with direction (positive and negative values, such as
#' a log fold change). If every score of a comparison is zero or positive, a
#' warning is issued, because sorting such scores in decreasing order does not
#' separate up- and down-regulated genes.
#'
#' @param data Table with the differential results, as returned by `processing_DEPs()`, with the
#'   SummarizedExperiment object in its attribute `se_track`. It must contain the columns `Comparison`,
#'   the ones named in `gene_col` and `protein_col`, and those needed by `ranking_method`.
#' @param ranking_method Score used to order the proteins: `"logFC"` (default),
#'   `"P.Value"`, `"adj.P.Val"` (the values of that column) or `"signed_Pval"`
#'   (computes `-log10(adj.P.Val) * logFC`; needs both columns).
#' @param comparison Specific comparison(s) to rank, as written in the column
#'   `Comparison`. If nothing is indicated (`NULL`, the default), all
#'   comparisons are ranked. A comparison that is not in the column gives an
#'   error listing the available ones.
#' @param repeated_genes What is done with an identifier repeated within a
#'   comparison: `"drop"` (default, all its entries are excluded), `"MAX"` (the highest score is kept) or
#'   `"MIN"` (the lowest score is kept). It is the same criterion as `multi_gene = "drop"` in `processing_DEPs()`:
#'   an identification that cannot be assigned to one protein or gene without ambiguity is excluded. `GSEA_analysis()`
#'   uses the same option (and the same default) when the proteins are translated to the identifiers of the annotation.
#' @param gene_col Name of the column of `data` with the gene names (default
#'   `"Gene.Names"`).
#' @param protein_col Name of the column of `data` with the protein accessions (default
#'   `"Protein.IDs"`). The ranking named with the proteins (`ranking_protein`) is the one that
#'   GSEA uses, because it is translated to the identifiers of each annotation.
#' @param names_sep Separator between identifiers inside one row (default `";"`). It is only used to
#'   detect rows with several identifiers.
#' @param from Name of the assay of the `se_track` that holds the differential
#'   results the ranking is built from (default `"DEPs"`). It is only used to record
#'   the origin of the steps.
#'
#' @return A list with one element per ranked comparison, named with the name of the comparison.
#'   Each element is a list with three objects: `ranking`, a named numeric vector (names = genes)
#'   sorted in decreasing order of the score given by `ranking_method`; `ranking_protein`, the same
#'   kind of vector named with the protein accessions; and `ranking_info`, a list with the number of
#'   input rows, rows excluded, repeated identifiers found, the `repeated_genes` option used, genes
#'   and proteins in the ranking and the `ranking_method` used. The attribute `se_track` has the
#'   SummarizedExperiment object of the input with one result per ranked comparison, named
#'   `geneRank_<comparison>` (the same as its element of the list), and one step with the same name,
#'   whose params are the `ranking_info` of that comparison. The input `data` is not modified.
#'
#' @examples
#' genes_df <- data.frame(
#'   Comparison  = rep(c("B_vs_A", "C_vs_A"), each = 5),
#'   Gene.Names  = rep(c("G1", "G2", "G3", "G4", "G1"), 2),
#'   Protein.IDs = rep(c("P1", "P2", "P3", "P4", "P5"), 2),
#'   logFC       = c(1.2, -0.8, 0.3, 2.0, 0.5, -1.1, 0.9, 0.4, 1.5, -0.2),
#'   P.Value     = c(0.01, 0.20, 0.50, 0.03, 0.30, 0.02, 0.10, 0.40, 0.05, 0.60),
#'   adj.P.Val   = c(0.03, 0.40, 0.60, 0.06, 0.45, 0.05, 0.20, 0.50, 0.10, 0.70),
#'   stringsAsFactors = FALSE
#' )
#' x <- genes_df
#' attr(x, "se_track") <- SummarizedExperiment::SummarizedExperiment(assays = list(DEPs = genes_df))
#'
#' # All comparisons, ranked by -log10(adj.P.Val) * logFC. G1 is repeated in each
#' # comparison (P1 and P5): a warning is issued and, with the default "drop", both entries are excluded.
#' res <- get_gene_ranking(x, ranking_method = "signed_Pval")
#' names(res)                                   # "B_vs_A" "C_vs_A"
#' res[["B_vs_A"]]$ranking
#' res[["B_vs_A"]]$ranking_info
#' # The same scores named with the proteins
#' res[["B_vs_A"]]$ranking_protein
#'
#' # What was added to the SE object
#' se <- attr(res, "se_track", exact = TRUE)
#' names(S4Vectors::metadata(se)$results)       # "geneRank_B_vs_A" "geneRank_C_vs_A"
#'
#' # One comparison, the highest score of a repeated gene kept
#' get_gene_ranking(x, ranking_method = "logFC", comparison = "C_vs_A", repeated_genes = "MAX")
#'
#' @export
get_gene_ranking <- function(data,
                             ranking_method = c("logFC", "P.Value", "adj.P.Val", "signed_Pval"),
                             comparison = NULL,
                             repeated_genes = c("drop", "MAX", "MIN"),
                             gene_col = "Gene.Names",
                             protein_col = "Protein.IDs",
                             names_sep = ";",
                             from = "DEPs") {
  
  #####################
  # CHECKING ARGUMENTS
  #####################
  
  data_name <- deparse(substitute(data))[1]
  
  # The SE object is read now and kept in a variable, because filtering the table removes its attributes
  if (!is.data.frame(data)) stop("`", data_name, "` must be a data frame.", call. = FALSE)
  se_track <- .get_se(data, data_name)
  
  if (!is.character(from) || length(from) != 1L || !(from %in% SummarizedExperiment::assayNames(se_track))) {
    stop("Assay '", paste(from, collapse = ", "), "' (`from`) not found in the se_track of `", data_name, "`. ",
         "Available assays: ", paste(SummarizedExperiment::assayNames(se_track), collapse = ", "), call. = FALSE)
  }
  
  ranking_method <- match.arg(ranking_method)
  
  # The same check of GSEA_analysis(), in one function
  repeated_genes <- .check_repeated_genes(repeated_genes)
  
  comparison_col <- "Comparison"
  needed       <- switch(ranking_method, signed_Pval = c("logFC", "adj.P.Val"), ranking_method)
  missing_cols <- setdiff(c(comparison_col, gene_col, protein_col, needed), names(data))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in ", data_name, ": ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  not_numeric <- needed[!vapply(data[needed], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    stop("Column(s) must be numeric: ", paste(not_numeric, collapse = ", "), call. = FALSE)
  }
  
  ##############################
  # COMPARISONS SELECTED (OR ALL)
  ##############################
  
  available <- unique(as.character(data[[comparison_col]]))
  available <- available[!is.na(available)]
  if (is.null(comparison)) {
    comparison <- available # All by default
  } else {
    # Check each one is written as in the column Comparison
    if (!is.character(comparison)) stop("Comparisons must be a character vector or NULL.", call. = FALSE)
    comparison <- unique(comparison)
    unknown <- setdiff(comparison, available)
    if (length(unknown) > 0) {
      stop("Some comparisons are not found in Comparison column. Available comparisons are: ",
           paste0("'", available, "'", collapse = ", "), call. = FALSE)
    }
  }
  if (length(comparison) == 0) stop("No comparison found in ", data_name, call. = FALSE)
  
  # Check now (before any work) that the results that will be saved do not exist yet in the SE object
  result_names <- paste0("geneRank_", comparison)
  repeated_res <- intersect(result_names, names(S4Vectors::metadata(se_track)$results))
  if (length(repeated_res) > 0) {
    stop("Result(s) already saved in the se_track of `", data_name, "`: ", paste(repeated_res, collapse = ", "), call. = FALSE)
  }
  
  # The identification is managed in processing_DEPs: a row has one accession and one gene name
  in_scope <- data[[comparison_col]] %in% comparison
  for (col in c(gene_col, protein_col)) {
    if (any(grepl(names_sep, data[[col]][in_scope], fixed = TRUE), na.rm = TRUE)) {
      stop("Column `", col, "` has rows with several identifiers (separated by \"", names_sep, "\"). ",
           "The protein groups and the proteins with several genes are managed in processing_DEPs(): run it first.",
           call. = FALSE)
    }
  }
  
  # Create the column with the signed score (only for ranking_method = "signed_Pval").
  # pmax() sets a minimum value so that an adj.P.Val of exactly 0 does not give Inf.
  if (ranking_method == "signed_Pval") {
    data$signed_Pval <- -log10(pmax(data$adj.P.Val, .Machine$double.xmin)) * data$logFC
  }
  
  ########################
  # RANKING EACH COMPARISON
  ########################
  
  rankings <- list()
  counts   <- list()
  for (cmp in comparison) {
    
    # Rows of this comparison, with their score. The score is the same for both
    # identifiers: only the names change.
    d     <- data[data[[comparison_col]] %in% cmp, , drop = FALSE]
    score <- d[[ranking_method]]
    
    # Genes and proteins: rows without a usable score or without an identifier are excluded, the repeated
    # identifiers are solved as set in `repeated_genes` and the identifiers are sorted from the highest to the lowest score.
    g <- .rank_vector(score, as.character(d[[gene_col]]), repeated_genes)
    p <- .rank_vector(score, as.character(d[[protein_col]]), repeated_genes)
    
    if (length(g$ranking) == 0 || length(p$ranking) == 0) {
      stop("Comparison '", cmp, "': no row with a valid gene name, protein accession and score was found.", call. = FALSE)
    }
    
    rankings[[cmp]] <- list(ranking = g$ranking, ranking_protein = p$ranking)
    counts[[cmp]] <- list(
      comparison        = cmp,
      n_rows_input      = g$n_input,
      n_rows_excluded   = g$n_excluded,
      n_repeated_genes  = g$n_dup,
      repeated_genes    = repeated_genes,
      n_genes_ranked    = length(g$ranking),
      n_proteins_ranked = length(p$ranking),
      ranking_method    = ranking_method
    )
  }
  
  # Warn once about the comparisons with repeated genes or scores without direction.
  with_dup <- names(counts)[vapply(counts, function(x) x$n_repeated_genes > 0, logical(1))]
  if (length(with_dup) > 0) {
    warning("Repeated genes found in ", length(with_dup), " comparison(s): ",
            paste(with_dup, collapse = ", "), ". They were solved with repeated_genes = \"", repeated_genes, "\".", call. = FALSE)
  }
  no_sign <- names(rankings)[vapply(rankings, function(x) all(x$ranking >= 0), logical(1))]
  if (length(no_sign) > 0) {
    warning("All scores are >= 0 in ", length(no_sign), " comparison(s) (", paste(no_sign, collapse = ", "),
            "): the ranking has no direction (up/down). Check that `", ranking_method,
            "` is the score you want to rank by.", call. = FALSE)
  }
  
  ################
  # OUTPUT OBJECTS
  ################
  
  # One element per comparison, named after it, with its rankings and its information.
  output <- lapply(comparison, function(cmp) {
    list(ranking = rankings[[cmp]]$ranking, ranking_protein = rankings[[cmp]]$ranking_protein, ranking_info = counts[[cmp]])
  })
  names(output) <- comparison
  
  #####################
  # UPDATING SE OBJECT
  #####################
  
  # One result per comparison (its step is recorded with the same name): its params are the ranking information.
  for (cmp in comparison) {
    se_track <- add_results(se = se_track, new_result = output[[cmp]], transformation = paste0("geneRank_", cmp),
                            from = from, params = counts[[cmp]], record_step = TRUE)
  }
  
  #####################
  # RETURNING OUTPUT
  #####################
  
  # The list of rankings, with the se_track in its attribute
  attr(output, "se_track") <- se_track
  return(output)
}


#############
# Internal functions
#############

#' What is done with the repeated identifiers: check of the option (internal)
#'
#' Shared by [GSEA_analysis()] and [get_gene_ranking()], so both accept and write the option in the same way.
#'
#' @param repeated_genes `"drop"`, `"MAX"` or `"MIN"` (not case sensitive).
#' @return `"drop"`, `"MAX"` or `"MIN"`. It stops with any other value.
#' @keywords internal
#' @noRd
.check_repeated_genes <- function(repeated_genes) {
  
  stopifnot("`repeated_genes` must be \"drop\", \"MAX\" or \"MIN\"" = is.character(repeated_genes) && length(repeated_genes) >= 1)
  
  switch(tolower(repeated_genes[1]),
         drop = "drop",
         max  = "MAX",
         min  = "MIN",
         stop("`repeated_genes` must be \"drop\", \"MAX\" or \"MIN\".", call. = FALSE))
}


#' Rank one set of identifiers by their score (internal)
#'
#' Internal helper of [get_gene_ranking()]. It is used for the genes and for the
#' proteins, so both rankings follow exactly the same steps.
#'
#' @param score Numeric vector with the score of each row.
#' @param ids Character vector with the identifier of each row.
#' @param repeated_genes `"MAX"`, `"MIN"` or `"drop"`: what is done with a repeated identifier.
#' @return A list with `ranking` (named numeric vector sorted in decreasing order, it can
#'   be empty), `n_dup` (repeated entries), `n_dropped` (entries excluded because they were repeated),
#'   `n_input` and `n_excluded` (rows without a usable score or identifier).
#' @keywords internal
#' @noRd
.rank_vector <- function(score, ids, repeated_genes) {
  
  # Exclude rows without a usable score or without an identifier.
  ok      <- is.finite(score) & !is.na(ids) & nzchar(trimws(ids))
  n_input <- length(score)
  
  ranked <- .rank_ids(score[ok], as.list(trimws(ids[ok])), repeated_genes)
  
  return(c(ranked, list(n_input = n_input, n_excluded = sum(!ok))))
}


#' Sort the scores by identifier, solving the repeated ones (internal)
#'
#' Internal helper of [get_gene_ranking()] and of `.run_gsea()`. Each element can have several
#' identifiers (for example, a protein with several Entrez IDs): the score is repeated for each one.
#'
#' @param score Numeric vector with the score of each element.
#' @param parts List with the same length as `score`: the identifiers of each element (it can be empty).
#' @param repeated_genes `"MAX"`, `"MIN"` or `"drop"`: the highest or the lowest score of a repeated
#'   identifier is kept, or all its entries are excluded.
#' @return A list with `ranking` (named numeric vector sorted in decreasing order), `n_dup` (repeated
#'   entries) and `n_dropped` (entries excluded because they were repeated).
#' @keywords internal
#' @noRd
.rank_ids <- function(score, parts, repeated_genes) {
  
  stopifnot(length(score) == length(parts), repeated_genes %in% c("MAX", "MIN", "drop"))
  
  # One entry for each identifier, with the score of its element
  score        <- rep(score, times = lengths(parts))
  names(score) <- unlist(parts, use.names = FALSE)
  
  n_dup     <- 0L
  n_dropped <- 0L
  if (length(score) > 0) {
    n_dup <- sum(duplicated(names(score)))
    if (repeated_genes == "drop") {
      # All the entries of a repeated identifier are excluded
      is_repeated <- names(score) %in% unique(names(score)[duplicated(names(score))])
      n_dropped   <- sum(is_repeated)
      score       <- score[!is_repeated]
    } else {
      # The highest ("MAX") or the lowest ("MIN") score of each repeated identifier is kept
      score <- score[order(score, decreasing = (repeated_genes == "MAX"))]
      score <- score[!duplicated(names(score))]
    }
    # GSEA requires the scores sorted from the highest to the lowest
    score <- sort(score, decreasing = TRUE)
  }
  
  return(list(ranking = score, n_dup = n_dup, n_dropped = n_dropped))
}
