# get_gene_ranking.R

#' Ranked gene vectors for each comparison
#'
#' Builds, for each comparison of the table of differential results, the named
#' and sorted vector of genes that GSEA needs (`geneList`). The genes are
#' ordered **only by the values of the column given in `ranking_method`**, from
#' the highest to the lowest value (descending order).
#'
#' @details
#' The function works in these steps:
#' \enumerate{
#'   \item The table is split by comparison (column `Comparison`). By default
#'     all comparisons are ranked; use `comparison` to rank only some of them.
#'   \item In each comparison, rows without a gene name, or whose score is `NA`,
#'     `NaN` or infinite, are excluded.
#'   \item Rows with several gene names (separated by `names_sep`) are handled
#'     according to `multi_gene`: `"first"` keeps the first name of each row;
#'     `"split"` creates one entry per gene, all with the score of that row;
#'     `"ask"` asks the user once for all comparisons (interactive sessions
#'     only; otherwise it warns and uses `"first"`).
#'   \item Repeated genes are not expected within a comparison. If any is found
#'     a warning is issued and, for each repeated gene, the highest (`"MAX"`) or
#'     the lowest (`"MIN"`) score is kept, as set in `repeated_genes`.
#'   \item The genes are sorted in decreasing order of their score, as GSEA
#'     requires.
#' }
#' The scores are used as they are. The only computed option is
#' `ranking_method = "signed_Pval"`, for which a new column is created with
#' `-log10(adj.P.Val) * logFC` and used as the score.
#'
#' GSEA expects a statistic with direction (positive and negative values, such as
#' a log fold change). If every score of a comparison is zero or positive, a
#' warning is issued, because sorting such scores in decreasing order does not
#' separate up- and down-regulated genes.
#'
#' @param data_list List with the loaded differential results, as returned by the
#'   loading functions. It must contain two elements: `data`, a data frame with
#'   the results of all comparisons, one row per protein (or protein group) and
#'   comparison (it must contain the columns `Comparison`, the one named in
#'   `gene_col` and those needed by `ranking_method`), and `se_track`, the
#'   SummarizedExperiment object where the tracking is saved.
#' @param ranking_method Score used to order the genes: `"logFC"` (default),
#'   `"P.Value"`, `"adj.P.Val"` (the values of that column) or `"signed_Pval"`
#'   (computes `-log10(adj.P.Val) * logFC`; needs both columns).
#' @param comparison Specific comparison(s) to rank, as written in the column
#'   `Comparison`. If nothing is indicated (`NULL`, the default), all
#'   comparisons are ranked. A comparison that is not in the column gives an
#'   error listing the available ones.
#' @param multi_gene How to handle rows with several gene names: `"ask"`
#'   (default), `"first"` or `"split"`.
#' @param repeated_genes Which score is kept when a gene is repeated within a
#'   comparison: `"MAX"` (default, the highest score) or `"MIN"` (the lowest
#'   score).
#' @param gene_col Name of the column of `data_list$data` with the gene names (default
#'   `"Gene.Names"`).
#' @param protein_col Name of the column of `data_list$data` with the protein identifiers (default
#'   `"Protein.IDs"`). If it is in the table, a second ranking named with the proteins
#'   (`ranking_protein`) is built from the same scores. `NULL` skips it.
#' @param multi_protein How to handle protein groups with several accessions (separated by
#'   `names_sep`) in the protein ranking: `"split"` (default, one entry per accession, all with
#'   the score of the group) or `"first"`.
#' @param names_sep Separator between identifiers inside one row (default `";"`).
#' @param from Name of the assay of `data_list$se_track` that holds the differential
#'   results the ranking is built from (default `"DEPs"`). It is only used to record
#'   the origin of the steps.
#'
#' @return A list with two elements:
#'   \itemize{
#'     \item `data`: list with one element per ranked comparison, named with the
#'       name of the comparison. Each element is a list with three objects:
#'       `ranking`, a named numeric vector (names = genes) sorted in decreasing
#'       order of the score given by `ranking_method`; `ranking_protein`, the same scores named with
#'       the protein accessions (`NULL` if `protein_col` is not available); and `ranking_info`, a list
#'       with the number of input rows, rows excluded, rows with several gene
#'       names, the `multi_gene` option used, repeated genes found, the
#'       `repeated_genes` option used, genes in the ranking and the
#'       `ranking_method` used.
#'     \item `se_track`: the SummarizedExperiment object of the input with the
#'       result `gene_ranking` (the same as `data`) added to its metadata, and one
#'       step per ranked comparison named `gene_ranking_<comparison>`, whose
#'       params are the `ranking_info` of that comparison.
#'   }
#'   The input `data_list` is not modified.
#'
#' @examples
#' genes_df <- data.frame(
#'   Comparison = rep(c("B_vs_A", "C_vs_A"), each = 5),
#'   Gene.Names = rep(c("G1", "G2;G3", "G4", "", "G1"), 2),
#'   Protein.IDs = rep(c("P1", "P2;P3", "P4", "P5", "P6"), 2),
#'   logFC      = c(1.2, -0.8, 0.3, 2.0, 0.5, -1.1, 0.9, 0.4, 1.5, -0.2),
#'   P.Value    = c(0.01, 0.20, 0.50, 0.03, 0.30, 0.02, 0.10, 0.40, 0.05, 0.60),
#'   adj.P.Val  = c(0.03, 0.40, 0.60, 0.06, 0.45, 0.05, 0.20, 0.50, 0.10, 0.70),
#'   stringsAsFactors = FALSE
#' )
#' data_list <- list(
#'   data     = genes_df,
#'   se_track = SummarizedExperiment::SummarizedExperiment(assays = list(DEPs = genes_df))
#' )
#' # All comparisons, ranked by -log10(adj.P.Val) * logFC. G1 is repeated in each
#' # comparison: a warning is issued and its highest score is kept.
#' res <- get_gene_ranking(data_list, ranking_method = "signed_Pval", multi_gene = "first")
#' names(res)                               # "data" "se_track"
#' res$data[["B_vs_A"]]$ranking
#' res$data[["B_vs_A"]]$ranking_info
#' # The same scores named with the proteins (P5 is ranked here, its row has no gene name)
#' res$data[["B_vs_A"]]$ranking_protein
#'
#' # What was added to the SE object
#' names(S4Vectors::metadata(res$se_track)$results)   # "gene_ranking"
#' names(S4Vectors::metadata(res$se_track)$steps)     # "gene_ranking_B_vs_A" ...
#'
#' # One comparison, one entry per gene of "G2;G3", lowest score for repeated genes
#' # (`data_list` itself is never modified, so it can be used again)
#' get_gene_ranking(data_list, ranking_method = "logFC", comparison = "C_vs_A",
#'                  multi_gene = "split", repeated_genes = "MIN")
#'
#' @export
get_gene_ranking <- function(data_list,
                             ranking_method = c("logFC", "P.Value", "adj.P.Val", "signed_Pval"),
                             comparison = NULL,
                             multi_gene = c("ask", "first", "split"),
                             repeated_genes = c("MAX", "MIN"),
                             gene_col = "Gene.Names",
                             protein_col = "Protein.IDs",
                             multi_protein = c("split", "first"),
                             names_sep = ";",
                             from = "DEPs") {
  
  #####################
  # CHECKING ARGUMENTS
  #####################
  
  # Check the arguments, the columns needed for the chosen score and their type.
  if (!is.list(data_list) || !all(c("data", "se_track") %in% names(data_list))) {
    stop("`data_list` must be a list with the elements `data` and `se_track`.", call. = FALSE)
  }
  if (!is.data.frame(data_list$data)) stop("`data_list$data` must be a data frame.", call. = FALSE)
  if (!inherits(data_list$se_track, "SummarizedExperiment")) {
    stop("`data_list$se_track` must be a SummarizedExperiment object.", call. = FALSE)
  }
  if (!is.character(from) || length(from) != 1L || !(from %in% assayNames(data_list$se_track))) {
    stop("Assay '", paste(from, collapse = ", "), "' (`from`) not found in `data_list$se_track`. ",
         "Available assays: ", paste(assayNames(data_list$se_track), collapse = ", "), call. = FALSE)
  }
  
  ranking_method <- match.arg(ranking_method)
  repeated_genes <- match.arg(toupper(repeated_genes), c("MAX", "MIN"))
  multi_gene     <- match.arg(multi_gene)
  multi_protein  <- match.arg(multi_protein)
  comparison_col <- "Comparison"
  needed <- switch(ranking_method, signed_Pval = c("logFC", "adj.P.Val"), ranking_method)
  missing_cols <- setdiff(c(comparison_col, gene_col, needed), names(data_list$data))
  
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in data_list$data ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  not_numeric <- needed[!vapply(data_list$data[needed], is.numeric, logical(1))]
  
  if (length(not_numeric) > 0) {
    stop("Column(s) must be numeric: ", paste(not_numeric, collapse = ", "), call. = FALSE)
  }
  
  # The protein ranking is built only if the column with the proteins exists
  build_protein <- !is.null(protein_col) && protein_col %in% names(data_list$data)
  if (!is.null(protein_col) && !build_protein) {
    warning("Column '", protein_col, "' (`protein_col`) not found in `data_list$data`: ",
            "the protein ranking is not built.", call. = FALSE)
  }
  
  ##############################
  # COMPARISONS SELECTED (OR ALL)
  ##############################
  
  available <- unique(as.character(data_list$data[[comparison_col]]))
  available <- available[!is.na(available)] 
  if (is.null(comparison)) {
    comparison <- available # All by default
  } else {
    # Check each one is written as in the column Comparison
    if (!is.character(comparison)) stop("Comparisons must be a character vector or NULL.", call. = FALSE)
    comparison <- unique(comparison)
    unknown <- setdiff(comparison, available)
    if (length(unknown) > 0) {
      stop("Some comparisons are not found in Comparison column. Available comparisons are: ", paste0("'", available, "'", collapse = ", "), call. = FALSE)
    }
  }
  if (length(comparison) == 0) stop("No comparison found in data_list$data", call. = FALSE)
  
  # Check now (before any work or question to the user) that the result and the
  # steps that will be saved do not exist yet in the SE object.
  step_names <- paste0("gene_ranking_", comparison)
  if ("gene_ranking" %in% names(metadata(data_list$se_track)$results)) {
    stop("The 'gene_ranking' result already exists in `data_list$se_track`.", call. = FALSE)
  }
  repeated_steps <- intersect(step_names, names(metadata(data_list$se_track)$steps))
  if (length(repeated_steps) > 0) {
    stop("Step(s) already recorded in `data_list$se_track`: ", paste(repeated_steps, collapse = ", "), call. = FALSE)
  }
  
  # Decide once, for all the selected comparisons, how to handle rows with several
  # gene names (it asks the user only if multi_gene = "ask" and there are such rows).
  in_scope   <- data_list$data[[comparison_col]] %in% comparison
  multi_gene <- .resolve_multi_gene(as.character(data_list$data[[gene_col]][in_scope]), multi_gene, names_sep)
  
  # Create the column with the signed score (only for ranking_method = "signed_Pval").
  # pmax() sets a minimum value so that an adj.P.Val of exactly 0 does not give Inf.
  if (ranking_method == "signed_Pval") {
    data_list$data$signed_Pval <- -log10(pmax(data_list$data$adj.P.Val, .Machine$double.xmin)) * data_list$data$logFC
  }
  
  # Rank each comparison separately.
  rankings         <- list()
  rankings_protein <- list()
  counts           <- list()
  for (cmp in comparison) {
    
    # Rows of this comparison, with their score. The score is the same for both
    # identifiers: only the names change.
    d     <- data_list$data[data_list$data[[comparison_col]] %in% cmp, , drop = FALSE]
    score <- d[[ranking_method]]
    
    # Genes: rows without a usable score or without a gene name are excluded, the rows
    # with several gene names are handled according to `multi_gene`, the highest ("MAX")
    # or the lowest ("MIN") score of each repeated gene is kept and the genes are sorted
    # from the highest to the lowest score.
    g <- .rank_vector(score, as.character(d[[gene_col]]), multi_gene, names_sep, repeated_genes)
    if (length(g$ranking) == 0) {
      stop("Comparison '", cmp, "': no gene with a valid name and score was found.", call. = FALSE)
    }
    
    # Proteins: the same steps with the protein accessions
    p <- NULL
    if (build_protein) {
      p <- .rank_vector(score, as.character(d[[protein_col]]), multi_protein, names_sep, repeated_genes)
    }
    
    rankings[[cmp]] <- g$ranking
    if (!is.null(p) && length(p$ranking) > 0) {
      rankings_protein[[cmp]] <- p$ranking
    }
    counts[[cmp]] <- list(
      comparison           = cmp,
      n_rows_input         = g$n_input,
      n_rows_excluded      = g$n_excluded,
      n_rows_multi_gene    = g$n_multi,
      multi_gene           = multi_gene,
      n_repeated_genes     = g$n_dup,
      repeated_genes       = repeated_genes,
      n_genes_ranked       = length(g$ranking),
      n_proteins_ranked    = if (is.null(p)) NA_integer_ else length(p$ranking),
      multi_protein        = if (build_protein) multi_protein else NA_character_,
      ranking_method       = ranking_method
    )
  }
  
  # Warn once about the comparisons with repeated genes or scores without direction.
  with_dup <- names(counts)[vapply(counts, function(x) x$n_repeated_genes > 0, logical(1))]
  if (length(with_dup) > 0) {
    warning("Repeated genes found in ", length(with_dup), " comparison(s): ",
            paste(with_dup, collapse = ", "), ". The ", repeated_genes,
            " score was kept for each repeated gene.", call. = FALSE)
  }
  no_sign <- names(rankings)[vapply(rankings, function(x) all(x >= 0), logical(1))]
  if (length(no_sign) > 0) {
    warning("All scores are >= 0 in ", length(no_sign), " comparison(s) (", paste(no_sign, collapse = ", "),
            "): the ranking has no direction (up/down). Check that `", ranking_method,
            "` is the score you want to rank by.", call. = FALSE)
  }
  
  #############
  # OUTPUT OBJECTS
  #############
  
  # One element per comparison, named after it, with its ranking and its information.
  output <- lapply(comparison, function(cmp) {
    list(ranking = rankings[[cmp]], ranking_protein = rankings_protein[[cmp]], ranking_info = counts[[cmp]])
  })
  names(output) <- comparison
  
  #####################
  # UPDATING SE OBJECT
  #####################
  
  # Save the rankings as the result `gene_ranking` (the step of each comparison is
  # recorded below, so that it can be named after the comparison).
  se_new <- add_results(se = data_list$se_track, new_result = output,
                        transformation = "gene_ranking", record_step = FALSE)
  
  # One step per comparison: its params are the ranking information.
  for (cmp in comparison) {
    metadata(se_new) <- add_steps(se = se_new, step = paste0("gene_ranking_", cmp),
                                  from = from, params = counts[[cmp]])
  }
  
  #####################
  # RETURNING OUTPUT
  #####################
  
  list(data = output, se_track = se_new)
}


#############
# Internal function
#############

#' Decide how to handle rows with several gene names (internal)
#'
#' Internal helper of [get_gene_ranking()]. If `multi_gene` is `"ask"` and the
#' table has rows with several gene names, it asks the user in an interactive
#' session; in a non-interactive session it warns and keeps the first name.
#'
#' @param gene_names Character vector with the gene names of the table.
#' @param multi_gene `"ask"`, `"first"` or `"split"`.
#' @param sep Separator between gene names inside one row.
#' @return `"first"` or `"split"`.
#' @keywords internal
#' @noRd
.resolve_multi_gene <- function(gene_names,
                                multi_gene = c("ask", "first", "split"),
                                sep = ";") {
  # Validate the option; "first" and "split" are returned without asking anything.
  multi_gene <- match.arg(multi_gene)
  if (multi_gene != "ask") return(multi_gene)
  
  # Find the rows with several gene names; if there are none, nothing to decide.
  multi <- !is.na(gene_names) & grepl(sep, gene_names, fixed = TRUE)
  if (!any(multi)) return("first")
  
  # Summarise the affected rows (how many, up to how many genes per row, examples).
  n_genes <- lengths(strsplit(gene_names[multi], sep, fixed = TRUE))
  msg <- sprintf(
    "%d row(s) (%.2f%% of the table) have several gene names (up to %d genes per row), e.g.: %s",
    sum(multi), 100 * mean(multi), max(n_genes),
    paste(utils::head(unique(gene_names[multi]), 3), collapse = " | ")
  )
  
  # A menu cannot be shown in a non-interactive session: warn and keep the first name.
  if (!interactive()) {
    warning(msg, ". Non-interactive session: keeping only the first gene name. ",
            "Set `multi_gene` to \"first\" or \"split\" to choose explicitly.", call. = FALSE)
    return("first")
  }
  
  # Interactive session: show the summary and let the user choose.
  message(msg)
  choice <- utils::menu(
    c("Keep only the first gene name of each row",
      "Split into one row per gene (same value for each gene)"),
    title = "How should rows with several gene names be handled?"
  )
  if (choice == 0) stop("No option selected.", call. = FALSE)
  c("first", "split")[choice]
}


#' Rank one set of identifiers by their score (internal)
#'
#' Internal helper of [get_gene_ranking()]. It is used for the genes and for the
#' proteins, so both rankings follow exactly the same steps.
#'
#' @param score Numeric vector with the score of each row.
#' @param ids Character vector with the identifiers of each row (one or several,
#'   separated by `names_sep`).
#' @param multi `"first"` or `"split"`: what is done with the rows with several identifiers.
#' @param names_sep Separator between identifiers inside one row.
#' @param repeated_genes `"MAX"` or `"MIN"`: score kept for a repeated identifier.
#' @return A list with `ranking` (named numeric vector sorted in decreasing order, it can
#'   be empty), `n_input`, `n_excluded`, `n_multi` and `n_dup`.
#' @keywords internal
#' @noRd
.rank_vector <- function(score, ids, multi, names_sep, repeated_genes) {
  
  # Exclude rows without a usable score or without an identifier.
  ok      <- is.finite(score) & !is.na(ids) & nzchar(trimws(ids))
  n_input <- length(score)
  score   <- score[ok]
  ids     <- ids[ok]
  
  # Separate the identifiers that share a row, trim spaces, drop empty pieces and
  # keep the first one or one entry per identifier, as set in `multi`.
  parts   <- strsplit(ids, names_sep, fixed = TRUE)
  parts   <- lapply(parts, function(p) { p <- trimws(p); p[nzchar(p)] })
  n_multi <- sum(lengths(parts) > 1)
  if (multi == "first") {
    parts <- lapply(parts, function(p) p[seq_len(min(1L, length(p)))])
  }
  score <- rep(score, times = lengths(parts))
  names(score) <- unlist(parts, use.names = FALSE)
  
  # Repeated identifiers: keep the highest ("MAX") or the lowest ("MIN") score, then
  # sort from the highest to the lowest score, as GSEA requires.
  n_dup <- 0L
  if (length(score) > 0) {
    score <- score[order(score, decreasing = (repeated_genes == "MAX"))]
    n_dup <- sum(duplicated(names(score)))
    score <- score[!duplicated(names(score))]
    score <- sort(score, decreasing = TRUE)
  }
  
  list(ranking = score, n_input = n_input, n_excluded = sum(!ok), n_multi = n_multi, n_dup = n_dup)
}