# loading_common.R

# Functions shared by the loading functions (loading_spectronaut, loading_nadia...), so each one does not repeat the same code.

#' Query UniProt in chunks, with a coloured progress bar
#'
#' Maps the identifiers with `UniProt.ws::mapUniProt()` in chunks, so that a progress bar can advance, and it hides the bar that
#' `mapUniProt()` shows itself (a spinner that says "binding paginated requests"). That bar is made with the package `progress`,
#' which is turned off with its option `progress_enabled` only while `mapUniProt()` works, so the bar of this function is shown.
#'
#' @param query character vector with the identifiers to map.
#' @param from,to databases of UniProt, as in `UniProt.ws::mapUniProt()`, e.g. `"UniProtKB_AC-ID"` and `"Gene_Name"`.
#' @param what what is being searched, to write it in the bar (e.g. `"Gene.Names"` or `"EntrezID"`).
#' @param chunk_size number of identifiers in each query to UniProt (2000 by default). Each query has a fixed cost of its own, so
#'   a small size makes the bar smoother but the whole search slower.
#'
#' @return A data.frame with the columns `From` and `To`, as `mapUniProt()` gives it (all the chunks together).
#' @keywords internal
#' @noRd
.query_uniprot <- function(query, from, to, what, chunk_size = 2000){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.character(query), is.character(what), length(what) == 1,
            is.numeric(chunk_size), length(chunk_size) == 1, chunk_size >= 1)
  
  # Nothing to search
  if (length(query) == 0){
    return(data.frame(From = character(0), To = character(0), stringsAsFactors = FALSE))
  }
  
  ###############
  # PROGRESS BAR
  ###############
  
  chunks <- split(query, ceiling(seq_along(query) / chunk_size))
  
  # Blocks if the console shows UTF-8, plain characters if not
  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  
  pb <- progress::progress_bar$new(
    format     = paste0("  ", crayon::cyan("Searching :what"), " in UniProt  [", crayon::green(":bar"), "] ",
                        crayon::yellow(":percent"), "  ", crayon::silver(":elapsedfull")),
    total      = length(chunks),
    complete   = if (utf8) "\u2588" else "=",
    incomplete = if (utf8) "\u2591" else "-",
    clear      = FALSE,
    show_after = 0
  )
  pb$tick(0, tokens = list(what = what))     # shows the bar at 0%
  
  ##########
  # QUERIES
  ##########
  
  res <- lapply(chunks, function(chunk){
    
    # The bar of mapUniProt is turned off only while it works, to be able to show the one of this function
    op <- options(progress_enabled = FALSE)
    out <- tryCatch(
      withCallingHandlers(
        UniProt.ws::mapUniProt(from = from, to = to, query = chunk),
        warning = function(w) invokeRestart("muffleWarning")
      ),
      finally = options(op)
    )
    
    pb$tick(tokens = list(what = what))
    out
  })
  
  res <- do.call(rbind, unname(res))
  rownames(res) <- NULL
  
  return(res)
}


#' Symbols and Entrez IDs of the protein groups (UniProt)
#'
#' Each kind of identifier is searched with its own coloured progress bar, which says if it is searching Gene.Names or EntrezID.
#'
#' @param groups character vector with the protein group of each row (UniProt accessions separated by ";"). 
#'   The repeated groups are queried only once
#' @param symbol,entrez which identifiers are obtained (at least one)
#'
#' @return list with `table` (data.frame with ProteinGroups and, as it is asked, Gene.Names and EntrezID; one row per 
#'   unique protein group; several identifiers of a group separated by ";") and `summary` (data.frame with the coverage)
#'
#' @keywords internal
#' @noRd
.annotate_groups <- function(groups, symbol = TRUE, entrez = TRUE){
  
  ###############
  # CHECKING ARGS
  ###############
  stopifnot(is.character(groups), !anyNA(groups), 
            is.logical(symbol), length(symbol) == 1, is.logical(entrez), length(entrez) == 1, symbol || entrez)
  
  ########################
  # UNIQUE GROUPS AND IDS
  ########################
  
  # Unique protein groups (avoid repeating work in every comparison)
  unique_groups <- unique(groups)
  
  # Unique UniProt IDs
  ids <- unique(unlist(strsplit(unique_groups, ";", fixed = TRUE)))
  
  ###########
  # MAPPING
  ###########
  
  # One progress bar for each kind of identifier, with its name (Gene.Names or EntrezID)
  map_ids <- function(to, what){
    .query_uniprot(ids, from = "UniProtKB_AC-ID", to = to, what = what)
  }
  
  symbol_map <- if (symbol) map_ids("Gene_Name", "Gene.Names") else NULL
  entrez_map <- if (entrez) map_ids("GeneID", "EntrezID") else NULL
  
  # IDs not mapped by any method
  unmapped_ids <- setdiff(ids, union(symbol_map$From, entrez_map$From))
  
  if (length(unmapped_ids) > 0){
    warning(length(unmapped_ids), " UniProt ID(s) could not be mapped to ", 
            paste(c("Symbol", "Entrez")[c(symbol, entrez)], collapse = " nor "), ": ",
            .show_ids(unmapped_ids), call. = FALSE)
  }
  
  # The identifiers of each protein group (all the ones of its accessions), collapsed with ;
  collapse_by_group <- function(map){
    lookup <- split(map$To, map$From)
    vapply(strsplit(unique_groups, ";", fixed = TRUE), function(pg_ids){
      x <- unique(unlist(lookup[pg_ids]))
      x <- x[!is.na(x) & nzchar(x)]
      if (length(x)) paste(x, collapse = ";") else NA_character_
    }, character(1))
  }
  
  annotation_tbl <- data.frame(ProteinGroups = unique_groups, stringsAsFactors = FALSE)
  if (symbol) annotation_tbl$Gene.Names <- collapse_by_group(symbol_map)
  if (entrez) annotation_tbl$EntrezID   <- collapse_by_group(entrez_map)
  
  ###########
  # COVERAGE
  ###########
  
  n <- nrow(annotation_tbl)
  
  has_symbol <- if (symbol) !is.na(annotation_tbl$Gene.Names) else rep(FALSE, n)
  has_entrez <- if (entrez) !is.na(annotation_tbl$EntrezID)   else rep(FALSE, n)
  
  both        <- has_symbol & has_entrez
  only_symbol <- has_symbol & !has_entrez
  only_entrez <- !has_symbol & has_entrez
  none        <- !has_symbol & !has_entrez
  
  # Warnings
  if (any(none)){
    warning(sum(none), " protein group(s) without ", paste(c("Symbol", "Entrez")[c(symbol, entrez)], collapse = " nor "), ": ",
            .show_ids(annotation_tbl$ProteinGroups[none]), call. = FALSE)
  }
  
  if (symbol && entrez && any(only_symbol)){
    warning(sum(only_symbol), " protein group(s) mapped only to Symbol (", round(100 * mean(only_symbol), 2), "%).", call. = FALSE)
  }
  
  if (symbol && entrez && any(only_entrez)){
    warning(sum(only_entrez), " protein group(s) mapped only to EntrezID (", round(100 * mean(only_entrez), 2), "%).", call. = FALSE)
  }
  
  # Summary table
  pct <- function(x) sprintf("%d (%.2f%%)", sum(x), 100 * sum(x) / n)
  
  annotation_summary <- if (symbol && entrez){
    data.frame(Proteins.Total = n, 
               Both.Names     = pct(both), 
               Only.Symbol    = pct(only_symbol), 
               Only.Entrez    = pct(only_entrez), 
               No.Match       = pct(none), 
               check.names = FALSE)
  } else {
    data.frame(Proteins.Total = n, 
               With.Id        = pct(!none), 
               No.Match       = pct(none), 
               check.names = FALSE)
  }
  
  return(list(table = annotation_tbl, summary = annotation_summary))
}


#' Change column: Up, Down or No change
#'
#' Adds the column `Change` to a table of differential results. A protein is `"Up"` if its adjusted p-value is at most 
#' `adj.Pvalue` and its `logFC` is at least `logFC`. It is `"Down"` if the adjusted p-value passes and its `logFC` is at most 
#' `-logFC`. Otherwise it is `"No change"` (also when `logFC` or `adj.P.Val` is `NA`). Both thresholds include their limit value.
#'
#' @param data data.frame with at least one row and the numeric columns `logFC` and `adj.P.Val`.
#' @param logFC threshold of the fold change (a single number). If it is negative, its absolute value is used, with a warning.
#' @param adj.Pvalue threshold of the adjusted p-value (a single number between 0 and 1).
#'
#' @return `data` with the new column `Change` (`"Up"`, `"Down"` or `"No change"`).
#' @keywords internal
#' @noRd
.get_change <- function(data, logFC, adj.Pvalue){
  
  #################
  # CHECKING INPUT
  #################
  
  # Check that data is a data.frame
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  
  # Check that data has at least one row
  if (nrow(data) == 0) {
    stop("`data` contains no rows.", call. = FALSE)
  }
  
  # Check that the compulsory columns are present
  required_cols <- c("logFC", "adj.P.Val")
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s) in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  
  # Check that the compulsory columns are numeric
  not_numeric <- required_cols[!vapply(data[required_cols], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    stop("Column(s) not numeric in `data`: ",
         paste(not_numeric, collapse = ", "), call. = FALSE)
  }
  
  # Check that logFC is a single, non-missing number
  if (!is.numeric(logFC) || length(logFC) != 1 || is.na(logFC)) {
    stop("`logFC` must be a single number.", call. = FALSE)
  }
  
  # If logFC is negative, its absolute value is used for both Up and Down
  if (logFC < 0) {
    warning("`logFC` is negative (", logFC, "). Its absolute value (", abs(logFC),
            ") will be used as threshold: proteins with logFC >= ", abs(logFC),
            " are Up and proteins with logFC <= -", abs(logFC), " are Down.",
            call. = FALSE)
    logFC <- abs(logFC)
  }
  
  # Check that adj.Pvalue is a single number between 0 and 1
  if (!is.numeric(adj.Pvalue) || length(adj.Pvalue) != 1 || is.na(adj.Pvalue) ||
      adj.Pvalue < 0 || adj.Pvalue > 1) {
    stop("`adj.Pvalue` must be a single number between 0 and 1.", call. = FALSE)
  }
  
  ###################
  # ASSIGNING CHANGE
  ###################
  
  # Row-wise conditions
  is_sig  <- !is.na(data$adj.P.Val) & data$adj.P.Val <= adj.Pvalue
  is_up   <- !is.na(data$logFC) & data$logFC >=  logFC
  is_down <- !is.na(data$logFC) & data$logFC <= -logFC
  
  data$Change <- "No change"
  data$Change[is_sig & is_up]   <- "Up"
  data$Change[is_sig & is_down] <- "Down"
  
  return(data)
}

#' Show the first identifiers of a vector
#'
#' Pastes the first `n` elements of `x`. If there are more, it says how many are left. It is used in the messages of the loading
#' functions.
#'
#' @param x vector with the identifiers.
#' @param n number of identifiers to show (20 by default).
#' @param sep separator between identifiers (`", "` by default).
#'
#' @return A single string. For example, `.show_ids(letters, 3)` gives `"a, b, c, ... (+23 more)"`.
#' @keywords internal
#' @noRd
.show_ids <- function(x, n = 20, sep = ", ") {
  if (length(x) > n) {
    paste0(paste(x[seq_len(n)], collapse = sep), sep, "... (+", length(x) - n, " more)")
  } else {
    paste(x, collapse = sep)
  }
}
