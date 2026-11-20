# loading_common.R

# Functions shared by the loading functions (loading_spectronaut, loading_nadia...), so each one does not repeat the same code.

#' Symbols and Entrez IDs of the protein groups (UniProt)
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
  
  #####################
  # UNIQUE GROUPS AND IDS
  #####################
  
  # Unique protein groups (avoid repeating work in every comparison)
  unique_groups <- unique(groups)
  
  # Unique UniProt IDs
  ids <- unique(unlist(strsplit(unique_groups, ";", fixed = TRUE)))
  
  ###########
  # MAPPING
  ###########
  
  map_ids <- function(to){
    withCallingHandlers(
      UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = to, query = ids),
      warning = function(w) invokeRestart("muffleWarning")
    )
  }
  
  symbol_map <- if (symbol) map_ids("Gene_Name") else NULL
  entrez_map <- if (entrez) map_ids("GeneID") else NULL
  
  # IDs not mapped by any method
  unmapped_ids <- setdiff(ids, union(symbol_map$From, entrez_map$From))
  
  if (length(unmapped_ids) > 0){
    warning(length(unmapped_ids), " UniProt ID(s) could not be mapped to ", 
            paste(c("Symbol", "Entrez")[c(symbol, entrez)], collapse = " nor "), ": ",
            show_ids(unmapped_ids), call. = FALSE)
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
            show_ids(annotation_tbl$ProteinGroups[none]), call. = FALSE)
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