# parse_enrichment_names.R

#' Parses the names of a list of enrichment results
#'
#' @param x named list of results (enrichResult / gseaResult) or character vector of names
#' @param default_analysis "ORA" or "GSEA", used for names without an analysis prefix
#' @param ortholog_sp species of the ortholog used in the functional analysis (`NULL` if none was used), as it is saved in the
#'   step `finded_ortholog` (`ortholog_sp`, e.g. "Homo sapiens" or "Saccharomyces cerevisiae S288C"). The results made with an
#'   ortholog end with `_<ortholog_sp>` (with `_` instead of spaces): that end is not part of the comparison. See `.parse_results_names()`
#'   to get it from a `se_track`.
#'
#' @return data.frame with name, analysis, db, ontology (NA if the db is not GO) and comparison
#'
#' @export

parse_enrichment_names <- function(x, default_analysis = NA_character_, ortholog_sp = NULL){
  
  ################
  # CHECKING ARGS
  ################
  
  nms <- if (is.character(x)) x else names(x)
  
  if (!is.null(ortholog_sp) && (!is.character(ortholog_sp) || length(ortholog_sp) != 1 ||
                                is.na(ortholog_sp) || !nzchar(trimws(ortholog_sp)))){
    stop("'ortholog_sp' must be NULL or a single non-empty character")
  }
  
  empty <- data.frame(name = character(0), analysis = character(0),
                      db = character(0), ontology = character(0),
                      comparison = character(0), stringsAsFactors = FALSE)
  
  if (length(nms) == 0) return(empty)
  
  ################
  # PARSING NAMES
  ################
  
  # The species of the ortholog is the end of the name (the same as .res_names() writes it): it is removed to parse the name,
  # the full name is the one that is returned
  nms_parse <- nms
  if (!is.null(ortholog_sp)){
    suffix       <- paste0("_", gsub("[[:space:]]+", "_", trimws(ortholog_sp)))
    has_suffix   <- !is.na(nms) & endsWith(nms, suffix)
    nms_parse[has_suffix] <- substr(nms[has_suffix], 1, nchar(nms[has_suffix]) - nchar(suffix))
  }

  # The comparison appears after the functional annotation in the name
  pattern <- "^(?:(ORA|GSEA)_)?(?:(GO)_(BP|CC|MF)|(KEGG|MKEGG|WP|PC))_(.+)$"
  m  <- regmatches(nms_parse, regexec(pattern, nms_parse, perl = TRUE))
  ok <- lengths(m) > 0
  
  if (any(!ok)){
    warning("These names do not follow the expected structure and are ignored: ",
            paste(nms[!ok], collapse = ", "), call. = FALSE)
  }
  if (!any(ok)) return(empty)
  
  has <- function(v) !is.na(v) && nzchar(v)
  
  rows <- lapply(which(ok), function(i){
    g     <- m[[i]]    #1 = all, 2 = analysis, 3 = GO, 4 = ontology, 5 = other db, 6 = comparison
    is_go <- has(g[3])
    data.frame(name       = nms[i],
               analysis   = if (has(g[2])) g[2] else default_analysis,
               db         = if (is_go) "GO" else g[5],
               ontology   = if (is_go) g[4] else NA_character_,
               comparison = g[6],
               stringsAsFactors = FALSE)
  })
  
  return(do.call(rbind, rows))
}
