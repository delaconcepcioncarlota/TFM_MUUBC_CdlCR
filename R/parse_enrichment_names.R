# parse_enrichment_names.R

#' Parses the names of a list of enrichment results
#'
#' @param x named list of results (enrichResult / gseaResult) or character vector of names
#' @param default_analysis "ORA" or "GSEA", used for names without an analysis prefix
#'
#' @return data.frame with name, analysis, db, ontology (NA if the db is not GO) and comparison
#'
#' @export

parse_enrichment_names <- function(x, default_analysis = NA_character_){
  
  ################
  # CHECKING ARGS
  ################
  
  nms <- if (is.character(x)) x else names(x)
  
  empty <- data.frame(name = character(0), analysis = character(0),
                      db = character(0), ontology = character(0),
                      comparison = character(0), stringsAsFactors = FALSE)
  
  if (length(nms) == 0) return(empty)
  
  ################
  # PARSING NAMES
  ################
  
  # The analysis prefix is optional, as the names of ora_all have no 'ORA_' FIX ME: will not be optional due there exist a functiona which generates the names
  # The comparison is everything after the db (and ontology), so it can contain '_'
  # 'PC' (Pathway Commons) is named like this in the steps of se_track
  pattern <- "^(?:(ORA|GSEA)_)?(?:(GO)_(BP|CC|MF)|(KEGG|MKEGG|WP|PC))_(.+)$"
  m  <- regmatches(nms, regexec(pattern, nms, perl = TRUE))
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