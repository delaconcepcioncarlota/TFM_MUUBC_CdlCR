# get_geneset.R
# Single entry point to obtain gene sets for GSEA from three possible sources:
#   "msigdbr"   : MSigDB collections through msigdbr (human, mouse and 18 more species)
#   "file"      : own annotation (GMT file, delimited table or data frame)
#   "orthologs" : human MSigDB sets translated to another species with babelgene
#                 (optional dependency, for species not covered by msigdbr)
#
# Always returns the same object: a data frame with two columns (term, gene),
# i.e. the TERM2GENE format expected by clusterProfiler::GSEA().
# TERM2NAME is not needed for MSigDB because the set ID already is its name.
#
# TESTED: syntax, source = "file" (GMT, csv, data frame), cleaning, overlap
# check, geneset_to_list() and the missing-package errors.
# NOT TESTED: the "msigdbr" and "orthologs" routes (msigdbr and babelgene could
# not be installed where this was written). Run the examples at the bottom and
# check names(msigdbr::msigdbr(...)) in your installed version.

#' Get gene sets for GSEA
#'
#' @param source One of "msigdbr", "file" or "orthologs".
#' @param species Scientific name of the species of the GENES in the output
#'   (e.g. "Homo sapiens"). For source = "orthologs" it is the target species
#'   and must not be human. Ignored for source = "file".
#' @param db_species Source MSigDB division for source = "msigdbr": "HS" (human
#'   database, converted to `species` by orthology when `species` is not human)
#'   or "MM" (mouse-native database).
#' @param collection,subcollection MSigDB collection (e.g. "H", "C5") and
#'   subcollection (e.g. "GO:BP"). Check valid values with
#'   msigdbr::msigdbr_collections(). NULL = all.
#' @param file For source = "file": a path to a .gmt file, a path to a .csv /
#'   .tsv / .txt table (first column = term, second column = gene) or a data
#'   frame with the same two columns.
#' @param id_type Gene identifier in the output for msigdbr / orthologs:
#'   "symbol", "entrez" or "ensembl". Must match the identifiers of your
#'   ranked proteins. Ignored for source = "file" (IDs are used as provided).
#' @param min_support For source = "orthologs": minimum number of databases
#'   supporting each ortholog pair (babelgene::orthologs).
#' @param check_ids Optional character vector with the gene IDs of your data.
#'   If given, the fraction found in the gene sets is reported.
#' @param min_overlap Warn when that fraction is below this value. It is a
#'   heuristic: small collections (e.g. Hallmark) cover few genes even when
#'   IDs are correct, so keep it low.
#' @param verbose Print a short summary.
#'
#' @return A data frame with columns `term` and `gene`. Provenance is stored in
#'   attr(x, "geneset_info").
#' @export
# FIX ME: CORREGIR PARA QUE NO SIEMPRE LLAME A MSigDB Y PODER LLAMAR A KEGG o lo que sea
get_geneset <- function(source = c("file","dataset"),
                        species = "Homo sapiens",
                        db_species = "HS",
                        collection = NULL,
                        subcollection = NULL,
                        file = NULL,
                        id_type = c("symbol", "entrez", "ensembl"),
                        min_support = 3,
                        check_ids = NULL,
                        min_overlap = 0.1,
                        verbose = TRUE) {
  source  <- match.arg(source)
  id_type <- match.arg(id_type)
  
  gs <- switch(
    source,
    msigdbr = .gs_from_msigdbr(species, db_species, collection, subcollection, id_type),
    file = {
      if (is.null(file)) stop("`file` is required when source = \"file\".", call. = FALSE)
      .gs_from_file(file)
    },
    orthologs = .gs_from_orthologs(species, collection, subcollection, id_type, min_support)
  )
  
  gs <- .gs_clean(gs)
  
  if (verbose) {
    sizes <- table(gs$term)
    message(sprintf(
      "get_geneset: %d gene sets, %d unique genes (set size: median %d, range %d-%d).",
      length(sizes), length(unique(gs$gene)),
      as.integer(stats::median(sizes)), as.integer(min(sizes)), as.integer(max(sizes))
    ))
  }
  
  if (!is.null(check_ids)) {
    ov <- mean(unique(as.character(check_ids)) %in% gs$gene)
    if (verbose) {
      message(sprintf("get_geneset: %.1f%% of `check_ids` are present in the gene sets.", 100 * ov))
    }
    if (ov < min_overlap) {
      warning(sprintf(
        paste0("Only %.1f%% of `check_ids` are present in the gene sets (< %.1f%%). ",
               "Check that the identifier type (id_type) and the species match your data."),
        100 * ov, 100 * min_overlap
      ), call. = FALSE)
    }
  }
  
  attr(gs, "geneset_info") <- list(
    source            = source,
    species           = if (source == "file") NA_character_ else species,
    db_species        = if (source == "msigdbr") db_species else NA_character_,
    collection        = collection,
    subcollection     = subcollection,
    id_type           = if (source == "file") "as provided" else id_type,
    msigdbr_version   = .gs_pkg_version("msigdbr"),
    babelgene_version = if (source == "orthologs") .gs_pkg_version("babelgene") else NA_character_,
    created           = Sys.time()
  )
  gs
}

#' Convert the output of get_geneset() to a named list
#' (the format expected by enrichit::gsea()).
#' @export
geneset_to_list <- function(geneset) {
  split(geneset$gene, geneset$term)
}

# ---- internal helpers -------------------------------------------------------

.gs_pkg_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(utils::packageVersion(pkg))
  } else {
    NA_character_
  }
}

.gs_pick_col <- function(df, candidates, what) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) {
    stop("Could not find a column for ", what, " in the msigdbr output. Columns available: ",
         paste(names(df), collapse = ", "), call. = FALSE)
  }
  hit[1]
}

.gs_from_msigdbr <- function(species, db_species, collection, subcollection, id_type) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required for source = \"msigdbr\". ",
         "Install it with install.packages(\"msigdbr\").", call. = FALSE)
  }
  if (!db_species %in% c("HS", "MM")) {
    stop("`db_species` must be \"HS\" or \"MM\".", call. = FALSE)
  }
  valid <- msigdbr::msigdbr_species()$species_name
  if (!species %in% valid) {
    stop(sprintf(
      paste0("Species '%s' is not available in msigdbr. Use source = \"orthologs\" ",
             "(requires babelgene) or source = \"file\"."), species), call. = FALSE)
  }
  
  args <- list(db_species = db_species, species = species)
  if (!is.null(collection))    args$collection    <- collection
  if (!is.null(subcollection)) args$subcollection <- subcollection
  gs_df <- do.call(msigdbr::msigdbr, args)
  
  if (nrow(gs_df) == 0) {
    stop("msigdbr returned no gene sets. Check `collection` and `subcollection` with ",
         "msigdbr::msigdbr_collections().", call. = FALSE)
  }
  
  term_col <- .gs_pick_col(gs_df, "gs_name", "gene set names")
  gene_col <- switch(
    id_type,
    symbol  = .gs_pick_col(gs_df, "gene_symbol", "gene symbols"),
    entrez  = .gs_pick_col(gs_df, c("ncbi_gene", "entrez_gene"), "NCBI/Entrez IDs"),
    ensembl = .gs_pick_col(gs_df, "ensembl_gene", "Ensembl IDs")
  )
  data.frame(term = as.character(gs_df[[term_col]]),
             gene = as.character(gs_df[[gene_col]]),
             stringsAsFactors = FALSE)
}

.gs_from_file <- function(file) {
  if (is.data.frame(file)) {
    if (ncol(file) < 2) stop("The data frame needs at least two columns (term, gene).", call. = FALSE)
    return(data.frame(term = as.character(file[[1]]),
                      gene = as.character(file[[2]]),
                      stringsAsFactors = FALSE))
  }
  if (!is.character(file) || length(file) != 1) {
    stop("`file` must be a path or a data frame.", call. = FALSE)
  }
  if (!file.exists(file)) stop("File not found: ", file, call. = FALSE)
  
  if (grepl("\\.gmt$", file, ignore.case = TRUE)) {
    # GMT: one set per row, tab-separated: name, description, genes...
    lines <- readLines(file, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    parts <- strsplit(lines, "\t", fixed = TRUE)
    ok <- lengths(parts) >= 3
    if (!any(ok)) {
      stop("No valid GMT rows (need name, description and at least one gene, tab-separated).",
           call. = FALSE)
    }
    if (any(!ok)) {
      warning(sum(!ok), " GMT row(s) with fewer than 3 fields were dropped.", call. = FALSE)
    }
    parts <- parts[ok]
    return(data.frame(
      term = rep(vapply(parts, `[`, character(1), 1), times = lengths(parts) - 2),
      gene = unlist(lapply(parts, function(p) p[-(1:2)]), use.names = FALSE),
      stringsAsFactors = FALSE
    ))
  }
  
  tab <- if (grepl("\\.csv$", file, ignore.case = TRUE)) {
    utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    utils::read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
  }
  if (ncol(tab) < 2) stop("The table needs at least two columns (term, gene).", call. = FALSE)
  data.frame(term = as.character(tab[[1]]),
             gene = as.character(tab[[2]]),
             stringsAsFactors = FALSE)
}

.gs_from_orthologs <- function(species, collection, subcollection, id_type, min_support) {
  if (!requireNamespace("babelgene", quietly = TRUE)) {
    stop("Package 'babelgene' is required for source = \"orthologs\" but is not installed. ",
         "Install it with install.packages(\"babelgene\").", call. = FALSE)
  }
  if (identical(species, "Homo sapiens")) {
    stop("source = \"orthologs\" needs a non-human target `species`.", call. = FALSE)
  }
  if (requireNamespace("msigdbr", quietly = TRUE) &&
      species %in% msigdbr::msigdbr_species()$species_name) {
    message("Note: '", species, "' is already supported by msigdbr; ",
            "source = \"msigdbr\" is the direct route.")
  }
  
  # 1. human MSigDB sets (symbols)
  human <- .gs_from_msigdbr("Homo sapiens", "HS", collection, subcollection, "symbol")
  names(human) <- c("term", "human_symbol")
  
  # 2. human -> target species orthologs
  orth <- tryCatch(
    babelgene::orthologs(genes = unique(human$human_symbol), species = species,
                         human = TRUE, min_support = min_support, top = TRUE),
    error = function(e) {
      stop("babelgene could not provide orthologs for '", species, "'. ",
           "Check the supported species with babelgene::species(). Original error: ",
           conditionMessage(e), call. = FALSE)
    }
  )
  if (nrow(orth) == 0) {
    stop("No orthologs found for '", species, "' with min_support = ", min_support, ".",
         call. = FALSE)
  }
  
  target_col <- switch(id_type, symbol = "symbol", entrez = "entrez", ensembl = "ensembl")
  needed <- c("human_symbol", target_col)
  if (!all(needed %in% names(orth))) {
    stop("Unexpected babelgene output. Needed columns: ", paste(needed, collapse = ", "),
         ". Columns available: ", paste(names(orth), collapse = ", "), call. = FALSE)
  }
  map <- data.frame(human_symbol = as.character(orth[["human_symbol"]]),
                    gene         = as.character(orth[[target_col]]),
                    stringsAsFactors = FALSE)
  map <- map[!is.na(map$gene) & nzchar(map$gene), , drop = FALSE]
  
  # 3. translate every set
  merged <- merge(human, map, by = "human_symbol")
  if (nrow(merged) == 0) stop("No gene could be translated to '", species, "'.", call. = FALSE)
  
  message(sprintf("Orthologs: %.1f%% of human genes in the selected sets were translated to '%s'.",
                  100 * length(unique(merged$human_symbol)) / length(unique(human$human_symbol)),
                  species))
  data.frame(term = merged$term, gene = merged$gene, stringsAsFactors = FALSE)
}

.gs_clean <- function(gs) {
  gs$term <- trimws(as.character(gs$term))
  gs$gene <- trimws(as.character(gs$gene))
  keep <- !is.na(gs$term) & nzchar(gs$term) & !is.na(gs$gene) & nzchar(gs$gene)
  gs <- unique(gs[keep, c("term", "gene"), drop = FALSE])
  rownames(gs) <- NULL
  if (nrow(gs) == 0) stop("No valid term-gene pairs were found.", call. = FALSE)
  gs
}

