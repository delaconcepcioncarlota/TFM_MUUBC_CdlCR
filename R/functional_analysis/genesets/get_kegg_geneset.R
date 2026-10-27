# get_kegg_geneset.R
# KEGG pathways of ANY organism as a TERM2GENE table whose genes match your data.
#
# Steps:
#   1. organism name  -> KEGG organism code      (clusterProfiler::search_kegg_organism,
#                                                 which uses a table bundled with the package)
#   2. pathway-gene links and pathway names       from your own files (kegg_link / kegg_list)
#                                                 or from clusterProfiler::download_KEGG()
#   3. KEGG gene IDs (Entrez numbers)            -> symbols and/or UniProt accessions
#
# Returns a data frame with the columns term (pathway), kegg_id (the KEGG gene without
# the organism prefix, e.g. "10327"), symbol and protein (UniProt accessions); symbol
# and/or protein, depending on id_type.
# kegg_term2gene() gives the two-column TERM2GENE for clusterProfiler::GSEA().
# The pathway names are in attr(x, "TERM2NAME") and the provenance in
# attr(x, "geneset_info").
#
# TESTED: the logic of every step with stand-in data (organism table, link/list
# data frames, a fake converter) and the error paths.
# NOT TESTED against the real services/packages (
# download_KEGG: https://rest.kegg.jp/link/hsa/pathway
# bitr_kegg: https://rest.kegg.jp/conv/uniprot/hsa
# UniProt.ws, search_kegg_organism could not be used where this was written).
# Assumptions to check on your side are marked "ASSUMPTION".
#
# Note: KEGG data are subject to KEGG's terms of use (https://www.kegg.jp/kegg/legal.html).

#' Get KEGG pathways as TERM2GENE for a given organism
#'
#' @param organism Scientific name, e.g. "Homo sapiens". Ignored if
#'   `organism_code` is given.
#' @param organism_code KEGG organism code (e.g. "hsa"). Skips the name lookup.
#' @param organism_table Optional data frame with columns `kegg_code` and
#'   `scientific_name` to use instead of clusterProfiler's bundled table
#'   (e.g. one built from a downloaded KEGG organism list).
#' @param kegg_link Your gene-pathway file, i.e. the output of
#'   https://rest.kegg.jp/link/pathway/<code> saved as text (path to the file
#'   or a data frame). Optional.
#' @param kegg_list Your pathway-name file, i.e. https://rest.kegg.jp/list/pathway/<code>
#'   (path or data frame). Optional.
#'   If `kegg_link` is NULL the data are downloaded with download_KEGG().
#' @param id_type Identifiers to obtain for each KEGG gene: "both" (default; the
#'   columns `symbol` and `protein`), "symbol" (only the column `symbol`; matches
#'   Gene.Names) or "protein" (only the column `protein`, UniProt accessions;
#'   matches Protein.IDs).
#' @param conv_method How KEGG gene IDs are converted: "uniprot_ws" (default,
#'   one step with UniProt.ws) or "bitr_kegg" (clusterProfiler; needs access to
#'   KEGG, and UniProt.ws for symbols).
#' @param converter Advanced: a function(entrez, id_type) returning a data
#'   frame with columns `entrez` (the KEGG gene number, as sent) and `gene` (the
#'   identifier obtained). It is called once per identifier: with `id_type`
#'   "symbol" and/or "protein". Replaces the conversion step.
#' @param batch_size Identifiers per UniProt request.
#' @param verbose Print a summary and the progress: "obtaining symbols...." and
#'   "obtaining proteins...." are printed when each step really starts (each one
#'   is a separate set of requests to UniProt, so "both" takes longer than one
#'   identifier).
#' @return A data frame with the columns `term` (pathway), `kegg_id` (the KEGG
#'   gene as in the link file, without the organism prefix) and, depending on
#'   `id_type`, `symbol` and/or `protein` (UniProt accessions), in that order.
#'   There is one symbol per KEGG gene (the first one UniProt gives) and one row
#'   per accession. With `id_type = "both"` a value can be `NA` (a gene with an
#'   accession but no symbol, or the other way round); rows without any
#'   identifier are not included. The pathway names are in `attr(x, "TERM2NAME")`
#'   and the provenance in `attr(x, "geneset_info")`. Use [kegg_term2gene()] to get
#'   the two-column TERM2GENE that GSEA() expects.
#' @export
get_kegg_geneset <- function(organism = NULL,
                             organism_code = NULL, # KEGG code
                             organism_table = NULL,
                             kegg_link = NULL,
                             kegg_list = NULL,
                             id_type = c("both", "symbol", "protein"),
                             conv_method = c("uniprot_ws", "bitr_kegg"),
                             converter = NULL,
                             batch_size = 500,
                             verbose = TRUE) {
  ####################
  # CHECKING ARGUMENTS
  ####################
  
  id_type     <- match.arg(id_type)
  conv_method <- match.arg(conv_method)
  if (is.null(organism) && is.null(organism_code)) {
    stop("Give `organism` (scientific name) or `organism_code`.", call. = FALSE)
  }
  what <- if (id_type == "both") c("symbol", "protein") else id_type   # identifiers to obtain
  
  ###############
  # ORGANISM CODE
  ###############
  
  org_code <- .kg_resolve_code(organism, organism_code, organism_table)
  
  ######################################
  # PATHWAY-GENE LINKS AND PATHWAY NAMES
  ######################################
  
  t2g <- NULL
  t2n <- NULL
  path_source <- character(0)
  
  # If TERM2GENE is given
  if (!is.null(kegg_link)) { t2g <- .kg_parse_link(kegg_link);  path_source <- c(path_source, "user kegg_link") }
  # If TERM2NAME is given
  if (!is.null(kegg_list)) { t2n <- .kg_parse_list(kegg_list);  path_source <- c(path_source, "user kegg_list") }
  # If TERM2GENE is not given
  if (is.null(t2g)) {
    dl  <- .kg_download(org_code)
    t2g <- dl$t2g
    if (is.null(t2n)) t2n <- dl$t2n
    path_source <- c(path_source, "download_KEGG")
  }
  # If TERM2NAME is not given
  if (is.null(t2n)) {
    dl <- tryCatch(.kg_download(org_code), error = function(e) NULL)
    if (!is.null(dl)) {
      t2n <- dl$t2n
      path_source <- c(path_source, "download_KEGG (names)")
    } else {
      warning("No pathway names (`kegg_list` not given and the download failed): term IDs are used as names.",
              call. = FALSE)
      t2n <- data.frame(term = unique(t2g$term), name = unique(t2g$term), stringsAsFactors = FALSE)
    }
  }
  
  #######################
  # CONVERTING KEGG GENES
  #######################
  
  conv <- .kg_convert(unique(t2g$kegg_id), what, conv_method, org_code, batch_size, converter, verbose)
  
  ###########################
  # BUILDING THE OUTPUT TABLE
  ###########################
  
  # Just mantain the genes which are present in some pathway.
  # Genes associated to some pathway which are not present on the sample or
  # genes without pathway association are not maintained
  merged <- merge(t2g, conv, by = "kegg_id")
  out <- unique(merged[, c("term", "kegg_id", what), drop = FALSE]) # Delete duplicates
  # FIX ME :  quizá deberia dejar los kegg_id que no tengan simbolo ni protiena asociada, si el usuario quiere usar kegg_id, estos se han eliminado
  out <- out[rowSums(!is.na(out[, what, drop = FALSE])) > 0, , drop = FALSE] # Delete genes with NA on symbol and on protein
  out <- out[order(out$term, suppressWarnings(as.numeric(out$kegg_id)), out$kegg_id), , drop = FALSE]
  rownames(out) <- NULL
  if (nrow(out) == 0) stop("No KEGG gene could be converted to `", id_type, "`.", call. = FALSE)
  
  pct <- 100 * mean(unique(t2g$kegg_id) %in% out$kegg_id)
  
  ###############
  # PATHWAY NAMES
  ###############
  
  t2n <- t2n[t2n$term %in% out$term, , drop = FALSE]
  missing_names <- setdiff(unique(out$term), t2n$term)
  if (length(missing_names)) {
    t2n <- rbind(t2n, data.frame(term = missing_names, name = missing_names, stringsAsFactors = FALSE))
  }
  rownames(t2n) <- NULL
  
  ################
  # OUTPUT OBJECTS
  ################
  
  if (verbose) {
    sizes <- table(out$term)
    found <- vapply(what, function(w) length(unique(out[[w]][!is.na(out[[w]])])), numeric(1))
    message(sprintf(
      "get_kegg_geneset [%s]: %d rows, %d pathways, %s; %.1f%% of KEGG genes converted; set size median %d, range %d-%d.",
      org_code, nrow(out), length(sizes), paste0(found, " unique ", what, "s", collapse = ", "), pct,
      as.integer(stats::median(sizes)), as.integer(min(sizes)), as.integer(max(sizes))))
  }
  
  attr(out, "TERM2NAME") <- t2n
  attr(out, "geneset_info") <- list(
    source = "KEGG", organism = organism, organism_code = org_code,
    pathways_from = path_source, id_type = id_type,
    conv_method = if (is.null(converter)) conv_method else "custom converter",
    pct_kegg_genes_converted = pct,
    clusterProfiler_version = .kg_pkg_version("clusterProfiler"),
    UniProt.ws_version = .kg_pkg_version("UniProt.ws"),
    created = Sys.time()
  )
  out
}

#' Two-column TERM2GENE from the output of get_kegg_geneset()
#'
#' GSEA() expects a two-column TERM2GENE (term and gene). This keeps `term` and
#' one identifier column (`symbol` or `protein`), drops `kegg_id` and the other
#' identifier, and names the columns `term` and `gene`. Rows where that
#' identifier is `NA` are dropped. The attributes `TERM2NAME` and `geneset_info`
#' are kept.
#'
#' @param x Output of [get_kegg_geneset()].
#' @param id Identifier to use: "symbol" or "protein". If `NULL` (default), the
#'   first one present in `x` (`symbol` if both are).
#' @return Data frame with columns `term` and `gene`.
#' @examples
#' \dontrun{
#' T2G <- get_kegg_geneset("Homo sapiens", kegg_link = "hsa_link.txt", kegg_list = "hsa_list.txt")
#' res <- clusterProfiler::GSEA(geneList, TERM2GENE = kegg_term2gene(T2G, id = "symbol"),
#'                              TERM2NAME = attr(T2G, "TERM2NAME"))
#' }
#' @export
kegg_term2gene <- function(x, id = NULL) {
  ####################
  # CHECKING ARGUMENTS
  ####################
  
  avail <- intersect(c("symbol", "protein"), names(x))
  if (!is.data.frame(x) || !"term" %in% names(x) || length(avail) == 0) {
    stop("`x` must be the output of get_kegg_geneset().", call. = FALSE)
  }
  if (is.null(id)) id <- avail[1]
  if (length(id) != 1 || !id %in% avail) {
    stop("`id` must be one of: ", paste(avail, collapse = ", "), ".", call. = FALSE)
  }
  
  ####################
  # BUILDING TERM2GENE
  ####################
  
  out <- unique(x[!is.na(x[[id]]), c("term", id), drop = FALSE])
  names(out) <- c("term", "gene")
  rownames(out) <- NULL
  attr(out, "TERM2NAME")    <- attr(x, "TERM2NAME")
  attr(out, "geneset_info") <- attr(x, "geneset_info")
  out
}

# ---- Internal helpers -------------------------------------------------------

.kg_pkg_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
}

.kg_resolve_code <- function(organism, organism_code, organism_table) {
  ######################
  # SHORTCUT: CODE GIVEN
  ######################
  
  if (!is.null(organism_code)) return(as.character(organism_code))
  
  ########################
  # SEARCHING THE ORGANISM
  ########################
  
  if (is.null(organism_table)) {
    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
      stop("clusterProfiler is needed to look up the KEGG organism code. ",
           "Install it, or give `organism_code` or `organism_table`.", call. = FALSE)
    }
    hits <- clusterProfiler::search_kegg_organism(organism, by = "scientific_name", ignore.case = TRUE)
  } else {
    if (!all(c("kegg_code", "scientific_name") %in% names(organism_table))) {
      stop("`organism_table` needs the columns `kegg_code` and `scientific_name`.", call. = FALSE)
    }
    hits <- organism_table[grepl(organism, organism_table$scientific_name, ignore.case = TRUE), , drop = FALSE]
  }
  
  ####################
  # CHOOSING ONE MATCH
  ####################
  
  if (nrow(hits) == 0) {
    stop("No KEGG organism matches '", organism, "'. Check the scientific name or give `organism_code`.",
         call. = FALSE)
  }
  exact <- hits[tolower(trimws(hits$scientific_name)) == tolower(trimws(organism)), , drop = FALSE]
  if (nrow(exact) >= 1) hits <- exact
  if (nrow(hits) > 1) {
    stop("'", organism, "' matches ", nrow(hits), " KEGG organisms (",
         paste(utils::head(hits$kegg_code, 10), collapse = ", "),
         "...). Give the exact `organism_code`.", call. = FALSE)
  }
  as.character(hits$kegg_code)
}

.kg_read <- function(x, what) {
  ####################
  # CHECKING ARGUMENTS
  ####################
  
  if (is.data.frame(x)) return(x)
  if (!is.character(x) || length(x) != 1 || !file.exists(x)) {
    stop("`", what, "` must be a data frame or the path to an existing file.", call. = FALSE)
  }
  
  ##################
  # READING THE FILE
  ##################
  
  utils::read.table(x, sep = "\t", quote = "", comment.char = "",
                    stringsAsFactors = FALSE, header = FALSE, fill = TRUE)
}

# Which of the two columns holds the pathway IDs (e.g. "path:mmu00010" or "mmu00010")
.kg_orient <- function(df, what) {
  ############################
  # FINDING THE PATHWAY COLUMN
  ############################
  
  if (ncol(df) < 2) stop("`", what, "` needs at least two columns.", call. = FALSE)
  a <- as.character(df[[1]]); b <- as.character(df[[2]])
  is_path <- function(x) mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", x), na.rm = TRUE)
  if (is_path(a) > is_path(b)) list(path = a, other = b) else list(path = b, other = a)
}

.kg_parse_link <- function(x) {
  ########################
  # PARSING THE LINK TABLE
  ########################
  
  o <- .kg_orient(.kg_read(x, "kegg_link"), "kegg_link")
  data.frame(term    = sub("^path:", "", o$path),
             kegg_id = sub("^[A-Za-z0-9]+:", "", o$other),   # KEGG gene without the organism prefix, e.g. "hsa:"
             stringsAsFactors = FALSE)
}

.kg_strip_suffix <- function(x) {
  ##############################
  # REMOVING THE ORGANISM SUFFIX
  ##############################
  
  suffix <- paste0(" - ", sub(".* - ", "", x[1]))             # e.g. " - Mus musculus (house mouse)"
  if (mean(endsWith(x, suffix)) >= 0.9) {
    ifelse(endsWith(x, suffix), substr(x, 1, nchar(x) - nchar(suffix)), x)
  } else x
}

.kg_parse_list <- function(x) {
  ########################
  # PARSING THE LIST TABLE
  ########################
  
  df <- .kg_read(x, "kegg_list")
  if (ncol(df) < 2) stop("`kegg_list` needs at least two columns.", call. = FALSE)
  a <- as.character(df[[1]]); b <- as.character(df[[2]])
  if (mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", b), na.rm = TRUE) >
      mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", a), na.rm = TRUE)) { tmp <- a; a <- b; b <- tmp }
  data.frame(term = sub("^path:", "", a), name = .kg_strip_suffix(b), stringsAsFactors = FALSE)
}

.kg_download <- function(org_code) {
  ##################
  # CHECKING PACKAGE
  ##################
  
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("clusterProfiler is required for download_KEGG().", call. = FALSE)
  }
  
  #######################
  # DOWNLOADING FROM KEGG
  #######################
  
  kg <- tryCatch(
    clusterProfiler::download_KEGG(org_code),
    error = function(e) stop(
      "download_KEGG('", org_code, "') failed: ", conditionMessage(e),
      "\nIf KEGG is blocked on your network, save https://rest.kegg.jp/link/pathway/", org_code,
      " and https://rest.kegg.jp/list/pathway/", org_code,
      " from a browser and pass them as `kegg_link` and `kegg_list`.", call. = FALSE)
  )
  
  #################################
  # CHECKING AND PARSING THE OUTPUT
  #################################
  
  # ASSUMPTION (from memory, not verified): a list with the elements
  # KEGGPATHID2EXTID (pathway-gene) and KEGGPATHID2NAME (pathway-name).
  if (!all(c("KEGGPATHID2EXTID", "KEGGPATHID2NAME") %in% names(kg))) {
    stop("Unexpected download_KEGG() output. Elements found: ", paste(names(kg), collapse = ", "),
         ". Use `kegg_link` and `kegg_list` instead.", call. = FALSE)
  }
  list(t2g = .kg_parse_link(as.data.frame(kg$KEGGPATHID2EXTID)),
       t2n = .kg_parse_list(as.data.frame(kg$KEGGPATHID2NAME)))
}

# Joins the protein table (kegg_id, protein) and the symbol table (kegg_id, symbol)
# according to the identifiers requested in `what`.
.kg_combine <- function(prot, sym, what) {
  #################################
  # SELECTING THE REQUESTED COLUMNS
  #################################
  
  if (identical(what, "symbol"))  return(sym)
  if (identical(what, "protein")) return(prot)
  merge(sym, prot, by = "kegg_id", all = TRUE)          # columns: kegg_id, symbol, protein
}

.kg_convert <- function(kegg_id, what, conv_method, org_code, batch_size, converter, verbose) {
  ################
  # USER CONVERTER
  ################
  
  if (!is.null(converter)) {
    res <- NULL
    for (w in what) {
      if (verbose) message("obtaining ", w, "s....")
      m <- converter(kegg_id, w)
      if (!is.data.frame(m) || !all(c("entrez", "gene") %in% names(m))) {
        stop("`converter` must return a data frame with columns `entrez` and `gene`.", call. = FALSE)
      }
      m <- unique(m[!is.na(m$gene), c("entrez", "gene")])
      if (w == "symbol") m <- m[!duplicated(m$entrez), , drop = FALSE]   # one symbol per gene
      names(m) <- c("kegg_id", w)
      res <- if (is.null(res)) m else merge(res, m, by = "kegg_id", all = TRUE)
    }
    return(res[, c("kegg_id", what), drop = FALSE])
  }
  
  ################################
  # CHOOSING THE CONVERSION METHOD
  ################################
  
  if (conv_method == "uniprot_ws") .kg_conv_uniprot_ws(kegg_id, what, batch_size, verbose)
  else .kg_conv_bitr(kegg_id, what, org_code, batch_size, verbose)
}

# Runs mapUniProt(GeneID -> UniProtKB) for all KEGG genes, in batches, and returns the
# combined result. Before each batch it prints which one it is, out of the total.
.kg_query_geneid <- function(kegg_id, columns, batch_size, verbose) {
  ################################
  # QUERYING UNIPROT.WS IN BATCHES
  ################################
  
  batches <- split(kegg_id, ceiling(seq_along(kegg_id) / batch_size))
  n_batches <- length(batches)
  res_list <- lapply(seq_along(batches), function(i) {
    if (verbose) message("  batch ", i, "/", n_batches)
    tryCatch(
      UniProt.ws::mapUniProt(from = "GeneID", to = "UniProtKB", columns = columns, query = batches[[i]]),
      error = function(e) {
        warning("UniProt.ws request failed for batch ", i, "/", n_batches, ": ", conditionMessage(e), call. = FALSE)
        NULL
      })
  })
  
  #######################
  # COMBINING THE BATCHES
  #######################
  
  res_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, res_list)
  if (!length(res_list)) stop("UniProt.ws returned no mappings.", call. = FALSE)
  do.call(rbind, res_list)
}

# Finds the columns of a mapUniProt() result.
# ASSUMPTION: "From" (the GeneID) and "Entry" (accession), as returned for the opposite
# direction in earlier runs; the gene-name column is found by pattern.
.kg_result_cols <- function(res) {
  #####################
  # FINDING THE COLUMNS
  #####################
  
  list(
    from = if ("From" %in% names(res)) "From" else names(res)[1],
    acc  = if ("Entry" %in% names(res)) "Entry" else
      grep("accession|entry", names(res), ignore.case = TRUE, value = TRUE)[1],
    gene = grep("gene", names(res), ignore.case = TRUE, value = TRUE)[1]
  )
}

# KEGG gene (Entrez GeneID) -> symbols and/or UniProt accessions with UniProt.ws.
# One real pass (one set of requests) per identifier; each one is announced when it starts.
.kg_conv_uniprot_ws <- function(kegg_id, what, batch_size, verbose) {
  ##################
  # CHECKING PACKAGE
  ##################
  
  if (!requireNamespace("UniProt.ws", quietly = TRUE)) {
    stop("Package 'UniProt.ws' is required (BiocManager::install(\"UniProt.ws\")).", call. = FALSE)
  }
  
  ###################
  # OBTAINING SYMBOLS
  ###################
  
  sym <- NULL
  if ("symbol" %in% what) {
    if (verbose) message("obtaining symbols....")
    res  <- .kg_query_geneid(kegg_id, c("accession", "gene_primary"), batch_size, verbose)
    cols <- .kg_result_cols(res)
    if (is.na(cols$gene)) {
      stop("UniProt.ws returned no gene-name column. Columns: ", paste(names(res), collapse = ", "), call. = FALSE)
    }
    s <- data.frame(kegg_id = as.character(res[[cols$from]]),
                    symbol  = as.character(res[[cols$gene]]), stringsAsFactors = FALSE)
    s <- s[!is.na(s$symbol) & nzchar(s$symbol), , drop = FALSE]
    sym <- s[!duplicated(s$kegg_id), , drop = FALSE]                    # one symbol per gene
  }
  
  ####################
  # OBTAINING PROTEINS
  ####################
  
  prot <- NULL
  if ("protein" %in% what) {
    if (verbose) message("obtaining proteins....")
    res  <- .kg_query_geneid(kegg_id, "accession", batch_size, verbose)
    cols <- .kg_result_cols(res)
    if (is.na(cols$acc)) {
      stop("UniProt.ws returned no accession column. Columns: ", paste(names(res), collapse = ", "), call. = FALSE)
    }
    p <- data.frame(kegg_id = as.character(res[[cols$from]]),
                    protein = as.character(res[[cols$acc]]), stringsAsFactors = FALSE)
    prot <- unique(p[!is.na(p$protein) & nzchar(p$protein), , drop = FALSE])   # all accessions
  }
  
  #####################
  # BUILDING THE OUTPUT
  #####################
  
  .kg_combine(prot, sym, what)
}

# KEGG gene -> UniProt with bitr_kegg(); then accession -> symbol with UniProt.ws
.kg_conv_bitr <- function(kegg_id, what, org_code, batch_size, verbose) {
  ##################
  # CHECKING PACKAGE
  ##################
  
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("clusterProfiler is required for conv_method = \"bitr_kegg\".", call. = FALSE)
  }
  
  ################################
  # KEGG GENE -> UNIPROT ACCESSION
  ################################
  
  if (verbose) {
    message("obtaining proteins....", if (identical(what, "symbol")) " (needed to get the symbols)" else "")
  }
  conv <- tryCatch(
    clusterProfiler::bitr_kegg(kegg_id, fromType = "kegg", toType = "uniprot", organism = org_code),
    error = function(e) stop("bitr_kegg() failed: ", conditionMessage(e),
                             "\nUse conv_method = \"uniprot_ws\" if KEGG is blocked.", call. = FALSE))
  if (!is.data.frame(conv) || nrow(conv) == 0 || ncol(conv) < 2) {
    stop("bitr_kegg() returned no mappings.", call. = FALSE)
  }
  # ASSUMPTION: first column = KEGG gene id, second = UniProt accession (maybe prefixed).
  m <- data.frame(kegg_id = as.character(conv[[1]]),
                  protein = sub("^[A-Za-z]+:", "", as.character(conv[[2]])),
                  stringsAsFactors = FALSE)
  prot <- unique(m[!is.na(m$protein) & nzchar(m$protein), , drop = FALSE])
  if (identical(what, "protein")) return(prot)
  
  #############################
  # UNIPROT ACCESSION -> SYMBOL
  #############################
  
  if (verbose) message("obtaining symbols....")
  m <- prot
  m$symbol <- unname(.kg_acc_to_symbol(unique(m$protein), batch_size, verbose)[m$protein])
  sym <- m[!is.na(m$symbol), c("kegg_id", "symbol"), drop = FALSE]
  sym <- sym[!duplicated(sym$kegg_id), , drop = FALSE]                             # one symbol per gene
  .kg_combine(prot, sym, what)
}

# Accession -> symbol in batches. Before each batch it prints which one it is, out of the total.
.kg_acc_to_symbol <- function(acc, batch_size, verbose) {
  ##################
  # CHECKING PACKAGE
  ##################
  
  if (!requireNamespace("UniProt.ws", quietly = TRUE)) {
    stop("Package 'UniProt.ws' is required (BiocManager::install(\"UniProt.ws\")).", call. = FALSE)
  }
  
  ################################
  # QUERYING UNIPROT.WS IN BATCHES
  ################################
  
  out <- stats::setNames(rep(NA_character_, length(acc)), acc)
  batches <- split(acc, ceiling(seq_along(acc) / batch_size))
  n_batches <- length(batches)
  for (i in seq_along(batches)) {
    b <- batches[[i]]
    if (verbose) message("  batch ", i, "/", n_batches)
    res <- tryCatch(
      UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = "UniProtKB",
                             columns = c("accession", "gene_primary"), query = b),
      error = function(e) {
        warning("UniProt.ws request failed for batch ", i, "/", n_batches, ": ", conditionMessage(e), call. = FALSE)
        NULL
      })
    if (is.null(res) || nrow(res) == 0) next
    from_col <- if ("From" %in% names(res)) "From" else names(res)[1]
    gene_col <- grep("gene", names(res), ignore.case = TRUE, value = TRUE)[1]
    sym <- as.character(res[[gene_col]])
    sym[!is.na(sym) & !nzchar(sym)] <- NA
    out[b] <- sym[match(b, res[[from_col]])]
  }
  
  ###############
  # OUTPUT OBJECT
  ###############
  
  out
}