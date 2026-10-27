# get_kegg_geneset.R
# KEGG pathways of ANY organism as a TERM2GENE table whose genes match your data.
#
# Steps:
#   1. organism name  -> KEGG organism code      (clusterProfiler::search_kegg_organism,
#                                                 which uses a table bundled with the package)
#   2. pathway-gene links and pathway names       from your own files (kegg_link / kegg_list)
#                                                 or from clusterProfiler::download_KEGG()
#   3. KEGG gene IDs (Entrez numbers)            -> symbols or UniProt accessions
#
# Returns a data frame (term, gene) = TERM2GENE for clusterProfiler::GSEA().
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
#' @param id_type Gene identifier in the output: "symbol" (default; matches
#'   Gene.Names), "uniprot" (accessions; matches Protein.IDs) or "entrez".
#' @param conv_method How KEGG gene IDs are converted: "uniprot_ws" (default,
#'   one step with UniProt.ws) or "bitr_kegg" (clusterProfiler; needs access to
#'   KEGG, and UniProt.ws for symbols).
#' @param converter Advanced: a function(entrez, id_type) returning a data
#'   frame with columns `entrez` and `gene`. Replaces the conversion step.
#' @param batch_size Identifiers per UniProt request.
#' @param verbose Print a summary.
#' @export
get_kegg_geneset <- function(organism = NULL,
                             organism_code = NULL, # KEGG code
                             organism_table = NULL,
                             kegg_link = NULL,
                             kegg_list = NULL,
                             id_type = c("symbol", "uniprot", "entrez"),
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
  
  # 1. Organism -> KEGG code
  org_code <- .kg_resolve_code(organism, organism_code, organism_table)
  
  # 2. Pathway-gene links and pathway names
  t2g <- NULL
  t2n <- NULL
  path_source <- character(0)
  if (!is.null(kegg_link)) { t2g <- .kg_parse_link(kegg_link);  path_source <- c(path_source, "user kegg_link") }
  if (!is.null(kegg_list)) { t2n <- .kg_parse_list(kegg_list);  path_source <- c(path_source, "user kegg_list") }
  if (is.null(t2g)) {
    dl  <- .kg_download(org_code)
    t2g <- dl$t2g
    if (is.null(t2n)) t2n <- dl$t2n
    path_source <- c(path_source, "download_KEGG")
  }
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
  names(t2g) <- c("term", "entrez")
  
  # 3. KEGG gene IDs -> requested identifier
  conv <- .kg_convert(unique(t2g$entrez), id_type, conv_method, org_code, batch_size, converter)
  merged <- merge(t2g, conv, by = "entrez")
  out <- unique(data.frame(term = merged$term, gene = merged$gene, stringsAsFactors = FALSE))
  rownames(out) <- NULL
  if (nrow(out) == 0) stop("No KEGG gene could be converted to `", id_type, "`.", call. = FALSE)
  
  pct <- 100 * mean(unique(t2g$entrez) %in% conv$entrez)
  
  t2n <- t2n[t2n$term %in% out$term, , drop = FALSE]
  missing_names <- setdiff(unique(out$term), t2n$term)
  if (length(missing_names)) {
    t2n <- rbind(t2n, data.frame(term = missing_names, name = missing_names, stringsAsFactors = FALSE))
  }
  rownames(t2n) <- NULL
  
  if (verbose) {
    sizes <- table(out$term)
    message(sprintf(
      "get_kegg_geneset [%s]: %d pathways, %d unique genes (%s); %.1f%% of KEGG genes converted; set size median %d, range %d-%d.",
      org_code, length(sizes), length(unique(out$gene)), id_type, pct,
      as.integer(stats::median(sizes)), as.integer(min(sizes)), as.integer(max(sizes))))
  }
  
  attr(out, "TERM2NAME") <- t2n
  attr(out, "geneset_info") <- list(
    source = "KEGG", organism = organism, organism_code = org_code,
    pathways_from = path_source, id_type = id_type,
    conv_method = if (id_type == "entrez") NA_character_ else if (is.null(converter)) conv_method else "custom converter",
    pct_kegg_genes_converted = pct,
    clusterProfiler_version = .kg_pkg_version("clusterProfiler"),
    UniProt.ws_version = .kg_pkg_version("UniProt.ws"),
    created = Sys.time()
  )
  out
}

# ---- Internal helpers -------------------------------------------------------

.kg_pkg_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
}

.kg_resolve_code <- function(organism, organism_code, organism_table) {
  if (!is.null(organism_code)) return(as.character(organism_code))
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
  if (is.data.frame(x)) return(x)
  if (!is.character(x) || length(x) != 1 || !file.exists(x)) {
    stop("`", what, "` must be a data frame or the path to an existing file.", call. = FALSE)
  }
  utils::read.table(x, sep = "\t", quote = "", comment.char = "",
                    stringsAsFactors = FALSE, header = FALSE, fill = TRUE)
}

# Which of the two columns holds the pathway IDs (e.g. "path:mmu00010" or "mmu00010")
.kg_orient <- function(df, what) {
  if (ncol(df) < 2) stop("`", what, "` needs at least two columns.", call. = FALSE)
  a <- as.character(df[[1]]); b <- as.character(df[[2]])
  is_path <- function(x) mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", x), na.rm = TRUE)
  if (is_path(a) > is_path(b)) list(path = a, other = b) else list(path = b, other = a)
}

.kg_parse_link <- function(x) {
  o <- .kg_orient(.kg_read(x, "kegg_link"), "kegg_link")
  data.frame(term   = sub("^path:", "", o$path),
             entrez = sub("^[A-Za-z0-9]+:", "", o$other),   # drops the organism prefix, e.g. "mmu:"
             stringsAsFactors = FALSE)
}

.kg_strip_suffix <- function(x) {
  suffix <- paste0(" - ", sub(".* - ", "", x[1]))             # e.g. " - Mus musculus (house mouse)"
  if (mean(endsWith(x, suffix)) >= 0.9) {
    ifelse(endsWith(x, suffix), substr(x, 1, nchar(x) - nchar(suffix)), x)
  } else x
}

.kg_parse_list <- function(x) {
  df <- .kg_read(x, "kegg_list")
  if (ncol(df) < 2) stop("`kegg_list` needs at least two columns.", call. = FALSE)
  a <- as.character(df[[1]]); b <- as.character(df[[2]])
  if (mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", b), na.rm = TRUE) >
      mean(grepl("^(path:)?[a-z]{2,6}[0-9]{5}$", a), na.rm = TRUE)) { tmp <- a; a <- b; b <- tmp }
  data.frame(term = sub("^path:", "", a), name = .kg_strip_suffix(b), stringsAsFactors = FALSE)
}

.kg_download <- function(org_code) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("clusterProfiler is required for download_KEGG().", call. = FALSE)
  }
  kg <- tryCatch(
    clusterProfiler::download_KEGG(org_code),
    error = function(e) stop(
      "download_KEGG('", org_code, "') failed: ", conditionMessage(e),
      "\nIf KEGG is blocked on your network, save https://rest.kegg.jp/link/pathway/", org_code,
      " and https://rest.kegg.jp/list/pathway/", org_code,
      " from a browser and pass them as `kegg_link` and `kegg_list`.", call. = FALSE)
  )
  # ASSUMPTION (from memory, not verified): a list with the elements
  # KEGGPATHID2EXTID (pathway-gene) and KEGGPATHID2NAME (pathway-name).
  if (!all(c("KEGGPATHID2EXTID", "KEGGPATHID2NAME") %in% names(kg))) {
    stop("Unexpected download_KEGG() output. Elements found: ", paste(names(kg), collapse = ", "),
         ". Use `kegg_link` and `kegg_list` instead.", call. = FALSE)
  }
  list(t2g = .kg_parse_link(as.data.frame(kg$KEGGPATHID2EXTID)),
       t2n = .kg_parse_list(as.data.frame(kg$KEGGPATHID2NAME)))
}

.kg_convert <- function(entrez, id_type, conv_method, org_code, batch_size, converter) {
  if (id_type == "entrez") {
    return(data.frame(entrez = entrez, gene = entrez, stringsAsFactors = FALSE))
  }
  if (!is.null(converter)) {
    m <- converter(entrez, id_type)
    if (!is.data.frame(m) || !all(c("entrez", "gene") %in% names(m))) {
      stop("`converter` must return a data frame with columns `entrez` and `gene`.", call. = FALSE)
    }
    return(unique(m[, c("entrez", "gene")]))
  }
  if (conv_method == "uniprot_ws") .kg_conv_uniprot_ws(entrez, id_type, batch_size)
  else .kg_conv_bitr(entrez, id_type, org_code, batch_size)
}

# Entrez (GeneID) -> UniProt accession / gene_primary in ONE step with UniProt.ws
.kg_conv_uniprot_ws <- function(entrez, id_type, batch_size) {
  if (!requireNamespace("UniProt.ws", quietly = TRUE)) {
    stop("Package 'UniProt.ws' is required (BiocManager::install(\"UniProt.ws\")).", call. = FALSE)
  }
  batches <- split(entrez, ceiling(seq_along(entrez) / batch_size))
  res_list <- lapply(batches, function(b) tryCatch(
    UniProt.ws::mapUniProt(from = "GeneID", to = "UniProtKB",
                           columns = c("accession", "gene_primary"), query = b),
    error = function(e) {
      warning("UniProt.ws request failed for one batch: ", conditionMessage(e), call. = FALSE)
      NULL
    }))
  res_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, res_list)
  if (!length(res_list)) stop("UniProt.ws returned no mappings.", call. = FALSE)
  res <- do.call(rbind, res_list)
  # ASSUMPTION: columns "From" (the GeneID) and "Entry" (accession), as returned for the
  # opposite direction in earlier runs; the gene column is found by pattern.
  from_col <- if ("From" %in% names(res)) "From" else names(res)[1]
  acc_col  <- if ("Entry" %in% names(res)) "Entry" else
    grep("accession|entry", names(res), ignore.case = TRUE, value = TRUE)[1]
  gene_col <- grep("gene", names(res), ignore.case = TRUE, value = TRUE)[1]
  val <- if (id_type == "uniprot") res[[acc_col]] else res[[gene_col]]
  m <- data.frame(entrez = as.character(res[[from_col]]), gene = as.character(val),
                  stringsAsFactors = FALSE)
  m <- m[!is.na(m$gene) & nzchar(m$gene), , drop = FALSE]
  if (id_type == "symbol") m <- m[!duplicated(m$entrez), , drop = FALSE]   # one symbol per gene
  unique(m)
}

# Entrez (KEGG id) -> UniProt with bitr_kegg(); then accession -> symbol with UniProt.ws
.kg_conv_bitr <- function(entrez, id_type, org_code, batch_size) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("clusterProfiler is required for conv_method = \"bitr_kegg\".", call. = FALSE)
  }
  conv <- tryCatch(
    clusterProfiler::bitr_kegg(entrez, fromType = "kegg", toType = "uniprot", organism = org_code),
    error = function(e) stop("bitr_kegg() failed: ", conditionMessage(e),
                             "\nUse conv_method = \"uniprot_ws\" if KEGG is blocked.", call. = FALSE))
  if (!is.data.frame(conv) || nrow(conv) == 0 || ncol(conv) < 2) {
    stop("bitr_kegg() returned no mappings.", call. = FALSE)
  }
  # ASSUMPTION: first column = KEGG gene id, second = UniProt accession (maybe prefixed).
  m <- data.frame(entrez  = as.character(conv[[1]]),
                  uniprot = sub("^[A-Za-z]+:", "", as.character(conv[[2]])),
                  stringsAsFactors = FALSE)
  m <- unique(m[!is.na(m$uniprot) & nzchar(m$uniprot), , drop = FALSE])
  if (id_type == "uniprot") return(data.frame(entrez = m$entrez, gene = m$uniprot, stringsAsFactors = FALSE))
  sym <- .kg_acc_to_symbol(unique(m$uniprot), batch_size)
  m$gene <- unname(sym[m$uniprot])
  m <- m[!is.na(m$gene), c("entrez", "gene"), drop = FALSE]
  unique(m[!duplicated(m$entrez), , drop = FALSE])
}

.kg_acc_to_symbol <- function(acc, batch_size) {
  if (!requireNamespace("UniProt.ws", quietly = TRUE)) {
    stop("Package 'UniProt.ws' is required (BiocManager::install(\"UniProt.ws\")).", call. = FALSE)
  }
  out <- stats::setNames(rep(NA_character_, length(acc)), acc)
  for (b in split(acc, ceiling(seq_along(acc) / batch_size))) {
    res <- tryCatch(
      UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = "UniProtKB",
                             columns = c("accession", "gene_primary"), query = b),
      error = function(e) {
        warning("UniProt.ws request failed for one batch: ", conditionMessage(e), call. = FALSE)
        NULL
      })
    if (is.null(res) || nrow(res) == 0) next
    from_col <- if ("From" %in% names(res)) "From" else names(res)[1]
    gene_col <- grep("gene", names(res), ignore.case = TRUE, value = TRUE)[1]
    sym <- as.character(res[[gene_col]])
    sym[!is.na(sym) & !nzchar(sym)] <- NA
    out[b] <- sym[match(b, res[[from_col]])]
  }
  out
}

