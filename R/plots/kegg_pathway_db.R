#' Build a pathway database list from KEGG pathways (via ggkegg)
#'
#' External helper that produces the \code{pathway_db} object consumed by
#' \code{pathways_graphs()}. It downloads (or reads from local KGML files) the
#' requested KEGG pathways with \code{ggkegg::pathway()} and converts the
#' resulting \code{tbl_graph} into plain data frames.
#'
#' Only nodes of type "gene" are meaningful for \code{pathways_graphs()};
#' other node types (e.g. groups, compounds) are kept in the table but are not
#' drawn in this version.
#'
#' @param pathway Character vector of KEGG pathway IDs, e.g. "hsa04110".
#' @param TERM2NAME Optional data frame (term, name). If \code{NULL}, the
#'   pathway ID is used as the name.
#' @param use_cache,directory Passed to \code{ggkegg::pathway()}: use the cache
#'   or read KGML files already downloaded into \code{directory}.
#' @param verbose Print progress messages.
#'
#' @return A list with \code{source}, \code{id_type} ("kegg_id": the
#'   \code{id_map} column of the gene identifiers of the nodes),
#'   \code{TERM2GENE}, \code{TERM2NAME}, \code{nodes} and \code{edges}.
#'
#' @export
kegg_pathway_db <- function(pathway,
                            TERM2NAME = NULL,
                            use_cache = TRUE,
                            directory = NULL,
                            verbose = TRUE) {

  ###############
  # CHECKING ARGS
  ###############
  if (!is.character(pathway) || length(pathway) == 0L || anyNA(pathway)) {
    stop("'pathway' must be a non-empty character vector of KEGG pathway IDs.", call. = FALSE)
  }
  pathway <- unique(pathway)
  if (!requireNamespace("ggkegg", quietly = TRUE) ||
      !requireNamespace("tidygraph", quietly = TRUE)) {
    stop("Packages 'ggkegg' and 'tidygraph' are required.", call. = FALSE)
  }
  if (!is.null(TERM2NAME) && (!is.data.frame(TERM2NAME) || ncol(TERM2NAME) < 2L)) {
    stop("'TERM2NAME' must be a data.frame with at least two columns (term, name).", call. = FALSE)
  }

  #####################################
  # DOWNLOADING AND CONVERTING PATHWAYS
  #####################################
  converted <- lapply(pathway, function(term) {
    if (verbose) message("Reading KEGG pathway ", term, " ...")
    graph <- if (is.null(directory)) {
      ggkegg::pathway(term, use_cache = use_cache)
    } else {
      ggkegg::pathway(term, directory = directory)
    }
    .tbl_graph_to_db(graph, term)
  })

  #####################
  # ASSEMBLING DATABASE
  #####################
  nodes <- do.call(rbind, lapply(converted, `[[`, "nodes"))
  edges <- do.call(rbind, lapply(converted, `[[`, "edges"))
  gene_nodes <- nodes[nodes$type == "gene", , drop = FALSE]
  ids <- strsplit(gene_nodes$gene_ids, ";", fixed = TRUE)
  TERM2GENE <- unique(data.frame(
    term = rep(gene_nodes$term, lengths(ids)),
    gene = unlist(ids),
    stringsAsFactors = FALSE
  ))
  if (is.null(TERM2NAME)) {
    TERM2NAME <- data.frame(term = pathway, name = pathway, stringsAsFactors = FALSE)
  }
  list(source = "KEGG", id_type = "kegg_id", TERM2GENE = TERM2GENE,
       TERM2NAME = TERM2NAME, nodes = nodes, edges = edges)
}

.tbl_graph_to_db <- function(graph, term) {
  #######################
  # EXTRACTING NODE TABLE
  #######################
  nodes <- as.data.frame(tidygraph::as_tibble(graph, active = "nodes"))
  first_alias <- vapply(strsplit(as.character(nodes$graphics_name), ",", fixed = TRUE),
                        function(v) if (length(v) == 0L) "" else trimws(v[1]),
                        character(1))
  nodes_out <- data.frame(
    term = term,
    node_id = seq_len(nrow(nodes)),
    gene_ids = gsub("[[:space:]]+", ";", trimws(as.character(nodes$name))),
    label = first_alias,
    type = as.character(nodes$type),
    x = as.numeric(nodes$x),
    y = as.numeric(nodes$y),
    width = as.numeric(nodes$width),
    height = as.numeric(nodes$height),
    graphics_type = if ("graphics_type" %in% names(nodes)) {
      as.character(nodes$graphics_type)
    } else {
      rep(NA_character_, nrow(nodes))
    },
    stringsAsFactors = FALSE
  )

  #######################
  # EXTRACTING EDGE TABLE
  #######################
  edges <- as.data.frame(tidygraph::as_tibble(graph, active = "edges"))
  edges_out <- data.frame(
    term = rep(term, nrow(edges)),
    from = as.integer(edges$from),
    to = as.integer(edges$to),
    subtype_name = as.character(edges$subtype_name),
    subtype_value = as.character(edges$subtype_value),
    stringsAsFactors = FALSE
  )
  list(nodes = nodes_out, edges = edges_out)
}
