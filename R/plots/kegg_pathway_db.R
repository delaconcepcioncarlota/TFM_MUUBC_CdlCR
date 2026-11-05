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
#' @param se Optional \code{SummarizedExperiment} (e.g. \code{data$se_track}).
#'   If given, the tables of every pathway are stored in
#'   \code{metadata(se)$plots} with \code{add_plots()}, one entry per pathway
#'   named \code{pathway_interaction_plot_<pathway>}, and the step
#'   \code{pathway_interaction_plot} is recorded once with \code{add_steps()}.
#'   Pathways already stored are not overwritten.
#' @param verbose Print progress messages.
#'
#' @return If \code{se = NULL}, a list with \code{source}, \code{id_type}
#'   ("kegg_id": the \code{id_map} column of the gene identifiers of the
#'   nodes), \code{TERM2GENE}, \code{TERM2NAME}, \code{nodes} and
#'   \code{edges}. If \code{se} is given, the updated \code{se}; the list can
#'   be recovered with \code{get_pathway_db()} and \code{pathways_graphs()}
#'   accepts the \code{se} directly.
#'
#' @export
kegg_pathway_db <- function(pathway,
                            TERM2NAME = NULL,
                            use_cache = TRUE,
                            directory = NULL,
                            se = NULL,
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
  if (!is.null(se)) {
    if (!inherits(se, "SummarizedExperiment")) {
      stop("'se' must be a SummarizedExperiment (e.g. data$se_track).", call. = FALSE)
    }
    if (!exists("add_plots", mode = "function") || !exists("add_steps", mode = "function")) {
      stop("Functions 'add_plots' and 'add_steps' (add_SE.R) are needed to store the tables in 'se'.", call. = FALSE)
    }
  }

  ##################################
  # SKIPPING PATHWAYS ALREADY STORED
  ##################################
  if (!is.null(se)) {
    prefix <- paste0(.PLOT_STEP, "_")
    stored_names <- grep(paste0("^", prefix), names(S4Vectors::metadata(se)$plots), value = TRUE)
    already <- intersect(pathway, sub(paste0("^", prefix), "", stored_names))
    if (length(already) > 0L && verbose) {
      message("Already stored in the SE and not downloaded again: ",
              paste(already, collapse = ", "), ".")
    }
    pathway <- setdiff(pathway, already)
    if (length(pathway) == 0L) {
      return(se)
    }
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
  db <- list(source = "KEGG", id_type = "kegg_id", TERM2GENE = TERM2GENE,
             TERM2NAME = TERM2NAME, nodes = nodes, edges = edges)

  ###############################
  # RETURNING OR STORING DATABASE
  ###############################
  if (is.null(se)) {
    return(db)
  }
  params <- list(pathway = pathway, source = "KEGG", id_type = "kegg_id",
                 use_cache = use_cache, directory = directory)
  .store_pathway_db(se, db, params, verbose)
}

# Name of the step recorded in metadata(se)$steps; each pathway is saved in
# metadata(se)$plots under <step>_<pathway>
.PLOT_STEP <- "pathway_interaction_plot"

.store_pathway_db <- function(se, db, params, verbose = TRUE) {
  ##############################
  # SAVING ONE ENTRY PER PATHWAY
  ##############################
  se_new <- se
  stored <- names(S4Vectors::metadata(se_new)$plots)
  for (term in unique(db$nodes$term)) {
    entry_name <- paste0(.PLOT_STEP, "_", term)
    if (entry_name %in% stored) {
      if (verbose) message("Pathway ", term, " is already stored in the SE: skipped.")
      next
    }
    entry <- list(
      result = list(
        nodes = db$nodes[db$nodes$term == term, , drop = FALSE],
        edges = db$edges[db$edges$term == term, , drop = FALSE],
        TERM2GENE = db$TERM2GENE[db$TERM2GENE[[1]] == term, , drop = FALSE],
        TERM2NAME = db$TERM2NAME[db$TERM2NAME[[1]] == term, , drop = FALSE]
      ),
      source = db$source,
      id_type = db$id_type
    )
    se_new <- add_plots(se = se_new, new_plot = entry, plot = entry_name,
                        from = NULL, params = NULL, record_step = FALSE)
  }

  #########################
  # RECORDING THE STEP ONCE
  #########################
  if (!(.PLOT_STEP %in% names(S4Vectors::metadata(se_new)$steps))) {
    S4Vectors::metadata(se_new) <- add_steps(se = se_new, step = .PLOT_STEP,
                                             from = NULL, params = params)
  }
  se_new
}

#' Recover the pathway database stored in a SummarizedExperiment
#'
#' Rebuilds the \code{pathway_db} list from the entries saved by
#' \code{kegg_pathway_db(..., se = se)}.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param pathway Optional character vector of pathways to recover.
#'
#' @return A list with \code{source}, \code{id_type}, \code{TERM2GENE},
#'   \code{TERM2NAME}, \code{nodes} and \code{edges}.
#'
#' @export
get_pathway_db <- function(se, pathway = NULL) {
  ##########################
  # SELECTING STORED ENTRIES
  ##########################
  plots <- S4Vectors::metadata(se)$plots
  prefix <- paste0(.PLOT_STEP, "_")
  entries <- if (is.null(names(plots))) list() else plots[startsWith(names(plots), prefix)]
  if (!is.null(pathway)) {
    entries <- entries[names(entries) %in% paste0(prefix, pathway)]
  }
  if (length(entries) == 0L) {
    stop("No pathway tables found in metadata(se)$plots. Run kegg_pathway_db(..., se = se) first.",
         call. = FALSE)
  }

  ######################
  # CHECKING CONSISTENCY
  ######################
  sources <- unique(vapply(entries, function(e) as.character(e$source)[1], character(1)))
  id_types <- unique(vapply(entries, function(e) as.character(e$id_type)[1], character(1)))
  if (length(sources) > 1L || length(id_types) > 1L) {
    stop("The stored pathways come from different sources or identifier types.", call. = FALSE)
  }

  #######################
  # REASSEMBLING DATABASE
  #######################
  bind <- function(name) {
    out <- do.call(rbind, lapply(entries, function(e) e$result[[name]]))
    rownames(out) <- NULL
    out
  }
  TERM2NAME <- bind("TERM2NAME")
  terms <- sub(paste0("^", prefix), "", names(entries))
  missing_name <- setdiff(terms, TERM2NAME[[1]])
  if (length(missing_name) > 0L) {
    extra <- data.frame(missing_name, missing_name, stringsAsFactors = FALSE)
    colnames(extra) <- colnames(TERM2NAME)[1:2]
    TERM2NAME <- rbind(TERM2NAME[, 1:2], extra)
  }
  list(source = sources, id_type = id_types, TERM2GENE = bind("TERM2GENE"),
       TERM2NAME = TERM2NAME, nodes = bind("nodes"), edges = bind("edges"))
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
