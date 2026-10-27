#' Draw pathways coloured by differential abundance
#'
#' For each requested pathway, draws every protein of the pathway as a
#' rounded-corner box and every interaction as an arrow (activation) or as an
#' arrow ending in a flat bar (inhibition). Box style depends on the data:
#' \itemize{
#'   \item not in the data: dashed grey border, white background;
#'   \item in the data but not significant: solid border, white background;
#'   \item significant and logFC > 0: colour \code{up_colour};
#'   \item significant and logFC < 0: colour \code{down_colour}.
#' }
#' The colour gets more intense as |logFC| moves away from \code{logFC_threshold}.
#' The colour scale spans the maximum |logFC| shown across ALL requested pathways,
#' so a single legend is valid for every plot.
#'
#' A warning is raised for every pathway in which no connection between the drawn
#' gene nodes exists (only the boxes are drawn).
#'
#' Gene nodes without box coordinates (genes drawn as lines in some KEGG maps)
#' are not drawn; pathways with no drawable gene node are skipped with a warning.
#'
#' Protein identifiers are related to the pathway genes through \code{id_map},
#' a table of identifier equivalences (columns \code{kegg_id}, \code{symbol} and
#' \code{protein}). The data identifiers (\code{Protein.IDs} or
#' \code{Gene.Name} of \code{DEPs_results}, see \code{data_id}) are translated,
#' through \code{id_map}, to the identifier type used by the pathway database
#' (\code{pathway_db$id_type}).
#'
#' Only KEGG pathway databases are supported in this version. The pathway
#' database is a source-agnostic list (see \code{pathway_db}) so other sources
#' can be added later without changing the drawing code: a new source only needs
#' to declare which \code{id_map} column its gene identifiers belong to.
#'
#' @param pathway Character vector of pathway IDs (terms of \code{pathway_db}).
#' @param pathway_db List with the elements \code{source}, \code{TERM2GENE},
#'   \code{TERM2NAME}, \code{nodes} and \code{edges}, and optionally
#'   \code{id_type}: the \code{id_map} column that holds the gene identifiers
#'   of the pathway nodes (default "kegg_id"). See \code{kegg_pathway_db()}.
#'   \code{TERM2GENE} (term, gene) and \code{TERM2NAME} (term, name) follow the
#'   clusterProfiler convention (first two columns).
#' @param DEPs_results Data frame with the differential abundance results
#'   (e.g. \code{res$DEPs_results} from NADIA). It must contain the columns
#'   \code{logFC}, \code{adj.P.Val} and the identifier column chosen with
#'   \code{data_id} (\code{Protein.IDs} or \code{Gene.Name}), plus
#'   \code{comparison} when several comparisons are present; these names are
#'   fixed. Identifiers may hold
#'   several entries separated by ";" (protein groups); each entry receives the
#'   same logFC and adjusted p-value.
#' @param id_map Data frame of identifier equivalences with the columns
#'   \code{kegg_id}, \code{symbol} and \code{protein}. It must contain the
#'   column named by \code{data_id} and the identifier column of the pathway
#'   database.
#'   The column \code{symbol}, if present, provides the box labels.
#' @param comparison Single comparison to plot. Needed only when
#'   \code{DEPs_results} contains several comparisons.
#' @param data_id Identifier of \code{DEPs_results} used to relate the data to
#'   the pathways: "protein" (column \code{Protein.IDs}, UniProt codes) or
#'   "symbol" (column \code{Gene.Name}). The same name must be a column of
#'   \code{id_map}.
#' @param alpha Significance threshold for the adjusted p-value.
#' @param logFC_threshold Minimum |logFC| to be coloured (0 = no logFC filter).
#' @param max_logFC Upper limit of the colour scale. If \code{NULL}, the maximum
#'   |logFC| of the significant proteins shown in all pathways is used.
#' @param up_colour,down_colour Colours for logFC > 0 and logFC < 0.
#' @param text_size Label size (ggplot2 size units, mm).
#' @param interactive If \code{TRUE}, return \pkg{ggiraph} widgets with tooltips.
#' @param output_dir Optional directory where one file per pathway is written
#'   (png/pdf/svg, or html when \code{interactive = TRUE}).
#' @param file_format Format of the static files.
#' @param verbose Print progress messages.
#'
#' @return A named list (one element per pathway) of ggplot objects, or of
#'   girafe widgets if \code{interactive = TRUE}. The attributes
#'   \code{fill_limits} (colour scale limits) and \code{node_data} (status of
#'   every node) are attached to the list.
#'
#' @importFrom rlang .data
#' @export
pathways_graphs <- function(pathway,
                            pathway_db,
                            DEPs_results,
                            id_map,
                            comparison = NULL,
                            data_id = c("protein", "symbol"),
                            alpha = 0.05,
                            logFC_threshold = 0,
                            max_logFC = NULL,
                            up_colour = "#B2182B",
                            down_colour = "#2166AC",
                            text_size = 2.2,
                            interactive = FALSE,
                            output_dir = NULL,
                            file_format = c("png", "pdf", "svg"),
                            verbose = TRUE) {

  ###############
  # CHECKING ARGS
  ###############
  file_format <- match.arg(file_format)
  data_id <- match.arg(data_id)
  data_col <- if (data_id == "protein") .COL_PROTEIN else .COL_GENE
  if (missing(id_map)) {
    stop("'id_map' is required: a table of identifier equivalences with the columns kegg_id, symbol and protein.", call. = FALSE)
  }
  if (!is.character(pathway) || length(pathway) == 0L || anyNA(pathway)) {
    stop("'pathway' must be a non-empty character vector of pathway IDs.", call. = FALSE)
  }
  pathway <- unique(pathway)
  .check_pathway_db(pathway_db)
  if (!is.data.frame(DEPs_results)) {
    stop("'DEPs_results' must be a data.frame.", call. = FALSE)
  }
  missing_cols <- setdiff(c(data_col, .COL_LOGFC, .COL_PADJ), colnames(DEPs_results))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Column(s) not found in 'DEPs_results': %s.",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  if (!is.data.frame(id_map)) {
    stop("'id_map' must be a data.frame with the columns kegg_id, symbol and protein.", call. = FALSE)
  }
  db_id_type <- if (is.null(pathway_db$id_type)) "kegg_id" else as.character(pathway_db$id_type)[1]
  missing_map <- setdiff(unique(c(data_id, db_id_type)), colnames(id_map))
  if (length(missing_map) > 0L) {
    stop(sprintf("Column(s) not found in 'id_map': %s. The data identifiers (data_id = '%s') and the pathway database identifiers ('%s') must both be columns of 'id_map'.",
                 paste(missing_map, collapse = ", "), data_id, db_id_type), call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha > 1) {
    stop("'alpha' must be a single number in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(logFC_threshold) || length(logFC_threshold) != 1L ||
      is.na(logFC_threshold) || logFC_threshold < 0) {
    stop("'logFC_threshold' must be a single number >= 0.", call. = FALSE)
  }
  if (!is.null(max_logFC) &&
      (!is.numeric(max_logFC) || length(max_logFC) != 1L || is.na(max_logFC) ||
       max_logFC <= logFC_threshold)) {
    stop("'max_logFC' must be a single number greater than 'logFC_threshold'.", call. = FALSE)
  }
  if (!.is_colour(up_colour) || !.is_colour(down_colour)) {
    stop("'up_colour' and 'down_colour' must be valid R colours.", call. = FALSE)
  }
  if (isTRUE(interactive) && !requireNamespace("ggiraph", quietly = TRUE)) {
    stop("Package 'ggiraph' is required when interactive = TRUE.", call. = FALSE)
  }
  if (!is.null(comparison) && (length(comparison) != 1L || is.na(comparison))) {
    stop("'comparison' must be a single value.", call. = FALSE)
  }
  missing_terms <- setdiff(pathway, unique(pathway_db$nodes$term))
  if (length(missing_terms) > 0L) {
    warning("Pathway(s) not found in 'pathway_db' and skipped: ",
            paste(missing_terms, collapse = ", "), call. = FALSE)
    pathway <- setdiff(pathway, missing_terms)
    if (length(pathway) == 0L) stop("None of the requested pathways is in 'pathway_db'.", call. = FALSE)
  }
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  ######################
  # SELECTING COMPARISON
  ######################
  data <- DEPs_results
  if (.COL_COMPARISON %in% colnames(data)) {
    available <- unique(as.character(data[[.COL_COMPARISON]]))
    if (is.null(comparison)) {
      if (length(available) > 1L) {
        stop("'DEPs_results' contains several comparisons (",
             paste(available, collapse = ", "),
             "); choose one with 'comparison'.", call. = FALSE)
      }
    } else {
      if (!comparison %in% available) {
        stop("Comparison '", comparison, "' not found. Available: ",
             paste(available, collapse = ", "), ".", call. = FALSE)
      }
      data <- data[as.character(data[[.COL_COMPARISON]]) == comparison, , drop = FALSE]
    }
  } else if (!is.null(comparison)) {
    stop("Column '", .COL_COMPARISON, "' not found in 'DEPs_results'.", call. = FALSE)
  }

  ################
  # PREPARING DATA
  ################
  gene_tbl <- .prepare_data(data, data_col, data_id, id_map, db_id_type, alpha, logFC_threshold)
  unmapped <- attr(gene_tbl, "unmapped")
  if (verbose && length(unmapped) > 0L) {
    message(length(unmapped), " data identifier(s) not found in 'id_map' and ignored",
            " (e.g. ", paste(utils::head(unmapped, 5), collapse = ", "), ").")
  }
  if (verbose) message("Data: ", nrow(gene_tbl), " ", db_id_type, " identifiers, ",
                       sum(gene_tbl$significant), " significant.")

  ####################
  # RESOLVING PATHWAYS
  ####################
  resolved <- lapply(pathway, .resolve_pathway, pathway_db = pathway_db,
                     gene_tbl = gene_tbl)
  names(resolved) <- pathway
  skipped <- vapply(resolved, function(r) isTRUE(r$skipped), logical(1))
  if (any(skipped)) {
    warning("Pathway(s) skipped because none of their gene nodes has box ",
            "coordinates (genes drawn as lines, e.g. in overview maps): ",
            paste(pathway[skipped], collapse = ", "), call. = FALSE)
    resolved <- resolved[!skipped]
    pathway <- pathway[!skipped]
    if (length(pathway) == 0L) {
      stop("No requested pathway has gene nodes with box coordinates.", call. = FALSE)
    }
  }
  partial <- vapply(resolved, function(r) r$n_no_box, numeric(1))
  if (verbose && any(partial > 0)) {
    message("Gene nodes without box coordinates were not drawn: ",
            paste0(names(partial)[partial > 0], " (", partial[partial > 0], ")",
                   collapse = ", "))
  }

  ########################
  # COMPUTING COLOUR SCALE
  ########################
  shown <- unlist(lapply(resolved, function(r) {
    r$nodes$logFC[r$nodes$status %in% c("up", "down")]
  }))
  limit <- if (!is.null(max_logFC)) {
    max_logFC
  } else if (length(shown) > 0L) {
    max(abs(shown))
  } else {
    NA_real_
  }
  if (!is.finite(limit) || limit <= logFC_threshold) {
    limit <- if (logFC_threshold > 0) logFC_threshold * 1.05 else 1
  }
  fill_pal <- .fill_palette(limit, logFC_threshold, up_colour, down_colour)
  if (verbose) message("Colour scale: logFC from -", signif(limit, 3), " to ", signif(limit, 3), ".")

  ##################
  # DRAWING PATHWAYS
  ##################
  plots <- vector("list", length(pathway))
  names(plots) <- pathway
  node_data <- vector("list", length(pathway))
  for (i in seq_along(pathway)) {
    term <- pathway[i]
    res <- resolved[[term]]
    t2n <- pathway_db$TERM2NAME
    term_name <- as.character(t2n[[2]][match(term, t2n[[1]])])
    if (is.na(term_name)) term_name <- term
    plots[[i]] <- .plot_pathway(term, term_name, res, fill_pal, text_size,
                                alpha, logFC_threshold, interactive,
                                pathway_db$source)
    nd <- res$nodes
    nd$pathway <- term
    node_data[[i]] <- nd[, c("pathway", "node_id", "label", "gene_ids",
                             "status", "logFC", "padj")]
  }

  ############################################
  # WARNING ABOUT PATHWAYS WITHOUT CONNECTIONS
  ############################################
  no_edges <- pathway[vapply(plots, function(p) identical(attr(p, "n_edges_drawn"), 0L),
                             logical(1))]
  if (length(no_edges) > 0L) {
    warning("No connections between the drawn gene nodes in: ",
            paste(no_edges, collapse = ", "),
            ". Only the boxes are drawn (the pathway has no relations between genes, ",
            "or they involve other node types such as compounds or linked maps).",
            call. = FALSE)
  }

  ###############
  # SAVING OUTPUT
  ###############
  if (!is.null(output_dir)) {
    for (term in pathway) {
      size <- attr(plots[[term]], "size_in")
      stem <- file.path(output_dir, gsub("[^A-Za-z0-9_.-]", "_", term))
      if (isTRUE(interactive)) {
        file <- paste0(stem, ".html")
        ok <- tryCatch({
          htmlwidgets::saveWidget(plots[[term]], file, selfcontained = TRUE)
          TRUE
        }, error = function(e) FALSE)
        if (!ok) {
          warning("Could not write a self-contained HTML for ", term,
                  " (pandoc may be missing); writing it with a separate library folder.",
                  call. = FALSE)
          htmlwidgets::saveWidget(plots[[term]], file, selfcontained = FALSE)
        }
      } else {
        file <- paste0(stem, ".", file_format)
        ggplot2::ggsave(file, plots[[term]], width = size[1], height = size[2],
                        dpi = 300, bg = "white")
      }
      if (verbose) message("Saved: ", file)
    }
  }

  ###################
  # RETURNING RESULTS
  ###################
  attr(plots, "fill_limits") <- c(-limit, limit)
  attr(plots, "node_data") <- do.call(rbind, node_data)
  plots
}


# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

# Column names of the NADIA differential abundance table (fixed, not arguments)
.COL_LOGFC <- "logFC"
.COL_PADJ <- "adj.P.Val"
.COL_COMPARISON <- "comparison"
.COL_PROTEIN <- "Protein.IDs"
.COL_GENE <- "Gene.Name"

.is_colour <- function(x) {
  is.character(x) && length(x) == 1L &&
    !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error")
}

.normalise_ids <- function(x) {
  #################
  # NORMALISING IDS
  #################
  x <- trimws(as.character(x))
  x <- sub("^[A-Za-z]{2,5}:", "", x)
  x[!nzchar(x)] <- NA_character_
  x
}

.check_pathway_db <- function(pathway_db) {
  #############################
  # CHECKING DATABASE STRUCTURE
  #############################
  required <- c("source", "TERM2GENE", "TERM2NAME", "nodes", "edges")
  absent <- setdiff(required, names(pathway_db))
  if (!is.list(pathway_db) || length(absent) > 0L) {
    stop("'pathway_db' must be a list with elements: ",
         paste(required, collapse = ", "), ".", call. = FALSE)
  }
  if (!identical(toupper(as.character(pathway_db$source)[1]), "KEGG")) {
    stop("Only KEGG pathway databases are supported in this version ",
         "(source = '", pathway_db$source[1], "').", call. = FALSE)
  }
  node_cols <- c("term", "node_id", "gene_ids", "label", "type",
                 "x", "y", "width", "height")
  edge_cols <- c("term", "from", "to", "subtype_name", "subtype_value")
  if (length(setdiff(node_cols, colnames(pathway_db$nodes))) > 0L) {
    stop("'pathway_db$nodes' must have the columns: ",
         paste(node_cols, collapse = ", "), ".", call. = FALSE)
  }
  if (length(setdiff(edge_cols, colnames(pathway_db$edges))) > 0L) {
    stop("'pathway_db$edges' must have the columns: ",
         paste(edge_cols, collapse = ", "), ".", call. = FALSE)
  }
  if (ncol(pathway_db$TERM2GENE) < 2L || ncol(pathway_db$TERM2NAME) < 2L) {
    stop("'TERM2GENE' and 'TERM2NAME' need at least two columns (term, gene/name).", call. = FALSE)
  }
  invisible(TRUE)
}

.prepare_data <- function(data, data_col, data_id, id_map, db_id_type, alpha, logFC_threshold) {
  ##########################
  # SPLITTING PROTEIN GROUPS
  ##########################
  parts <- strsplit(as.character(data[[data_col]]), ";", fixed = TRUE)
  n <- lengths(parts)
  long <- data.frame(
    id = trimws(unlist(parts)),
    logFC = rep(as.numeric(data[[.COL_LOGFC]]), n),
    padj = rep(as.numeric(data[[.COL_PADJ]]), n),
    stringsAsFactors = FALSE
  )
  long <- long[!is.na(long$id) & nzchar(long$id) & !is.na(long$logFC), , drop = FALSE]
  if (nrow(long) == 0L) {
    stop("No usable rows in 'DEPs_results' (IDs or logFC missing).", call. = FALSE)
  }

  ###############################
  # BUILDING ID PAIRS FROM ID MAP
  ###############################
  same_type <- identical(data_id, db_id_type)
  from <- trimws(as.character(id_map[[data_id]]))
  to <- .normalise_ids(id_map[[db_id_type]])
  symbol <- if ("symbol" %in% colnames(id_map)) {
    trimws(as.character(id_map[["symbol"]]))
  } else if (data_id == "symbol") {
    from
  } else {
    rep(NA_character_, nrow(id_map))
  }
  if (same_type) {
    from <- .normalise_ids(from)
    long$id <- .normalise_ids(long$id)
  }
  pairs <- data.frame(from = from, to = to, symbol = symbol, stringsAsFactors = FALSE)
  pairs <- unique(pairs[!is.na(pairs$from) & nzchar(pairs$from) & !is.na(pairs$to), , drop = FALSE])

  #################################
  # TRANSLATING IDS WITH THE ID MAP
  #################################
  mapped <- merge(long, pairs, by.x = "id", by.y = "from", all.x = TRUE, sort = FALSE)
  if (same_type) {
    mapped$to <- ifelse(is.na(mapped$to), mapped$id, mapped$to)
  }
  unmapped <- unique(mapped$id[is.na(mapped$to)])
  long <- data.frame(gene = mapped$to, logFC = mapped$logFC, padj = mapped$padj,
                     symbol = mapped$symbol, stringsAsFactors = FALSE)
  long <- long[!is.na(long$gene), , drop = FALSE]
  if (nrow(long) == 0L) {
    stop("None of the identifiers in 'DEPs_results$", data_col,
         "' was found in 'id_map$", data_id, "'.", call. = FALSE)
  }

  ###########################
  # FLAGGING SIGNIFICANT ROWS
  ###########################
  long$significant <- !is.na(long$padj) & long$padj < alpha &
    abs(long$logFC) >= logFC_threshold

  ##########################
  # RESOLVING REPEATED GENES
  ##########################
  long <- long[order(!long$significant, -abs(long$logFC), long$padj), , drop = FALSE]
  long <- long[!duplicated(long$gene), , drop = FALSE]
  attr(long, "unmapped") <- unmapped
  long
}

.resolve_pathway <- function(term, pathway_db, gene_tbl) {
  ###################################
  # SELECTING PATHWAY NODES AND EDGES
  ###################################
  all_nodes <- pathway_db$nodes[pathway_db$nodes$term == term, , drop = FALSE]
  nodes <- all_nodes[all_nodes$type == "gene", , drop = FALSE]
  no_box <- is.na(nodes$x) | is.na(nodes$y) | is.na(nodes$width) | is.na(nodes$height)
  n_no_box <- sum(no_box)
  nodes <- nodes[!no_box, , drop = FALSE]
  if (nrow(nodes) == 0L) {
    return(list(skipped = TRUE, n_no_box = n_no_box))
  }
  all_edges <- pathway_db$edges[pathway_db$edges$term == term, , drop = FALSE]
  edges <- all_edges[all_edges$from %in% nodes$node_id &
                       all_edges$to %in% nodes$node_id &
                       all_edges$from != all_edges$to, , drop = FALSE]

  ########################
  # MATCHING NODES TO DATA
  ########################
  ids_list <- lapply(strsplit(as.character(nodes$gene_ids), ";", fixed = TRUE),
                     function(v) unique(stats::na.omit(.normalise_ids(v))))
  node_long <- data.frame(
    node_id = rep(nodes$node_id, lengths(ids_list)),
    gene = as.character(unlist(ids_list)),
    stringsAsFactors = FALSE
  )
  m <- merge(node_long, gene_tbl, by = "gene")
  m <- m[order(m$node_id, !m$significant, -abs(m$logFC), m$padj), , drop = FALSE]
  best <- m[!duplicated(m$node_id),
            c("node_id", "logFC", "padj", "significant", "symbol")]
  nodes <- merge(nodes, best, by = "node_id", all.x = TRUE, sort = FALSE)

  #######################
  # ASSIGNING NODE STATUS
  #######################
  nodes$status <- ifelse(is.na(nodes$logFC), "not_in_data",
                         ifelse(!nodes$significant, "not_significant",
                                ifelse(nodes$logFC > 0, "up", "down")))
  nodes$label <- ifelse(!is.na(nodes$symbol) & nzchar(nodes$symbol),
                        nodes$symbol, as.character(nodes$label))

  ##################
  # COLLAPSING EDGES
  ##################
  if (nrow(edges) > 0L) {
    nm <- tolower(as.character(edges$subtype_name))
    val <- as.character(edges$subtype_value)
    nm[is.na(nm)] <- ""
    val[is.na(val)] <- ""
    edges$inhibition <- nm %in% c("inhibition", "repression") | val == "--|"
    edges$indirect <- grepl("indirect", nm, fixed = TRUE) | grepl("..", val, fixed = TRUE)
    key <- paste(edges$from, edges$to, sep = "->")
    first <- !duplicated(key)
    edges <- data.frame(
      from = edges$from[first],
      to = edges$to[first],
      inhibition = as.logical(tapply(edges$inhibition, key, any)[key[first]]),
      indirect = as.logical(tapply(edges$indirect, key, all)[key[first]]),
      stringsAsFactors = FALSE
    )
  } else {
    edges <- data.frame(from = integer(0), to = integer(0),
                        inhibition = logical(0), indirect = logical(0))
  }

  ###########################
  # COUNTING PATHWAY COVERAGE
  ###########################
  t2g <- pathway_db$TERM2GENE
  genes <- unique(stats::na.omit(.normalise_ids(t2g[[2]][t2g[[1]] == term])))
  list(nodes = nodes, edges = edges, skipped = FALSE, n_no_box = n_no_box,
       n_genes = length(genes),
       n_in_data = length(intersect(genes, gene_tbl$gene)),
       n_edges_dropped = nrow(all_edges) - sum(all_edges$from %in% nodes$node_id &
                                                 all_edges$to %in% nodes$node_id))
}

.fill_palette <- function(limit, logFC_threshold, up_colour, down_colour) {
  ############################
  # BUILDING DIVERGING PALETTE
  ############################
  tint <- function(col, a) {
    rgb <- grDevices::col2rgb(col)[, 1]
    grDevices::rgb(rgb[1] * a + 255 * (1 - a), rgb[2] * a + 255 * (1 - a),
                   rgb[3] * a + 255 * (1 - a), maxColorValue = 255)
  }
  eps <- limit * 1e-6
  thr <- max(logFC_threshold, eps)
  raw <- c(-limit, -thr, 0, thr, limit)
  values <- (raw + limit) / (2 * limit)
  colours <- c(down_colour, tint(down_colour, 0.25), "#FFFFFF",
               tint(up_colour, 0.25), up_colour)
  pal <- scales::pal_gradient_n(colours, values)

  ########################
  # DEFINING COLOUR MAPPER
  ########################
  mapper <- function(v) {
    out <- rep(NA_character_, length(v))
    ok <- !is.na(v)
    out[ok] <- pal((pmin(pmax(v[ok], -limit), limit) + limit) / (2 * limit))
    out
  }
  list(colours = colours, values = values, limit = limit, mapper = mapper)
}

.rounded_rect <- function(cx, cy, w, h, r, n = 8L) {
  ############################
  # BUILDING ROUNDED RECTANGLE
  ############################
  r <- min(r, w / 2, h / 2)
  th <- seq(0, base::pi / 2, length.out = n)
  cxs <- c(cx + w / 2 - r, cx - w / 2 + r, cx - w / 2 + r, cx + w / 2 - r)
  cys <- c(cy + h / 2 - r, cy + h / 2 - r, cy - h / 2 + r, cy - h / 2 + r)
  starts <- c(0, base::pi / 2, base::pi, 3 * base::pi / 2)
  data.frame(
    x = unlist(lapply(1:4, function(i) cxs[i] + r * cos(starts[i] + th))),
    y = unlist(lapply(1:4, function(i) cys[i] + r * sin(starts[i] + th)))
  )
}

.edge_geometry <- function(edges, nodes, gap = 1.5, bar_half = 7) {
  #########################
  # LOCATING EDGE ENDPOINTS
  #########################
  i <- match(edges$from, nodes$node_id)
  j <- match(edges$to, nodes$node_id)
  dx <- nodes$x[j] - nodes$x[i]
  dy <- nodes$y[j] - nodes$y[i]
  len <- sqrt(dx^2 + dy^2)
  clip <- function(hw, hh) {
    sx <- ifelse(abs(dx) > 0, (hw / 2) / abs(dx), Inf)
    sy <- ifelse(abs(dy) > 0, (hh / 2) / abs(dy), Inf)
    pmin(sx, sy)
  }
  s_from <- clip(nodes$width[i], nodes$height[i]) + gap / pmax(len, 1e-9)
  s_to <- clip(nodes$width[j], nodes$height[j]) + gap / pmax(len, 1e-9)
  keep <- len > 0 & (s_from + s_to) < 1

  ########################
  # BUILDING EDGE SEGMENTS
  ########################
  geo <- data.frame(
    x0 = nodes$x[i] + dx * s_from, y0 = nodes$y[i] + dy * s_from,
    x1 = nodes$x[j] - dx * s_to,   y1 = nodes$y[j] - dy * s_to,
    inhibition = edges$inhibition,
    lty = ifelse(edges$indirect, "dashed", "solid"),
    stringsAsFactors = FALSE
  )
  px <- -dy / pmax(len, 1e-9)
  py <- dx / pmax(len, 1e-9)
  geo$bx0 <- geo$x1 - px * bar_half
  geo$by0 <- geo$y1 - py * bar_half
  geo$bx1 <- geo$x1 + px * bar_half
  geo$by1 <- geo$y1 + py * bar_half
  geo[keep, , drop = FALSE]
}

.plot_pathway <- function(term, term_name, res, fill_pal, text_size, alpha,
                          logFC_threshold, interactive, source) {
  ###############
  # STYLING NODES
  ###############
  nodes <- res$nodes
  coloured <- nodes$status %in% c("up", "down")
  nodes$fill_value <- ifelse(coloured, nodes$logFC, NA_real_)
  nodes$border_col <- ifelse(nodes$status == "not_in_data", "#8A8985", "#2C2C2A")
  nodes$border_lty <- ifelse(nodes$status == "not_in_data", "dashed", "solid")
  fill_hex <- fill_pal$mapper(nodes$fill_value)
  rgb <- grDevices::col2rgb(ifelse(is.na(fill_hex), "#FFFFFF", fill_hex))
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  nodes$text_col <- ifelse(coloured & lum < 0.5, "#FFFFFF",
                           ifelse(nodes$status == "not_in_data", "#6B6A66", "#2C2C2A"))
  nodes$tooltip <- ifelse(
    nodes$status == "not_in_data",
    sprintf("%s\nnot in data", nodes$label),
    sprintf("%s\nlogFC = %s\nadj.P = %s", nodes$label,
            signif(nodes$logFC, 3), signif(nodes$padj, 3))
  )

  ########################
  # BUILDING NODE POLYGONS
  ########################
  polys <- do.call(rbind, lapply(seq_len(nrow(nodes)), function(k) {
    p <- .rounded_rect(nodes$x[k], nodes$y[k], nodes$width[k], nodes$height[k],
                       r = 0.35 * min(nodes$width[k], nodes$height[k]))
    p$node_id <- nodes$node_id[k]
    p$fill_value <- nodes$fill_value[k]
    p$border_col <- nodes$border_col[k]
    p$border_lty <- nodes$border_lty[k]
    p$tooltip <- nodes$tooltip[k]
    p
  }))

  ########################
  # BUILDING EDGE GEOMETRY
  ########################
  geo <- if (nrow(res$edges) > 0L) .edge_geometry(res$edges, nodes) else NULL
  act <- if (!is.null(geo)) geo[!geo$inhibition, , drop = FALSE] else NULL
  inh <- if (!is.null(geo)) geo[geo$inhibition, , drop = FALSE] else NULL

  #################
  # ASSEMBLING PLOT
  #################
  p <- ggplot2::ggplot()
  edge_col <- "#5F5E5A"
  if (!is.null(act) && nrow(act) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = act,
      ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1,
                   linetype = .data$lty),
      colour = edge_col, linewidth = 0.35,
      arrow = grid::arrow(length = grid::unit(1.8, "mm"), type = "closed"))
  }
  if (!is.null(inh) && nrow(inh) > 0L) {
    p <- p +
      ggplot2::geom_segment(
        data = inh,
        ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1,
                     linetype = .data$lty),
        colour = edge_col, linewidth = 0.35) +
      ggplot2::geom_segment(
        data = inh,
        ggplot2::aes(x = .data$bx0, y = .data$by0, xend = .data$bx1, yend = .data$by1),
        colour = edge_col, linewidth = 0.7, lineend = "butt")
  }
  if (interactive) {
    p <- p + ggiraph::geom_polygon_interactive(
      data = polys,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id,
                   fill = .data$fill_value, colour = .data$border_col,
                   linetype = .data$border_lty,
                   tooltip = .data$tooltip, data_id = .data$node_id),
      linewidth = 0.5)
  } else {
    p <- p + ggplot2::geom_polygon(
      data = polys,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id,
                   fill = .data$fill_value, colour = .data$border_col,
                   linetype = .data$border_lty),
      linewidth = 0.5)
  }
  p <- p + ggplot2::geom_text(
    data = nodes,
    ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, colour = .data$text_col),
    size = text_size)

  ##########################
  # SETTING SCALES AND THEME
  ##########################
  subtitle <- sprintf("%s | %s | genes in data: %d/%d | significant nodes: %d",
                      source, term, res$n_in_data, res$n_genes, sum(coloured))
  caption <- sprintf(
    paste0("Dashed grey border: not in data. White background: not significant ",
           "(adj.P.Val < %s and |logFC| >= %s required).\n",
           "Arrow: activation. Flat-end arrow: inhibition. Dashed line: indirect."),
    alpha, logFC_threshold)
  p <- p +
    ggplot2::scale_fill_gradientn(
      colours = fill_pal$colours, values = fill_pal$values,
      limits = c(-fill_pal$limit, fill_pal$limit), oob = scales::squish,
      na.value = "#FFFFFF", name = "logFC",
      guide = ggplot2::guide_colourbar(order = 1)) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = term_name, subtitle = subtitle, caption = caption) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "#5F5E5A", hjust = 0),
      plot.caption = ggplot2::element_text(colour = "#5F5E5A", size = 8, hjust = 0),
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))

  ###############
  # SIZING OUTPUT
  ###############
  xr <- diff(range(polys$x)) + 30
  yr <- diff(range(polys$y)) + 30
  width_in <- 12
  height_in <- min(max(width_in * yr / xr + 1.4, 4), 30)
  if (interactive) {
    p <- ggiraph::girafe(ggobj = p, width_svg = width_in, height_svg = height_in,
                         options = list(ggiraph::opts_hover(css = "stroke-width:2px;")))
  }
  attr(p, "size_in") <- c(width_in, height_in)
  attr(p, "n_edges_drawn") <- if (is.null(geo)) 0L else nrow(geo)
  p
}
