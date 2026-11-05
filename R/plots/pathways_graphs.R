#' Draw pathways coloured by differential abundance
#'
#' For each pathway, draws every protein as a rounded box and every interaction
#' as an arrow (activation), an arrow ending in a flat bar (inhibition) or a
#' dashed line (indirect). Box style:
#' \itemize{
#'   \item not in the data: dashed grey border, white background;
#'   \item in the data but not significant: solid border, white background;
#'   \item significant: red (logFC > 0) or blue (logFC < 0), more intense as
#'     |logFC| grows. The scale is shared by all the pathways drawn.
#' }
#' A pathway is not drawn if fewer than \code{min_direct} of its interactions are
#' direct interactions between proteins present in the data. Isolated proteins
#' that are not in the data or not significant are not drawn.
#'
#' If the labels would need a font smaller than 6 pt to fit on screen, the plot
#' is not returned (it is not printed): it is saved, with legible labels, in
#' \code{output_dir}; without \code{output_dir} it is neither printed nor saved.
#'
#' Text uses the Lato font bundled in \code{inst/fonts} (needs \pkg{sysfonts} and
#' \pkg{showtext}).
#'
#' @param pathway Character vector of pathway IDs (terms of \code{pathway_db}).
#' @param pathway_db A \code{SummarizedExperiment} where
#'   \code{kegg_pathway_db(..., se = se)} stored the tables, or the list returned
#'   by \code{kegg_pathway_db()}.
#' @param DEPs_results Differential abundance table with the columns
#'   \code{logFC}, \code{adj.P.Val}, \code{Protein.IDs} / \code{Gene.Name} (see
#'   \code{data_id}) and \code{comparison} when it has several comparisons.
#'   Entries separated by ";" (protein groups) share the same logFC and p-value.
#' @param id_map Table of identifier equivalences (columns \code{kegg_id},
#'   \code{symbol}, \code{protein}).
#' @param comparison Comparison to plot (only if \code{DEPs_results} has several).
#' @param data_id "protein" (column \code{Protein.IDs}) or "symbol" (column
#'   \code{Gene.Name}): identifier of the data, also a column of \code{id_map}.
#' @param alpha Threshold of the adjusted p-value.
#' @param logFC_threshold Minimum |logFC| to colour a protein.
#' @param min_direct Minimum fraction (0-1) of the interactions of a pathway that
#'   must be direct (not "indirect effect" nor "missing interaction") and connect
#'   two proteins present in the data.
#' @param output_dir Folder where the figures are saved (one file per pathway).
#'   \code{NULL} (default): nothing is saved.
#' @param file_format "png" or "pdf".
#' @param verbose Print progress messages.
#'
#' @return Named list of ggplot objects (only the pathways that can be printed),
#'   with the attributes \code{pathway_stats} (outcome of every requested
#'   pathway) and \code{fill_limits}. The size of each plot (inches) is in
#'   \code{attr(plot, "size_in")}.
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
                            min_direct = 0.10,
                            output_dir = NULL,
                            file_format = c("png", "pdf"),
                            verbose = TRUE) {

  ###############
  # CHECKING ARGS
  ###############
  if (missing(id_map)) {
    stop("'id_map' is required: a table with the columns kegg_id, symbol and protein.", call. = FALSE)
  }
  data_id <- match.arg(data_id)
  file_format <- match.arg(file_format)
  data_col <- if (data_id == "protein") .COL_PROTEIN else .COL_GENE
  if (!is.character(pathway) || length(pathway) == 0L || anyNA(pathway)) {
    stop("'pathway' must be a non-empty character vector of pathway IDs.", call. = FALSE)
  }
  pathway <- unique(pathway)
  if (!is.data.frame(DEPs_results) || !is.data.frame(id_map)) {
    stop("'DEPs_results' and 'id_map' must be data.frames.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha > 1) {
    stop("'alpha' must be a single number in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(logFC_threshold) || length(logFC_threshold) != 1L ||
      is.na(logFC_threshold) || logFC_threshold < 0) {
    stop("'logFC_threshold' must be a single number >= 0.", call. = FALSE)
  }
  if (!is.numeric(min_direct) || length(min_direct) != 1L || is.na(min_direct) ||
      min_direct < 0 || min_direct > 1) {
    stop("'min_direct' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(comparison) && (length(comparison) != 1L || is.na(comparison))) {
    stop("'comparison' must be a single value.", call. = FALSE)
  }
  missing_cols <- setdiff(c(data_col, .COL_LOGFC, .COL_PADJ), colnames(DEPs_results))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Column(s) not found in 'DEPs_results': %s.",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  ##########################
  # READING PATHWAY DATABASE
  ##########################
  if (inherits(pathway_db, "SummarizedExperiment")) {
    pathway_db <- get_pathway_db(pathway_db, pathway)
  }
  .check_pathway_db(pathway_db)
  db_id_type <- if (is.null(pathway_db$id_type)) "kegg_id" else as.character(pathway_db$id_type)[1]
  missing_map <- setdiff(unique(c(data_id, db_id_type)), colnames(id_map))
  if (length(missing_map) > 0L) {
    stop(sprintf("Column(s) not found in 'id_map': %s (needed for data_id = '%s' and the pathway identifiers '%s').",
                 paste(missing_map, collapse = ", "), data_id, db_id_type), call. = FALSE)
  }
  missing_terms <- setdiff(pathway, unique(pathway_db$nodes$term))
  if (length(missing_terms) > 0L) {
    warning("Pathway(s) not found in 'pathway_db' and skipped: ",
            paste(missing_terms, collapse = ", "), call. = FALSE)
    pathway <- setdiff(pathway, missing_terms)
    if (length(pathway) == 0L) stop("None of the requested pathways is in 'pathway_db'.", call. = FALSE)
  }

  ##############
  # SETTING FONT
  ##############
  font <- .set_font()

  ######################
  # SELECTING COMPARISON
  ######################
  data <- DEPs_results
  if (.COL_COMPARISON %in% colnames(data)) {
    available <- unique(as.character(data[[.COL_COMPARISON]]))
    if (is.null(comparison) && length(available) > 1L) {
      stop("'DEPs_results' contains several comparisons (", paste(available, collapse = ", "),
           "); choose one with 'comparison'.", call. = FALSE)
    }
    if (!is.null(comparison)) {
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
    message(length(unmapped), " data identifier(s) not found in 'id_map' and ignored (e.g. ",
            paste(utils::head(unmapped, 5), collapse = ", "), ").")
  }

  ####################
  # RESOLVING PATHWAYS
  ####################
  requested <- pathway
  stats <- data.frame(pathway = requested, fraction_direct = NA_real_,
                      result = NA_character_, file = NA_character_,
                      stringsAsFactors = FALSE)
  resolved <- lapply(requested, .resolve_pathway, pathway_db = pathway_db, gene_tbl = gene_tbl)
  names(resolved) <- requested
  no_box <- vapply(resolved, is.null, logical(1))
  if (any(no_box)) {
    stats$result[no_box] <- "no box coordinates"
    warning("Pathway(s) skipped because none of their gene nodes has box coordinates ",
            "(genes drawn as lines, e.g. in overview maps): ",
            paste(requested[no_box], collapse = ", "), call. = FALSE)
  }
  resolved <- resolved[!no_box]
  stats$fraction_direct[match(names(resolved), stats$pathway)] <-
    vapply(resolved, function(r) r$fraction_direct, numeric(1))

  ###########################################
  # FILTERING PATHWAYS BY DIRECT INTERACTIONS
  ###########################################
  enough <- vapply(resolved, function(r) r$fraction_direct >= min_direct && nrow(r$nodes) > 0L, logical(1))
  stats$result[match(names(resolved)[!enough], stats$pathway)] <- "below min_direct"
  if (any(!enough)) {
    warning(sprintf("Pathway(s) not drawn: fewer than %s%% of their interactions are direct interactions between proteins present in the data: %s.",
                    format(100 * min_direct),
                    paste0(names(resolved)[!enough], " (",
                           format(round(100 * stats$fraction_direct[match(names(resolved)[!enough], stats$pathway)], 1)),
                           "%)", collapse = ", ")), call. = FALSE)
  }
  resolved <- resolved[enough]
  pathway <- names(resolved)
  if (!is.null(output_dir)) {
    .warn_stale_files(output_dir, setdiff(requested, pathway), file_format)
  }
  if (length(pathway) == 0L) {
    warning("Nothing to draw.", call. = FALSE)
    out <- list()
    attr(out, "pathway_stats") <- stats
    return(out)
  }

  ########################
  # COMPUTING COLOUR SCALE
  ########################
  shown <- unlist(lapply(resolved, function(r) r$nodes$logFC[r$nodes$status %in% c("up", "down")]))
  limit <- if (length(shown) > 0L) max(abs(shown)) else NA_real_
  # FIX ME: si ninguna proteina es significativa se usa una escala de -1 a 1 (o el umbral de logFC si es mayor)
  if (!is.finite(limit) || limit <= logFC_threshold) {
    limit <- if (logFC_threshold > 0) logFC_threshold * 1.05 else 1
  }
  pal <- .fill_palette(limit, logFC_threshold)

  ####################
  # DRAWING AND SAVING
  ####################
  if (!is.null(output_dir) && isTRUE(attr(font, "showtext"))) {
    old_dpi <- showtext::showtext_opts()$dpi
    showtext::showtext_opts(dpi = 300)
    on.exit(showtext::showtext_opts(dpi = old_dpi), add = TRUE)
  }
  plots <- list()
  printable <- logical(length(pathway))
  for (i in seq_along(pathway)) {
    term <- pathway[i]
    res <- resolved[[term]]
    term_name <- as.character(pathway_db$TERM2NAME[[2]][match(term, pathway_db$TERM2NAME[[1]])])
    if (is.na(term_name)) term_name <- term
    canvas <- .canvas(res$nodes)
    printable[i] <- canvas$printable
    p <- .plot_pathway(term_name, term, res, pal, canvas, font, alpha, logFC_threshold,
                       pathway_db$source)
    if (!is.null(output_dir)) {
      stats$file[stats$pathway == term] <- .save_plot(p, term, output_dir, file_format, verbose)
    }
    if (printable[i]) plots[[term]] <- p
  }
  stats$result[match(pathway, stats$pathway)] <- ifelse(printable, "drawn", "not printed: labels too small")

  ############################################
  # WARNING ABOUT FIGURES THAT ARE NOT PRINTED
  ############################################
  not_printed <- pathway[!printable]
  if (length(not_printed) > 0L) {
    if (is.null(output_dir)) {
      warning("Too many proteins to keep the labels legible on screen: ",
              paste(not_printed, collapse = ", "),
              ". They will NOT be printed on screen and will NOT be saved, because no 'output_dir' ",
              "was given. Providing a folder in 'output_dir' to save the image is recommended.",
              call. = FALSE)
    } else {
      saved <- !is.na(stats$file[match(not_printed, stats$pathway)])
      warning("Too many proteins to keep the labels legible on screen: ",
              paste(not_printed, collapse = ", "), ". They will NOT be printed on screen; ",
              if (all(saved)) "they have been saved" else "they could NOT all be saved",
              " with legible labels in '", normalizePath(output_dir, mustWork = FALSE), "'.",
              call. = FALSE)
    }
  }

  ###################
  # RETURNING RESULTS
  ###################
  attr(plots, "pathway_stats") <- stats
  attr(plots, "fill_limits") <- c(-limit, limit)
  plots
}


# ------------------------------------------------------------------------------
# Constants
# ------------------------------------------------------------------------------

# Column names of the NADIA differential abundance table (fixed)
.COL_LOGFC <- "logFC"
.COL_PADJ <- "adj.P.Val"
.COL_COMPARISON <- "comparison"
.COL_PROTEIN <- "Protein.IDs"
.COL_GENE <- "Gene.Name"

# FIX ME: ajustes de aspecto (tamanos en puntos y pulgadas)
.FONT_PT <- 8            # label size when it fits
.MIN_FONT_PT <- 6        # below this the figure is not printed on screen
.SCREEN_WIDTH_IN <- 12   # canvas width used for printing
.MAX_WIDTH_IN <- 30      # largest canvas when exporting
.UP_COLOUR <- "#B2182B"
.DOWN_COLOUR <- "#2166AC"
# FIX ME: ancho medio de una letra mayuscula (en em) y margen (pulgadas) usados para
# estimar si una etiqueta cabe en su caja; es una aproximacion, no la metrica real de Lato
.EM_WIDTH <- 0.72
.LABEL_PAD_IN <- 0.10


# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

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
  if (!is.list(pathway_db) || length(setdiff(required, names(pathway_db))) > 0L) {
    stop("'pathway_db' must be a list with elements: ", paste(required, collapse = ", "), ".", call. = FALSE)
  }
  # FIX ME: de momento solo KEGG; para otras fuentes habra que quitar esta comprobacion
  if (!identical(toupper(as.character(pathway_db$source)[1]), "KEGG")) {
    stop("Only KEGG pathway databases are supported in this version.", call. = FALSE)
  }
  node_cols <- c("term", "node_id", "gene_ids", "label", "type", "x", "y", "width", "height")
  edge_cols <- c("term", "from", "to", "subtype_name", "subtype_value")
  if (length(setdiff(node_cols, colnames(pathway_db$nodes))) > 0L ||
      length(setdiff(edge_cols, colnames(pathway_db$edges))) > 0L) {
    stop("'pathway_db$nodes' needs the columns ", paste(node_cols, collapse = ", "),
         " and 'pathway_db$edges' the columns ", paste(edge_cols, collapse = ", "), ".", call. = FALSE)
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

  #################################
  # TRANSLATING IDS WITH THE ID MAP
  #################################
  same_type <- identical(data_id, db_id_type)
  from <- trimws(as.character(id_map[[data_id]]))
  to <- .normalise_ids(id_map[[db_id_type]])
  symbol <- if ("symbol" %in% colnames(id_map)) trimws(as.character(id_map[["symbol"]])) else rep(NA_character_, nrow(id_map))
  if (same_type) {
    from <- .normalise_ids(from)
    long$id <- .normalise_ids(long$id)
  }
  pairs <- data.frame(from = from, to = to, symbol = symbol, stringsAsFactors = FALSE)
  pairs <- unique(pairs[!is.na(pairs$from) & nzchar(pairs$from) & !is.na(pairs$to), , drop = FALSE])
  mapped <- merge(long, pairs, by.x = "id", by.y = "from", all.x = TRUE, sort = FALSE)
  if (same_type) mapped$to <- ifelse(is.na(mapped$to), mapped$id, mapped$to)
  unmapped <- unique(mapped$id[is.na(mapped$to)])
  long <- data.frame(gene = mapped$to, logFC = mapped$logFC, padj = mapped$padj,
                     symbol = mapped$symbol, stringsAsFactors = FALSE)
  long <- long[!is.na(long$gene), , drop = FALSE]
  if (nrow(long) == 0L) {
    stop("None of the identifiers in 'DEPs_results$", data_col,
         "' was found in 'id_map$", data_id, "'.", call. = FALSE)
  }

  ##########################
  # KEEPING ONE ROW PER GENE
  ##########################
  # FIX ME: si un gen sale varias veces se queda la fila significativa con mayor |logFC|
  long$significant <- !is.na(long$padj) & long$padj < alpha & abs(long$logFC) >= logFC_threshold
  long <- long[order(!long$significant, -abs(long$logFC), long$padj), , drop = FALSE]
  long <- long[!duplicated(long$gene), , drop = FALSE]
  attr(long, "unmapped") <- unmapped
  long
}

.resolve_pathway <- function(term, pathway_db, gene_tbl) {
  #######################################
  # SELECTING GENE NODES WITH COORDINATES
  #######################################
  nodes <- pathway_db$nodes[pathway_db$nodes$term == term & pathway_db$nodes$type == "gene", , drop = FALSE]
  nodes <- nodes[stats::complete.cases(nodes[, c("x", "y", "width", "height")]), , drop = FALSE]
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  edges <- pathway_db$edges[pathway_db$edges$term == term, , drop = FALSE]
  edges <- edges[edges$from %in% nodes$node_id & edges$to %in% nodes$node_id &
                   edges$from != edges$to, , drop = FALSE]

  ########################
  # MATCHING NODES TO DATA
  ########################
  # FIX ME: un nodo de KEGG puede tener varios genes; se queda el significativo con mayor |logFC|
  ids_list <- lapply(strsplit(as.character(nodes$gene_ids), ";", fixed = TRUE),
                     function(v) unique(stats::na.omit(.normalise_ids(v))))
  node_long <- data.frame(node_id = rep(nodes$node_id, lengths(ids_list)),
                          gene = as.character(unlist(ids_list)), stringsAsFactors = FALSE)
  m <- merge(node_long, gene_tbl, by = "gene")
  m <- m[order(m$node_id, !m$significant, -abs(m$logFC), m$padj), , drop = FALSE]
  best <- m[!duplicated(m$node_id), c("node_id", "logFC", "padj", "significant", "symbol")]
  nodes <- merge(nodes, best, by = "node_id", all.x = TRUE, sort = FALSE)
  nodes$status <- ifelse(is.na(nodes$logFC), "not_in_data",
                         ifelse(!nodes$significant, "not_significant",
                                ifelse(nodes$logFC > 0, "up", "down")))
  nodes$label <- ifelse(!is.na(nodes$symbol) & nzchar(nodes$symbol), nodes$symbol, as.character(nodes$label))

  #########################################
  # CLASSIFYING AND COLLAPSING INTERACTIONS
  #########################################
  name <- tolower(as.character(edges$subtype_name)); name[is.na(name)] <- ""
  value <- as.character(edges$subtype_value); value[is.na(value)] <- ""
  edges$inhibition <- name %in% c("inhibition", "repression") | value == "--|"
  edges$indirect <- grepl("indirect", name, fixed = TRUE)
  edges$direct <- !(edges$indirect | grepl("missing", name, fixed = TRUE))
  if (nrow(edges) > 0L) {
    key <- paste(edges$from, edges$to)
    first <- !duplicated(key)
    pick <- function(col, f) as.logical(tapply(edges[[col]], key, f)[key[first]])
    edges <- data.frame(from = edges$from[first], to = edges$to[first],
                        inhibition = pick("inhibition", any), indirect = pick("indirect", all),
                        direct = pick("direct", any))
  }

  #######################################
  # COMPUTING DIRECT INTERACTION FRACTION
  #######################################
  present <- nodes$node_id[nodes$status != "not_in_data"]
  fraction_direct <- if (nrow(edges) > 0L) {
    sum(edges$direct & edges$from %in% present & edges$to %in% present) / nrow(edges)
  } else {
    0
  }

  ####################################################
  # REMOVING ISOLATED NODES WITHOUT SIGNIFICANT CHANGE
  ####################################################
  connected <- nodes$node_id %in% c(edges$from, edges$to)
  nodes <- nodes[connected | nodes$status %in% c("up", "down"), , drop = FALSE]

  ###########################
  # COUNTING PATHWAY COVERAGE
  ###########################
  t2g <- pathway_db$TERM2GENE
  genes <- unique(stats::na.omit(.normalise_ids(t2g[[2]][t2g[[1]] == term])))
  list(nodes = nodes, edges = edges, fraction_direct = fraction_direct,
       n_genes = length(genes), n_in_data = length(intersect(genes, gene_tbl$gene)))
}

.fill_palette <- function(limit, logFC_threshold) {
  ############################
  # BUILDING DIVERGING PALETTE
  ############################
  tint <- function(col, a) {
    rgb <- grDevices::col2rgb(col)[, 1]
    grDevices::rgb(rgb[1] * a + 255 * (1 - a), rgb[2] * a + 255 * (1 - a),
                   rgb[3] * a + 255 * (1 - a), maxColorValue = 255)
  }
  thr <- max(logFC_threshold, limit * 1e-6)
  values <- (c(-limit, -thr, 0, thr, limit) + limit) / (2 * limit)
  colours <- c(.DOWN_COLOUR, tint(.DOWN_COLOUR, 0.25), "#FFFFFF", tint(.UP_COLOUR, 0.25), .UP_COLOUR)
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

.canvas <- function(nodes) {
  ###################
  # MEASURING THE MAP
  ###################
  xr <- diff(range(c(nodes$x - nodes$width / 2, nodes$x + nodes$width / 2))) + 30
  yr <- diff(range(c(nodes$y - nodes$height / 2, nodes$y + nodes$height / 2))) + 30
  chars <- pmax(nchar(as.character(nodes$label)), 1L)
  fit <- function(width_in) {
    pmin(.FONT_PT, (width_in / xr * nodes$width - .LABEL_PAD_IN) * 72 / (chars * .EM_WIDTH))
  }

  ######################################
  # CHECKING IF THE LABELS FIT ON SCREEN
  ######################################
  width_in <- .SCREEN_WIDTH_IN
  pt <- fit(width_in)
  printable <- stats::quantile(pt, 0.1, names = FALSE) >= .MIN_FONT_PT

  ################################
  # ENLARGING THE CANVAS TO EXPORT
  ################################
  if (!printable) {
    needed <- (.FONT_PT * chars * .EM_WIDTH / 72 + .LABEL_PAD_IN) / nodes$width   # in per map unit
    width_in <- min(max(.SCREEN_WIDTH_IN, stats::quantile(needed, 0.9, names = FALSE) * xr), .MAX_WIDTH_IN)
    pt <- fit(width_in)
  }
  list(width_in = width_in, height_in = min(max(width_in * yr / xr + 1.4, 4), 2 * .MAX_WIDTH_IN),
       pt = pmax(pt, 3), printable = printable)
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
    x1 = nodes$x[j] - dx * s_to, y1 = nodes$y[j] - dy * s_to,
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

.plot_pathway <- function(term_name, term, res, pal, canvas, font, alpha, logFC_threshold, source) {
  ###############
  # STYLING NODES
  ###############
  nodes <- res$nodes
  coloured <- nodes$status %in% c("up", "down")
  nodes$fill_value <- ifelse(coloured, nodes$logFC, NA_real_)
  nodes$border_col <- ifelse(nodes$status == "not_in_data", "#8A8985", "#2C2C2A")
  nodes$border_lty <- ifelse(nodes$status == "not_in_data", "dashed", "solid")
  fill_hex <- pal$mapper(nodes$fill_value)
  rgb <- grDevices::col2rgb(ifelse(is.na(fill_hex), "#FFFFFF", fill_hex))
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  nodes$text_col <- ifelse(coloured & lum < 0.5, "#FFFFFF",
                           ifelse(nodes$status == "not_in_data", "#6B6A66", "#2C2C2A"))
  nodes$size_mm <- canvas$pt / ggplot2::.pt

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
    p
  }))

  ######################
  # BUILDING EDGE LAYERS
  ######################
  p <- ggplot2::ggplot()
  geo <- if (nrow(res$edges) > 0L) .edge_geometry(res$edges, nodes) else NULL
  edge_col <- "#5F5E5A"
  act <- if (is.null(geo)) NULL else geo[!geo$inhibition, , drop = FALSE]
  inh <- if (is.null(geo)) NULL else geo[geo$inhibition, , drop = FALSE]
  if (!is.null(act) && nrow(act) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = act,
      ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1, linetype = .data$lty),
      colour = edge_col, linewidth = 0.35,
      arrow = grid::arrow(length = grid::unit(1.8, "mm"), type = "closed"))
  }
  if (!is.null(inh) && nrow(inh) > 0L) {
    p <- p +
      ggplot2::geom_segment(
        data = inh,
        ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1, linetype = .data$lty),
        colour = edge_col, linewidth = 0.35) +
      ggplot2::geom_segment(
        data = inh,
        ggplot2::aes(x = .data$bx0, y = .data$by0, xend = .data$bx1, yend = .data$by1),
        colour = edge_col, linewidth = 0.7, lineend = "butt")
  }

  #########################
  # ADDING NODES AND LABELS
  #########################
  p <- p +
    ggplot2::geom_polygon(
      data = polys,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id, fill = .data$fill_value,
                   colour = .data$border_col, linetype = .data$border_lty),
      linewidth = 0.5) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, colour = .data$text_col,
                   size = .data$size_mm),
      family = font)

  ##################################
  # SETTING SCALES, LEGEND AND THEME
  ##################################
  subtitle <- sprintf("%s | %s | genes in data: %d/%d | significant nodes: %d",
                      source, term, res$n_in_data, res$n_genes, sum(coloured))
  caption <- sprintf(
    paste0("Dashed grey border: not in data. White background: not significant ",
           "(adj.P.Val < %s and |logFC| >= %s required).\n",
           "Arrow: activation. Flat-end arrow: inhibition. Dashed line: indirect."),
    alpha, logFC_threshold)
  p <- p +
    ggplot2::scale_fill_gradientn(
      colours = pal$colours, values = pal$values, limits = c(-pal$limit, pal$limit),
      oob = scales::squish, na.value = "#FFFFFF", name = "logFC",
      guide = ggplot2::guide_colourbar(
        theme = ggplot2::theme(
          legend.key.width = grid::unit(3.5, "cm"),
          legend.key.height = grid::unit(0.25, "cm"),
          legend.frame = ggplot2::element_rect(colour = "black", linewidth = 0.5),
          legend.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3)))) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = term_name, subtitle = subtitle, caption = caption) +
    ggplot2::theme_void(base_size = 11, base_family = font) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.title = ggplot2::element_text(face = "bold", size = 8, hjust = 0.5),
      legend.text = ggplot2::element_text(size = 7),
      legend.background = ggplot2::element_blank(),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(6, 0, 0, 0),
      plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "#5F5E5A", hjust = 0),
      plot.caption = ggplot2::element_text(colour = "#5F5E5A", size = 8, hjust = 0),
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "size_in") <- c(canvas$width_in, canvas$height_in)
  p
}

.save_plot <- function(p, term, output_dir, file_format, verbose) {
  ##################
  # WRITING THE FILE
  ##################
  file <- file.path(output_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", term), ".", file_format))
  existed <- file.exists(file)
  size <- attr(p, "size_in")
  ok <- tryCatch({
    ggplot2::ggsave(file, p, width = size[1], height = size[2], dpi = 300, bg = "white",
                    limitsize = FALSE)
    TRUE
  }, error = function(e) {
    warning("Could not write '", file, "'",
            if (existed) " (the previous file was NOT overwritten; is it open in another program?)" else "",
            ": ", conditionMessage(e), call. = FALSE)
    FALSE
  })
  if (!ok) {
    return(NA_character_)
  }
  if (verbose) message(if (existed) "Saved (overwritten): " else "Saved: ", file)
  normalizePath(file, mustWork = FALSE)
}

.warn_stale_files <- function(output_dir, not_drawn, file_format) {
  ###################################################
  # LOOKING FOR FILES OF PATHWAYS THAT WERE NOT DRAWN
  ###################################################
  old_files <- file.path(output_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", not_drawn), ".", file_format))
  old_files <- old_files[file.exists(old_files)]
  if (length(old_files) > 0L) {
    warning("These files come from a previous run and were NOT overwritten, because their ",
            "pathway was not drawn in this run: ", paste(normalizePath(old_files), collapse = ", "),
            ".", call. = FALSE)
  }
  invisible(NULL)
}

.set_font <- function() {
  ########################
  # CHECKING FONT PACKAGES
  ########################
  if (!requireNamespace("sysfonts", quietly = TRUE) || !requireNamespace("showtext", quietly = TRUE)) {
    warning("Packages 'sysfonts' and 'showtext' are needed to use the font 'Lato'; ",
            "using the default font instead.", call. = FALSE)
    return("sans")
  }

  ###################################
  # REGISTERING THE BUNDLED LATO FONT
  ###################################
  if (!"Lato" %in% sysfonts::font_families()) {
    # FIX ME: fuera del paquete (source()) indica la carpeta con los .ttf:
    # options(pathways_graphs.font_dir = "ruta/a/inst/fonts")
    font_dir <- getOption("pathways_graphs.font_dir")
    pkg <- utils::packageName()
    if (is.null(font_dir) && !is.null(pkg)) font_dir <- system.file("fonts", package = pkg)
    if (is.null(font_dir)) font_dir <- ""
    regular <- file.path(font_dir, "Lato-Regular.ttf")
    bold <- file.path(font_dir, "Lato-Bold.ttf")
    if (nzchar(font_dir) && file.exists(regular) && file.exists(bold)) {
      sysfonts::font_add("Lato", regular = regular, bold = bold)
    } else {
      warning("The font 'Lato' was not found (folder with the .ttf files: '", font_dir,
              "'); using the default font instead.", call. = FALSE)
      return("sans")
    }
  }
  showtext::showtext_auto()
  structure("Lato", showtext = TRUE)
}
