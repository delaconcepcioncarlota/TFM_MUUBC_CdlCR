# kegg_pathways.R
# Draws enriched KEGG pathways as networks coloured by logFC.
#
#   plot_all_enrichment() --> pathways_graphs() --> kegg_pathway_db()
#
#   kegg_pathway_db(): downloads the boxes and interactions of KEGG pathways (KGML, with
#                      ggkegg) and, if wanted, stores them in metadata(se_track)$plots.
#   pathways_graphs(): chooses the most significant pathways of an enrichment result,
#                      gets their tables (stored in se_track or downloaded) and draws them.
#
# Needs: ggkegg, tidygraph, ggplot2, scales, rlang, S4Vectors, sysfonts and showtext
# (font), progress and crayon (progress bar), and add_plots()/add_steps() (add_SE.R)
# only to store the tables in se_track.


#' Download KEGG pathways (boxes and interactions)
#'
#' Reads the KGML of every pathway with \code{ggkegg::pathway()}. KEGG asks for at
#' most 3 calls per second, so the downloads are spaced out (ggkegg makes one call per
#' pathway). A progress bar is shown when there is more than one pathway.
#'
#' @param pathway Character vector of KEGG pathway IDs, e.g. "hsa04110".
#' @param se Optional \code{SummarizedExperiment} (\code{se_track}). If given, the tables
#'   of every pathway are stored in \code{metadata(se)$plots} (entry
#'   \code{pathway_interaction_plot_<pathway>}) with \code{add_plots()}, the step
#'   \code{pathway_interaction_plot} is recorded with \code{add_steps()} and the updated
#'   \code{se} is returned.
#' @param use_cache,directory Passed to \code{ggkegg::pathway()}: use its cache, or read
#'   KGML files already downloaded into \code{directory} (no KEGG calls then).
#' @param overwrite If \code{TRUE} (default), pathways already stored in \code{se} are
#'   downloaded again and replaced. If \code{FALSE}, they are skipped.
#' @param verbose Print progress messages.
#'
#' @return If \code{se = NULL}, a named list with, for every pathway, a list with the data
#'   frames \code{nodes} and \code{edges}. If \code{se} is given, the updated \code{se}.
#'
#' @export
kegg_pathway_db <- function(pathway,
                            se = NULL,
                            use_cache = TRUE,
                            directory = NULL,
                            overwrite = TRUE,
                            verbose = TRUE) {
  
  ###############
  # CHECKING ARGS
  ###############
  if (!is.character(pathway) || length(pathway) == 0L || anyNA(pathway)) {
    stop("'pathway' must be a non-empty character vector of KEGG pathway IDs.", call. = FALSE)
  }
  pathway <- unique(pathway)
  if (!requireNamespace("ggkegg", quietly = TRUE) || !requireNamespace("tidygraph", quietly = TRUE)) {
    stop("Packages 'ggkegg' and 'tidygraph' are required.", call. = FALSE)
  }
  if (!is.null(se)) {
    if (!inherits(se, "SummarizedExperiment")) {
      stop("'se' must be a SummarizedExperiment (se_track).", call. = FALSE)
    }
    if (!exists("add_plots", mode = "function") || !exists("add_steps", mode = "function")) {
      stop("Functions 'add_plots' and 'add_steps' (add_SE.R) are needed to store the tables in 'se'.", call. = FALSE)
    }
  }
  
  ##################################
  # SKIPPING PATHWAYS ALREADY STORED
  ##################################
  if (!is.null(se) && !overwrite) {
    already <- pathway[vapply(pathway, function(t) !is.null(.stored_tables(se, t)), logical(1))]
    if (length(already) > 0L && verbose) {
      message("Already stored in se_track and not downloaded again: ", paste(already, collapse = ", "), ".")
    }
    pathway <- setdiff(pathway, already)
    if (length(pathway) == 0L) return(se)
  }
  
  ######################
  # DOWNLOADING PATHWAYS
  ######################
  bar <- .progress_bar(length(pathway), verbose)
  tables <- lapply(pathway, function(term) {
    out <- .download_pathway(term, use_cache, directory)
    bar(term)
    out
  })
  names(tables) <- pathway
  if (is.null(se)) return(tables)
  
  ##############################
  # STORING PATHWAYS IN SE_TRACK
  ##############################
  .store_tables(se, tables, list(pathway = pathway, source = "KEGG", id_type = "kegg_id",
                                 use_cache = use_cache, directory = directory), verbose)
}


#' Draw the most significant KEGG pathways
#'
#' Draws every protein as a rounded box with the gene name inside, and every interaction
#' as an arrow (activation), an arrow ending in a flat bar (inhibition), a solid line
#' (direct) or a dashed line (indirect). The proteins of the pathway that are in
#' \code{logFC} are coloured by logFC; the others have a dashed grey border and no colour.
#' A visual key below the map explains the lines and the boxes, followed by the colour bar,
#' which is shared by all the pathways drawn.
#'
#' A pathway is not drawn if fewer than \code{min_direct} of its interactions are direct
#' interactions between proteins present in \code{logFC} (e.g. metabolic maps). Proteins
#' of the pathway that are not in \code{logFC} and are not connected to one that is, are not
#' drawn either.
#'
#' If the labels would need a font smaller than 6 pt to fit on screen, the plot is still
#' returned but it is meant to be seen in the saved file, not in R: with \code{output_dir}
#' it is saved with legible labels; without it, it is neither printed nor saved. A warning
#' says so.
#'
#' The tables of a pathway are read from \code{metadata(se_track)$plots} when they were
#' stored with \code{kegg_pathway_db(..., se = se_track)}; otherwise they are downloaded
#' (not stored, since \code{se_track} is not returned). The genes of every box are
#' translated to proteins with \code{metadata(se_track)$protein_annotations} (columns
#' \code{Protein.IDs}, \code{Gene.Names}, \code{EntrezID} and, optionally,
#' \code{Gene.Names.by_accession} and \code{EntrezID.by_accession}).
#'
#' Text uses the Montserrat font (static files \code{Montserrat-Regular.ttf} and
#' \code{Montserrat-Bold.ttf}, bundled in \code{inst/fonts} or found in
#' \code{options(pathways_graphs.font_dir)}, a folder or a .zip; needs \pkg{sysfonts} and \pkg{showtext}).
#'
#' @param pathway An \code{enrichResult} or \code{gseaResult} from KEGG (or a data frame
#'   with the columns \code{ID} and \code{p.adjust}, and optionally \code{Description}), or
#'   a character vector of pathway IDs. With a result, the \code{n_terms} most significant
#'   pathways are drawn; with IDs, all of them.
#' @param logFC Named numeric vector with the logFC of the differentially abundant
#'   proteins. The names are UniProt accessions (\code{Protein.IDs}); entries separated by
#'   ";" share the logFC.
#' @param se_track \code{SummarizedExperiment} with \code{metadata(se_track)$protein_annotations}.
#' @param n_terms Number of pathways to draw when \code{pathway} is a result (5 by default).
#' @param palette \code{NULL} (default: blue for negative and red for positive logFC, white
#'   for 0) or a vector of at least two colours. The first colour is for the lowest logFC and
#'   the last for the highest, evenly spaced between \code{-max|logFC|} and \code{max|logFC|}.
#' @param min_direct Minimum fraction (0-1) of the interactions of a pathway that must be
#'   direct and connect two proteins present in \code{logFC}.
#' @param only_drawable Only when \code{pathway} is a result: if \code{TRUE} (default), a
#'   pathway that cannot be drawn is replaced by the next most significant one until
#'   \code{n_terms} are drawn; if \code{FALSE}, only the \code{n_terms} most significant
#'   are tried.
#' @param output_dir Folder where the figures are saved (one file per pathway). \code{NULL}
#'   (default): nothing is saved.
#' @param file_format "svg" (default, editable), "png" or "pdf".
#' @param use_cache Passed to \code{kegg_pathway_db()} when a pathway has to be downloaded.
#' @param verbose Print progress messages.
#'
#' @return Named list with the ggplot object of every pathway drawn, including those too
#'   large to be legible on screen (they have \code{attr(plot, "legible_on_screen")} =
#'   \code{FALSE}). Attributes of the list: \code{pathway_stats} (outcome of every pathway
#'   tried, with the number of genes of the pathway and how many are in \code{logFC}) and \code{fill_limits}. The size of each plot (inches) is in
#'   \code{attr(plot, "size_in")}.
#'
#' @importFrom rlang .data
#' @export
pathways_graphs <- function(pathway,
                            logFC,
                            se_track,
                            n_terms = 5,
                            palette = NULL,
                            min_direct = 0.10,
                            only_drawable = TRUE,
                            output_dir = NULL,
                            file_format = c("svg", "png", "pdf"),
                            use_cache = TRUE,
                            verbose = TRUE) {
  
  ###############
  # CHECKING ARGS
  ###############
  file_format <- match.arg(file_format)
  if (!is.numeric(logFC) || is.null(names(logFC))) {
    stop("'logFC' must be a named numeric vector (names = UniProt accessions).", call. = FALSE)
  }
  if (length(logFC) == 0L) {
    stop("'logFC' is empty (0 proteins): check the filter used to build it (name of the comparison, ",
         "column names and thresholds).", call. = FALSE)
  }
  if (!inherits(se_track, "SummarizedExperiment")) {
    stop("'se_track' must be a SummarizedExperiment with metadata(se_track)$protein_annotations.", call. = FALSE)
  }
  if (!is.numeric(n_terms) || length(n_terms) != 1L || is.na(n_terms) || n_terms < 1) {
    stop("'n_terms' must be a number greater than 0.", call. = FALSE)
  }
  if (!is.numeric(min_direct) || length(min_direct) != 1L || is.na(min_direct) ||
      min_direct < 0 || min_direct > 1) {
    stop("'min_direct' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(palette)) {
    valid <- is.character(palette) && length(palette) >= 2L && !anyNA(palette) &&
      all(vapply(palette, function(x) !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error"),
                 logical(1)))
    if (!valid) stop("'palette' must be NULL or a vector of at least two valid colours.", call. = FALSE)
  }
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  #############################
  # CHOOSING CANDIDATE PATHWAYS
  #############################
  from_result <- !is.character(pathway)
  term_names <- NULL
  if (from_result) {
    res_df <- as.data.frame(pathway)
    if (!all(c("ID", "p.adjust") %in% colnames(res_df))) {
      stop("'pathway' must be an enrichment result with the columns ID and p.adjust, or a character vector.",
           call. = FALSE)
    }
    res_df <- res_df[order(res_df$p.adjust), , drop = FALSE]
    res_df <- res_df[grepl("^[a-z]{3,4}[0-9]{5}$", res_df$ID), , drop = FALSE]
    if (nrow(res_df) == 0L) stop("The enrichment result has no KEGG terms (IDs like 'hsa04110').", call. = FALSE)
    candidates <- as.character(res_df$ID)
    if ("Description" %in% colnames(res_df)) term_names <- stats::setNames(as.character(res_df$Description), candidates)
    if (!only_drawable) candidates <- utils::head(candidates, n_terms)
    wanted <- n_terms
  } else {
    candidates <- unique(pathway)
    wanted <- length(candidates)
  }
  
  ##############
  # SETTING FONT
  ##############
  font <- .set_font()
  
  ################
  # PREPARING DATA
  ################
  gene_tbl <- .gene_table(logFC, se_track)
  unmapped <- attr(gene_tbl, "unmapped")
  if (verbose && length(unmapped) > 0L) {
    message(length(unmapped), " protein(s) of 'logFC' without EntrezID in protein_annotations: not drawn (e.g. ",
            paste(utils::head(unmapped, 5), collapse = ", "), ").")
  }
  
  ####################
  # RESOLVING PATHWAYS
  ####################
  resolved <- list()
  stats <- data.frame(pathway = character(0), fraction_direct = numeric(0), genes = integer(0),
                      genes_in_data = integer(0), result = character(0), file = character(0),
                      stringsAsFactors = FALSE)
  note <- function(term, fraction, result, genes = NA_integer_, in_data = NA_integer_) {
    stats[nrow(stats) + 1L, ] <<- list(term, fraction, genes, in_data, result, NA_character_)
  }
  for (term in candidates) {
    if (length(resolved) >= wanted) break
    tables <- .get_tables(term, se_track, use_cache)
    if (is.null(tables)) {
      note(term, NA_real_, "not available")
      next
    }
    r <- .resolve_pathway(tables, gene_tbl)
    if (is.null(r)) {
      note(term, NA_real_, "no box coordinates")
    } else if (r$fraction_direct < min_direct || nrow(r$nodes) == 0L) {
      note(term, r$fraction_direct, "below min_direct", r$n_genes, r$n_in_data)
    } else {
      resolved[[term]] <- r
      note(term, r$fraction_direct, "drawn", r$n_genes, r$n_in_data)
    }
  }
  
  ##################################
  # WARNING ABOUT PATHWAYS NOT DRAWN
  ##################################
  skipped <- stats[stats$result != "drawn", , drop = FALSE]
  if (nrow(skipped) > 0L) {
    warning("Pathway(s) not drawn: ",
            paste0(skipped$pathway, " (", skipped$result,
                   ifelse(is.na(skipped$fraction_direct), "",
                          sprintf(": %.1f%% of the interactions are direct between proteins in the data; %d of %d genes of the pathway are in the data",
                                  100 * skipped$fraction_direct, skipped$genes_in_data, skipped$genes)), ")", collapse = ", "),
            if (from_result && only_drawable && length(resolved) > 0L) "; replaced by the next most significant ones" else "",
            ".", call. = FALSE)
  }
  if (length(resolved) == 0L) {
    warning("Nothing to draw.", call. = FALSE)
    out <- list()
    attr(out, "pathway_stats") <- stats
    return(out)
  }
  if (from_result && length(resolved) < n_terms) {
    warning("Only ", length(resolved), " of ", n_terms, " pathways could be drawn.", call. = FALSE)
  }
  
  ########################
  # COMPUTING COLOUR SCALE
  ########################
  shown <- unlist(lapply(resolved, function(r) r$nodes$logFC[r$nodes$status == "in_data"]))
  limit <- if (length(shown) > 0L) max(abs(shown)) else 1
  if (!is.finite(limit) || limit == 0) limit <- 1
  pal <- .fill_palette(limit, palette)
  
  ####################
  # DRAWING AND SAVING
  ####################
  if (!is.null(output_dir) && isTRUE(attr(font, "showtext"))) {
    old_dpi <- showtext::showtext_opts()$dpi
    showtext::showtext_opts(dpi = 300)
    on.exit(showtext::showtext_opts(dpi = old_dpi), add = TRUE)
  }
  plots <- list()
  printable <- logical(length(resolved))
  for (i in seq_along(resolved)) {
    term <- names(resolved)[i]
    term_name <- if (!is.null(term_names) && !is.na(term_names[term])) term_names[[term]] else term
    canvas <- .canvas(resolved[[term]]$nodes)
    printable[i] <- canvas$printable
    p <- .plot_pathway(term_name, term, resolved[[term]], pal, canvas, font)
    if (!is.null(output_dir)) {
      stats$file[stats$pathway == term] <- .save_plot(p, term, output_dir, file_format, verbose)
    }
    attr(p, "legible_on_screen") <- printable[i]
    plots[[term]] <- p
  }
  stats$result[match(names(resolved), stats$pathway)] <- ifelse(printable, "drawn", "not printed: labels too small")
  
  ############################################
  # WARNING ABOUT FIGURES THAT ARE NOT PRINTED
  ############################################
  not_printed <- names(resolved)[!printable]
  if (length(not_printed) > 0L) {
    if (is.null(output_dir)) {
      warning("Too many proteins to keep the labels legible on screen: ",
              paste(not_printed, collapse = ", "),
              ". They will NOT be printed on screen and will NOT be saved, because no 'output_dir' ",
              "was given: they are only returned in the list and would look illegible in R. ",
              "Providing a folder in 'output_dir' to save the image is recommended.",
              call. = FALSE)
    } else {
      saved <- !is.na(stats$file[match(not_printed, stats$pathway)])
      warning("Too many proteins to keep the labels legible on screen: ",
              paste(not_printed, collapse = ", "), ". They will NOT be printed on screen ",
              "(they are returned in the list but would look illegible in R); ",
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

# Name of the step recorded in metadata(se)$steps; each pathway is saved in
# metadata(se)$plots under <step>_<pathway>
.PLOT_STEP <- "pathway_interaction_plot"

# Plot adjustment
.FONT_PT <- 8            # label size when it fits
.MIN_FONT_PT <- 6        # below this the figure is not printed on screen
.KEY_PT <- 7             # size of the text of the visual key
.SCREEN_WIDTH_IN <- 12   # canvas width used for printing
.MAX_WIDTH_IN <- 30      # largest canvas when exporting
.UP_COLOUR <- "#B2182B"
.DOWN_COLOUR <- "#2166AC"
.NEUTRAL_COLOUR <- "#F7F7F7"
.EM_WIDTH <- 0.80
.LABEL_PAD_IN <- 0.10
.FONT_FAMILY <- "Montserrat"

# Time of the last call to the KEGG API (see .kegg_wait())
.kegg_clock <- new.env(parent = emptyenv())
.kegg_clock$last <- 0


# ------------------------------------------------------------------------------
# Tables of the pathways: download, store and read
# ------------------------------------------------------------------------------

.kegg_wait <- function(max_per_second = 3) {
  ###################################
  # SPACING THE CALLS TO THE KEGG API
  ###################################
  # KEGG indication: "limit your API calls up to 3 times per second, otherwise your access will be blocked"
  # ggkegg::pathway() calls rest.kegg.jp once per pathway. 0.05 seconds avoid call more than 3 times in 1 second
  gap <- 1 / max_per_second + 0.05
  wait <- .kegg_clock$last + gap - as.numeric(Sys.time())
  if (wait > 0) Sys.sleep(wait)
  .kegg_clock$last <- as.numeric(Sys.time())
  invisible(NULL)
}

.progress_bar <- function(total, verbose) {
  #######################
  # BUILDING PROGRESS BAR
  #######################
  if (!verbose) return(function(term) invisible(NULL))
  if (total > 1L && requireNamespace("progress", quietly = TRUE) && requireNamespace("crayon", quietly = TRUE)) {
    pb <- progress::progress_bar$new(
      format = paste0(crayon::cyan("KEGG pathways"), " [:bar] ", crayon::bold(":current/:total"), " ",
                      crayon::silver(":pathway")),
      total = total, width = 70, clear = FALSE)
    return(function(term) pb$tick(tokens = list(pathway = term)))
  }
  function(term) message("Read KEGG pathway ", term)
}

.read_kgml <- function(term, use_cache, directory) {
  #################################
  # READING THE KGML OF ONE PATHWAY
  #################################
  if (is.null(directory)) {
    ggkegg::pathway(term, use_cache = use_cache)
  } else {
    ggkegg::pathway(term, directory = directory)
  }
}

.download_pathway <- function(term, use_cache = TRUE, directory = NULL) {
  ########################################
  # DOWNLOADING AND CONVERTING ONE PATHWAY
  ########################################
  if (is.null(directory)) .kegg_wait()
  graph <- tryCatch(.read_kgml(term, use_cache, directory),
                    error = function(e) stop("Could not read KEGG pathway '", term, "': ", conditionMessage(e),
                                             call. = FALSE))
  .graph_to_tables(graph)
}

.graph_to_tables <- function(graph) {
  #######################
  # EXTRACTING NODE TABLE
  #######################
  col <- function(df, name) if (name %in% names(df)) df[[name]] else rep(NA, nrow(df))
  nodes <- as.data.frame(tidygraph::as_tibble(graph, active = "nodes"))
  first_alias <- vapply(strsplit(as.character(col(nodes, "graphics_name")), ",", fixed = TRUE),
                        function(v) if (length(v) == 0L) "" else trimws(v[1]), character(1))
  nodes_out <- data.frame(
    node_id = seq_len(nrow(nodes)),
    gene_ids = gsub("[[:space:]]+", ";", trimws(as.character(col(nodes, "name")))),
    label = first_alias,
    type = as.character(col(nodes, "type")),
    x = as.numeric(col(nodes, "x")),
    y = as.numeric(col(nodes, "y")),
    width = as.numeric(col(nodes, "width")),
    height = as.numeric(col(nodes, "height")),
    stringsAsFactors = FALSE
  )
  
  #######################
  # EXTRACTING EDGE TABLE
  #######################
  # Metabolic maps can have edges without subtype columns
  edges <- as.data.frame(tidygraph::as_tibble(graph, active = "edges"))
  edges_out <- data.frame(
    from = as.integer(col(edges, "from")),
    to = as.integer(col(edges, "to")),
    subtype_name = as.character(col(edges, "subtype_name")),
    subtype_value = as.character(col(edges, "subtype_value")),
    stringsAsFactors = FALSE
  )
  list(nodes = nodes_out, edges = edges_out)
}

.stored_tables <- function(se, term) {
  #######################
  # READING STORED TABLES
  #######################
  entry <- S4Vectors::metadata(se)$plots[[paste0(.PLOT_STEP, "_", term)]]
  if (is.null(entry) || is.null(entry$result$nodes)) return(NULL)
  list(nodes = entry$result$nodes, edges = entry$result$edges)
}

.get_tables <- function(term, se_track, use_cache) {
  #################################
  # GETTING THE TABLES OF A PATHWAY
  #################################
  tables <- .stored_tables(se_track, term)
  if (!is.null(tables)) return(tables)
  tryCatch(.download_pathway(term, use_cache, NULL), error = function(e) {
    warning(conditionMessage(e), call. = FALSE)
    NULL
  })
}

.store_tables <- function(se, tables, params, verbose = TRUE) {
  ##############################
  # SAVING ONE ENTRY PER PATHWAY
  ##############################
  se_new <- se
  for (term in names(tables)) {
    entry_name <- paste0(.PLOT_STEP, "_", term)
    if (entry_name %in% names(S4Vectors::metadata(se_new)$plots)) {
      if (verbose) message("Pathway ", term, " is already stored in se_track: overwritten.")
      md <- S4Vectors::metadata(se_new)
      md$plots[[entry_name]] <- NULL
      S4Vectors::metadata(se_new) <- md
    }
    entry <- list(result = tables[[term]], source = "KEGG", id_type = "kegg_id")
    se_new <- add_plots(se = se_new, new_plot = entry, plot = entry_name,
                        from = NULL, params = NULL, record_step = FALSE)
  }
  
  #################################################
  # RECORDING THE STEP WITH ALL THE STORED PATHWAYS
  #################################################
  md <- S4Vectors::metadata(se_new)
  prefix <- paste0(.PLOT_STEP, "_")
  params$pathway <- sub(paste0("^", prefix), "", grep(paste0("^", prefix), names(md$plots), value = TRUE))
  md$steps[[.PLOT_STEP]] <- NULL
  S4Vectors::metadata(se_new) <- md
  S4Vectors::metadata(se_new) <- add_steps(se = se_new, step = .PLOT_STEP, from = NULL, params = params)
  se_new
}


# ------------------------------------------------------------------------------
# Identifiers and data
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

.as_id <- function(x) {
  ########################
  # CONVERTING IDS TO TEXT
  ########################
  # as.character(1e5) would give "1e+05"
  if (is.numeric(x)) x <- ifelse(is.na(x), NA_character_, format(x, scientific = FALSE, trim = TRUE))
  x <- trimws(as.character(x))
  x[!nzchar(x) | x == "NA"] <- NA_character_
  x
}

.id_table <- function(se_track) {
  #############################
  # READING PROTEIN ANNOTATIONS
  #############################
  ann <- S4Vectors::metadata(se_track)$protein_annotations
  if (is.null(ann)) {
    stop("metadata(se_track)$protein_annotations not found.", call. = FALSE)
  }
  ann <- as.data.frame(ann)
  entrez_cols <- intersect(c("EntrezID", "EntrezID.by_accession"), colnames(ann))
  if (!"Protein.IDs" %in% colnames(ann) || length(entrez_cols) == 0L) {
    stop("'protein_annotations' needs the columns Protein.IDs and EntrezID (or EntrezID.by_accession).",
         call. = FALSE)
  }
  
##########################
  # CHOOSING THE GENE SYMBOL
  ##########################
  symbol <- if ("Gene.Names" %in% colnames(ann)) .as_id(ann$Gene.Names) else rep(NA_character_, nrow(ann))
  if ("Gene.Names.by_accession" %in% colnames(ann)) {
    symbol <- ifelse(is.na(symbol), .as_id(ann$Gene.Names.by_accession), symbol)
  }

  ###############################
  # BUILDING PROTEIN-ENTREZ PAIRS
  ###############################
  # If a row has more than one Protein.IDs or EntrezIDs (";" separated), they are paired by position.
  split_ids <- function(x) strsplit(x, ";", fixed = TRUE)
  prot_list <- split_ids(.as_id(ann$Protein.IDs))
  sym_list <- split_ids(symbol)
  discarded <- 0L
  pairs <- do.call(rbind, lapply(entrez_cols, function(col) {
    kegg_list <- split_ids(.as_id(ann[[col]]))
    #If one of them has a single value it is paired with all of the other
    rows <- lapply(seq_along(prot_list), function(i) {
      p <- prot_list[[i]]; k <- kegg_list[[i]]; sy <- sym_list[[i]]
      n <- max(length(p), length(k))
      if (length(p) == 1L) p <- rep(p, n)
      if (length(k) == 1L) k <- rep(k, n)
      #If both have several and different lengths the row is discarded
      if (length(p) != length(k)) {
        if (!all(is.na(p)) && !all(is.na(k))) discarded <<- discarded + 1L
        return(NULL)
      }
      sy <- if (length(sy) == length(k)) sy else rep(sy[1L], length(k))
      list(protein = trimws(p), kegg_id = trimws(k), symbol = trimws(sy))
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    d <- data.frame(protein = unlist(lapply(rows, `[[`, "protein")),
                    kegg_id = unlist(lapply(rows, `[[`, "kegg_id")),
                    symbol = unlist(lapply(rows, `[[`, "symbol")), stringsAsFactors = FALSE)
    d[!is.na(d$protein) & nzchar(d$protein) & !is.na(d$kegg_id) & nzchar(d$kegg_id), , drop = FALSE]
  }))
  if (discarded > 0L) {
    warning(discarded, " rows of protein_annotations have several Protein.IDs and several ",
            "EntrezIDs of different length: they cannot be paired by position and were discarded.", call. = FALSE)
  }
  pairs$kegg_id <- .normalise_ids(pairs$kegg_id)
  pairs <- unique(pairs[!is.na(pairs$kegg_id) & !is.na(pairs$protein), , drop = FALSE])
  rownames(pairs) <- NULL
  pairs
}

.gene_table <- function(logFC, se_track) {
  ##########################
  # SPLITTING PROTEIN GROUPS
  ##########################
  parts <- strsplit(names(logFC), ";", fixed = TRUE)
  long <- data.frame(protein = trimws(unlist(parts)), logFC = rep(unname(as.numeric(logFC)), lengths(parts)),
                     stringsAsFactors = FALSE)
  long <- long[!is.na(long$protein) & nzchar(long$protein) & !is.na(long$logFC), , drop = FALSE]
  if (nrow(long) == 0L) {
    stop("'logFC' has no usable values: all its names are missing or empty, or all its values are NA.", call. = FALSE)
  }
  
  ################################
  # TRANSLATING PROTEINS TO ENTREZ
  ################################
  ids <- .id_table(se_track)
  mapped <- merge(long, ids, by = "protein")
  unmapped <- setdiff(long$protein, ids$protein)
  if (nrow(mapped) == 0L) {
    stop("None of the proteins of 'logFC' was found in metadata(se_track)$protein_annotations.", call. = FALSE)
  }
  
  ##########################
  # KEEPING ONE ROW PER GENE
  ##########################
  # If a gene appear few times, the highest logFC is plotted
  mapped <- mapped[order(-abs(mapped$logFC)), , drop = FALSE]
  gene_tbl <- data.frame(gene = mapped$kegg_id, logFC = mapped$logFC, symbol = mapped$symbol,
                         stringsAsFactors = FALSE)
  gene_tbl <- gene_tbl[!duplicated(gene_tbl$gene), , drop = FALSE]
  attr(gene_tbl, "unmapped") <- unmapped
  gene_tbl
}

.resolve_pathway <- function(tables, gene_tbl) {
  #######################################
  # SELECTING GENE NODES WITH COORDINATES
  #######################################
  all_nodes <- tables$nodes[tables$nodes$type == "gene", , drop = FALSE]
  genes <- unique(stats::na.omit(.normalise_ids(unlist(strsplit(as.character(all_nodes$gene_ids), ";", fixed = TRUE)))))
  nodes <- all_nodes[stats::complete.cases(all_nodes[, c("x", "y", "width", "height")]), , drop = FALSE]
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  edges <- tables$edges
  edges <- edges[edges$from %in% nodes$node_id & edges$to %in% nodes$node_id &
                   edges$from != edges$to, , drop = FALSE]
  
  ########################
  # MATCHING NODES TO DATA
  ########################
  # If a KEGG node can have more than one gene, the highest logFC gene is mantained
  ids_list <- lapply(strsplit(as.character(nodes$gene_ids), ";", fixed = TRUE),
                     function(v) unique(stats::na.omit(.normalise_ids(v))))
  node_long <- data.frame(node_id = rep(nodes$node_id, lengths(ids_list)),
                          gene = as.character(unlist(ids_list)), stringsAsFactors = FALSE)
  m <- merge(node_long, gene_tbl, by = "gene")
  m <- m[order(m$node_id, -abs(m$logFC)), , drop = FALSE]
  best <- m[!duplicated(m$node_id), c("node_id", "logFC", "symbol")]
  nodes <- merge(nodes, best, by = "node_id", all.x = TRUE, sort = FALSE)
  nodes$status <- ifelse(is.na(nodes$logFC), "not_in_data", "in_data")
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
  present <- nodes$node_id[nodes$status == "in_data"]
  fraction_direct <- if (nrow(edges) > 0L) {
    sum(edges$direct & edges$from %in% present & edges$to %in% present) / nrow(edges)
  } else {
    0
  }
  
  #########################################
  # REMOVING ISOLATED NODES NOT IN THE DATA
  #########################################
  connected <- nodes$node_id %in% c(edges$from, edges$to)
  nodes <- nodes[connected | nodes$status == "in_data", , drop = FALSE]
  
  list(nodes = nodes, edges = edges, fraction_direct = fraction_direct,
       n_genes = length(genes), n_in_data = length(intersect(genes, gene_tbl$gene)))
}


# ------------------------------------------------------------------------------
# Drawing
# ------------------------------------------------------------------------------

.fill_palette <- function(limit, palette = NULL) {
  #########################
  # BUILDING COLOUR PALETTE
  #########################
  colours <- if (is.null(palette)) c(.DOWN_COLOUR, .NEUTRAL_COLOUR, .UP_COLOUR) 
            else palette
  # Neutral colour in the middle
  if (length(colours) %% 2L == 0L) {
    half <- length(colours) / 2L
    colours <- c(colours[seq_len(half)], .NEUTRAL_COLOUR, colours[-seq_len(half)])
  }  
  values <- seq(0, 1, length.out = length(colours))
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
  list(width_in = width_in, height_in = min(max(width_in * yr / xr + 2.0, 4), 2 * .MAX_WIDTH_IN),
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

.plot_pathway <- function(term_name, term, res, pal, canvas, font) {
  ###############
  # STYLING NODES
  ###############
  nodes <- res$nodes
  coloured <- nodes$status == "in_data"
  nodes$fill_value <- ifelse(coloured, nodes$logFC, NA_real_)
  nodes$border_col <- ifelse(coloured, "#2C2C2A", "#8A8985")
  nodes$border_lty <- ifelse(coloured, "solid", "dashed")
  fill_hex <- pal$mapper(nodes$fill_value)
  rgb <- grDevices::col2rgb(ifelse(is.na(fill_hex), "#FFFFFF", fill_hex))
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  nodes$text_col <- ifelse(coloured & lum < 0.5, "#FFFFFF", ifelse(coloured, "#2C2C2A", "#6B6A66"))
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
  
  ###################
  # ADDING VISUAL KEY
  ###################
  p <- p + .key_layers(nodes, canvas, font, edge_col)
  
  ##################################
  # SETTING SCALES, LEGEND AND THEME
  ##################################
  subtitle <- sprintf("KEGG | %s | genes in data: %d/%d", term, res$n_in_data, res$n_genes)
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
    ggplot2::labs(title = term_name, subtitle = subtitle) +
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
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "size_in") <- c(canvas$width_in, canvas$height_in)
  p
}

.key_layers <- function(nodes, canvas, font, edge_col, bar_half = 7) {
  ########################################
  # MEASURING THE KEY (MAP UNITS PER INCH)
  ########################################
  xr <- diff(range(c(nodes$x - nodes$width / 2, nodes$x + nodes$width / 2))) + 30
  u <- xr / canvas$width_in
  x0 <- min(nodes$x - nodes$width / 2)
  y_edges <- min(nodes$y - nodes$height / 2) - 0.45 * u
  y_boxes <- y_edges - 0.40 * u
  len <- 0.50 * u
  gap <- 0.08 * u
  spacing <- 0.35 * u
  # FIX ME: ancho de letra medio estimado para colocar los textos de la leyenda
  text_width <- function(label) nchar(label) * .KEY_PT / 72 * 0.60 * u
  txt_mm <- .KEY_PT / ggplot2::.pt
  
  ######################
  # DRAWING EDGE SAMPLES
  ######################
  labels <- c("Activation", "Inhibition", "Direct", "Indirect")
  w <- len + gap + text_width(labels)
  x_start <- x0 + c(0, cumsum(w + spacing))[seq_along(labels)]
  seg <- data.frame(x0 = x_start, x1 = x_start + len, y = y_edges,
                    lty = c("solid", "solid", "solid", "dashed"), stringsAsFactors = FALSE)
  layers <- list(
    ggplot2::geom_segment(data = seg[1, ], ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y,
                                                        linetype = .data$lty),
                          colour = edge_col, linewidth = 0.35,
                          arrow = grid::arrow(length = grid::unit(1.8, "mm"), type = "closed")),
    ggplot2::geom_segment(data = seg[2, ], ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y,
                                                        linetype = .data$lty),
                          colour = edge_col, linewidth = 0.35),
    ggplot2::geom_segment(data = data.frame(x = seg$x1[2], y0 = y_edges - bar_half, y1 = y_edges + bar_half),
                          ggplot2::aes(x = .data$x, xend = .data$x, y = .data$y0, yend = .data$y1),
                          colour = edge_col, linewidth = 0.7, lineend = "butt"),
    ggplot2::geom_segment(data = seg[3:4, ], ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y,
                                                          linetype = .data$lty),
                          colour = edge_col, linewidth = 0.35))
  key_labels <- data.frame(x = x_start + len + gap, y = y_edges, label = labels, stringsAsFactors = FALSE)
  
  ####################
  # DRAWING BOX SAMPLE
  ####################
  # only if the pathway has proteins that are not in the data
  if (any(nodes$status == "not_in_data")) {
    bw <- stats::median(nodes$width)
    bh <- stats::median(nodes$height)
    q <- .rounded_rect(x0 + bw / 2, y_boxes, bw, bh, r = 0.35 * min(bw, bh))
    q$node_id <- "key_box"
    q$fill_value <- NA_real_
    q$border_col <- "#8A8985"
    q$border_lty <- "dashed"
    layers <- c(layers, list(
      ggplot2::geom_polygon(data = q,
                            ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id, fill = .data$fill_value,
                                         colour = .data$border_col, linetype = .data$border_lty),
                            linewidth = 0.5)))
    key_labels <- rbind(key_labels, data.frame(x = x0 + bw + gap, y = y_boxes, label = "Not in data",
                                               stringsAsFactors = FALSE))
  }
  
  ####################
  # WRITING KEY LABELS
  ####################
  c(layers, list(ggplot2::geom_text(data = key_labels, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                                    hjust = 0, size = txt_mm, colour = "#2C2C2A", family = font)))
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

.set_font <- function() {
  ###########################
  # CHECKING FONT PACKAGES
  ###########################
  if (!requireNamespace("sysfonts", quietly = TRUE) || !requireNamespace("showtext", quietly = TRUE)) {
    warning("Packages 'sysfonts' and 'showtext' are needed to use the font '", .FONT_FAMILY, "'; ",
            "using the default font instead.", call. = FALSE)
    return("sans")
  }
  
  ###########################################
  # REGISTERING THE MONTSERRAT FONT
  ###########################################
  if (!.FONT_FAMILY %in% sysfonts::font_families()) {
    # FIX ME: fuera del paquete (source()) indica la carpeta donde estan los .ttf de Montserrat
    # (vale la carpeta descomprimida, o el .zip tal cual; se buscan tambien en las subcarpetas, p. ej. "static"):
    # options(pathways_graphs.font_dir = "ruta/completa/a/Montserrat.zip")
    font_dir <- getOption("pathways_graphs.font_dir")
    pkg <- utils::packageName()
    if (is.null(font_dir) && !is.null(pkg)) font_dir <- system.file("fonts", package = pkg)
    if (is.null(font_dir)) font_dir <- ""
    # a .zip is extracted to a temporary folder (the fonts are found in its subfolders)
    if (grepl("\\.zip$", font_dir, ignore.case = TRUE) && file.exists(font_dir)) {
      zip_dir <- file.path(tempdir(), "pathways_graphs_font")
      utils::unzip(font_dir, exdir = zip_dir)
      font_dir <- zip_dir
    }
    find_font <- function(file) {
      found <- list.files(font_dir, pattern = paste0("^", file, "$"), recursive = TRUE, full.names = TRUE)
      if (length(found) > 0L) found[1] else NA_character_
    }
    regular <- if (nzchar(font_dir) && dir.exists(font_dir)) find_font("Montserrat-Regular\\.ttf") else NA_character_
    bold <- if (nzchar(font_dir) && dir.exists(font_dir)) find_font("Montserrat-Bold\\.ttf") else NA_character_
    if (!is.na(regular) && !is.na(bold)) {
      sysfonts::font_add(.FONT_FAMILY, regular = regular, bold = bold)
    } else {
      warning("The font '", .FONT_FAMILY, "' was not found: Montserrat-Regular.ttf and Montserrat-Bold.ttf ",
              "(the static files, not the VariableFont ones) must be in '", font_dir, "' or in one of its ",
              "subfolders. Set options(pathways_graphs.font_dir = \"full/path/to/Montserrat\"). ",
              "Using the default font instead.", call. = FALSE)
      return("sans")
    }
  }
  showtext::showtext_auto()
  structure(.FONT_FAMILY, showtext = TRUE)
}