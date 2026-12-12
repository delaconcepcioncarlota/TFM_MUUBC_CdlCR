# kegg_pathways.R
# Draws enriched KEGG pathways as networks coloured by logFC.
#
#   plot_all_enrichment() --> pathways_graphs() --> kegg_pathway_db()
#
#   kegg_pathway_db(): downloads the boxes and interactions of KEGG pathways (KGML, with
#                      ggkegg) or KEGG modules (KEGG API) and, if wanted, stores them in
#                      metadata(se_track)$plots.
#   pathways_graphs(): chooses the most significant pathways of an enrichment result,
#                      gets their tables (stored in se_track or downloaded) and draws them.
#   pathway_interactive(): interactive version (ggiraph) of a plot of pathways_graphs(), with the
#                      gene name, the protein and the exact logFC of every box. It does not need se_track.
#
# Needs: ggkegg, tidygraph, ggplot2, scales, rlang, S4Vectors, sysfonts and showtext
# (font), progress and crayon (progress bar), and add_plots()/add_steps() (add_SE.R)
# only to store the tables in se_track.


#' Download KEGG pathways and modules (boxes and interactions)
#'
#' Reads the KGML of every pathway with \code{ggkegg::pathway()}. KEGG asks for at
#' most 3 calls per second, so the downloads are spaced out (ggkegg makes one call per
#' pathway). A progress bar is shown when there is more than one pathway.
#'
#' KEGG modules (IDs like "M00002" or "hsa_M00002") have no KGML map. Their definition is read
#' from the KEGG API and the boxes are laid out from top to bottom in the order of the steps:
#' alternatives side by side, the subunits of a complex together inside a frame. Every box is a
#' KO (K number) linked to the genes of \code{organism}; the KO without genes in that organism
#' are left out. A module needs one call for its definition and, the first time in a session,
#' one call for the KO-gene links of the organism.
#'
#' @param pathway Character vector of KEGG pathway IDs, e.g. "hsa04110", or module IDs, e.g. "M00002".
#' @param se Optional \code{SummarizedExperiment} (\code{se_track}). If given, the tables
#'   of every pathway are stored in \code{metadata(se)$plots} (entry
#'   \code{pathway_interaction_plot_<pathway>}) with \code{add_plots()}, the step
#'   \code{pathway_interaction_plot} is recorded with \code{add_steps()} and the updated
#'   \code{se} is returned.
#' @param use_cache,directory Passed to \code{ggkegg::pathway()}: use its cache, or read
#'   KGML files already downloaded into \code{directory} (no KEGG calls then). \code{directory}
#'   does not apply to modules; \code{use_cache} keeps the KO-gene links in memory during the session.
#' @param organism KEGG code of the organism whose genes are linked to the KO of a module
#'   (\code{"hsa"} by default). Ignored for IDs with an organism prefix (\code{"hsa_M00002"}).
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
                            organism = "hsa",
                            overwrite = TRUE,
                            verbose = TRUE) {
  
  ###############
  # CHECKING ARGS
  ###############
  if (!is.character(pathway) || length(pathway) == 0L || anyNA(pathway)) {
    stop("'pathway' must be a non-empty character vector of KEGG pathway or module IDs.", call. = FALSE)
  }
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) || !nzchar(organism)) {
    stop("'organism' must be a single KEGG organism code, e.g. \"hsa\".", call. = FALSE)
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
    out <- if (.is_module(term)) .download_module(term, organism, use_cache) else .download_pathway(term, use_cache, directory)
    bar(term)
    out
  })
  names(tables) <- pathway
  if (is.null(se)) return(tables)
  
  ##############################
  # STORING PATHWAYS IN SE_TRACK
  ##############################
  .store_tables(se, tables, list(pathway = pathway, source = "KEGG", id_type = "kegg_id",
                                 use_cache = use_cache, directory = directory, organism = organism), verbose)
}


#' Draw the most significant KEGG pathways and modules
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
#' KEGG modules (IDs like "M00002", also the result of \code{clusterProfiler::enrichMKEGG()})
#' are drawn from top to bottom in the order of the steps of their definition: the boxes of a
#' step are alternatives (isoenzymes) placed side by side, the subunits of a complex go together
#' inside a frame (a * marks an optional subunit) and every step is joined to the next one with
#' an arrow. The box of a KO is coloured with the gene in \code{logFC} that has the largest
#' absolute logFC, and shows its gene name; the KO without genes in the data show the K number.
#' A module is drawn if at least one of its genes is in \code{logFC} (\code{min_direct} does not apply).
#' The KO without genes in \code{organism} are not drawn. See \code{\link{kegg_pathway_db}}.
#'
#' If the labels would need a font smaller than 6 pt to fit on screen, the plot is still
#' returned but it is meant to be seen in the saved file, not in R: with \code{output_dir}
#' it is saved with legible labels; without it, it is neither printed nor saved. A warning
#' says so.
#'
#' It does not need \code{se_track}: with \code{protein_annotations} (a data frame) it works alone. If
#' \code{se_track} is given, the tables of a pathway are read from \code{metadata(se_track)$plots} when they were
#' stored with \code{kegg_pathway_db(..., se = se_track)}; otherwise they are downloaded
#' (stored only if \code{store = TRUE} and \code{se_track} is given). The genes of every box are
#' translated to proteins with \code{protein_annotations} or, if it is \code{NULL}, with
#' \code{metadata(se_track)$protein_annotations} (columns
#' \code{Protein.IDs}, \code{Gene.Names}, \code{EntrezID} and, optionally,
#' \code{Gene.Names.by_accession} and \code{EntrezID.by_accession}).
#'
#' Text uses the Montserrat font (static files \code{Montserrat-Regular.ttf} and
#' \code{Montserrat-Bold.ttf}, bundled in \code{inst/fonts} or found in
#' \code{options(pathways_graphs.font_dir)}, a folder or a .zip; needs \pkg{sysfonts} and \pkg{showtext}).
#'
#' @param pathway An \code{enrichResult} or \code{gseaResult} from KEGG (or a data frame
#'   with the columns \code{ID} and \code{p.adjust}, and optionally \code{Description}), or
#'   a character vector of pathway or module IDs. With a result, the \code{n_terms} most
#'   significant pathways or modules are drawn; with IDs, all of them.
#' @param logFC Named numeric vector with the logFC of the differentially abundant
#'   proteins. The names are UniProt accessions (\code{Protein.IDs}); entries separated by
#'   ";" share the logFC.
#' @param se_track Optional \code{SummarizedExperiment} (\code{NULL} by default). If given, it provides
#'   \code{metadata(se_track)$protein_annotations} (when \code{protein_annotations} is \code{NULL}) and the tables
#'   of the pathways already stored, and it is where the new ones and the record of the run are stored.
#' @param protein_annotations Optional data frame with the columns \code{Protein.IDs} and \code{EntrezID} (and,
#'   optionally, \code{Gene.Names}) used to translate the proteins of \code{logFC} to genes. It is needed if
#'   \code{se_track} is not given. If both are given, this one is used.
#' @param n_terms Number of pathways to draw when \code{pathway} is a result (5 by default).
#' @param palette \code{NULL} (default: blue for negative and red for positive logFC, very light
#'   grey for 0) or a vector of at least two colours. The first colour is for the lowest logFC and
#'   the last for the highest, evenly spaced between \code{-max|logFC|} and \code{max|logFC|}.
#'   logFC = 0 is always very light grey: with an even number of colours (e.g. two) it is
#'   inserted in the middle; with an odd number the middle colour is used as given.
#' @param organism KEGG code of the organism whose genes are linked to the KO of the modules
#'   (\code{"hsa"} by default).
#' @param comparison Optional name of the comparison (e.g. \code{"C.48H.50MTA-48H.0MTA"}). It names
#'   the record of the run in \code{se_track}: \code{pathway_interaction_run_<comparison>}
#'   (\code{pathway_interaction_run} if \code{NULL}).
#' @param store If \code{TRUE} (default) and \code{se_track} is given, what is obtained is saved in \code{se_track} with
#'   \code{add_plots()} and \code{add_steps()} (add_SE.R) and the updated object is returned in
#'   \code{attr(<result>, "se_track")}: the tables of the pathways that had to be downloaded
#'   (\code{plots$pathway_interaction_plot_<pathway>}, so they are not downloaded again) and a
#'   record of the run (\code{plots$pathway_interaction_run_<comparison>}, with the pathways drawn,
#'   the outcome of every pathway tried, the files and the colour limits; its parameters are in
#'   \code{steps}). An entry with the same name is overwritten.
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
#'   tried, with the number of genes of the pathway and how many are in \code{logFC}), \code{fill_limits}
#'   and, if \code{store = TRUE}, \code{se_track} (the updated \code{se_track}: do
#'   \code{se_track <- attr(result, "se_track")} to keep it). The size of each plot (inches) is in
#'   \code{attr(plot, "size_in")}.
#'
#' @importFrom rlang .data
#' @export
pathways_graphs <- function(pathway,
                            logFC,
                            se_track = NULL,
                            n_terms = 5,
                            palette = NULL,
                            min_direct = 0.10,
                            only_drawable = TRUE,
                            output_dir = NULL,
                            file_format = c("svg", "png", "pdf"),
                            organism = "hsa",
                            comparison = NULL,
                            store = TRUE,
                            use_cache = TRUE,
                            verbose = TRUE,
                            protein_annotations = NULL) {
  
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
  # se_track is optional. Without it the proteins are translated with 'protein_annotations' and nothing is stored
  if (!is.null(se_track) && !inherits(se_track, "SummarizedExperiment")) {
    stop("'se_track' must be NULL or a SummarizedExperiment.", call. = FALSE)
  }
  if (!is.null(protein_annotations) && !is.data.frame(protein_annotations)) {
    stop("'protein_annotations' must be NULL or a data frame with the columns Protein.IDs and EntrezID.", call. = FALSE)
  }
  if (is.null(protein_annotations) && is.null(se_track)) {
    stop("Give 'protein_annotations' (data frame with Protein.IDs and EntrezID) or 'se_track' with metadata(se_track)$protein_annotations.",
         call. = FALSE)
  }
  if (!is.numeric(n_terms) || length(n_terms) != 1L || is.na(n_terms) || n_terms < 1) {
    stop("'n_terms' must be a number greater than 0.", call. = FALSE)
  }
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) || !nzchar(organism)) {
    stop("'organism' must be a single KEGG organism code, e.g. \"hsa\".", call. = FALSE)
  }
  if (!is.null(comparison) && (!is.character(comparison) || length(comparison) != 1L || is.na(comparison) ||
                               !nzchar(comparison))) {
    stop("'comparison' must be NULL or a single non-empty string.", call. = FALSE)
  }
  # Nothing can be stored without se_track
  store <- isTRUE(store) && !is.null(se_track)
  if (store && !(exists("add_plots", mode = "function") && exists("add_steps", mode = "function"))) {
    warning("Functions 'add_plots' and 'add_steps' (add_SE.R) were not found: the results will NOT be ",
            "stored in se_track.", call. = FALSE)
    store <- FALSE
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
  if (!is.null(output_dir) && file_format == "svg" && !requireNamespace("svglite", quietly = TRUE)) {
    warning("Package 'svglite' is needed to save SVG files and it is not installed: the figures will NOT be saved.",
            call. = FALSE)
    output_dir <- NULL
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
    res_df <- res_df[grepl("^[a-z]{3,4}[0-9]{5}$", res_df$ID) | .is_module(res_df$ID), , drop = FALSE]
    if (nrow(res_df) == 0L) stop("The enrichment result has no KEGG terms (IDs like 'hsa04110' or 'M00002').", call. = FALSE)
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
  gene_tbl <- .gene_table(logFC, se_track, protein_annotations)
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
  fetched <- list()
  for (term in candidates) {
    if (length(resolved) >= wanted) break
    was_stored <- !is.null(.stored_tables(se_track, term))
    tables <- .get_tables(term, se_track, use_cache, organism)
    if (!was_stored && !is.null(tables)) fetched[[term]] <- tables
    if (is.null(tables)) {
      note(term, NA_real_, "not available")
      next
    }
    r <- .resolve_pathway(tables, gene_tbl)
    module <- !is.null(r) && identical(r$kind, "module")
    if (is.null(r)) {
      note(term, NA_real_, "no box coordinates")
    } else if (module && r$n_in_data == 0L) {
      note(term, NA_real_, "no genes in data", r$n_genes, r$n_in_data)
    } else if (!module && (r$fraction_direct < min_direct || nrow(r$nodes) == 0L)) {
      note(term, r$fraction_direct, "below min_direct", r$n_genes, r$n_in_data)
    } else {
      resolved[[term]] <- r
      note(term, if (module) NA_real_ else r$fraction_direct, "drawn", r$n_genes, r$n_in_data)
    }
  }
  
  ####################################
  # STORING THE NEW TABLES IN SE_TRACK
  ####################################
  se_out <- NULL
  if (store) {
    se_out <- if (length(fetched) > 0L) {
      .store_tables(se_track, fetched, list(source = "KEGG", id_type = "kegg_id", use_cache = use_cache,
                                            organism = organism), verbose)
    } else {
      se_track
    }
  }
  
  ##################################
  # WARNING ABOUT PATHWAYS NOT DRAWN
  ##################################
  skipped <- stats[stats$result != "drawn", , drop = FALSE]
  if (nrow(skipped) > 0L) {
    warning("Pathway(s) not drawn: ",
            paste0(skipped$pathway, " (", skipped$result,
                   ifelse(is.na(skipped$fraction_direct), ifelse(is.na(skipped$genes), "",
                                                                 sprintf(": %d of %d genes of the module are in the data", skipped$genes_in_data, skipped$genes)),
                          sprintf(": %.1f%% of the interactions are direct between proteins in the data; %d of %d genes of the pathway are in the data",
                                  100 * skipped$fraction_direct, skipped$genes_in_data, skipped$genes)), ")", collapse = ", "),
            if (from_result && only_drawable && length(resolved) > 0L) "; replaced by the next most significant ones" else "",
            ".", call. = FALSE)
  }
  if (length(resolved) == 0L) {
    warning("Nothing to draw.", call. = FALSE)
    out <- list()
    attr(out, "pathway_stats") <- stats
    if (!is.null(se_out)) attr(out, "se_track") <- se_out
    return(out)
  }
  if (from_result && length(resolved) < n_terms) {
    warning("Only ", length(resolved), " of ", n_terms, " pathways or modules could be drawn.", call. = FALSE)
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
    term_name <- if (!is.null(term_names) && !is.na(term_names[term])) {
      term_names[[term]]
    } else if (!is.null(resolved[[term]]$name) && !is.na(resolved[[term]]$name)) {
      resolved[[term]]$name
    } else {
      term
    }
    canvas <- .canvas(resolved[[term]]$nodes, resolved[[term]]$kind)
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
              ". They will NOT be printed on screen and will NOT be saved, because nothing is being saved ",
              "(no usable 'output_dir'): they are only returned in the list and would look illegible in R. ",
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
  
  ###############################
  # RECORDING THE RUN IN SE_TRACK
  ###############################
  if (store) {
    run <- .run_name(comparison)
    drawn <- names(plots)
    files <- stats$file[match(drawn, stats$pathway)]
    names(files) <- drawn
    se_out <- .store_run(
      se_out, run,
      result = list(pathways = drawn, stats = stats, files = files, fill_limits = c(-limit, limit)),
      params = list(comparison = comparison, pathway = drawn, n_terms = n_terms, organism = organism,
                    palette = palette, min_direct = min_direct, only_drawable = only_drawable,
                    output_dir = output_dir, file_format = file_format, n_proteins = length(logFC)),
      verbose = verbose)
    attr(plots, "se_track") <- se_out
    if (verbose) message("Results stored in se_track (plots$", run, "): keep it with se_track <- attr(<result>, \"se_track\").")
  }
  plots
}


#' Interactive version of a KEGG pathway or module
#'
#' Turns a plot returned by \code{\link{pathways_graphs}} into an interactive widget (\pkg{ggiraph}): when the
#' mouse is over a box, the gene name, the protein (\code{Protein.IDs} of the data) and the exact logFC are shown.
#' The boxes that are not in the data only show their name. It does not need \code{se_track}: all it needs is
#' stored in the plot.
#'
#' @param p a plot of the list returned by \code{pathways_graphs()}.
#' @param width_svg,height_svg size of the drawing in inches. By default, the size of the plot
#'   (\code{attr(p, "size_in")}). The widget is rescaled to the width of the page.
#'
#' @return A \code{girafe} htmlwidget, or \code{NULL} (with a warning) if \pkg{ggiraph} is not installed or the plot
#'   has no interactive data.
#'
#' @examples
#' \dontrun{
#' plots <- pathways_graphs("hsa04110", logFC, protein_annotations = annotations)
#' pathway_interactive(plots[[1]])
#' }
#'
#' @export
pathway_interactive <- function(p, width_svg = NULL, height_svg = NULL) {
  
  ###############
  # CHECKING ARGS
  ###############
  if (!requireNamespace("ggiraph", quietly = TRUE)) {
    warning("Package 'ggiraph' is needed for the interactive pathway and it is not installed: ",
            "install it with install.packages(\"ggiraph\")", call. = FALSE)
    return(NULL)
  }
  data <- attr(p, "interactive_data")
  if (!inherits(p, "ggplot") || is.null(data)) {
    warning("'p' must be a plot returned by pathways_graphs() (it has no data for the interactive version).",
            call. = FALSE)
    return(NULL)
  }
  size <- attr(p, "size_in")
  if (is.null(width_svg)) width_svg <- if (is.null(size)) 9 else size[1]
  if (is.null(height_svg)) height_svg <- if (is.null(size)) 7 else size[2]
  
  ###################
  # BUILDING TOOLTIPS
  ###################
  esc  <- function(x) htmltools::htmlEscape(as.character(x))
  # The exact logFC (up to 15 digits), without scientific notation and without padding zeros
  exact <- function(x) vapply(x, function(v) format(v, digits = 15, scientific = FALSE, trim = TRUE), character(1))
  info <- data$info
  tip  <- ifelse(info$in_data,
                 paste0("<b>Gene:</b> ", esc(info$gene),
                        "<br/><b>Protein:</b> ", esc(ifelse(is.na(info$protein), "-", info$protein)),
                        "<br/><b>logFC:</b> ", esc(exact(info$logFC))),
                 paste0("<b>", esc(info$gene), "</b><br/>Not in the data"))
  polys <- data$polys
  polys$tooltip <- tip[match(polys$node_id, info$node_id)]
  polys$data_id <- as.character(polys$node_id)
  
  ######################################
  # TRANSPARENT INTERACTIVE LAYER ON TOP
  ######################################
  # The boxes of the plot are not changed: a layer of almost transparent polygons with the same shape catches the mouse
  q <- p + ggiraph::geom_polygon_interactive(
    data = polys,
    ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id, tooltip = .data$tooltip, data_id = .data$data_id),
    fill = "white", alpha = 0.01, colour = NA, inherit.aes = FALSE)
  
  ##################
  # BUILDING WIDGET
  ##################
  # showtext (used by the static plots) is stopped while the widget is drawn: ggiraph uses the fonts of systemfonts
  if (requireNamespace("showtext", quietly = TRUE)) {
    showtext::showtext_auto(FALSE)
    on.exit(showtext::showtext_auto(TRUE), add = TRUE)
  }
  ggiraph::girafe(
    ggobj = q, width_svg = width_svg, height_svg = height_svg,
    options = list(
      ggiraph::opts_tooltip(css = paste0("background:#FFFFFF;color:#2C2C2A;border:1px solid #12908E;border-radius:4px;",
                                         "padding:6px 8px;font-size:12px;"), use_fill = FALSE),
      ggiraph::opts_hover(css = "fill:rgba(18,144,142,0.25);stroke:#12908E;stroke-width:2px;"),
      ggiraph::opts_sizing(rescale = TRUE, width = 1)))
}


# ------------------------------------------------------------------------------
# Constants
# ------------------------------------------------------------------------------

# Name of the step recorded in metadata(se)$steps; each pathway is saved in
# metadata(se)$plots under <step>_<pathway>
.PLOT_STEP <- "pathway_interaction_plot"

# Prefix of the record of every run of pathways_graphs() in metadata(se)$plots and $steps
.RUN_PREFIX <- "pathway_interaction_run"

# Display settings
.FONT_PT <- 8            # label size when it fits
.MIN_FONT_PT <- 6        # below this the figure is not printed on screen
.KEY_PT <- 11            # size of the text of the visual key
.SCREEN_WIDTH_IN <- 9    # canvas width used for printing
.MAX_WIDTH_IN <- 30      # largest canvas when exporting
.UP_COLOUR <- "#B2182B"
.DOWN_COLOUR <- "#2166AC"
.NEUTRAL_COLOUR <- "#F7F7F7"   # colour of logFC = 0 (very light grey)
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
  # KEGG: "limit your API calls up to 3 times per second, otherwise your access will be blocked"
  # ggkegg::pathway() calls rest.kegg.jp once per pathway
  gap <- 1 / max_per_second + 0.05 # 0.05 to avoid saturate the kegg api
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
  if (total > 1L) {
    if (requireNamespace("progress", quietly = TRUE) && requireNamespace("crayon", quietly = TRUE)) {
      pb <- progress::progress_bar$new(
        format = paste0(crayon::cyan("KEGG pathways"), " [:bar] ", crayon::bold(":current/:total"), " ",
                        crayon::silver(":pathway")),
        total = total, width = 70, clear = FALSE)
      return(function(term) pb$tick(tokens = list(pathway = term)))
    }
    warning("Packages 'progress' and 'crayon' are needed for the progress bar and are not installed: ",
            "the progress is shown as messages instead.", call. = FALSE)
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
  # metabolic maps can have edges without subtype columns
  edges <- as.data.frame(tidygraph::as_tibble(graph, active = "edges"))
  edges_out <- data.frame(
    from = as.integer(col(edges, "from")),
    to = as.integer(col(edges, "to")),
    subtype_name = as.character(col(edges, "subtype_name")),
    subtype_value = as.character(col(edges, "subtype_value")),
    type = as.character(col(edges, "type")),
    stringsAsFactors = FALSE
  )

  ###################################
  # EXTRACTING THE COMPLEXES (GROUPS)
  ###################################
  # FIX ME: put this in the memory. In the KGML a protein complex is an entry of type "group" whose components are other entries.
  # ggkegg joins every group to its components with edges of type "in_group" (the direction is not documented, so
  # the group is the end of the edge whose node has type "group"). The table 'groups' keeps these pairs and the edges
  # in_group are removed from the interactions. Relations that point to a group (e.g. collagen -> integrin alpha1/beta1)
  # are kept: .resolve_pathway() draws them towards the frame of the complex
  in_group <- edges_out$type %in% "in_group"
  from_is_group <- nodes_out$type[match(edges_out$from, nodes_out$node_id)] %in% "group"
  groups <- data.frame(group = ifelse(from_is_group, edges_out$from, edges_out$to)[in_group],
                       member = ifelse(from_is_group, edges_out$to, edges_out$from)[in_group],
                       stringsAsFactors = FALSE)
  groups <- unique(groups[!is.na(groups$group) & !is.na(groups$member), , drop = FALSE])
  rownames(groups) <- NULL
  edges_out <- edges_out[!in_group, , drop = FALSE]
  rownames(edges_out) <- NULL

  list(nodes = nodes_out, edges = edges_out, groups = groups)
}

.stored_tables <- function(se, term) {
  #######################
  # READING STORED TABLES
  #######################
  if (is.null(se)) return(NULL)
  entry <- S4Vectors::metadata(se)$plots[[paste0(.PLOT_STEP, "_", term)]]
  if (is.null(entry) || is.null(entry$result$nodes)) return(NULL)
  # Tables stored by an older version have no 'groups' (complexes): they are treated as not stored, so they are
  # downloaded again. The tables of the modules never have groups
  if (is.null(entry$result$groups) && !identical(entry$result$kind, "module")) return(NULL)
  list(nodes = entry$result$nodes, edges = entry$result$edges, groups = entry$result$groups,
       name = entry$result$name, kind = entry$result$kind)
}

.get_tables <- function(term, se_track, use_cache, organism = "hsa") {
  #################################
  # GETTING THE TABLES OF A PATHWAY
  #################################
  tables <- .stored_tables(se_track, term)
  if (!is.null(tables)) return(tables)
  tryCatch(if (.is_module(term)) .download_module(term, organism, use_cache) else .download_pathway(term, use_cache, NULL),
           error = function(e) {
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


.run_name <- function(comparison = NULL) {
  #######################
  # NAMING THE RUN RECORD
  #######################
  if (is.null(comparison)) .RUN_PREFIX else paste0(.RUN_PREFIX, "_", comparison)
}

.store_run <- function(se, name, result, params, verbose = TRUE) {
  #################################################
  # SAVING THE RECORD OF A RUN (ENTRY AND ITS STEP)
  #################################################
  # one entry in metadata(se)$plots and one step with the same name; add_plots() records the step
  md <- S4Vectors::metadata(se)
  if (name %in% names(md$plots)) {
    if (verbose) message("The record '", name, "' is already stored in se_track: overwritten.")
    md$plots[[name]] <- NULL
  }
  md$steps[[name]] <- NULL
  S4Vectors::metadata(se) <- md
  add_plots(se = se, new_plot = list(result = result, source = "KEGG"), plot = name,
            from = NULL, params = params, record_step = TRUE)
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

.id_table <- function(se_track = NULL, protein_annotations = NULL) {
  #############################
  # READING PROTEIN ANNOTATIONS
  #############################
  ann <- protein_annotations
  if (is.null(ann) && !is.null(se_track)) ann <- S4Vectors::metadata(se_track)$protein_annotations
  if (is.null(ann)) {
    stop("'protein_annotations' not given and metadata(se_track)$protein_annotations not found.", call. = FALSE)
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
  split_ids <- function(x) strsplit(x, ";", fixed = TRUE)
  prot_list <- split_ids(.as_id(ann$Protein.IDs))
  sym_list <- split_ids(symbol)
  discarded <- 0L
  pairs <- do.call(rbind, lapply(entrez_cols, function(col) {
    kegg_list <- split_ids(.as_id(ann[[col]]))
    rows <- lapply(seq_along(prot_list), function(i) {
      p <- prot_list[[i]]; k <- kegg_list[[i]]; sy <- sym_list[[i]]
      n <- max(length(p), length(k))
      if (length(p) == 1L) p <- rep(p, n)
      if (length(k) == 1L) k <- rep(k, n)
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

.gene_table <- function(logFC, se_track = NULL, protein_annotations = NULL) {
  ##########################
  # SPLITTING PROTEIN GROUPS
  ##########################
  parts <- strsplit(names(logFC), ";", fixed = TRUE)
  # FIX ME: 'group' keeps the name of logFC the accession comes from (the Protein.IDs of the data, e.g. "P1;P2"): it is the
  # protein shown in the interactive maps (pathway_interactive())
  long <- data.frame(protein = trimws(unlist(parts)), group = rep(as.character(names(logFC)), lengths(parts)),
                     logFC = rep(unname(as.numeric(logFC)), lengths(parts)),
                     stringsAsFactors = FALSE)
  long <- long[!is.na(long$protein) & nzchar(long$protein) & !is.na(long$logFC), , drop = FALSE]
  if (nrow(long) == 0L) {
    stop("'logFC' has no usable values: all its names are missing or empty, or all its values are NA.", call. = FALSE)
  }
  
  ################################
  # TRANSLATING PROTEINS TO ENTREZ
  ################################
  ids <- .id_table(se_track, protein_annotations)
  mapped <- merge(long, ids, by = "protein")
  unmapped <- setdiff(long$protein, ids$protein)
  if (nrow(mapped) == 0L) {
    stop("None of the proteins of 'logFC' was found in the protein annotations ('protein_annotations' or metadata(se_track)$protein_annotations).", call. = FALSE)
  }
  
  ##########################
  # KEEPING ONE ROW PER GENE
  ##########################
  mapped <- mapped[order(-abs(mapped$logFC)), , drop = FALSE]
  gene_tbl <- data.frame(gene = mapped$kegg_id, logFC = mapped$logFC, symbol = mapped$symbol,
                         protein = mapped$group, stringsAsFactors = FALSE)
  gene_tbl <- gene_tbl[!duplicated(gene_tbl$gene), , drop = FALSE]
  attr(gene_tbl, "unmapped") <- unmapped
  gene_tbl
}

.resolve_pathway <- function(tables, gene_tbl, max_per_row = 3L) {
  is_module <- identical(tables$kind, "module")
  
  #######################################
  # SELECTING GENE NODES WITH COORDINATES
  #######################################
  all_nodes <- tables$nodes[tables$nodes$type == "gene", , drop = FALSE]
  genes <- unique(stats::na.omit(.normalise_ids(unlist(strsplit(as.character(all_nodes$gene_ids), ";", fixed = TRUE)))))
  nodes <- all_nodes[stats::complete.cases(all_nodes[, c("x", "y", "width", "height")]), , drop = FALSE]
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  
  ####################################################
  # SELECTING THE INTERACTIONS (GENES AND COMPLEXES)
  ####################################################
  # A relation can end in a complex (group of the KGML): it is kept if the complex has components drawn
  groups <- tables$groups
  if (is.null(groups) || is_module) groups <- data.frame(group = integer(0), member = integer(0))
  groups <- groups[groups$member %in% nodes$node_id, , drop = FALSE]
  edges <- tables$edges
  valid <- c(nodes$node_id, unique(groups$group))
  edges <- edges[edges$from %in% valid & edges$to %in% valid & edges$from != edges$to, , drop = FALSE]
  
  ########################
  # MATCHING NODES TO DATA
  ########################
  ids_list <- lapply(strsplit(as.character(nodes$gene_ids), ";", fixed = TRUE),
                     function(v) unique(stats::na.omit(.normalise_ids(v))))
  node_long <- data.frame(node_id = rep(nodes$node_id, lengths(ids_list)),
                          gene = as.character(unlist(ids_list)), stringsAsFactors = FALSE)
  m <- merge(node_long, gene_tbl, by = "gene")
  m <- m[order(m$node_id, -abs(m$logFC)), , drop = FALSE]
  
  frames <- data.frame(node_id = integer(0), x = numeric(0), y = numeric(0), width = numeric(0),
                       height = numeric(0), draw = logical(0))
  kids <- list()       # boxes of every frame (names = id of the frame)
  redirect <- integer(0)
  
  if (is_module) {
    # modules: one box per KO, coloured with the gene of largest |logFC|
    best <- m[!duplicated(m$node_id), c("node_id", "logFC", "symbol", "protein")]
    nodes <- merge(nodes, best, by = "node_id", all.x = TRUE, sort = FALSE)
    nodes$orig_id <- nodes$node_id
  } else {
    ##################################################
    # ONE BOX PER GENE OF THE NODE THAT IS IN THE DATA
    ##################################################
    # FIX ME put this in memory: a KEGG node can be a family of genes (e.g. "Collagen"). All the genes of the node that are in the data
    # are drawn, one box each, touching each other (max_per_row per row) and centred on the original node. A node
    # without genes in the data stays as one dashed box. The relations of the node end in the block of boxes
    nodes$orig_id <- nodes$node_id
    nodes$logFC   <- NA_real_
    nodes$symbol  <- NA_character_
    nodes$protein <- NA_character_
    next_id <- max(c(tables$nodes$node_id, 0L)) + 1L
    rows <- vector("list", nrow(nodes))
    for (k in seq_len(nrow(nodes))) {
      nd <- nodes[k, , drop = FALSE]
      mk <- m[m$node_id == nd$node_id, , drop = FALSE]
      mk <- mk[!duplicated(mk$gene), , drop = FALSE]
      n  <- nrow(mk)
      if (n <= 1L) {
        if (n == 1L) {
          nd$logFC   <- mk$logFC
          nd$symbol  <- mk$symbol
          nd$protein <- mk$protein
        }
        rows[[k]] <- nd
        next
      }
      mk$symbol <- ifelse(is.na(mk$symbol) | !nzchar(mk$symbol), mk$gene, mk$symbol)
      n_col <- min(n, max_per_row)
      n_row <- ceiling(n / n_col)
      i     <- seq_len(n) - 1L
      box   <- nd[rep(1L, n), , drop = FALSE]
      box$node_id <- next_id + i
      box$x       <- nd$x - n_col * nd$width / 2 + (i %% n_col + 0.5) * nd$width
      box$y       <- nd$y + n_row * nd$height / 2 - (i %/% n_col + 0.5) * nd$height
      box$logFC   <- mk$logFC
      box$symbol  <- mk$symbol
      box$protein <- mk$protein
      next_id     <- next_id + n
      rows[[k]]   <- box
      frames <- rbind(frames, data.frame(node_id = nd$node_id, x = nd$x, y = nd$y,
                                         width = n_col * nd$width, height = n_row * nd$height, draw = FALSE))
      kids[[as.character(nd$node_id)]] <- box$node_id
    }
    nodes <- do.call(rbind, rows)
    
    ###################################
    # FRAMES AROUND THE COMPLEXES
    ###################################
    for (g in unique(groups$group)) {
      b <- nodes[nodes$orig_id %in% groups$member[groups$group == g], , drop = FALSE]
      if (nrow(b) == 0L) next
      if (nrow(b) == 1L) {
        # a complex with a single box: its relations go to that box
        redirect[as.character(g)] <- b$node_id[1L]
        next
      }
      x0 <- min(b$x - b$width / 2) - .FRAME_PAD
      x1 <- max(b$x + b$width / 2) + .FRAME_PAD
      y0 <- min(b$y - b$height / 2) - .FRAME_PAD
      y1 <- max(b$y + b$height / 2) + .FRAME_PAD
      frames <- rbind(frames, data.frame(node_id = g, x = (x0 + x1) / 2, y = (y0 + y1) / 2,
                                         width = x1 - x0, height = y1 - y0, draw = TRUE))
      kids[[as.character(g)]] <- b$node_id
    }
    if (length(redirect) > 0L) {
      fix <- function(v) {
        r <- unname(redirect[as.character(v)])
        ifelse(is.na(r), v, r)
      }
      edges$from <- fix(edges$from)
      edges$to   <- fix(edges$to)
      edges <- edges[edges$from != edges$to, , drop = FALSE]
    }
  }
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
    link <- if ("link" %in% names(edges)) edges$link[first] else NULL
    edges <- data.frame(from = edges$from[first], to = edges$to[first],
                        inhibition = pick("inhibition", any), indirect = pick("indirect", all),
                        direct = pick("direct", any))
    if (!is.null(link)) edges$link <- link
  }
  
  #######################################
  # COMPUTING DIRECT INTERACTION FRACTION
  #######################################
  # a frame is "present" if any of its boxes is in the data
  frame_in_data <- vapply(as.character(frames$node_id), function(f) {
    any(nodes$status[nodes$node_id %in% kids[[f]]] == "in_data")
  }, logical(1))
  present <- c(nodes$node_id[nodes$status == "in_data"], frames$node_id[frame_in_data])
  fraction_direct <- if (nrow(edges) > 0L) {
    sum(edges$direct & edges$from %in% present & edges$to %in% present) / nrow(edges)
  } else {
    0
  }
  
  #########################################
  # REMOVING ISOLATED NODES NOT IN THE DATA
  #########################################
  ends <- c(edges$from, edges$to)
  in_framed_end <- unlist(kids[as.character(intersect(frames$node_id, ends))])
  connected <- nodes$node_id %in% c(ends, in_framed_end) | nodes$orig_id %in% ends
  nodes <- nodes[connected | nodes$status == "in_data", , drop = FALSE]
  frames <- frames[vapply(as.character(frames$node_id), function(f) any(kids[[f]] %in% nodes$node_id), logical(1)), ,
                   drop = FALSE]
  
  list(nodes = nodes, edges = edges, frames = frames, fraction_direct = fraction_direct,
       n_genes = length(genes), n_in_data = length(intersect(genes, gene_tbl$gene)),
       kind = if (is.null(tables$kind)) "pathway" else tables$kind, name = tables$name)
}


# ------------------------------------------------------------------------------
# Drawing
# ------------------------------------------------------------------------------

.fill_palette <- function(limit, palette = NULL) {
  #########################
  # BUILDING COLOUR PALETTE
  #########################
  colours <- if (is.null(palette)) c(.DOWN_COLOUR, .NEUTRAL_COLOUR, .UP_COLOUR) else palette
  # logFC = 0 is always the neutral colour: with an even number of colours (e.g. 2) it is inserted in the middle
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

.canvas <- function(nodes, kind = "pathway") {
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
  width_in <- if (identical(kind, "module")) {
    max(6.5, min(2 * .SCREEN_WIDTH_IN, 1.3 * xr / stats::median(nodes$width)))
  } else {
    .SCREEN_WIDTH_IN
  }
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
  is_module <- identical(res$kind, "module")
  
  # FIX ME: data of the interactive version (see pathway_interactive()): gene name, protein and exact logFC of every box
  info <- data.frame(node_id = nodes$node_id,
                     gene = ifelse(!is.na(nodes$symbol) & nzchar(nodes$symbol), nodes$symbol, as.character(nodes$label)),
                     protein = if ("protein" %in% names(nodes)) as.character(nodes$protein) else NA_character_,
                     logFC = nodes$logFC, in_data = coloured, stringsAsFactors = FALSE)
  
  if (is_module && "optional" %in% names(nodes)) {
    nodes$label <- ifelse(nodes$optional, paste0(nodes$label, "*"), nodes$label)
  }
  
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
  # The relations end in a box or in a frame (family of genes or complex): both are anchors of the arrows
  frames  <- res$frames
  anchors <- nodes[, c("node_id", "x", "y", "width", "height")]
  if (!is.null(frames) && nrow(frames) > 0L) {
    anchors <- rbind(anchors, frames[, c("node_id", "x", "y", "width", "height")])
  }
  geo <- if (!is_module && nrow(res$edges) > 0L) .edge_geometry(res$edges, anchors) else NULL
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
  
  ###########################################
  # ADDING MODULE FRAMES AND CONNECTING LINES
  ###########################################
  if (is_module) p <- p + .module_layers(res$edges, nodes, edge_col)

  ##############################################
  # ADDING THE FRAMES OF THE COMPLEXES (PATHWAYS)
  ##############################################
  # Only the complexes (groups of the KGML) get a frame; the boxes of a family of genes just touch each other
  drawn_frames <- if (!is_module && !is.null(frames) && nrow(frames) > 0L) frames[frames$draw, , drop = FALSE] else NULL
  if (!is.null(drawn_frames) && nrow(drawn_frames) > 0L) {
    frame_polys <- do.call(rbind, lapply(seq_len(nrow(drawn_frames)), function(k) {
      q <- .rounded_rect(drawn_frames$x[k], drawn_frames$y[k], drawn_frames$width[k], drawn_frames$height[k],
                         r = 0.35 * min(nodes$width, nodes$height))
      q$frame <- drawn_frames$node_id[k]
      q
    }))
    p <- p + ggplot2::geom_polygon(data = frame_polys, ggplot2::aes(x = .data$x, y = .data$y, group = .data$frame),
                                   fill = NA, colour = "#B8B7B1", linewidth = 0.4)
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
  p <- p + if (is_module) .key_layers_module(nodes, canvas, font, edge_col) else .key_layers(nodes, canvas, font, edge_col)
  
  ##################################
  # SETTING SCALES, LEGEND AND THEME
  ##################################
  subtitle <- sprintf("KEGG %s | %s | genes in data: %d/%d", if (is_module) "module" else "pathway", term,
                      res$n_in_data, res$n_genes)
  p <- p +
    ggplot2::scale_fill_gradientn(
      colours = pal$colours, values = pal$values, limits = c(-pal$limit, pal$limit),
      oob = scales::squish, na.value = "#FFFFFF", name = "logFC",
      guide = ggplot2::guide_colourbar(
        theme = ggplot2::theme(
          legend.key.width = grid::unit(7, "cm"),
          legend.key.height = grid::unit(0.5, "cm"),
          legend.frame = ggplot2::element_rect(colour = "black", linewidth = 0.5),
          legend.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3)))) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = paste(strwrap(term_name, width = 50), collapse = "\n"), subtitle = subtitle) +
    ggplot2::theme_void(base_size = 11, base_family = font) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title.position = "top",
      legend.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
      legend.text = ggplot2::element_text(size = 11),
      legend.background = ggplot2::element_blank(),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(6, 0, 0, 0),
      plot.title = ggplot2::element_text(face = "bold", size = 20, hjust = 0, lineheight = 1.05),
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(colour = "#5F5E5A", size = 13, hjust = 0),
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "size_in") <- c(canvas$width_in, canvas$height_in)
  attr(p, "interactive_data") <- list(polys = polys[, c("x", "y", "node_id")], info = info)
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
  # a package missing for the device must give an error (caught below), not an interactive question
  old_opts <- options(rlang_interactive = FALSE)
  on.exit(options(old_opts), add = TRUE)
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
  ########################
  # CHECKING FONT PACKAGES
  ########################
  if (!requireNamespace("sysfonts", quietly = TRUE) || !requireNamespace("showtext", quietly = TRUE)) {
    warning("Packages 'sysfonts' and 'showtext' are needed to use the font '", .FONT_FAMILY, "'; ",
            "using the default font instead.", call. = FALSE)
    return("sans")
  }
  
  #################################
  # REGISTERING THE MONTSERRAT FONT
  #################################
  if (!.FONT_FAMILY %in% sysfonts::font_families()) {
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
      # FIX ME: pathway_interactive() draws with ggiraph
      if (requireNamespace("systemfonts", quietly = TRUE)) {
        try(systemfonts::register_font(.FONT_FAMILY, plain = regular, bold = bold), silent = TRUE)
      }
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


# ------------------------------------------------------------------------------
# KEGG modules: download, parse and layout (top to bottom, in the order of the steps)
# ------------------------------------------------------------------------------

# Pathway modules (M00002) or modules of one organism (hsa_M00002)
.MODULE_RE <- "^([a-z]{3,4}_)?M[0-9]{5}$"

.BOX_W <- 84        # width of a box
.BOX_H <- 26        # height of a box
.GAP_X <- 14        # horizontal gap between alternatives
.CPLX_GAP <- 6      # horizontal gap between the subunits of a complex
.GAP_Y <- 46        # vertical gap between steps (room for the connecting lines)
.FRAME_PAD <- 5     # margin of the frame drawn around a complex

.is_module <- function(id) {
  ######################
  # DETECTING MODULE IDS
  ######################
  grepl(.MODULE_RE, id)
}

.kegg_text <- function(path) {
  ################################
  # READING TEXT FROM THE KEGG API
  ################################
  .kegg_wait()
  tmp <- tempfile(fileext = ".txt")
  on.exit(unlink(tmp), add = TRUE)
  tryCatch(utils::download.file(paste0("https://rest.kegg.jp/", path), tmp, quiet = TRUE, mode = "wb"),
           error = function(e) stop("KEGG request '", path, "' failed: ", conditionMessage(e), call. = FALSE))
  readLines(tmp, warn = FALSE)
}

.ko_genes <- function(organism, use_cache = TRUE) {
  #################################
  # LINKING KO (K NUMBERS) TO GENES
  #################################
  key <- paste0("ko_", organism)
  if (use_cache && !is.null(.kegg_clock[[key]])) return(.kegg_clock[[key]])
  lines <- .kegg_text(paste0("link/", organism, "/ko"))
  parts <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 2L]
  if (length(parts) == 0L) {
    stop("KEGG returned no KO-gene links for organism '", organism, "'.", call. = FALSE)
  }
  tbl <- data.frame(ko = sub("^ko:", "", vapply(parts, `[`, character(1), 1L)),
                    gene = .normalise_ids(vapply(parts, `[`, character(1), 2L)),
                    stringsAsFactors = FALSE)
  .kegg_clock[[key]] <- tbl
  tbl
}

.parse_module_entry <- function(lines) {
  #############################
  # READING NAME AND DEFINITION
  #############################
  field <- function(name) {
    i <- grep(paste0("^", name, "[[:space:]]"), lines)
    if (length(i) == 0L) return(NA_character_)
    i <- i[1L]
    j <- i
    while (j < length(lines) && grepl("^[[:space:]]{6,}", lines[j + 1L])) j <- j + 1L
    first <- sub(paste0("^", name, "[[:space:]]+"), "", lines[i])
    paste(c(first, trimws(lines[seq_len(j - i) + i])), collapse = " ")
  }
  list(name = trimws(field("NAME")), definition = trimws(field("DEFINITION")))
}

.parse_module_definition <- function(definition) {
  ############
  # TOKENISING
  ############
  # KEGG syntax: space = next step; comma = alternatives; "+" = complex; "-" = optional subunit;
  # "--" = missing step. Precedence inside parentheses: comma < space < "+"/"-". At the top level
  # every space-separated block is a step.
  def <- gsub("[[:space:]]+", " ", trimws(definition))
  def <- gsub("\\( ", "(", def)
  def <- gsub(" \\)", ")", def)
  def <- gsub(" ?, ?", ",", def)
  def <- gsub(" ?\\+ ?", "+", def)
  tokens <- regmatches(def, gregexpr("--|[A-Z]{1,2}[0-9]{5}|[(),+ -]", def))[[1L]]
  pos <- 1L
  peek <- function() if (pos <= length(tokens)) tokens[pos] else ""
  take <- function() {
    tok <- peek()
    pos <<- pos + 1L
    tok
  }
  group <- function(type, items) if (length(items) == 1L) items[[1L]] else list(type = type, children = items)
  
  #########
  # PARSING
  #########
  parse_unary <- function() {
    tok <- take()
    if (tok == "(") {
      node <- parse_alt(TRUE)
      if (peek() == ")") take()
      return(node)
    }
    if (tok == "-") {
      node <- parse_unary()
      node$optional <- TRUE
      return(node)
    }
    if (grepl("^[A-Z]{1,2}[0-9]{5}$", tok)) return(list(type = "leaf", id = tok))
    list(type = "leaf", id = NA_character_)
  }
  parse_cplx <- function() {
    items <- list(parse_unary())
    while (peek() %in% c("+", "-")) {
      op <- take()
      node <- parse_unary()
      if (op == "-") node$optional <- TRUE
      items[[length(items) + 1L]] <- node
    }
    group("cplx", items)
  }
  parse_seq <- function() {
    items <- list(parse_cplx())
    while (peek() == " ") {
      take()
      if (peek() %in% c("", ")", ",")) break
      items[[length(items) + 1L]] <- parse_cplx()
    }
    group("seq", items)
  }
  parse_alt <- function(nested) {
    inner <- if (nested) parse_seq else parse_cplx
    items <- list(inner())
    while (peek() == ",") {
      take()
      items[[length(items) + 1L]] <- inner()
    }
    group("alt", items)
  }
  blocks <- list(parse_alt(FALSE))
  while (peek() == " ") {
    take()
    if (peek() == "") break
    blocks[[length(blocks) + 1L]] <- parse_alt(FALSE)
  }
  tree <- group("seq", blocks)
  
  #############################
  # SPREADING THE OPTIONAL FLAG
  #############################
  spread <- function(node, optional = FALSE) {
    node$optional <- optional || isTRUE(node$optional)
    if (!is.null(node$children)) node$children <- lapply(node$children, spread, optional = node$optional)
    node
  }
  spread(tree)
}

.prune_module <- function(node, keep) {
  ################################################
  # KEEPING ONLY THE KO WITH GENES IN THE ORGANISM
  ################################################
  if (node$type == "leaf") {
    return(if (!is.na(node$id) && node$id %in% keep) node else NULL)
  }
  kids <- Filter(Negate(is.null), lapply(node$children, .prune_module, keep = keep))
  if (length(kids) == 0L) return(NULL)
  if (length(kids) == 1L) return(kids[[1L]])
  node$children <- kids
  node
}

.module_layout <- function(tree) {
  ##############################
  # PREPARING THE LAYOUT HELPERS
  ##############################
  # Every element is laid out in its own coordinates (origin at its top-left corner, y downwards):
  #   box          = one KO
  #   alternatives = side by side (columns), aligned at the top
  #   complex      = subunits side by side, close together
  #   steps        = stacked from top to bottom, centred, in the order of the definition
  next_id <- 0L
  next_complex <- 0L
  shift <- function(res, dx, dy) {
    res$nodes$cx <- res$nodes$cx + dx
    res$nodes$cy <- res$nodes$cy + dy
    res$links <- lapply(res$links, function(l) {
      l$bus_y <- l$bus_y + dy
      l
    })
    res
  }
  lay <- function(node) {
    #######
    # BOXES
    #######
    if (node$type == "leaf") {
      next_id <<- next_id + 1L
      return(list(
        nodes = data.frame(node_id = next_id, ko = node$id, optional = isTRUE(node$optional),
                           complex = NA_integer_, cx = .BOX_W / 2, cy = .BOX_H / 2,
                           stringsAsFactors = FALSE),
        w = .BOX_W, h = .BOX_H, entries = next_id, exits = next_id, links = list()))
    }
    kids <- lapply(node$children, lay)
    
    ###############################
    # STEPS: STACKED, TOP TO BOTTOM
    ###############################
    if (node$type == "seq") {
      width <- max(vapply(kids, function(k) k$w, numeric(1)))
      y <- 0
      nodes <- list()
      links <- list()
      entries <- NULL
      prev <- NULL
      for (i in seq_along(kids)) {
        kid <- shift(kids[[i]], (width - kids[[i]]$w) / 2, y)
        if (i == 1L) entries <- kid$entries
        if (!is.null(prev)) {
          links[[length(links) + 1L]] <- list(from = prev$exits, to = kid$entries, bus_y = y - .GAP_Y / 2)
        }
        nodes[[i]] <- kid$nodes
        links <- c(links, kid$links)
        prev <- kid
        y <- y + kid$h + .GAP_Y
      }
      return(list(nodes = do.call(rbind, nodes), w = width, h = y - .GAP_Y, entries = entries,
                  exits = prev$exits, links = links))
    }
    
    ##########################################
    # ALTERNATIVES AND COMPLEXES: SIDE BY SIDE
    ##########################################
    gap <- if (node$type == "cplx") .CPLX_GAP else .GAP_X
    x <- 0
    nodes <- list()
    links <- list()
    for (i in seq_along(kids)) {
      kid <- shift(kids[[i]], x, 0)
      nodes[[i]] <- kid$nodes
      links <- c(links, kid$links)
      kids[[i]] <- kid
      x <- x + kid$w + gap
    }
    nodes <- do.call(rbind, nodes)
    if (node$type == "cplx") {
      next_complex <<- next_complex + 1L
      nodes$complex[is.na(nodes$complex)] <- next_complex
    }
    list(nodes = nodes, w = x - gap, h = max(vapply(kids, function(k) k$h, numeric(1))),
         entries = unlist(lapply(kids, function(k) k$entries)),
         exits = unlist(lapply(kids, function(k) k$exits)), links = links)
  }
  lay(tree)
}

.module_to_tables <- function(definition, ko_table, name = NA_character_) {
  ##############################
  # PARSING AND PRUNING THE TREE
  ##############################
  tree <- .prune_module(.parse_module_definition(definition), unique(ko_table$ko))
  if (is.null(tree)) {
    stop("None of the KO of the module has genes in the organism.", call. = FALSE)
  }
  
  ######################
  # LAYING OUT THE BOXES
  ######################
  lay <- .module_layout(tree)
  nodes <- lay$nodes
  genes <- split(ko_table$gene, ko_table$ko)
  gene_ids <- vapply(nodes$ko, function(k) paste(unique(stats::na.omit(genes[[k]])), collapse = ";"),
                     character(1))
  nodes_out <- data.frame(node_id = nodes$node_id, gene_ids = gene_ids, label = nodes$ko, type = "gene",
                          x = nodes$cx, y = -nodes$cy, width = .BOX_W, height = .BOX_H,
                          optional = nodes$optional, complex = nodes$complex, stringsAsFactors = FALSE)
  
  #############################
  # BUILDING THE TABLE OF STEPS
  #############################
  edges <- do.call(rbind, lapply(seq_along(lay$links), function(i) {
    l <- lay$links[[i]]
    g <- expand.grid(from = l$from, to = l$to)
    data.frame(from = g$from, to = g$to, subtype_name = "next step", subtype_value = "-->", link = i,
               stringsAsFactors = FALSE)
  }))
  if (is.null(edges)) {
    edges <- data.frame(from = integer(0), to = integer(0), subtype_name = character(0),
                        subtype_value = character(0), link = integer(0), stringsAsFactors = FALSE)
  }
  list(nodes = nodes_out, edges = edges, name = name, kind = "module")
}

.download_module <- function(term, organism = "hsa", use_cache = TRUE) {
  #######################
  # CHOOSING THE ORGANISM
  #######################
  org <- if (grepl("_", term, fixed = TRUE)) sub("_.*$", "", term) else organism
  module <- sub("^.*_", "", term)
  
  ##############################
  # DOWNLOADING THE MODULE ENTRY
  ##############################
  entry <- tryCatch(.parse_module_entry(.kegg_text(paste0("get/", module))),
                    error = function(e) stop("Could not read KEGG module '", term, "': ", conditionMessage(e),
                                             call. = FALSE))
  if (is.na(entry$definition) || !nzchar(entry$definition)) {
    stop("Could not read KEGG module '", term, "': it has no definition.", call. = FALSE)
  }
  
  #########################################
  # LINKING KO TO GENES AND BUILDING TABLES
  #########################################
  tryCatch(.module_to_tables(entry$definition, .ko_genes(org, use_cache), entry$name),
           error = function(e) stop("Module '", term, "': ", conditionMessage(e), call. = FALSE))
}

.module_geometry <- function(edges, nodes, gap = 1.5) {
  ###############################
  # BUILDING THE CONNECTING LINES
  ###############################
  # one link = the boxes at the end of a step (exits) and the boxes at the start of the next one
  # (entries): a single arrow if there is one of each, otherwise stubs down to a bar and arrows
  # from the bar to every entry
  segs <- list()
  add <- function(x0, y0, x1, y1, arrow) {
    segs[[length(segs) + 1L]] <<- data.frame(x0 = x0, y0 = y0, x1 = x1, y1 = y1, arrow = arrow)
  }
  for (lk in unique(edges$link)) {
    e <- edges[edges$link == lk, , drop = FALSE]
    from <- match(unique(e$from), nodes$node_id)
    to <- match(unique(e$to), nodes$node_id)
    from <- from[!is.na(from)]
    to <- to[!is.na(to)]
    if (length(from) == 0L || length(to) == 0L) next
    y_from <- nodes$y[from] - nodes$height[from] / 2 - gap
    y_to <- nodes$y[to] + nodes$height[to] / 2 + gap
    if (length(from) == 1L && length(to) == 1L && abs(nodes$x[from] - nodes$x[to]) < 1) {
      add(nodes$x[from], y_from, nodes$x[to], y_to, TRUE)
      next
    }
    bus <- (min(y_from) + max(y_to)) / 2
    xs <- c(nodes$x[from], nodes$x[to])
    add(nodes$x[from], y_from, nodes$x[from], bus, FALSE)
    if (max(xs) > min(xs)) add(min(xs), bus, max(xs), bus, FALSE)
    add(nodes$x[to], bus, nodes$x[to], y_to, TRUE)
  }
  if (length(segs) == 0L) NULL else do.call(rbind, segs)
}

.module_frames <- function(nodes) {
  ##########################################
  # BUILDING THE FRAMES AROUND THE COMPLEXES
  ##########################################
  if (!"complex" %in% names(nodes)) return(NULL)
  ids <- unique(stats::na.omit(nodes$complex))
  frames <- lapply(ids, function(id) {
    n <- nodes[!is.na(nodes$complex) & nodes$complex == id, , drop = FALSE]
    if (nrow(n) < 2L) return(NULL)
    x0 <- min(n$x - n$width / 2) - .FRAME_PAD
    x1 <- max(n$x + n$width / 2) + .FRAME_PAD
    y0 <- min(n$y - n$height / 2) - .FRAME_PAD
    y1 <- max(n$y + n$height / 2) + .FRAME_PAD
    p <- .rounded_rect((x0 + x1) / 2, (y0 + y1) / 2, x1 - x0, y1 - y0, r = 6)
    p$frame <- id
    p
  })
  frames <- Filter(Negate(is.null), frames)
  if (length(frames) == 0L) NULL else do.call(rbind, frames)
}

.module_layers <- function(edges, nodes, edge_col) {
  #############################################
  # DRAWING COMPLEX FRAMES AND CONNECTING LINES
  #############################################
  layers <- list()
  frames <- .module_frames(nodes)
  if (!is.null(frames)) {
    layers <- c(layers, list(ggplot2::geom_polygon(
      data = frames, ggplot2::aes(x = .data$x, y = .data$y, group = .data$frame),
      fill = NA, colour = "#B8B7B1", linewidth = 0.4)))
  }
  geo <- if (nrow(edges) > 0L) .module_geometry(edges, nodes) else NULL
  if (!is.null(geo)) {
    plain <- geo[!geo$arrow, , drop = FALSE]
    arr <- geo[geo$arrow, , drop = FALSE]
    if (nrow(plain) > 0L) {
      layers <- c(layers, list(ggplot2::geom_segment(
        data = plain, ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1),
        colour = edge_col, linewidth = 0.35, lineend = "round")))
    }
    if (nrow(arr) > 0L) {
      layers <- c(layers, list(ggplot2::geom_segment(
        data = arr, ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1, yend = .data$y1),
        colour = edge_col, linewidth = 0.35,
        arrow = grid::arrow(length = grid::unit(1.8, "mm"), type = "closed"))))
    }
  }
  layers
}

.key_layers_module <- function(nodes, canvas, font, edge_col) {
  ########################################
  # MEASURING THE KEY (MAP UNITS PER INCH)
  ########################################
  xr <- diff(range(c(nodes$x - nodes$width / 2, nodes$x + nodes$width / 2))) + 30
  u <- xr / canvas$width_in
  x0 <- min(nodes$x - nodes$width / 2)
  y_row1 <- min(nodes$y - nodes$height / 2) - 0.45 * u
  y_row2 <- y_row1 - 0.40 * u
  len <- 0.50 * u
  gap <- 0.08 * u
  spacing <- 0.35 * u
  text_width <- function(label) nchar(label) * .KEY_PT / 72 * 0.60 * u
  txt_mm <- .KEY_PT / ggplot2::.pt
  
  ##########################
  # DRAWING THE ARROW SAMPLE
  ##########################
  layers <- list(ggplot2::geom_segment(
    data = data.frame(x0 = x0, x1 = x0 + len, y = y_row1),
    ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y),
    colour = edge_col, linewidth = 0.35,
    arrow = grid::arrow(length = grid::unit(1.8, "mm"), type = "closed")))
  key_labels <- data.frame(x = x0 + len + gap, y = y_row1, label = "Next step", stringsAsFactors = FALSE)
  
  ############################
  # DRAWING THE COMPLEX SAMPLE
  ############################
  if (!is.null(.module_frames(nodes))) {
    x_frame <- x0 + len + gap + text_width("Next step") + spacing
    q <- .rounded_rect(x_frame + len / 2, y_row1, len, 0.22 * u, r = 0.06 * u)
    layers <- c(layers, list(ggplot2::geom_polygon(data = q, ggplot2::aes(x = .data$x, y = .data$y),
                                                   fill = NA, colour = "#B8B7B1", linewidth = 0.4)))
    key_labels <- rbind(key_labels, data.frame(x = x_frame + len + gap, y = y_row1, label = "Complex",
                                               stringsAsFactors = FALSE))
  }
  
  ################################
  # DRAWING THE BOX SAMPLE (ROW 2)
  ################################
  x_next <- x0
  if (any(nodes$status == "not_in_data")) {
    bw <- min(stats::median(nodes$width), 0.7 * u)
    bh <- 0.25 * u
    q <- .rounded_rect(x0 + bw / 2, y_row2, bw, bh, r = 0.35 * min(bw, bh))
    q$node_id <- "key_box"
    q$fill_value <- NA_real_
    q$border_col <- "#8A8985"
    q$border_lty <- "dashed"
    layers <- c(layers, list(
      ggplot2::geom_polygon(data = q,
                            ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id, fill = .data$fill_value,
                                         colour = .data$border_col, linetype = .data$border_lty),
                            linewidth = 0.5)))
    key_labels <- rbind(key_labels, data.frame(x = x0 + bw + gap, y = y_row2, label = "Not in data",
                                               stringsAsFactors = FALSE))
    x_next <- x0 + bw + gap + text_width("Not in data") + spacing
  }
  if ("optional" %in% names(nodes) && any(nodes$optional)) {
    key_labels <- rbind(key_labels, data.frame(x = x_next, y = y_row2, label = "* Optional subunit",
                                               stringsAsFactors = FALSE))
  }
  
  ####################
  # WRITING KEY LABELS
  ####################
  c(layers, list(ggplot2::geom_text(data = key_labels, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                                    hjust = 0, size = txt_mm, colour = "#2C2C2A", family = font)))
}