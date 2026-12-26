#' plotting_results.R
#'
#' plotting all clusterProfiler enrichplot plots
#'
#' It is an independent function to make the plots of a result integrating clusterProfiler functoins .
#' All of them by default, or only the ones indicated in plots param.
#'
#' @param res object from GSEA or ORA analysis
#' @param logFC named numeric vector use to colour genes
#' @param n_terms number of terms to show in each plot
#' @param n_sets number of gene sets for gsea
#' @param dir directory to save the plots as png (NULL as default, not saved)
#' @param plots plots to make. `"ALL"` (default) generates every plot available for the result (`FALSE` does the same, it is kept for
#' compatibility). To choose plots they should be given in a vector (`c("dotplot", "cnetplot")`).
#' Plots available:
#' 
#' common (plots that work for both ORA and GSEA):
#' \itemize{
#'   \item 'dotplot'
#'   \item 'manhattanplot'
#'   \item 'upsetplot' (needs ggupset)
#'   \item 'cnetplot'
#'   \item 'cnetplot_edges'
#'   \item 'heatplot'
#'   \item 'emapplot'
#'   \item 'emapplot_group'
#'   \item 'treeplot'
#'   \item 'ssplot'
#' }
#' 
#' ORA:
#' \itemize{
#'   \item 'dotplot_ratio'
#'   \item 'barplot'
#'   \item 'volplot'
#'   \item 'goplot' (only for GO results, ontology BP, MF or CC; needs ggarchery)
#' }
#' 
#' GSEA:
#' \itemize{
#'   \item 'ridgeplot' (needs ggridges)
#'   \item 'gseaplot'
#'   \item 'gseaplot2'
#'   \item 'gseaplot2_multi'
#'   \item 'gsearank'
#'   \item 'hplot' (needs ggHoriPlot, in Suggests)
#'   \item 'barplot_nes'
#' }
#' 
#' \itemize{
#'   \item 'kegg_pathways' (KEGG results only; needs 'se_track' and 'logFC'):
#'   the 'n_terms' most significant pathways or modules (KEGG IDs like 'hsa04110' or
#'   'M00002') drawn as networks coloured by logFC, saved
#'   as SVG in 'dir' (see \code{pathways_graphs()}). It is only generated when it is
#'   requested in 'plots' or when 'plots' is FALSE and 'se_track' is given.
#' }
#' 
#' To see more details about the plots: \url{https://yulab-smu.top/biomedical-knowledge-mining-book/04-visualization.html}
#' 
#' @param palette colour palette applied to all the plots (NULL as default, the enrichplot colours are kept).
#' It can be a vector of at least two colours (c('#e06663', '#327eba')) or the name of a palette:
#' a RColorBrewer palette ('Blues', 'RdBu') or a grDevices::hcl.colors palette ('viridis', 'plasma').
#' In the plots coloured by p.adjust the first colour is for the smallest p.adjust and the last colour for the largest one.
#' In the plots coloured by logFC or NES the first colour is for the lowest values and the last colour for the highest ones.
#' In 'gseaplot2' and 'gseaplot2_multi' the colours are used for the running score lines (one colour per gene set).
#' 'upsetplot', 'gseaplot' and 'gsearank' do not use the palette.
#' If the palette cannot be applied to a plot, a warning is given and the plot keeps its default colours.
#' 
#' @param se_track SummarizedExperiment needed for 'kegg_pathways' (NULL as default). Its
#' metadata must have 'protein_annotations' (Protein.IDs, Gene.Names, EntrezID...) and may have the
#' pathway tables stored with kegg_pathway_db(..., se = se_track); the missing ones are downloaded
#' and stored in the se_track that is returned (see 'return').
#' 
#' @param protein_annotations data.frame with the columns 'Protein.IDs', 'EntrezID' (and 'Gene.Names') (NULL as default).
#' It allows 'kegg_pathways' without 'se_track' (see \code{pathways_graphs()}); nothing is stored then.
#' 
#' @param comparison name of the comparison (NULL as default). It names the record of the
#' 'kegg_pathways' run in se_track (see \code{pathways_graphs()}).
#' 
#' @param label name shown in the messages and warnings (e.g. the name of the analysis), to know which
#' result a plot belongs to (NULL as default).
#' 
#' @return named list with the plots that could be generated. If 'kegg_pathways' was generated, the
#' attribute 'se_track' has the updated se_track (with the pathway tables and the record of the run):
#' keep it with \code{se_track <- attr(result, "se_track")}. The attribute 'plot_status' is a data.frame
#' with one row per plot requested ('plot', 'status' and 'reason'). 'status' is "ok", "not_applicable"
#' (the plot cannot be generated because of the nature of the data), "missing_package" or "error".
#'
#' @export

plot_all_enrichment <- function(res, logFC = NULL, n_terms = 5, n_sets = 5,
                                dir = NULL, plots = "ALL", palette = NULL,
                                se_track = NULL, comparison = NULL, label = NULL, protein_annotations = NULL){
  
  #########
  # CHECKS
  #########
  
  is_ora  <- methods::is(res, "enrichResult")
  is_gsea <- methods::is(res, "gseaResult")
  
  if (!is_ora && !is_gsea){
    stop("'res' must be an 'enrichResult' or a 'gseaResult' object, but it is: ",
         paste(class(res), collapse = ", "))
  }
  
  # The repeated descriptions are numbered, "Glycolysis (1)", "Glycolysis (2)" (only in the copy of the result used here)
  if (methods::.hasSlot(res, "result") && is.data.frame(res@result) && "Description" %in% names(res@result)){
    desc <- as.character(res@result$Description)
    dup  <- desc %in% desc[duplicated(desc)]
    if (any(dup)){
      number <- stats::ave(seq_along(desc), desc, FUN = seq_along)
      res@result$Description <- ifelse(dup, paste0(desc, " (", number, ")"), desc)
      message(if (is.null(label)) "" else paste0("[", label, "] "), sum(dup),
              " terms with a repeated description were numbered so every plot can use them")
    }
  }
  
  df <- as.data.frame(res)
  
  if (nrow(df) == 0){
    stop("'res' has no enriched terms: nothing to plot")
  }
  
  if (!is.null(logFC) && (!is.numeric(logFC) || is.null(names(logFC)))){
    stop("'logFC' must be a named numeric vector")
  }
  
  if (!is.numeric(n_terms) || length(n_terms) != 1 || n_terms < 1){
    stop("'n_terms' must be a number greater than 0")
  }
  
  if (!is.numeric(n_sets) || length(n_sets) != 1 || n_sets < 1){
    stop("'n_sets' must be a number greater than 0")
  }
  
  if (!is.null(dir) && !dir.exists(dir)){
    dir.create(dir, recursive = TRUE)
  }
  
  # Text used to say which result a message belongs to
  tag <- if (is.null(label)) "" else paste0("[", label, "] ")
  
  # Plots available for each type of result
  available_plots <- if (is_ora){
    c("dotplot", "dotplot_ratio", "manhattanplot", "upsetplot", "cnetplot",
      "cnetplot_edges", "emapplot", "emapplot_group", "treeplot", "barplot",
      "heatplot", "ssplot", "volplot", "goplot", "kegg_pathways")
  } else {
    c("dotplot", "manhattanplot", "upsetplot", "cnetplot", "cnetplot_edges",
      "emapplot", "emapplot_group", "treeplot", "ridgeplot", "gseaplot",
      "gseaplot2", "gseaplot2_multi", "gsearank", "hplot", "heatplot",
      "barplot_nes", "ssplot", "kegg_pathways")
  }
  
  # kegg_pathways needs se_track or protein_annotations (to translate the proteins to genes)
  kegg_inputs <- !is.null(se_track) || !is.null(protein_annotations)
  se_out <- NULL
  
  # "ALL" is the default
  all_plots <- isFALSE(plots) || (is.character(plots) && length(plots) == 1 && !is.na(plots) && toupper(plots) == "ALL")
  if (all_plots){
    selected <- available_plots
    if (!kegg_inputs) selected <- setdiff(selected, "kegg_pathways")
  } else {
    if (!is.character(plots)){
      stop("'plots' must be \"ALL\" (all the plots) or a character vector with the names of the plots")
    }
    unknown <- setdiff(plots, available_plots)
    if (length(unknown) > 0){
      stop("Plot(s) not available for this result: ", paste(unknown, collapse = ", "),
           ". Available: ", paste(available_plots, collapse = ", "))
    }
    selected <- plots
    if ("kegg_pathways" %in% selected && !kegg_inputs){
      stop("'kegg_pathways' needs 'se_track' or 'protein_annotations'")
    }
  }
  
  old_opts <- options(rlang_interactive = FALSE)
  on.exit(options(old_opts), add = TRUE)
  
  needed_pkgs  <- c(upsetplot = "ggupset", ridgeplot = "ggridges", goplot = "ggarchery", hplot = "ggHoriPlot")
  needed_pkgs  <- needed_pkgs[names(needed_pkgs) %in% selected]
  missing_pkgs <- needed_pkgs[!vapply(needed_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0){
    warning(tag, "Missing package(s) for ", paste(names(missing_pkgs), collapse = ", "), ": ",
            paste(missing_pkgs, collapse = ", "), ". Install them with BiocManager::install(c(",
            paste0("\"", missing_pkgs, "\"", collapse = ", "), ")). Those plots will be skipped.",
            call. = FALSE)
  }
  
  # The colour is lost if the IDs of the result and of logFC do not match
  if (!is.null(logFC) && is_ora && "geneID" %in% colnames(df)){
    genes_res <- unique(unlist(strsplit(df$geneID, "/")))
    overlap   <- mean(genes_res %in% names(logFC))
    if (overlap < 0.5){
      warning(tag, "Only ", round(100 * overlap, 1), "% of the genes of 'res' are in ",
              "names(logFC): check that both use the same IDs", call. = FALSE)
    }
  }
  
  ##########
  # PALETTE
  ##########
  
  palette_cols <- .palette_colours(palette)
  
  if (!is.null(palette)){
    
    # enrichplot function used to colour the plots
    if (!("set_enrichplot_color" %in% getNamespaceExports("enrichplot"))){
      warning("enrichplot::set_enrichplot_color() is not available in this version of ",
              "enrichplot: 'palette' is ignored", call. = FALSE)
      palette_cols <- NULL
    }
  }
  
  ###############
  # MANAGE PLOTS
  ###############
  
  plot_list <- list()    # plots that worked (the name `plots` is the argument)
  failed    <- character(0)
  
  # Status of every plot requested: ok / not_applicable / missing_package / error
  plot_status <- data.frame(plot = character(), status = character(), reason = character(),
                            stringsAsFactors = FALSE)
  set_status <- function(name, status, reason = ""){
    plot_status[nrow(plot_status) + 1, ] <<- list(name, status, reason)
    invisible(NULL)
  }
  
  # FIX ME for 20261209: un plot "no aplicable" es uno que no se puede dibujar por cómo son los datos
  not_applicable_patterns <- getOption("PROA.not_applicable_patterns",
                                       c("no (enriched )?term", "no gene", "not enough", "at least",
                                         "only one", "only 1", "too few", "empty", "zero",
                                         "no (significant|enriched)", "subscript out of bounds",
                                         "must have .* (two|2) ", "number of (nodes|terms|categories)",
                                         "no edges", "cannot be (drawn|computed) with",
                                         "must be between 1 and",
                                         "non-unique value when setting 'row.names'",
                                         "row.names. duplicados", "duplicate 'row.names'",
                                         "Length of new attribute value",
                                         # FIX ME: treeplot of a result whose terms do not form clusters (data.frame() error)
                                         "arguments imply differing number of rows"))
  classify_failure <- function(msg){
    if (length(not_applicable_patterns) > 0 &&
        any(vapply(not_applicable_patterns, grepl, logical(1), x = msg, ignore.case = TRUE))){
      "not_applicable"
    } else {
      "error"
    }
  }
  
  # Packages that were not installed: those plots are skipped
  if (length(missing_pkgs) > 0){
    for (nm in names(missing_pkgs)){
      set_status(nm, "missing_package", paste0("install ", missing_pkgs[[nm]]))
    }
    selected <- setdiff(selected, names(missing_pkgs))
  }
  
  # Muffling the message of geom_line()
  quiet_ggplot <- function(expr){
    withCallingHandlers(expr, message = function(m){
      if (grepl("Each group consists of only one observation|group aesthetic", conditionMessage(m))){
        invokeRestart("muffleMessage")
      }
    })
  }
  
  # Draws the plot in a null device: many errors only appear when drawing
  draws_ok <- function(p){
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    quiet_ggplot(print(p))
    TRUE
  }
  
  # Returns a function that adds the palette to a plot as a colour scale
  # FIX ME for 20261209: type ('color' or 'fill') and reverse of each plot have not been checked
  # with real results: if a plot does not change its colours, change the type
  paint_scale <- function(types, reverse = TRUE){
    function(p){
      for (tp in types){
        p <- p + enrichplot::set_enrichplot_color(palette_cols, type = tp,
                                                  reverse = reverse)
      }
      p
    }
  }
  
  # n colours taken from the palette (one colour for each gene set in gseaplot2)
  set_cols <- function(n){
    grDevices::colorRampPalette(palette_cols)(n)
  }
  
  # Runs the expression only if the plot is selected (expr is evaluated lazily, so
  # a skipped plot costs nothing), keeps the plot if it works and warns if it fails.
  # paint is a function(p) that returns the plot with the palette: if it fails,
  # a warning is given and the plot keeps its default colours
  add_plot <- function(name, expr, group = name, paint = NULL){
    if (!(group %in% selected)) return(invisible(NULL))
    p <- tryCatch({
      p_new   <- expr
      checked <- FALSE
      if (!is.null(palette_cols) && !is.null(paint)){
        p_col <- tryCatch({
          q <- paint(p_new)
          draws_ok(q)
          q
        }, error = function(e){
          warning(tag, "Palette could not be applied to plot '", name, "': ",
                  conditionMessage(e), call. = FALSE)
          NULL
        })
        if (!is.null(p_col)){
          p_new   <- p_col
          checked <- TRUE
        }
      }
      if (!checked) draws_ok(p_new)
      p_new
    }, error = function(e){
      msg    <- conditionMessage(e)
      status <- classify_failure(msg)
      if (status == "error"){
        warning(tag, "Plot '", name, "' failed (error): ", msg, call. = FALSE)
      } else {
        message(tag, "Plot '", name, "' cannot be generated because of the nature of the data: ", msg)
      }
      set_status(name, status, msg)
      NULL
    })
    if (is.null(p)){
      failed <<- c(failed, name)
    } else {
      plot_list[[name]] <<- p
      set_status(name, "ok")
    }
    invisible(NULL)
  }
  
  #################
  # NEEDED OBJECTS
  #################
  
  # Number of terms and sets actually available
  n_total <- nrow(df)
  n_cat   <- min(n_terms, n_total)
  n_sets  <- min(n_sets, n_total)
  
  # foldChange: in GSEA, enrichplot uses the ranked list stored in the object
  fc <- if (is_ora) logFC else NULL
  
  # heatplot: in GSEA the ranked list stored in the object is used, so the IDs always match
  fc_heat <- if (is_ora) logFC else res@geneList
  
  # NES barplot for GSEA: the n terms with the highest |NES|, filled by p.adjust
  
  gsea_barplot <- function(df, n, cols = NULL){
    d <- df[order(abs(df$NES), decreasing = TRUE), , drop = FALSE]
    d <- d[seq_len(min(n, nrow(d))), , drop = FALSE]
    d$Description <- factor(d$Description, levels = d$Description[order(d$NES)])
    ggplot2::ggplot(d, ggplot2::aes(x = .data[["NES"]], y = .data[["Description"]],
                                    fill = .data[["p.adjust"]])) +
      ggplot2::geom_col() +
      (if (is.null(cols)){
        ggplot2::scale_fill_gradient(low = "#e06663", high = "#327eba", name = "p.adjust")
      } else {
        ggplot2::scale_fill_gradientn(colours = cols, name = "p.adjust")
      }) +
      ggplot2::ylab(NULL) +
      ggplot2::theme_bw()
  }
  
  # Similarity matrix needed by emapplot, treeplot and ssplot (only if selected)
  res_sim <- NULL
  if (any(c("emapplot", "emapplot_group", "treeplot", "ssplot") %in% selected)){
    res_sim <- tryCatch(enrichplot::pairwise_termsim(res), error = function(e){
      msg    <- conditionMessage(e)
      status <- classify_failure(msg)
      if (status == "error"){
        warning(tag, "pairwise_termsim() failed (error): ", msg, call. = FALSE)
      } else {
        message(tag, "pairwise_termsim() cannot be computed because of the nature of the data: ", msg)
      }
      for (nm in intersect(c("emapplot", "emapplot_group", "treeplot", "ssplot"), selected)){
        set_status(nm, status, paste0("pairwise_termsim(): ", msg))
      }
      NULL
    })
  }
  
  ###############
  # COMMON PLOTS
  ###############
  
  add_plot("dotplot", enrichplot::dotplot(res, showCategory = n_cat),
           paint = paint_scale("color"))
  add_plot("manhattanplot", enrichplot::manhattanplot(res, showCategory = n_cat),
           paint = paint_scale(c("color", "fill")))
  add_plot("upsetplot", enrichplot::upsetplot(res, n = n_cat))
  add_plot("cnetplot", enrichplot::cnetplot(res, showCategory = n_cat, foldChange = fc),
           paint = if (!is.null(fc)) paint_scale("color", reverse = FALSE))
  add_plot("cnetplot_edges", enrichplot::cnetplot(res, showCategory = n_cat,
                                                  foldChange = fc,
                                                  node_label = "category",
                                                  color_edge = "category"),
           paint = if (!is.null(fc)) paint_scale("color", reverse = FALSE))
  add_plot("heatplot", enrichplot::heatplot(res, showCategory = n_cat,
                                            foldChange = fc_heat),
           paint = if (!is.null(fc_heat)) paint_scale("fill", reverse = FALSE))
  
  if (!is.null(res_sim)){
    add_plot("emapplot", enrichplot::emapplot(res_sim, showCategory = n_cat),
             paint = paint_scale(c("color", "fill")))
    add_plot("emapplot_group", enrichplot::emapplot(res_sim, showCategory = n_cat,
                                                    node_label = "group"),
             paint = paint_scale(c("color", "fill")))
    # Explicit text sizes/offsets to avoid text overlapping of treeplot labels
    add_plot("treeplot", do.call(enrichplot::treeplot, .treeplot_args(res_sim, n_cat)),
             paint = paint_scale(c("color", "fill")))
    add_plot("ssplot", enrichplot::ssplot(res_sim, showCategory = n_cat),
             paint = paint_scale(c("color", "fill")))
  }
  
  ####################
  # KEGG PATHWAY PLOTS
  ####################
  
  if ("kegg_pathways" %in% selected){
    if (is.null(logFC)){
      warning(tag, "'kegg_pathways' needs 'logFC': skipped", call. = FALSE)
      set_status("kegg_pathways", "error", "'logFC' not given")
    } else {
      # they are saved as svg in 'dir' by pathways_graphs()
      kegg_plots <- tryCatch(
        pathways_graphs(res, logFC, se_track, n_terms = n_terms,
                        palette = palette_cols, output_dir = dir,
                        protein_annotations = protein_annotations),
        error = function(e){
          warning(tag, "Plot 'kegg_pathways' failed (error): ", conditionMessage(e),
                  call. = FALSE)
          set_status("kegg_pathways", "error", conditionMessage(e))
          NULL
        })
      for (nm in names(kegg_plots)){
        plot_list[[paste0("kegg_", nm)]] <- kegg_plots[[nm]]
      }
      se_out <- attr(kegg_plots, "se_track")
      if (length(kegg_plots) == 0){
        failed <- c(failed, "kegg_pathways")
        if (!("kegg_pathways" %in% plot_status$plot)){
          set_status("kegg_pathways", "error", "no pathway could be drawn")
        }
      } else {
        set_status("kegg_pathways", "ok")
      }
    }
  }
  
  ###############
  # ORA PLOTS
  ###############
  
  if (is_ora){
    
    add_plot("dotplot_ratio", enrichplot::dotplot(res, x = ~GeneRatio/BgRatio,
                                                  showCategory = n_cat),
             paint = paint_scale("color"))
    # barplot only has a method for enrichResult (not for GSEA)
    add_plot("barplot", graphics::barplot(res, showCategory = n_cat),
             paint = paint_scale("fill"))
    add_plot("volplot", enrichplot::volplot(res),
             paint = paint_scale(c("color", "fill"), reverse = FALSE))
    
    # goplot only makes sense for GO results
    ont <- tryCatch(res@ontology, error = function(e) NA_character_)
    if (isTRUE(ont %in% c("BP", "MF", "CC"))){
      add_plot("goplot", enrichplot::goplot(res),
               paint = paint_scale(c("color", "fill")))
    }
  }
  
  ###############
  # GSEA PLOTS
  ###############
  
  if (is_gsea){
    
    add_plot("ridgeplot", enrichplot::ridgeplot(res, showCategory = n_cat),
             paint = paint_scale("fill"))
    add_plot("gseaplot", enrichplot::gseaplot(res, geneSetID = 1,
                                              title = df$Description[1]))
    # gseaplot2: the colour of the running score line is an argument of the function
    add_plot("gseaplot2", enrichplot::gseaplot2(res, geneSetID = 1,
                                                title = df$Description[1]),
             paint = function(p){
               enrichplot::gseaplot2(res, geneSetID = 1, title = df$Description[1],
                                     color = set_cols(1))
             })
    
    if (n_sets > 1){
      # FIX ME on 20261209: check that gseaplot2() accepts one colour per gene set in 'color'
      add_plot("gseaplot2_multi", enrichplot::gseaplot2(res, geneSetID = seq_len(n_sets),
                                                        pvalue_table = TRUE),
               paint = function(p){
                 enrichplot::gseaplot2(res, geneSetID = seq_len(n_sets),
                                       pvalue_table = TRUE, color = set_cols(n_sets))
               })
    }
    
    # One gsearank per gene set (all of them are selected with "gsearank")
    for (i in seq_len(n_sets)){
      add_plot(paste0("gsearank_", i),
               enrichplot::gsearank(res, i, title = df$Description[i]),
               group = "gsearank")
    }
    
    # Top NES positive and negative sets for hplot
    pos  <- head(df$ID[order(-df$NES)][df$NES[order(-df$NES)] > 0], 10)
    neg  <- head(df$ID[order(df$NES)][df$NES[order(df$NES)] < 0], 10)
    sets <- c(pos, neg)
    if (length(sets) > 0){
      add_plot("hplot", enrichplot::hplot(res, geneSetID = sets),
               paint = paint_scale("fill", reverse = FALSE))
    }
    
    # Barplot of NES (enrichplot has no barplot for gseaResult)
    add_plot("barplot_nes", gsea_barplot(df, n_cat, cols = palette_cols))
  }
  
  ###############
  # SAVING PLOTS
  ###############
  
  if (length(plot_list) == 0){
    warning(tag, "No plot could be generated", call. = FALSE)
  }
  
  if (!is.null(dir)){
    # the KEGG pathway plots are already saved as svg
    png_plots <- names(plot_list)[!startsWith(names(plot_list), "kegg_")]
    for (nm in png_plots){
      file <- file.path(dir, paste0(gsub("[^A-Za-z0-9._-]", "_", nm), ".png"))
      
      # ggsave first. If the object is not supported, draw it in a png device
      tryCatch(
        quiet_ggplot(ggplot2::ggsave(file, plot_list[[nm]], width = 10, height = 8, dpi = 300)), 
        error = function(e){
          tryCatch({
            grDevices::png(file, width = 10, height = 8, units = "in", res = 300)
            on.exit(grDevices::dev.off(), add = TRUE)
            quiet_ggplot(print(plot_list[[nm]])) 
          }, error = function(e2){
            warning(tag, "Plot '", nm, "' could not be saved: ", conditionMessage(e2),
                    call. = FALSE)
            set_status(nm, "error", paste0("could not be saved: ", conditionMessage(e2)))
          })
        }
      )
    }
  }
  
  #########
  # RETURN
  #########
  
  # Summary in the console: every plot not generated in its own line (the name of the result is already in the header
  # printed by functional_analysis())
  lines_of <- function(v) paste0("\n  - ", v, collapse = "")
  
  plots_ok  <- names(plot_list)
  plots_na  <- plot_status$plot[plot_status$status == "not_applicable"]
  plots_bad <- plot_status$plot[plot_status$status %in% c("error", "missing_package")]
  
  # The plots generated are only counted; the ones not applicable and the ones that failed are listed
  message(length(plots_ok), " plots generated",
          if (length(plots_na) > 0) paste0("\n", length(plots_na), " not applicable to these data:", lines_of(plots_na)),
          if (length(plots_bad) > 0) paste0("\n", length(plots_bad), " failed:", lines_of(plots_bad)))
  
  attr(plot_list, "plot_status") <- plot_status
  
  # the updated se_track (tables and record of the KEGG plots), if there is one
  if (!is.null(se_out)) attr(plot_list, "se_track") <- se_out
  
  return(plot_list)
}

#' Venn diagram of two to seven sets
#'
#' @param sets named list of vectors, e.g. `list(Spectronaut = vector_a, NADIA = vector_b)`
#' @param title title of the plot
#' @param font font family of the texts (which has to be installed in the computer).
#'   By default it is taken from `getOption("PROA.font")`. If it is `NULL`, the font of the graphics device is used.
#' @param low,high colours of the regions with the lowest and the highest counts. FIX ME: specify which colours are allowed.
#' @param file path of the file to export the plot to. `NULL` (default) does not export it
#' @param format format of the exported file: `"svg"` (default), `"png"`, `"pdf"` or `"tiff"`
#' @param width,height size of the exported file, in inches
#' @param dpi resolution of the `"png"` and `"tiff"` files
#' @param interactive if `TRUE` an interactive widget is returned. If ggiraph package is not installed, a static plot is returned. 
#'   The exported `file` is always the static plot.
#' @param items named character vector used to write the elements in the tooltips (names: the elements of `sets`, values: what is
#'   shown, e.g. the gene names). By default, the elements themselves
#' @param max_items maximum number of elements written in the tooltip of each region
#' @param click only with `interactive = TRUE`. 
#'
#' @return a `ggplot` object (a `girafe` widget if `interactive = TRUE`).
#'
#' @examples
#' # The font can be set once for the whole session
#' # options(PROA.font = "Montserrat")
#' venn_plot(list(A = 1:10, B = 6:15), title = "Example")
#'
#' @export
venn_plot <- function(sets, title = NULL, font = getOption("PROA.font"), low = "#E3F4F1", high = "#3A9E9B",
                      file = NULL, format = c("svg", "png", "pdf", "tiff"),
                      width = 7, height = 5.5, dpi = 300,
                      interactive = FALSE, items = NULL, max_items = 5, click = NULL){

  ################
  # CHECKING ARGS
  ################

  stopifnot("'sets' has to be a named list of 2 to 7 vectors" =
              is.list(sets) && length(sets) >= 2 && length(sets) <= 7 && !is.null(names(sets)),
            "'font' has to be NULL or a single character string" =
              is.null(font) || (is.character(font) && length(font) == 1),
            "'file' has to be NULL or a single character string" =
              is.null(file) || (is.character(file) && length(file) == 1),
            "'interactive' has to be TRUE or FALSE" = isTRUE(interactive) || isFALSE(interactive),
            "'max_items' has to be a number greater than 0" =
              is.numeric(max_items) && length(max_items) == 1 && max_items >= 1,
            "'click' has to be NULL or a single character string" =
              is.null(click) || (is.character(click) && length(click) == 1 && !is.na(click)))
  format <- match.arg(format)

  # Without ggiraph the static plot is returned
  if (interactive && !requireNamespace("ggiraph", quietly = TRUE)){
    warning("Package 'ggiraph' is needed for the interactive Venn diagram and it is not installed: ",
            "install it with install.packages(\"ggiraph\"). The static plot is returned", call. = FALSE)
    interactive <- FALSE
  }

  needed <- c("ggVennDiagram", "ggplot2",
              if (!is.null(font)) c("sysfonts", "showtext", "systemfonts"),
              if (!is.null(file) && format == "svg") "svglite")
  missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0){
    warning("Venn diagram not drawn. Packages not installed: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
    return(invisible(NULL))
  }

  sets <- lapply(sets, function(x) unique(as.character(x[!is.na(x)])))

  #####################
  # PREPARING THE FONT
  #####################

  family <- ""
  if (!is.null(font)){
    available <- font %in% sysfonts::font_families()

    # The font is searched among the installed ones and registered from its files
    if (!available){
      installed <- systemfonts::system_fonts()
      installed <- installed[tolower(installed$family) == tolower(font), ]

      if (nrow(installed) > 0){
        face <- function(style){
          path <- installed$path[installed$style %in% style]
          if (length(path) > 0) path[1] else NULL
        }
        regular <- face(c("Regular", "Book"))
        if (is.null(regular)){
          regular <- installed$path[order(installed$italic, installed$weight != "normal", installed$width != "normal")][1]
        }

        sysfonts::font_add(font, regular = regular, bold = face("Bold"))
        available <- TRUE
      } else {
        warning("Font '", font, "' is not installed in this computer: the default font is used", call. = FALSE)
      }
    }

    if (available){
      family <- font
      showtext::showtext_auto()
    }
  }

  ######################
  # DRAWING THE DIAGRAM
  ######################

  if (length(unlist(sets)) == 0){

    p <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = "No items in any of the sets", family = family)

  } else {

    venn_data  <- ggVennDiagram::process_data(ggVennDiagram::Venn(sets))
    regions    <- as.data.frame(ggVennDiagram::venn_regionedge(venn_data))
    counts     <- as.data.frame(ggVennDiagram::venn_regionlabel(venn_data))
    set_labels <- as.data.frame(ggVennDiagram::venn_setlabel(venn_data))

    # The border of each region has the colour of its fill, 30 % darker
    limits   <- range(regions$count)
    position <- if (diff(limits) == 0) rep(0.5, nrow(regions)) else (regions$count - limits[1]) / diff(limits)
    inside   <- grDevices::colorRamp(c(low, high))(position)
    regions$border <- grDevices::rgb(inside * 0.7, maxColorValue = 255)

    # Tooltip of each region (only the interactive plot): its sets, its number of elements and some of them
    if (interactive){
      region_items <- tryCatch(as.data.frame(ggVennDiagram::venn_region(venn_data)), error = function(e) NULL)
      esc <- function(x) htmltools::htmlEscape(as.character(x))
      # Name of a region: the names of its sets joined with "/"
      region_nm <- function(i){
        k <- if (is.null(region_items)) NA_integer_ else match(i, region_items$id)
        if (!is.na(k) && "name" %in% names(region_items)) region_items$name[k]
        else if ("name" %in% names(regions)) regions$name[regions$id == i][1] else as.character(i)
      }
      tip <- vapply(unique(regions$id), function(i){
        k     <- if (is.null(region_items)) NA_integer_ else match(i, region_items$id)
        elems <- if (is.na(k)) character(0) else as.character(unlist(region_items$item[[k]]))
        shown <- if (is.null(items)) elems else ifelse(is.na(items[elems]), elems, items[elems])
        shown <- sort(unique(as.character(shown)))
        nm    <- region_nm(i)
        paste0("<b>", esc(gsub("/", " & ", nm, fixed = TRUE)), "</b><br/>", length(elems), " in this region",
               if (length(shown) > 0) paste0("<br/>", esc(paste(utils::head(shown, max_items), collapse = ", ")),
                                             if (length(shown) > max_items) paste0("<br/>... and ", length(shown) - max_items, " more")))
      }, character(1))
      regions$tooltip <- tip[match(regions$id, unique(regions$id))]
      count_id        <- if ("id" %in% names(counts)) counts$id else regions$id[match(counts$name, regions$name)]
      counts$tooltip  <- tip[match(count_id, unique(regions$id))]
      counts$id       <- count_id

      # JavaScript of the click (the sets of the region, in alphabetical order and joined with " & "; the quotes and the
      # backslashes are escaped, because the text is written between single quotes)
      if (!is.null(click)){
        key <- vapply(unique(regions$id), function(i){
          key <- paste(sort(strsplit(region_nm(i), "/", fixed = TRUE)[[1]]), collapse = " & ")
          key <- gsub("\\", "\\\\", key, fixed = TRUE)
          gsub("'", "\\'", key, fixed = TRUE)
        }, character(1))
        js              <- vapply(key, function(k) gsub("{region}", k, click, fixed = TRUE), character(1))
        regions$onclick <- js[match(regions$id, unique(regions$id))]
        counts$onclick  <- js[match(counts$id, unique(regions$id))]
      }
    }

    polygon_layer <- if (interactive && !is.null(click)){
      ggiraph::geom_polygon_interactive(ggplot2::aes(x = .data$X, y = .data$Y, group = .data$id, fill = .data$count,
                                                     colour = .data$border, tooltip = .data$tooltip,
                                                     data_id = .data$id, onclick = .data$onclick),
                                        data = regions, linewidth = 0.9)
    } else if (interactive){
      ggiraph::geom_polygon_interactive(ggplot2::aes(x = .data$X, y = .data$Y, group = .data$id, fill = .data$count,
                                                     colour = .data$border, tooltip = .data$tooltip,
                                                     data_id = .data$id),
                                        data = regions, linewidth = 0.9)
    } else {
      ggplot2::geom_polygon(ggplot2::aes(x = .data$X, y = .data$Y, group = .data$id,
                                         fill = .data$count, colour = .data$border),
                            data = regions, linewidth = 0.9)
    }
    count_layer <- if (interactive && !is.null(click)){
      ggiraph::geom_text_interactive(ggplot2::aes(x = .data$X, y = .data$Y, label = .data$count,
                                                  tooltip = .data$tooltip, onclick = .data$onclick),
                                     data = counts, family = family, size = 4.5)
    } else if (interactive){
      # no data_id: the tooltip works but the text is not highlighted when the mouse is over it
      ggiraph::geom_text_interactive(ggplot2::aes(x = .data$X, y = .data$Y, label = .data$count,
                                                  tooltip = .data$tooltip),
                                     data = counts, family = family, size = 4.5)
    } else {
      ggplot2::geom_text(ggplot2::aes(x = .data$X, y = .data$Y, label = .data$count),
                         data = counts, family = family, size = 4.5)
    }

    p <- ggplot2::ggplot() +
      polygon_layer +
      ggplot2::geom_text(ggplot2::aes(x = .data$X, y = .data$Y, label = .data$name),
                         data = set_labels, family = family, fontface = "bold", size = 4.5) +
      count_layer +
      ggplot2::scale_fill_gradient(low = low, high = high, name = "Count") +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.2)) +
      ggplot2::coord_equal(clip = "off")
  }

  p <- p +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_family = family) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 18, face = "bold", hjust = 0.5,
                                                      margin = ggplot2::margin(b = 12)),
                   plot.title.position = "plot")

  #################
  # EXPORTING PLOT
  #################

  if (!is.null(file)){
    path <- paste0(tools::file_path_sans_ext(file), ".", format)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)

    # showtext needs the resolution of the file for the bitmap formats; the previous one is restored
    if (family != "" && format %in% c("png", "tiff")){
      old_opts <- showtext::showtext_opts(dpi = dpi)
      on.exit(showtext::showtext_opts(old_opts), add = TRUE)
    }

    ggplot2::ggsave(path, plot = p, device = format, width = width, height = height, dpi = dpi, bg = "white")
  }

  ###########################
  # INTERACTIVE WIDGET
  ###########################

  if (interactive && length(unlist(sets)) > 0){
    # showtext (static plots) is stopped while the widget is drawn: ggiraph reads the fonts from systemfonts
    if (family != ""){
      showtext::showtext_auto(FALSE)
      on.exit(showtext::showtext_auto(TRUE), add = TRUE)
    }
    p <- ggiraph::girafe(ggobj = p, width_svg = width, height_svg = height,
                         options = list(
                           ggiraph::opts_tooltip(css = paste0("background:#FFFFFF;color:#2C2C2A;border:1px solid #12908E;",
                                                              "border-radius:4px;padding:6px 8px;font-size:12px;"),
                                                 use_fill = FALSE),
                           ggiraph::opts_hover(css = paste0("stroke:#0B6E6B;stroke-width:3px;", if (!is.null(click)) "cursor:pointer;")),
                           ggiraph::opts_sizing(rescale = TRUE, width = 1),
                           # no PNG button: FIX ME: activate it!!! the figures are downloaded only as svg (button of the report)
                           ggiraph::opts_toolbar(saveaspng = FALSE, hidden = "saveaspng")))
  }

  p
}

#' Proteins shared between enrichment analyses
#'
#' Venn diagram of the proteins that belong to some enriched term of each enrichment result given, to see which
#' proteins are shared between the enrichments (for example GO BP, KEGG and WikiPathways). It does not need `se_track`:
#' it only needs the results.
#'
#' Each database identifies the genes with different IDs (EntrezID for GO and WikiPathways, UniProt for KEGG and MKEGG,
#' gene names for Pathway Commons). To compare them, give `DEPs`: the IDs of each result are searched in the column of
#' `DEPs` that its database uses and the sets are made of `Protein.IDs`. Without `DEPs` the IDs of the results are
#' compared as they are, which only makes sense if all the results use the same IDs.
#'
#' @param results named list of `enrichResult` / `gseaResult` objects (for example `ora_all`, or some of its elements).
#'   Between 2 and 7. Its names are the names of the sets
#' @param DEPs data.frame with the DEPs (`NULL` as default). It needs the columns `Protein.IDs` and, according to the
#'   databases of `results`, `EntrezID` and / or `Gene.Names`
#' @param comparison name of the comparison (`NULL` as default). With `DEPs`, only the significant proteins (`Change`
#'   Up or Down) of this comparison are used (`DEPs` needs the columns `Comparison` and `Change`). It is also removed from
#'   the end of the names of the sets
#' @param interactive if `TRUE`, the list also has the interactive Venn (`interactive`, a `ggiraph` widget) that shows, for
#'   each region, up to `max_items` gene names (`Gene.Names` of `DEPs`; the IDs if they are not given). It needs `ggiraph`
#' @param max_items maximum number of genes written in the tooltip of each region
#' @param ... other arguments of `venn_plot()` (`title`, `font`, `low`, `high`, `file`, `format`, `width`, `height`, `dpi`, and `click`, the
#'   JavaScript that is run when a region of the interactive diagram is clicked)
#'
#' @return A list with:
#' \itemize{
#'   \item `plot`: the `ggplot` of `venn_plot()`.
#'   \item `interactive`: the interactive widget (only if `interactive = TRUE` and `ggiraph` is installed, `NULL` if not).
#'   \item `proteins`: data.frame with one row per protein (or ID) that is in some set: `ID` (the `Protein.IDs` if `DEPs`
#'     was given), `Gene.Names` (only with `DEPs`), one logical column per set and `n_sets` (number of sets where it is).
#'     Ordered from the most shared to the least.
#'   \item `shared`: the IDs that are in all the sets.
#' }
#'
#' @examples
#' # enrichment_venn(ora_all[c("GO_BP_MTA_48h", "KEGG_MTA_48h")], DEPs = spectronaut_DEPs, comparison = "MTA_48h")
#'
#' @export
enrichment_venn <- function(results, DEPs = NULL, comparison = NULL, interactive = FALSE, max_items = 5, ...){

  ################
  # CHECKING ARGS
  ################

  is_res <- is.list(results) && length(results) > 0 &&
    all(vapply(results, function(x) methods::is(x, "enrichResult") || methods::is(x, "gseaResult"), logical(1)))
  if (!is_res){
    stop("'results' must be a named list of 'enrichResult' or 'gseaResult' objects")
  }
  if (is.null(names(results)) || any(names(results) == "") || anyDuplicated(names(results)) > 0){
    stop("'results' must have a different name for each element")
  }
  if (length(results) < 2 || length(results) > 7){
    stop("Between 2 and 7 results are needed and there are ", length(results))
  }
  if (!is.null(comparison) && (!is.character(comparison) || length(comparison) != 1)){
    stop("'comparison' must be NULL or a single name")
  }

  ##############################
  # SELECTING PROTEINS OF TERMS
  ##############################

  if (!is.null(DEPs)){

    DEPs <- as.data.frame(DEPs)
    if (!("Protein.IDs" %in% names(DEPs))){
      stop("'DEPs' needs the column 'Protein.IDs'")
    }

    # Only the significant proteins of the comparison
    if (!is.null(comparison)){
      if (!all(c("Comparison", "Change") %in% names(DEPs))){
        stop("'DEPs' needs the columns 'Comparison' and 'Change' to select the comparison")
      }
      DEPs <- .select_significants(DEPs, comparison)
      if (nrow(DEPs) == 0){
        stop("There are no significant proteins in the comparison '", comparison, "'")
      }
    }

    sets <- .annotated_lists(DEPs, results)$annotated

  } else {

    # Without DEPs the IDs of each result are compared as they are
    sets <- lapply(results, function(x) .select_annotated(x)$genes)

    keytypes <- unique(vapply(results, function(x) .ontology_id_column(.res_ontology(x)), character(1)))
    if (length(keytypes) > 1){
      warning("The results use different IDs (", paste(keytypes, collapse = ", "), "): the sets do not share IDs, ",
              "so the Venn is not meaningful. Give 'DEPs' to compare them by protein", call. = FALSE)
    }
  }

  # Name of each set: the comparison is removed from its end
  set_names <- names(results)
  if (!is.null(comparison)){
    suffix   <- paste0("_", comparison)
    has_suff <- endsWith(set_names, suffix)
    set_names[has_suff] <- substr(set_names[has_suff], 1, nchar(set_names[has_suff]) - nchar(suffix))
  }
  names(sets) <- set_names

  ###################
  # BUILDING TABLE
  ###################

  all_ids    <- unique(unlist(sets, use.names = FALSE))
  membership <- as.data.frame(lapply(sets, function(x) all_ids %in% x), check.names = FALSE)
  membership$n_sets <- rowSums(membership)

  proteins <- data.frame(ID = all_ids, stringsAsFactors = FALSE)
  if (!is.null(DEPs) && "Gene.Names" %in% names(DEPs)){
    proteins$Gene.Names <- DEPs$Gene.Names[match(all_ids, DEPs$Protein.IDs)]
  }
  proteins <- cbind(proteins, membership)
  proteins <- proteins[order(-proteins$n_sets, proteins$ID), , drop = FALSE]
  rownames(proteins) <- NULL

  shared <- Reduce(intersect, sets)
  if (is.null(shared)) shared <- character(0)

  ################
  # DRAWING VENN
  ################

  args <- list(...)
  if (is.null(args$title)){
    args$title <- paste0("Proteins in enriched terms", if (!is.null(comparison)) paste0(": ", comparison))
  }
  plot <- do.call(venn_plot, c(list(sets = sets), args))

  # Interactive version: the tooltip shows the gene names (the first one of each protein group)
  widget <- NULL
  if (interactive){
    labels <- proteins$ID
    if ("Gene.Names" %in% names(proteins)){
      first  <- trimws(sub(";.*$", "", as.character(proteins$Gene.Names)))
      labels <- ifelse(is.na(first) | !nzchar(first), proteins$ID, first)
    }
    args$file <- NULL
    widget <- do.call(venn_plot, c(list(sets = sets), args,
                                   list(interactive = TRUE, items = stats::setNames(labels, proteins$ID),
                                        max_items = max_items)))
    if (!inherits(widget, "girafe")) widget <- NULL
  }

  list(plot = plot, interactive = widget, proteins = proteins, shared = shared)
}

##############################
# TREEPLOT ARGUMENTS (HELPER)
##############################

# enrichplot::treeplot() changed its text/offset arguments between versions
# ('fontsize' -> 'leave_fontsize' + 'clade_fontsize'; 'offset'/'hexpand' -> 'offset.params'),
# so only the arguments accepted by the installed version are passed.
# They can be overridden with options(PROA.treeplot = list(fontsize = 3, offset = 2, hexpand = 0.5, wrap = 20)).
.treeplot_args <- function(res, n_cat){
  
  user <- getOption("PROA.treeplot", list())
  get_opt <- function(name, default) if (!is.null(user[[name]])) user[[name]] else default
  
  fn <- tryCatch(utils::getFromNamespace("treeplot.enrichResult", "enrichplot"),
                 error = function(e) NULL)
  fm <- if (is.null(fn)) character() else names(formals(fn))
  
  fontsize <- get_opt("fontsize", 3)    # size of term and cluster labels
  offset   <- get_opt("offset", 2)      # distance between terms and cluster bar/label (relative)
  hexpand  <- get_opt("hexpand", 0.5)   # extra room on the right so the cluster labels are not cut
  wrap     <- get_opt("wrap", 25)       # wrap length of cluster labels
  
  args <- list(res, showCategory = n_cat)
  
  # text size
  if (all(c("leave_fontsize", "clade_fontsize") %in% fm)){
    args$leave_fontsize <- fontsize
    args$clade_fontsize <- fontsize
  } else if ("fontsize" %in% fm){
    args$fontsize <- fontsize
  }
  
  # distances
  if ("offset" %in% fm) args$offset <- ggplot2::rel(offset)
  if ("hexpand" %in% fm) args$hexpand <- hexpand
  if (!any(c("offset", "hexpand") %in% fm) && "offset.params" %in% fm)
    args$offset.params <- list(bar_tree = ggplot2::rel(offset), tiplab = ggplot2::rel(1),
                               extend = 0.3, hexpand = hexpand)
  
  # wrapping of cluster labels
  if ("label_format_cladelab" %in% fm) args$label_format_cladelab <- wrap
  
  args
}

#' Colours of a palette
#'
#' Converts the `palette` argument (a palette name of RColorBrewer or of [grDevices::hcl.pals()], or a vector of at least
#' two colours) into a vector of colours.
#'
#' @param palette `NULL`, the name of a palette or a vector of colours.
#' @return A vector of colours, or `NULL` if `palette` is `NULL`.
#' @noRd
.palette_colours <- function(palette){
  palette_cols <- NULL
  
  if (!is.null(palette)){
    
    if (!is.character(palette) || anyNA(palette)){
      stop("'palette' must be NULL, a palette name or a vector of colours")
    }
    
    if (length(palette) == 1){
      
      # A single value must be the name of a palette
      brewer_info <- NULL
      if (requireNamespace("RColorBrewer", quietly = TRUE)){
        brewer_info <- RColorBrewer::brewer.pal.info
      }
      hcl_names <- grDevices::hcl.pals()
      
      if (!is.null(brewer_info) && palette %in% rownames(brewer_info)){
        if (brewer_info[palette, "category"] == "qual"){
          warning("'", palette, "' is a qualitative palette: it is not ideal for ",
                  "continuous colour scales", call. = FALSE)
        }
        palette_cols <- RColorBrewer::brewer.pal(brewer_info[palette, "maxcolors"], palette)
      } else if (tolower(palette) %in% tolower(hcl_names)){
        hcl_name     <- hcl_names[tolower(hcl_names) == tolower(palette)][1]
        palette_cols <- grDevices::hcl.colors(9, hcl_name)
      } else {
        stop("'palette' has only one value and it is not the name of a palette (RColorBrewer ",
             "or grDevices::hcl.pals()): ", palette, ". To give colours use a vector ",
             "with at least two colours")
      }
      
    } else {
      
      valid <- vapply(palette, function(x){
        !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error")
      }, logical(1))
      if (!all(valid)){
        stop("'palette' has invalid colours: ", paste(palette[!valid], collapse = ", "))
      }
      palette_cols <- palette
    }
    
  }
  palette_cols
}
