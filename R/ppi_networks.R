# ppi_networks.R
#
#' Draw the PPI networks of the proteins searched in STRING
#'
#' For each protein saved by [protein_interactors()] in `se_track` a network is drawn with the
#' searched protein, its interactors and the interactions among all of them. The style
#' is the one of [pathways_graphs()]: rounded boxes coloured with the logFC (red up, blue
#' down), dashed grey border for the proteins that are not in the data and an asterisk
#' (`*`) in the label of the interactors that belong to an enriched term. The thickness
#' of the edges depends on the STRING score.
#'
#' @param se_track SummarizedExperiment where [protein_interactors()] was run (the DEPs are taken from its assay "DEPs").
#' @param dir folder where the files are saved (it is created if it does not exist).
#' @param comparison comparison(s) to draw (`NULL`, all of them).
#' @param file_format format of the files (`"svg"` by default).
#' @param seed seed of the layout, to get the same figure every time.
#' @param verbose if `TRUE` messages are shown.
#'
#' @return A named character vector with the path of each file (`NA` if the figure could
#'   not be saved). The proteins without PPIs (`interactors_table` is `NULL`) have no network and are not included. The `ggplot` objects are in `attr(x, "plots")`.
#'
#' @export

ppi_networks <- function(se_track, dir, comparison = NULL, file_format = "svg", seed = 1, verbose = TRUE){
  
  ################
  # CHECKING ARGS
  ################
  
  ppi_results <- get_PPIs(se_track, comparison)
  DEPs_data <- .get_DEPs(se_track)
  # Only the proteins with PPIs can be drawn
  ppi_results <- ppi_results[vapply(ppi_results, function(x) !is.null(x$interactors_table), logical(1))]
  
  if (!is.data.frame(DEPs_data) ||
      !all(c("Protein.IDs", "Gene.Names", "Comparison", "logFC") %in% names(DEPs_data))){
    stop("'DEPs_data' must be a data.frame with the columns 'Protein.IDs', 'Gene.Names', 'Comparison' and 'logFC'")
  }
  if (!is.character(dir) || length(dir) != 1){
    stop("'dir' must be a single path")
  }
  
  needed <- c("igraph", "ggplot2", "scales")
  if (file_format == "svg") needed <- c(needed, "svglite")
  not_installed <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(not_installed) > 0){
    warning("Install the missing packages to draw the PPI networks: install.packages(c(",
            paste0("'", not_installed, "'", collapse = ", "), "))", call. = FALSE)
    return(stats::setNames(rep(NA_character_, length(ppi_results)), names(ppi_results)))
  }
  
  if (length(ppi_results) == 0){
    return(character(0))
  }
  
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  
  font <- .set_font()
  
  ##########################
  # DRAWING EACH NETWORK
  ##########################
  
  files <- stats::setNames(rep(NA_character_, length(ppi_results)), names(ppi_results))
  plots <- list()
  
  for (name in names(ppi_results)){
    
    res <- ppi_results[[name]]
    DEPs_comp <- DEPs_data[DEPs_data$Comparison == res$comparison, , drop = FALSE]
    limit <- max(abs(DEPs_comp$logFC), na.rm = TRUE)
    
    p <- tryCatch(.plot_ppi(res, DEPs_comp, .fill_palette(limit), font, seed),
                  error = function(e){
                    warning("PPI network of '", name, "' could not be drawn: ",
                            conditionMessage(e), call. = FALSE)
                    NULL
                  })
    if (is.null(p)){
      next
    }
    
    plots[[name]] <- p
    files[[name]] <- .save_plot(p, name, dir, file_format, verbose)
  }
  
  attr(files, "plots") <- plots
  
  return(files)
}


#' Draw the network of one protein
#'
#' @param res one element of the list returned by [protein_interactors()].
#' @param DEPs_comp rows of the DEPs table of the comparison.
#' @param pal output of `.fill_palette()`.
#' @param font font family.
#' @param seed seed of the layout.
#'
#' @return A `ggplot` object with the attribute `size_in` (width and height in inches).
#'
#' @keywords internal

.plot_ppi <- function(res, DEPs_comp, pal, font, seed = 1){
  
  ###############
  # BUILDING NODES
  ###############
  
  tab <- res$interactors_table
  query <- res$gene
  
  # logFC of the searched protein
  query_row <- DEPs_comp[DEPs_comp$Protein.IDs == res$protein, , drop = FALSE]
  query_logFC <- if (nrow(query_row) > 0) query_row$logFC[1] else NA_real_
  
  nodes <- data.frame(node_id = c(query, tab$Interactor),
                      logFC = c(query_logFC, tab$logFC),
                      in_data = c(!is.na(query_logFC), tab$In_data),
                      enriched = c(FALSE, !is.na(tab$Enriched_terms)),
                      is_query = c(TRUE, rep(FALSE, nrow(tab))),
                      stringsAsFactors = FALSE)
  nodes <- nodes[!duplicated(nodes$node_id), , drop = FALSE]
  nodes$label <- paste0(nodes$node_id, ifelse(nodes$enriched, "*", ""))
  
  ###############
  # BUILDING EDGES
  ###############
  
  edges <- data.frame(from = character(), to = character(), score = numeric(),
                      stringsAsFactors = FALSE)
  
  if (!is.null(res$network) && nrow(res$network) > 0){
    edges <- rbind(edges, data.frame(from = as.character(res$network$preferredName_A),
                                     to = as.character(res$network$preferredName_B),
                                     score = res$network$score, stringsAsFactors = FALSE))
  }
  # Interactions of the searched protein (they are also in the network, but if the call failed they are needed)
  edges <- rbind(edges, data.frame(from = query, to = tab$Interactor,
                                   score = tab$Score, stringsAsFactors = FALSE))
  
  edges <- edges[edges$from %in% nodes$node_id & edges$to %in% nodes$node_id &
                   edges$from != edges$to, , drop = FALSE]
  key <- paste(pmin(edges$from, edges$to), pmax(edges$from, edges$to))
  edges <- edges[!duplicated(key), , drop = FALSE]
  
  ###########
  # LAYOUT
  ###########
  
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes[, "node_id", drop = FALSE])
  
  set.seed(seed)
  coords <- if (igraph::vcount(g) > 2) igraph::layout_with_fr(g) else igraph::layout_in_circle(g)
  
  # Box size (map units) depends on the label length
  nodes$width <- pmax(nchar(nodes$label), 4) * 3.2 + 4
  nodes$height <- 8
  
  # The layout is scaled until the closest nodes do not overlap
  d <- as.matrix(stats::dist(coords))
  min_d <- min(d[d > 0])
  scale_factor <- max(nodes$width) * 1.3 / max(min_d, 1e-6)
  nodes$x <- coords[, 1] * scale_factor
  nodes$y <- coords[, 2] * scale_factor
  
  ###############
  # STYLING NODES
  ###############
  
  coloured <- nodes$in_data
  nodes$fill_value <- ifelse(coloured, nodes$logFC, NA_real_)
  nodes$border_col <- ifelse(coloured, "#2C2C2A", "#8A8985")
  nodes$border_lty <- ifelse(coloured, "solid", "dashed")
  fill_hex <- pal$mapper(nodes$fill_value)
  rgb <- grDevices::col2rgb(ifelse(is.na(fill_hex), "#FFFFFF", fill_hex))
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  nodes$text_col <- ifelse(coloured & lum < 0.5, "#FFFFFF", ifelse(coloured, "#2C2C2A", "#6B6A66"))
  
  polys <- do.call(rbind, lapply(seq_len(nrow(nodes)), function(k){
    p <- .rounded_rect(nodes$x[k], nodes$y[k], nodes$width[k], nodes$height[k],
                       r = 0.35 * min(nodes$width[k], nodes$height[k]))
    p$node_id <- nodes$node_id[k]
    p$fill_value <- nodes$fill_value[k]
    p$border_col <- nodes$border_col[k]
    p$border_lty <- nodes$border_lty[k]
    p$lw <- if (nodes$is_query[k]) 1.4 else 0.5
    p
  }))
  
  # Size of the figure and of the text
  xr <- diff(range(c(nodes$x - nodes$width / 2, nodes$x + nodes$width / 2))) + 30
  yr <- diff(range(c(nodes$y - nodes$height / 2, nodes$y + nodes$height / 2))) + 30
  width_in <- min(max(10, xr / 12), 30)
  height_in <- min(max(width_in * yr / xr + 2, 4), 30)

  pt <- min(8, max(3, (width_in / xr * min(nodes$width / (nchar(nodes$label) + 1)) * 72) / 0.72 / 1.2))
  nodes$size_mm <- pt / ggplot2::.pt
  
  ###############
  # PLOTTING
  ###############
  
  edge_data <- data.frame(x = nodes$x[match(edges$from, nodes$node_id)],
                          y = nodes$y[match(edges$from, nodes$node_id)],
                          xend = nodes$x[match(edges$to, nodes$node_id)],
                          yend = nodes$y[match(edges$to, nodes$node_id)],
                          lw = 0.2 + 1.2 * edges$score,
                          stringsAsFactors = FALSE)
  
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edge_data,
                          ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                                       linewidth = .data$lw),
                          colour = "#B4B2A9", lineend = "round") +
    ggplot2::geom_polygon(data = polys,
                          ggplot2::aes(x = .data$x, y = .data$y, group = .data$node_id,
                                       fill = .data$fill_value, colour = .data$border_col,
                                       linetype = .data$border_lty, linewidth = .data$lw)) +
    ggplot2::geom_text(data = nodes,
                       ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                                    colour = .data$text_col, size = .data$size_mm),
                       family = font) +
    ggplot2::scale_fill_gradientn(colours = pal$colours, values = pal$values,
                                  limits = c(-pal$limit, pal$limit), oob = scales::squish,
                                  na.value = "#FFFFFF", name = "logFC",
                                  guide = ggplot2::guide_colourbar(
                                    theme = ggplot2::theme(
                                      legend.key.width = grid::unit(3.5, "cm"),
                                      legend.key.height = grid::unit(0.25, "cm")))) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::scale_linewidth_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = 15)) +
    ggplot2::coord_fixed() +
    # With an ortholog the protein shown is the ortholog, as in the report
    ggplot2::labs(title = if (is.null(res$ortholog)) paste0(query, " (", res$protein, ")")
                          else if (is.na(res$ortholog$Protein.IDs)) query
                          else paste0(query, " (", res$ortholog$Protein.IDs, ")"),
                  subtitle = sprintf(paste0("STRING | %s | interactors: %d, in data: %d | ",
                                            "* in an enriched term | dashed: not in data"),
                                     res$comparison, nrow(tab), sum(tab$In_data))) +
    ggplot2::theme_void(base_size = 11, base_family = font) +
    ggplot2::theme(legend.position = "bottom",
                   legend.direction = "horizontal",
                   legend.title.position = "top",
                   legend.title = ggplot2::element_text(face = "bold", size = 8, hjust = 0.5),
                   legend.text = ggplot2::element_text(size = 7),
                   plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = 0),
                   plot.subtitle = ggplot2::element_text(colour = "#5F5E5A", hjust = 0),
                   plot.margin = ggplot2::margin(10, 10, 10, 10),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  
  attr(p, "size_in") <- c(width_in, height_in)
  
  return(p)
}
