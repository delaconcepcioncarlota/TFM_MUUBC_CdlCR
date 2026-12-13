# go_barplots.R

#' Saves the GO barplots of the report as png
#'
#' The barplots of GO that the html report shows as interactive charts (one for each subontology, BP, MF and CC, and the
#' one with the three together) are also drawn as static plots with the same data and colours and saved in `dir`, so they
#' are in the folder `pics/` of the zip. For each analysis (ORA / GSEA) and comparison, up to four files are saved:
#' `<analysis>_<comparison>_BP.png`, `_MF.png`, `_CC.png` and `_BP_MF_CC.png`.
#'
#' @param enrichment_data named list of results (`enrichResult` / `gseaResult`), as in `metadata(se_track)$results`.
#' @param enr_index data.frame of [parse_enrichment_names()] with the results to plot.
#' @param n_terms number of terms of each barplot (the most significant ones).
#' @param dir folder where the png files are saved (it is created if it does not exist).
#'
#' @return Character vector with the files saved (invisibly).
#'
#' @keywords internal

.save_go_barplots <- function(enrichment_data, enr_index, n_terms, dir){

  ################
  # CHECKING ARGS
  ################

  rows <- enr_index[enr_index$db == "GO", , drop = FALSE]
  if (nrow(rows) == 0) return(invisible(character(0)))

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  #####################
  # SETTINGS OF THE PLOTS
  #####################

  # The same colours as the charts of the report: one colour scale for each subontology and one colour for each one in the joint plot
  pal        <- list(BP = c("#FCBBA1", "#B2182B"), MF = c("#C6DBEF", "#08519C"), CC = c("#C7E9C0", "#006D2C"))
  cols       <- c(BP = "#12908E", MF = "#F28E2B", CC = "#2F5D9E")
  names_onto <- c(BP = "Biological Process", MF = "Molecular Function", CC = "Cellular Component")

  safe    <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)
  shorten <- function(x) ifelse(nchar(x) > 55, paste0(substr(x, 1, 52), "..."), x)

  files <- character(0)

  ###########################
  # ONE PLOT PER SUBONTOLOGY
  ###########################

  for (a in unique(rows$analysis)){
    for (cmp in unique(rows$comparison[rows$analysis == a])){

      rr <- rows[rows$analysis == a & rows$comparison == cmp, , drop = FALSE]
      ds <- list()

      for (o in intersect(names(pal), rr$ontology)){
        d <- as.data.frame(enrichment_data[[rr$name[rr$ontology == o][1]]])
        if (nrow(d) == 0) next

        d              <- head(d[order(d$p.adjust), , drop = FALSE], n_terms)
        xlab           <- if ("Count" %in% names(d)) "Count" else "Set size"
        d$value        <- if ("Count" %in% names(d)) d$Count else d$setSize
        d$significance <- -log10(d$p.adjust)
        d$onto         <- o
        ds[[o]]        <- d[, c("ID", "Description", "p.adjust", "value", "significance", "onto")]

        d$Description <- factor(d$Description, levels = rev(unique(d$Description)))
        p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[["value"]], y = .data[["Description"]],
                                             fill = .data[["significance"]])) +
          ggplot2::geom_col() +
          ggplot2::scale_fill_gradient(low = pal[[o]][1], high = pal[[o]][2], name = "-log10(p.adjust)") +
          ggplot2::scale_y_discrete(labels = shorten) +
          ggplot2::labs(x = xlab, y = NULL, title = paste0(names_onto[[o]], " (", o, ")"),
                        subtitle = paste(a, cmp)) +
          ggplot2::theme_bw()

        file <- file.path(dir, paste0(safe(paste(a, cmp, o, sep = "_")), ".png"))
        ggplot2::ggsave(file, p, width = 9, height = max(3.5, 0.3 * nrow(d) + 2), dpi = 300)
        files <- c(files, file)
      }

      ####################################
      # THE THREE SUBONTOLOGIES TOGETHER
      ####################################

      if (length(ds) == 0) next

      all_d <- do.call(rbind, ds)
      cats  <- make.unique(as.character(all_d$Description))
      all_d$label <- factor(cats, levels = rev(cats))
      all_d$onto  <- factor(all_d$onto, levels = names(cols))

      p <- ggplot2::ggplot(all_d, ggplot2::aes(x = .data[["value"]], y = .data[["label"]], fill = .data[["onto"]])) +
        ggplot2::geom_col() +
        ggplot2::scale_fill_manual(values = cols, breaks = names(ds),
                                   labels = paste0(names_onto[names(ds)], " (", names(ds), ")"), name = NULL) +
        ggplot2::scale_y_discrete(labels = shorten) +
        ggplot2::labs(x = xlab, y = NULL, title = "Biological Process, Molecular Function and Cellular Component",
                      subtitle = paste(a, cmp)) +
        ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "top")

      file <- file.path(dir, paste0(safe(paste(a, cmp, paste(names(ds), collapse = "_"), sep = "_")), ".png"))
      ggplot2::ggsave(file, p, width = 9, height = max(4, 0.3 * nrow(all_d) + 2), dpi = 300)
      files <- c(files, file)
    }
  }

  invisible(files)
}