# boxplot_pathways.R
# Interactive boxplots (highcharter) of the proteins that belong to enriched
# pathways, comparing two groups (e.g. CK vs Treatment).
#
# Workflow:
#   1. boxplot_data()               -> selects pathways / proteins and builds tidy data
#   2. boxplot_highchart_pathways() -> draws one interactive panel per protein

#' Check that abundances correspond to the DEPs table
#'
#' Recomputes the log2 fold change (treatment - control) from the abundances
#' for ALL proteins shared with the DEPs table and compares it with the
#' reported logFC. It only warns; it never stops the analysis.
#' The comparison is exact only for simple two-group limma designs; with
#' covariates, batch terms or precision weights small differences are expected,
#' hence the tolerance.
#'
#' @param expr_log2 Matrix proteins x samples, log2 scale.
#' @param metadata Data frame with sample and group columns.
#' @param deps_data DEPs table with protein IDs and logFC.
#' @param control_group,treatment_group Groups defining the comparison.
#' @param tolerance Median absolute difference (log2 units) tolerated.
#' @return Invisibly, a list with the diagnostics.
#' @export
check_abundance_vs_deps <- function(expr_log2,
                                    metadata,
                                    deps_data,
                                    control_group,
                                    treatment_group,
                                    sample_col = "sample",
                                    group_col = "group",
                                    protein_col = "protein",
                                    logfc_col = "logFC",
                                    tolerance = 0.1) {
  
  ##########################
  # MATCHING IDS AND SAMPLES
  ##########################
  ctrl <- metadata[[sample_col]][metadata[[group_col]] == control_group]
  trt <- metadata[[sample_col]][metadata[[group_col]] == treatment_group]
  common <- intersect(rownames(expr_log2), deps_data[[protein_col]])
  if (length(common) == 0) {
    warning("No protein ID is shared between the abundances and the DEPs table. ",
            "The abundances may not correspond to these DEPs.", call. = FALSE)
    return(invisible(NULL))
  }
  frac_common <- length(common) / nrow(deps_data)
  
  ###################
  # RECOMPUTING LOGFC
  ###################
  obs <- rowMeans(expr_log2[common, trt, drop = FALSE], na.rm = TRUE) -
    rowMeans(expr_log2[common, ctrl, drop = FALSE], na.rm = TRUE)
  ref <- deps_data[[logfc_col]][match(common, deps_data[[protein_col]])]
  ok <- is.finite(obs) & is.finite(ref)
  if (sum(ok) < 3) {
    warning("Fewer than 3 proteins can be compared; the check was skipped.", call. = FALSE)
    return(invisible(NULL))
  }
  
  #####################
  # COMPARING WITH DEPS
  #####################
  r <- stats::cor(obs[ok], ref[ok])
  slope <- unname(stats::coef(stats::lm(ref[ok] ~ obs[ok]))[2])
  diffs <- abs(obs[ok] - ref[ok])
  n_na <- sum(is.na(expr_log2[common, c(ctrl, trt), drop = FALSE]))
  
  ###########
  # REPORTING
  ###########
  if (frac_common < 0.9)
    warning(sprintf("Only %.0f%% of the DEPs proteins are in the abundances.",
                    100 * frac_common), call. = FALSE)
  if (n_na > 0)
    warning(n_na, " missing values found in the abundances: they may not be imputed.",
            call. = FALSE)
  if (r < -0.5)
    warning("logFC recomputed from the abundances is negatively correlated with the ",
            "DEPs logFC (r = ", round(r, 3), "): the comparison direction may be inverted.",
            call. = FALSE)
  else if (r < 0.95 || abs(slope - 1) > 0.2 || stats::median(diffs) > tolerance)
    warning(sprintf(paste0("The abundances do not reproduce the DEPs logFC ",
                           "(r = %.3f, slope = %.2f, median |diff| = %.3f). ",
                           "They may not be the normalised and imputed data used ",
                           "for the DEPs, or the model includes covariates."),
                    r, slope, stats::median(diffs)), call. = FALSE)
  
  invisible(list(n_compared = sum(ok), r = r, slope = slope,
                 median_abs_diff = stats::median(diffs),
                 max_abs_diff = max(diffs), n_missing = n_na))
}


#' Select pathways and proteins and prepare the boxplot data
#'
#' @param deps_data Data frame with DEPs (protein ID, logFC, adjusted p-value).
#' @param abundance_data Matrix/data.frame proteins x samples (rownames = protein IDs)
#'   with the normalised and imputed abundances used for the DEPs.
#' @param metadata Data frame with one row per sample (sample and group columns).
#' @param enrichment Enrichment results, one row per pathway. The defaults of the
#'   column arguments follow the clusterProfiler GSEA output
#'   (Description, NES, p.adjust, core_enrichment); change them if yours differ.
#' @param pathways "ALL" or exact pathway names. If names are given, the pathway
#'   filters below are ignored.
#' @param pathways_no If pathways = "ALL", number of pathways kept, ranked by
#'   adjusted p-value and then by |NES|. NULL keeps all.
#' @param pathways_NES If pathways = "ALL": "ALL", "P" (positive NES) or "N" (negative).
#' @param pathways_adjpval If pathways = "ALL": maximum adjusted p-value.
#' @param genes "ALL" or exact protein IDs (restricted to each pathway's proteins).
#' @param genes_no If genes = "ALL", number of proteins per pathway, ranked by adjusted
#'   p-value and then |logFC|. NULL keeps all.
#' @param genes_logFC,genes_adjpval If genes = "ALL": minimum |logFC| and maximum
#'   adjusted p-value of the DEPs table.
#' @param control_group,treatment_group Groups compared. Defaults: first and second
#'   group found in the metadata.
#' @param y_scale "relative" (abundance / mean of the control group, control = 1)
#'   or "log2".
#' @param log2_input Are the abundances already in log2?
#' @param check_abundance Run check_abundance_vs_deps()?
#' @return A list of class "boxplot_data": data, annotation, pathways, params.
#' @export
boxplot_data <- function(deps_data,
                         abundance_data,
                         metadata,
                         enrichment,
                         pathways = "ALL",
                         pathways_no = 5,
                         pathways_NES = c("ALL", "P", "N"),
                         pathways_adjpval = 0.05,
                         genes = "ALL",
                         genes_no = 6,
                         genes_logFC = 1,
                         genes_adjpval = 0.05,
                         control_group = NULL,
                         treatment_group = NULL,
                         y_scale = c("relative", "log2"),
                         log2_input = TRUE,
                         check_abundance = TRUE,
                         tolerance = 0.1,
                         sample_col = "sample",
                         group_col = "group",
                         protein_col = "protein",
                         logfc_col = "logFC",
                         deps_padj_col = "adj.P.Val",
                         pathway_col = "Description",
                         pathway_padj_col = "p.adjust",
                         nes_col = "NES",
                         pathway_genes_col = "core_enrichment",
                         pathway_sep = "/") {
  
  ###############
  # CHECKING ARGS
  ###############
  pathways_NES <- match.arg(pathways_NES)
  y_scale <- match.arg(y_scale)
  
  if (!is.matrix(abundance_data) && !is.data.frame(abundance_data))
    stop("'abundance_data' must be a matrix or data.frame (proteins x samples).")
  abundance_data <- as.matrix(abundance_data)
  if (is.null(rownames(abundance_data)))
    stop("'abundance_data' must have protein IDs as rownames.")
  
  need <- function(df, cols, name) {
    miss <- setdiff(cols, colnames(df))
    if (length(miss) > 0)
      stop("'", name, "' lacks the column(s): ", paste(miss, collapse = ", "))
  }
  need(metadata, c(sample_col, group_col), "metadata")
  need(deps_data, c(protein_col, logfc_col, deps_padj_col), "deps_data")
  need(enrichment, c(pathway_col, pathway_padj_col, nes_col, pathway_genes_col), "enrichment")
  
  if (!all(metadata[[sample_col]] %in% colnames(abundance_data)))
    stop("Some samples of 'metadata' are not columns of 'abundance_data'.")
  if (!is.character(pathways) || length(pathways) == 0)
    stop("'pathways' must be \"ALL\" or a character vector of pathway names.")
  if (!is.character(genes) || length(genes) == 0)
    stop("'genes' must be \"ALL\" or a character vector of protein IDs.")
  for (arg in c("pathways_no", "genes_no")) {
    v <- get(arg)
    if (!is.null(v) && (!is.numeric(v) || length(v) != 1 || v < 1))
      stop("'", arg, "' must be NULL or a positive number.")
  }
  
  all_groups <- unique(as.character(metadata[[group_col]]))
  if (is.null(control_group)) {
    control_group <- all_groups[1]
    message("'control_group' not provided. Using '", control_group, "'.")
  }
  if (is.null(treatment_group)) {
    treatment_group <- setdiff(all_groups, control_group)[1]
    message("'treatment_group' not provided. Using '", treatment_group, "'.")
  }
  if (!all(c(control_group, treatment_group) %in% all_groups) ||
      identical(control_group, treatment_group))
    stop("'control_group' and 'treatment_group' must be two different groups of the metadata.")
  
  metadata <- metadata[metadata[[group_col]] %in% c(control_group, treatment_group), , drop = FALSE]
  ctrl_samples <- metadata[[sample_col]][metadata[[group_col]] == control_group]
  expr <- abundance_data[, metadata[[sample_col]], drop = FALSE]
  expr_log2 <- if (log2_input) expr else log2(expr)
  
  #####################
  # CHECKING ABUNDANCES
  #####################
  if (check_abundance) {
    check_abundance_vs_deps(expr_log2, metadata, deps_data,
                            control_group, treatment_group,
                            sample_col = sample_col, group_col = group_col,
                            protein_col = protein_col, logfc_col = logfc_col,
                            tolerance = tolerance)
  }
  
  ####################
  # SELECTING PATHWAYS
  ####################
  if (identical(pathways, "ALL")) {
    sel <- enrichment[!is.na(enrichment[[pathway_padj_col]]) &
                        enrichment[[pathway_padj_col]] <= pathways_adjpval, , drop = FALSE]
    if (pathways_NES == "P") sel <- sel[sel[[nes_col]] > 0, , drop = FALSE]
    if (pathways_NES == "N") sel <- sel[sel[[nes_col]] < 0, , drop = FALSE]
    sel <- sel[order(sel[[pathway_padj_col]], -abs(sel[[nes_col]])), , drop = FALSE]
    if (!is.null(pathways_no)) sel <- utils::head(sel, pathways_no)
  } else {
    found <- pathways %in% enrichment[[pathway_col]]
    if (any(!found))
      warning("Pathways not found: ", paste(pathways[!found], collapse = "; "), call. = FALSE)
    sel <- enrichment[match(pathways[found], enrichment[[pathway_col]]), , drop = FALSE]
  }
  if (nrow(sel) == 0)
    stop("No pathway passes the selection criteria.")
  
  ####################
  # SELECTING PROTEINS
  ####################
  keep_rows <- logical(nrow(sel))
  pathway_proteins <- vector("list", nrow(sel))
  for (i in seq_len(nrow(sel))) {
    prots <- trimws(strsplit(as.character(sel[[pathway_genes_col]][i]),
                             pathway_sep, fixed = TRUE)[[1]])
    prots <- intersect(prots, rownames(expr_log2))
    
    if (identical(genes, "ALL")) {
      d <- match(prots, deps_data[[protein_col]])
      lfc <- deps_data[[logfc_col]][d]
      padj <- deps_data[[deps_padj_col]][d]
      ok <- !is.na(lfc) & !is.na(padj) & abs(lfc) >= genes_logFC & padj <= genes_adjpval
      prots <- prots[ok][order(padj[ok], -abs(lfc[ok]))]
      if (!is.null(genes_no)) prots <- utils::head(prots, genes_no)
    } else {
      prots <- intersect(genes, prots)
    }
    
    pathway_proteins[[i]] <- prots
    keep_rows[i] <- length(prots) > 0
    if (!keep_rows[i])
      message("Pathway '", sel[[pathway_col]][i], "' has no proteins after filtering: dropped.")
  }
  sel <- sel[keep_rows, , drop = FALSE]
  pathway_proteins <- pathway_proteins[keep_rows]
  if (nrow(sel) == 0)
    stop("No protein passes the selection criteria (check 'genes_logFC' and 'genes_adjpval').")
  if (!identical(genes, "ALL")) {
    not_used <- setdiff(genes, unlist(pathway_proteins))
    if (length(not_used) > 0)
      message("Proteins not found in the selected pathways/abundances: ",
              paste(not_used, collapse = ", "))
  }
  
  ##################
  # COMPUTING VALUES
  ##################
  sel_prots <- unique(unlist(pathway_proteins))
  if (y_scale == "relative") {
    lin <- 2^expr_log2[sel_prots, , drop = FALSE]
    ctrl_mean <- rowMeans(lin[, ctrl_samples, drop = FALSE], na.rm = TRUE)
    vals <- lin / ctrl_mean
  } else {
    vals <- expr_log2[sel_prots, , drop = FALSE]
  }
  
  #####################
  # BUILDING LONG TABLE
  #####################
  grp <- as.character(metadata[[group_col]])[match(colnames(vals), metadata[[sample_col]])]
  long <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) {
    prots <- pathway_proteins[[i]]
    m <- vals[prots, , drop = FALSE]
    data.frame(pathway = as.character(sel[[pathway_col]][i]),
               protein = rep(prots, times = ncol(m)),
               sample = rep(colnames(m), each = length(prots)),
               group = rep(grp, each = length(prots)),
               value = as.vector(m),
               stringsAsFactors = FALSE)
  }))
  long$group <- factor(long$group, levels = c(control_group, treatment_group))
  
  #####################
  # BUILDING ANNOTATION
  #####################
  ann <- unique(long[, c("pathway", "protein")])
  idx <- match(ann$protein, deps_data[[protein_col]])
  ann$logFC <- deps_data[[logfc_col]][idx]
  ann$adj_pval <- deps_data[[deps_padj_col]][idx]
  ann$label <- .bp_signif_label(ann$adj_pval)
  ann$y_min <- mapply(function(pw, pr) min(long$value[long$pathway == pw & long$protein == pr],
                                           na.rm = TRUE),
                      ann$pathway, ann$protein)
  rownames(ann) <- NULL
  
  ########
  # OUTPUT
  ########
  pathway_info <- data.frame(pathway = as.character(sel[[pathway_col]]),
                             NES = sel[[nes_col]],
                             adj_pval = sel[[pathway_padj_col]],
                             n_proteins = lengths(pathway_proteins),
                             stringsAsFactors = FALSE)
  structure(list(data = long,
                 annotation = ann,
                 pathways = pathway_info,
                 params = list(y_scale = y_scale,
                               control_group = control_group,
                               treatment_group = treatment_group)),
            class = "boxplot_data")
}


# Series definitions of one panel (pure R, no highcharter needed)
.bp_series_spec <- function(d, groups, colors, ann, show_outliers, show_mean) {
  
  #################
  # COMPUTING STATS
  #################
  stats_by_group <- lapply(groups, function(g) .bp_stats(d$value[d$group == g]))
  names(stats_by_group) <- groups
  specs <- list()
  
  ####################
  # BOXES AND OUTLIERS
  ####################
  for (i in seq_along(groups)) {
    g <- groups[i]
    st <- stats_by_group[[g]]
    if (is.null(st)) next
    col <- unname(colors[g])
    specs[[length(specs) + 1]] <- list(
      id = paste0("box_", i), name = g, type = "boxplot",
      data = list(list(x = i - 1, low = st$low, q1 = st$q1, median = st$median,
                       q3 = st$q3, high = st$high, n = st$n)),
      color = col, fillColor = .bp_rgba(col, 0.85),
      lineWidth = 1.5, whiskerLength = "50%",
      medianColor = "#000000", medianWidth = 2, showInLegend = FALSE,
      tooltip = list(headerFormat = "<b>{series.name}</b><br/>",
                     pointFormat = paste0("Max: {point.high:.3f}<br/>Q3: {point.q3:.3f}<br/>",
                                          "Median: {point.median:.3f}<br/>Q1: {point.q1:.3f}<br/>",
                                          "Min: {point.low:.3f}<br/>n = {point.n}")))
    if (show_outliers && length(st$outliers) > 0) {
      specs[[length(specs) + 1]] <- list(
        name = g, type = "scatter",
        data = lapply(st$outliers, function(o) list(x = i - 1, y = o)),
        color = "#000000", linkedTo = paste0("box_", i), showInLegend = FALSE,
        marker = list(symbol = "circle", radius = 3, fillColor = "#000000"),
        tooltip = list(headerFormat = "", pointFormat = "Outlier: <b>{point.y:.3f}</b>"))
    }
  }
  
  #######
  # MEANS
  #######
  if (show_mean) {
    pts <- lapply(seq_along(groups), function(i) {
      st <- stats_by_group[[groups[i]]]
      if (is.null(st)) NULL else list(x = i - 1, y = st$mean)
    })
    pts <- Filter(Negate(is.null), pts)
    specs[[length(specs) + 1]] <- list(
      name = "Mean", type = "scatter", data = pts, color = "#FF0000",
      showInLegend = FALSE,
      marker = list(symbol = "square", radius = 3, fillColor = "#FF0000", lineWidth = 0),
      tooltip = list(headerFormat = "", pointFormat = "Mean: <b>{point.y:.3f}</b>"))
  }
  
  ####################
  # SIGNIFICANCE LABEL
  ####################
  if (nrow(ann) == 1 && nzchar(ann$label)) {
    vals <- d$value[is.finite(d$value)]
    span <- diff(range(vals))
    if (span == 0) span <- max(abs(vals) * 0.1, 0.1)
    has_p <- !is.na(ann$adj_pval)
    specs[[length(specs) + 1]] <- list(
      name = "Significance", type = "scatter",
      data = list(list(x = (length(groups) - 1) / 2, y = min(vals) - 0.12 * span)),
      marker = list(enabled = FALSE), showInLegend = FALSE,
      enableMouseTracking = has_p,
      dataLabels = list(enabled = TRUE, format = ann$label, allowOverlap = TRUE,
                        style = list(fontWeight = "normal", fontSize = "12px",
                                     textOutline = "none", color = "#333333")),
      tooltip = list(headerFormat = "",
                     pointFormat = paste0("adj. p-value: <b>",
                                          format(signif(ann$adj_pval, 3)), "</b>")))
  }
  
  specs
}


#' Interactive boxplots (one panel per protein) for the selected pathways
#'
#' @param bp Output of boxplot_data().
#' @param group_colors Named vector of colours (names = groups). Default: ggplot2-like.
#' @param show_outliers,show_mean Draw outliers / the mean (red square).
#' @param ncol Panels per row when as_grid = TRUE.
#' @param height Height of each panel (px).
#' @param as_grid If TRUE each pathway is returned as a ready-to-print grid of panels;
#'   if FALSE, as a named list of highchart objects.
#' @param pathway_heading Add the pathway name (NES, adj. p-value) above each grid.
#' @return Named list (one element per pathway).
#' @export
boxplot_highchart_pathways <- function(bp,
                                       group_colors = NULL,
                                       show_outliers = TRUE,
                                       show_mean = TRUE,
                                       ncol = 3,
                                       height = 300,
                                       box_width = 45,
                                       as_grid = TRUE,
                                       pathway_heading = TRUE) {
  
  ###############
  # CHECKING ARGS
  ###############
  if (!requireNamespace("highcharter", quietly = TRUE))
    stop("Package 'highcharter' is required. Install it with install.packages('highcharter').")
  if (!inherits(bp, "boxplot_data"))
    stop("'bp' must be the output of boxplot_data().")
  
  groups <- levels(bp$data$group)
  if (is.null(group_colors)) {
    group_colors <- stats::setNames(rep(.bp_group_colors, length.out = length(groups)), groups)
  } else if (!all(groups %in% names(group_colors))) {
    stop("'group_colors' must be a named vector with names: ", paste(groups, collapse = ", "))
  }
  y_title <- if (bp$params$y_scale == "relative") "Relative expression" else "log<sub>2</sub> abundance"
  
  #################
  # BUILDING PANELS
  #################
  result <- lapply(unique(bp$data$pathway), function(pw) {
    d_pw <- bp$data[bp$data$pathway == pw, , drop = FALSE]
    
    charts <- lapply(unique(d_pw$protein), function(pr) {
      d <- d_pw[d_pw$protein == pr, , drop = FALSE]
      ann <- bp$annotation[bp$annotation$pathway == pw & bp$annotation$protein == pr, , drop = FALSE]
      specs <- .bp_series_spec(d, groups, group_colors, ann, show_outliers, show_mean)
      
      hc <- highcharter::highchart()
      hc <- highcharter::hc_chart(hc, type = "boxplot", height = height, backgroundColor = "#FFFFFF")
      hc <- highcharter::hc_title(hc, text = pr, style = list(fontStyle = "italic", fontSize = "14px"))
      hc <- highcharter::hc_xAxis(hc, categories = groups, lineColor = "#DEE2E6")
      hc <- highcharter::hc_yAxis(hc, title = list(text = y_title, useHTML = TRUE),
                                  gridLineColor = "#E9ECEF", gridLineDashStyle = "Dot")
      hc <- highcharter::hc_legend(hc, enabled = FALSE)
      hc <- highcharter::hc_plotOptions(hc, boxplot = list(grouping = FALSE, pointWidth = box_width))
      hc <- highcharter::hc_exporting(hc, enabled = TRUE)
      for (s in specs) hc <- do.call(highcharter::hc_add_series, c(list(hc), s))
      hc
    })
    names(charts) <- unique(d_pw$protein)
    
    if (!as_grid) return(charts)
    
    grid <- highcharter::hw_grid(charts, ncol = ncol)
    if (!pathway_heading) return(grid)
    info <- bp$pathways[bp$pathways$pathway == pw, , drop = FALSE]
    heading <- sprintf("%s (NES = %.2f, adj. p-value = %s)", pw, info$NES[1],
                       format(signif(info$adj_pval[1], 3)))
    htmltools::browsable(htmltools::tagList(htmltools::tags$h4(heading), grid))
  })
  
  ########
  # OUTPUT
  ########
  names(result) <- unique(bp$data$pathway)
  result
}



.bp_group_colors <- c("#F8766D", "#00BFC4", "#7CAE00", "#C77CFF", "#E68613", "#00A9FF")

.bp_rgba <- function(hex, alpha) {
  rgb <- grDevices::col2rgb(hex)
  sprintf("rgba(%d,%d,%d,%s)", rgb[1], rgb[2], rgb[3], alpha)
}

.bp_signif_label <- function(p) {
  lab <- as.character(cut(p, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                          labels = c("***", "**", "*", "NS"), right = FALSE))
  lab[is.na(lab)] <- ""
  lab
}

.bp_stats <- function(x, coef = 1.5) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NULL)
  q <- unname(stats::quantile(x, probs = c(0.25, 0.5, 0.75)))
  iqr <- q[3] - q[1]
  lower <- q[1] - coef * iqr
  upper <- q[3] + coef * iqr
  list(low = min(x[x >= lower]), q1 = q[1], median = q[2], q3 = q[3],
       high = max(x[x <= upper]), outliers = x[x < lower | x > upper],
       mean = mean(x), n = length(x))
}

