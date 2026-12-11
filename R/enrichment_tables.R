# enrichment_tables.R

#' Interactive tables for enrichResult / gseaResult objects
#'
#' @param res enrichResult (ORA) or gseaResult (GSEA) object
#' @param alpha significance threshold, p.adjust below it is shown in bold
#' @param page_size rows per page
#' @param element_id table id (must be unique if there are several tables in one HTML)
#' @param file_name name of the CSV downloaded with the button of enrichment_widget()
#'
#' @name enrichment_tables
NULL

# Shared helper: checks the object and returns its table
.enrichment_df <- function(res){
  
  ################
  # CHECKING ARGS
  ################
  
  is_ora  <- methods::is(res, "enrichResult")
  is_gsea <- methods::is(res, "gseaResult")
  
  if (!is_ora && !is_gsea){
    stop("'res' must be an 'enrichResult' or a 'gseaResult' object, but it is: ",
         paste(class(res), collapse = ", "))
  }
  
  df <- as.data.frame(res)
  
  if (nrow(df) == 0){
    stop("'res' has no enriched terms: nothing to show")
  }
  
  rownames(df) <- NULL
  
  # Gene column names taken from the objects geneID (ORA) and core_enrichment (GSEA)
  gene_col <- if (is_ora) "geneID" 
              else "core_enrichment"
  
  return(list(df = df, gene_col = gene_col))
}

#' @rdname enrichment_tables
#' @export
enrichment_reactable <- function(res, alpha = 0.05, page_size = 15,
                                 element_id = "enrichment_table"){
  
  ################
  # CHECKING ARGS
  ################
  
  if (!requireNamespace("reactable", quietly = TRUE)){
    warning("Package 'reactable' is needed to build the table", call. = FALSE)
    return(invisible(NULL))
  }
  
  x        <- .enrichment_df(res)
  df       <- x$df
  gene_col <- x$gene_col
  
  ###################
  # DEFINING COLUMNS
  ###################
  
  pval_cols <- intersect(c("pvalue", "p.adjust", "qvalue"), names(df))
  num_cols  <- intersect(c("RichFactor", "FoldEnrichment", "oddsRatio", "zScore",
                           "enrichmentScore", "NES"), names(df))
  
  columns <- list()
  
  columns[["ID"]]          <- reactable::colDef(minWidth = 110)
  columns[["Description"]] <- reactable::colDef(minWidth = 280)
  
  for (cn in num_cols){
    columns[[cn]] <- reactable::colDef(format = reactable::colFormat(digits = 2),
                                       minWidth = 90)
  }
  
  for (cn in pval_cols){
    columns[[cn]] <- reactable::colDef(
      minWidth = 90,
      cell     = function(value) format(value, digits = 3, scientific = TRUE),
      style    = function(value){
        if (!is.na(value) && value < alpha) list(fontWeight = "bold") 
        else NULL
      }
    )
  }
  
  # The gene list is hidden in the table and shown in the expandable row
  # FIX ME: check that hidden columns are included in the table CSV download
  columns[[gene_col]] <- reactable::colDef(show = FALSE)
  
  # Hiding DESize and UniverseSize because they are the same in all rows
  for (cn in intersect(c("DESize", "UniverseSize"), names(df))){
    columns[[cn]] <- reactable::colDef(show = FALSE)
  }
  
  # FIX ME: GeneRatio and BgRatio are text ("30/515"), so they are sorted alphabetically.
  # Sort by Count, RichFactor or FoldEnrichment instead
  
  ###################
  # BUILDING TABLE
  ###################
  
  reactable::reactable(
    df,
    columns         = columns,
    searchable      = TRUE,
    filterable      = TRUE,
    striped         = TRUE,
    highlight       = TRUE,
    compact         = TRUE,
    resizable       = TRUE,
    defaultPageSize = page_size,
    defaultSorted   = list(p.adjust = "asc"),
    elementId       = element_id,
    # Expandable row with the genes of each term
    details = function(index){
      genes <- strsplit(df[[gene_col]][index], "/", fixed = TRUE)[[1]]
      htmltools::div(
        style = "padding: 12px 16px;",
        htmltools::strong(paste0("Genes (", length(genes), "): ")),
        paste(genes, collapse = ", ")
      )
    },
    theme = reactable::reactableTheme(
      style          = list(fontFamily = "Montserrat, sans-serif"),
      headerStyle    = list(background = "#F1E9F7", borderColor = "#7B3FA0", fontWeight = "bold"),
      highlightColor = "#F6F0FA"
    )
  )
}

#' @rdname enrichment_tables
#' @export
enrichment_widget <- function(res, alpha = 0.05, page_size = 15,
                              element_id = "enrichment_table",
                              file_name = "enrichment_results.csv"){
  
  tbl <- enrichment_reactable(res, alpha = alpha, page_size = page_size,
                              element_id = element_id)
  if (is.null(tbl)) return(invisible(NULL))
  
  ##################
  # ADDING TOOLBAR
  ##################
  
  # FIX ME: Reactable.downloadDataCSV() is the CSV download of reactable, the Excel one is in enrichment_DT()
  btn <- htmltools::tags$button(
    "Download CSV",
    style   = "margin-bottom: 8px; padding: 4px 12px; border: 1px solid #7B3FA0; background: #F1E9F7; border-radius: 6px; cursor: pointer;",
    onclick = sprintf("Reactable.downloadDataCSV('%s', '%s')", element_id, file_name)
  )
  
  htmltools::browsable(htmltools::tagList(btn, tbl))
}

#' @rdname enrichment_tables
#' @export
enrichment_DT <- function(res, alpha = 0.05, page_size = 15){
  
  ################
  # CHECKING ARGS
  ################
  
  if (!requireNamespace("DT", quietly = TRUE)){
    warning("Package 'DT' is needed to build the table", call. = FALSE)
    return(invisible(NULL))
  }
  
  x        <- .enrichment_df(res)
  df       <- x$df
  gene_col <- x$gene_col
  
  pval_cols <- intersect(c("pvalue", "p.adjust", "qvalue"), names(df))
  num_cols  <- intersect(c("RichFactor", "FoldEnrichment", "oddsRatio", "zScore",
                           "enrichmentScore", "NES"), names(df))
  
  ###################
  # BUILDING TABLE
  ###################
  
  # 0-based indexes, as DT uses them with rownames = FALSE
  gene_idx <- which(names(df) == gene_col) - 1
  sort_idx <- which(names(df) == "p.adjust") - 1
  
  # Long gene lists are cut in the cell and complete when the mouse is over them
  trunc_js <- DT::JS(
    "function(data, type, row){",
    "  return type === 'display' && data.length > 40 ?",
    "    '<span title=\"' + data + '\">' + data.substr(0, 40) + '...</span>' : data;",
    "}"
  )
  
  dt <- DT::datatable(
    df,
    rownames   = FALSE,
    filter     = "top",
    extensions = "Buttons",
    options    = list(
      pageLength = page_size,
      scrollX    = TRUE,
      dom        = "Bfrtip",
      buttons    = c("copy", "csv", "excel"),
      order      = list(list(sort_idx, "asc")),
      columnDefs = list(list(targets = gene_idx, render = trunc_js))
    )
  )
  
  dt <- DT::formatSignif(dt, columns = pval_cols, digits = 3)
  dt <- DT::formatRound(dt, columns = num_cols, digits = 2)
  
  # Bold when p.adjust is below alpha
  dt <- DT::formatStyle(dt, "p.adjust",
                        fontWeight = DT::styleInterval(alpha, c("bold", "normal")))
  
  return(dt)
}
