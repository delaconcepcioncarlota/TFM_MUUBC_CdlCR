# functional_analysis.R

#' Functional analysis report
#'
#' The inputs are the ORA and / or GSEA results (the whole object, with all the comparisons). They carry the `se_track`
#' as an attribute (`attr(x, "se_track")`) and it is taken from there: it has the assay "DEPs", the species (step param
#' `species_used`) and all the previous steps. The results that are not saved yet in `metadata(se_track)$results` are
#' added with the names `ORA_GO_BP_<comparison>`, `ORA_KEGG_<comparison>`... Everything that is calculated is saved in the
#' `se_track` that is returned.
#'
#' If ortholog, it should be warning at the begining of the html report on orange (also in R console with warning).
#' The tissue quality control with PaGenBase: 10.1371/journal.pone.0080747n will be included at the beginig taking DEPs in count.
#' For each functional annotation (ORA or GSEA result) every plot available is generated (see [plot_all_enrichment()]),
#' including the KEGG coloured pathways.
#'
#' The significant proteins which are not associated to any enriched term are analyzed individually, for each comparison
#' (see [relevance_significant_proteins()] and [protein_interactors()]): they are searched in STRING following their relevance
#' until `n_ppi_proteins` of them have PPIs. For each one the interactions are downloaded, the interactors are shown in a table
#' (with the enriched terms where they appear) and the network is drawn as an svg ([ppi_networks()]). The proteins without PPIs
#' are shown with their GO terms and, if the species is Homo sapiens, their PE and FE of the HPP Portal.
#' If no PPIs are found the analysis finishes and the report says it.
#' Finally, if include_tracking is TRUE, the track parameters will be displayed.
#'
#' @param ORA_results named list with the ORA results (enrichResult) of all the comparisons, with the `se_track` attribute.
#' @param GSEA_result named list with the GSEA results (gseaResult) of all the comparisons, with the `se_track` attribute.
#'   At least one of `ORA_results` and `GSEA_result` is needed.
#' @param comparison comparisons to analyse (`"ALL"`, all of them).
#' @param export_dir folder where the zip file is saved.
#' @param include_tracking if `TRUE` the steps of `se_track` are shown at the end of the report.
#' @param n_terms number of terms shown in each plot.
#' @param n_sets number of gene sets shown in the GSEA plots.
#' @param n_ppi_proteins number of proteins of the PPIs result of each comparison: the proteins with PPIs and,
#' if there are less than `n_ppi_proteins`, the most relevant ones without PPIs (with their GO terms and, if the species is
#' Homo sapiens, their PE and FE of the HPP Portal).
#' @param palette colour palette of the plots (`NULL`, the default colours of each plot). A vector of at least two
#' colours (`c("#e06663", "#327eba")`) or the name of a RColorBrewer palette (`"Blues"`, `"RdBu"`) or of a
#' [grDevices::hcl.colors()] palette (`"viridis"`). It is passed to [plot_all_enrichment()], which gives a warning
#' for the plots that cannot use it. It also colours the KEGG pathway maps (`pathways_graphs()`).
#' @param hpp_table table downloaded from the HPP Portal with the FE scores (see [HPP_portal_info()]).
#'
#' @return Invisibly, the path of the zip file (`functional_analysis.zip`) with:
#' \itemize{
#'   \item `functional_analysis.html`, the report
#'   \item `pics/<annotation>/`, the plots of each annotation, and `pics/PPIs/`, the PPI networks (svg)
#'   \item `tables/`, `plots_report.tsv`, the non annotated proteins, and in `tables/PPIs/` the interactions
#'   downloaded from STRING and the tables of each protein
#' }
#' The updated `se_track` is in `attr(x, "se_track")`: do `se_track <- attr(x, "se_track")` to keep it.
#'
#' Review: Publication-ready and specialized views (34) and Reproducibility record (35)
#'
#' Add a button to download pics from the HTML
#'
#' @export

functional_analysis <- function(ORA_results = NULL, GSEA_result = NULL, comparison = "ALL",
                                export_dir = getwd(), include_tracking = FALSE,
                                n_terms = 10, n_sets = 5, n_ppi_proteins = 5,
                                palette = NULL, hpp_table = getOption("PROA.hpp_table")){

  #########
  # CHECKS
  #########

  # FIX ME: comprobar si los necesito tener incluso siendo un paquete
  needed        <- c("rmarkdown", "knitr", "reactable", "DT", "htmltools", "zip", "enrichplot",
                     "igraph", "ggplot2", "scales", "svglite", "httr", "jsonlite", "httr2",
                     "progress", "crayon", "DOSE", "dplyr", "clusterProfiler", "GO.db", "AnnotationDbi",
                     "SummarizedExperiment", "S4Vectors")
  not_installed <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(not_installed) > 0){
    warning("Missing packages: ", paste(not_installed, collapse = ", "), call. = FALSE)
    return(invisible(NULL))
  }

  if (!is.numeric(n_ppi_proteins) || length(n_ppi_proteins) != 1 || n_ppi_proteins < 1){
    stop("'n_ppi_proteins' must be a number greater than 0")
  }
  
  # se_track is taken from the attribute of the ORA / GSEA objects
  if (is.null(ORA_results) && is.null(GSEA_result)){
    stop("'ORA_results' or 'GSEA_result' must be given")
  }
  inputs <- list(ORA = ORA_results, GSEA = GSEA_result)
  inputs <- inputs[!vapply(inputs, is.null, logical(1))]
  
  for (a in names(inputs)){
    if (!is.list(inputs[[a]]) || length(inputs[[a]]) == 0 || is.null(names(inputs[[a]]))){
      stop("The ", a, " results must be a non-empty named list (one result per annotation and comparison)")
    }
  }
  
  se <- NULL
  for (a in names(inputs)){
    se_a <- attr(inputs[[a]], "se_track")
    if (methods::is(se_a, "SummarizedExperiment")){
      se <- se_a
      break
    }
  }
  if (is.null(se)){
    stop("The ORA / GSEA results must have the 'se_track' attribute (SummarizedExperiment)")
  }
  
  DEPs_df <- .get_DEPs(se)
  
  # The results that are not in se_track yet are added (names ORA_GO_BP_<comparison>, GSEA_KEGG_<comparison>...)
  analysis_names <- character(0)
  for (a in names(inputs)){
    idx <- parse_enrichment_names(inputs[[a]], default_analysis = a)
    for (i in seq_len(nrow(idx))){
      res_obj <- inputs[[a]][[idx$name[i]]]
      if (!(methods::is(res_obj, "enrichResult") || methods::is(res_obj, "gseaResult"))) next
      
      canonical <- paste0(idx$analysis[i], "_", sub("^(ORA|GSEA)_", "", idx$name[i]))
      if (!(canonical %in% names(S4Vectors::metadata(se)$results))){
        se <- add_results(se, new_result = res_obj, transformation = canonical,
                          from = NULL, params = list(comparison = idx$comparison[i]))
      }
      analysis_names <- c(analysis_names, canonical)
    }
  }
  
  enrichment_data <- S4Vectors::metadata(se)$results[unique(analysis_names)]
  if (length(enrichment_data) == 0){
    stop("No enrichResult or gseaResult object was found in the ORA / GSEA results")
  }

  # identical() because 'comparison' can be a vector (c(C1, C2))
  if (identical(comparison, "ALL")){
    comparison <- unique(DEPs_df$Comparison)
  }

  # Index of the results is name, analysis (ORA / GSEA), db, ontology and comparison
  enr_index <- parse_enrichment_names(names(enrichment_data))
  enr_index <- enr_index[enr_index$comparison %in% comparison, , drop = FALSE]

  if (nrow(enr_index) == 0){
    stop("No ORA / GSEA result matches the comparisons")
  }

  show_ora  <- "ORA" %in% enr_index$analysis
  show_gsea <- "GSEA" %in% enr_index$analysis

  # Only the comparisons that have results are analysed
  comparison <- intersect(comparison, unique(enr_index$comparison))

  ###################
  # TISSUE SPECIFITY
  ###################

  # Wrapped in tryCatch to not stop the zip generation. 
  tryCatch({
    # EntrezID column is used (DOSE needs ENTREZ IDs)
    de  <- unique(unlist(strsplit(as.character(DEPs_df$EntrezID[DEPs_df$Change %in% c("Up", "Down")]), ";")))
    de  <- de[!is.na(de) & nzchar(de)]
    # enrichDO() belongs to DOSE 
    edo <- DOSE::enrichDO(de)

    dplyr::mutate(edo, qscore = -log(p.adjust, base = 10)) |>
      graphics::barplot(x = "qscore")
  }, error = function(e){
    warning("Tissue specifity step failed: ", conditionMessage(e), call. = FALSE)
  })

  ##################
  # TEMPORARY FOLDER
  ##################

  # Files are built in a temporary folder and only the zip is left in export_dir.
  # If something fails, the folder is not deleted and the plots already made are not lost -> the path is shown
  tmp_dir    <- file.path(tempdir(), paste0("functional_analysis_", format(Sys.time(), "%Y%m%d%H%M%S")))
  pics_dir   <- file.path(tmp_dir, "pics")
  tables_dir <- file.path(tmp_dir, "tables")
  dir.create(pics_dir, recursive = TRUE)
  dir.create(file.path(tables_dir, "PPIs"), recursive = TRUE)

  success <- FALSE
  on.exit({
    if (success){
      unlink(tmp_dir, recursive = TRUE)
    } else {
      message("The analysis did not finish. The files already generated are in: ", tmp_dir)
    }
  }, add = TRUE)

  ################
  # GETTING PLOTS
  ################

  # Named vector of logFC for one result. The names must be the identifiers used in the enrichment:
  # GO and WikiPathways -> EntrezID, KEGG and MKEGG -> Protein.IDs, Pathway Commons -> Gene.Names
  fc_for <- function(res, comp){
    id_col <- .ontology_id_column(.res_ontology(res))

    if (!all(c(id_col, "logFC") %in% names(DEPs_df))){
      warning("DEPs has no '", id_col, "' or 'logFC' column, genes will not be coloured", call. = FALSE)
      return(NULL)
    }

    fc_data <- DEPs_df[DEPs_df$Comparison == comp, ]
    fc      <- stats::setNames(fc_data$logFC, fc_data[[id_col]])
    fc[!is.na(names(fc)) & names(fc) != "" & !duplicated(names(fc))]
  }

  # One folder per annotation inside pics/. All the plots available for each type of result are generated
  all_plots   <- list()
  plot_report <- list()
  kegg_svgs   <- character(0) # svg of the most significant pathway of each KEGG / MKEGG result

  for (i in seq_len(nrow(enr_index))){
    nm  <- enr_index$name[i]
    res <- enrichment_data[[nm]]

    # Every functional analysis is separated by a line, with its name in bold
    message("\n", strrep("-", 60))
    message("Plotting ", crayon::bold(nm), " (", i, "/", nrow(enr_index), ")")

    # kegg_pathways is only requested for KEGG and MKEGG results (pathways_graphs draws pathways and modules)
    is_kegg <- isTRUE(.res_ontology(res) %in% c("KEGG", "MKEGG"))

    plots_nm <- tryCatch(
      plot_all_enrichment(res,
                          logFC      = fc_for(res, enr_index$comparison[i]),
                          n_terms    = n_terms,
                          n_sets     = n_sets,
                          dir        = file.path(pics_dir, gsub("[^A-Za-z0-9._-]", "_", nm)),
                          plots      = FALSE,
                          palette    = palette,
                          se_track   = if (is_kegg) se else NULL,
                          comparison = enr_index$comparison[i],
                          label      = nm),
      error = function(e){
        warning("[", nm, "] plots failed (error): ", conditionMessage(e), call. = FALSE)
        structure(list(), plot_status = data.frame(plot = "all", status = "error",
                                                   reason = conditionMessage(e),
                                                   stringsAsFactors = FALSE))
      }
    )

    # KEGG plots update se_track. Pathway tables and record of the run. 
    if (!is.null(attr(plots_nm, "se_track"))){
      se <- attr(plots_nm, "se_track")
    }

    all_plots[[nm]] <- plots_nm
    
    # pathways_graphs() saves one svg per pathway (named after its ID) in the folder of the annotation.
    if (is_kegg){
      kegg_res   <- as.data.frame(res)
      kegg_res   <- kegg_res[order(kegg_res$p.adjust), , drop = FALSE]
      kegg_files <- file.path(pics_dir, gsub("[^A-Za-z0-9._-]", "_", nm),
                              paste0(gsub("[^A-Za-z0-9_.-]", "_", kegg_res$ID), ".svg"))
      kegg_files <- kegg_files[file.exists(kegg_files)]
      # Only the most significant one is shown in the report
      if (length(kegg_files) > 0){
        kegg_svgs[nm] <- kegg_files[1]
      }
    }

    status <- attr(plots_nm, "plot_status")
    if (!is.null(status) && nrow(status) > 0){
      plot_report[[nm]] <- cbind(annotation = nm, status, row.names = NULL)
    }
  }

  plot_report <- if (length(plot_report) > 0) do.call(rbind, plot_report) 
                 else NULL

  if (!is.null(plot_report)){
    utils::write.table(plot_report, file.path(tables_dir, "plots_report.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
  }

  ################
  # SEARCHING PPIs
  ################

  # One search per comparison. 
  # The functions receive se and return the updated se, so the results
  # of all the comparisons are kept in the same object (metadata$significant_proteins)
  non_annotated <- list()
  ppi_failures  <- character(0)

  for (comp in comparison){

    message("Searching PPIs of the comparison ", comp)

    se_rel <- tryCatch(
      relevance_significant_proteins(se, comp, analyses = names(enrichment_data)),
      error = function(e){
        ppi_failures <<- c(ppi_failures, paste0(comp, ": ", conditionMessage(e)))
        warning("Relevance of the proteins of '", comp, "' could not be computed: ",
                conditionMessage(e), call. = FALSE)
        NULL
      })

    if (is.null(se_rel)){
      next
    }
    se <- se_rel

    rel_df <- S4Vectors::metadata(se)$significant_proteins[[comp]]$relevance_proteins
    non_annotated[[comp]] <- rel_df

    utils::write.table(as.data.frame(rel_df),
                       file.path(tables_dir, paste0("non_annotated_proteins_",
                                                    gsub("[^A-Za-z0-9._-]", "_", comp), ".tsv")),
                       sep = "\t", quote = FALSE, row.names = FALSE)

    se_ppi <- tryCatch(
      protein_interactors(se, comparison = comp,
                          n_proteins = n_ppi_proteins,
                          hpp_table = hpp_table),
      error = function(e){
        ppi_failures <<- c(ppi_failures, paste0(comp, ": ", conditionMessage(e)))
        warning("PPIs of '", comp, "' could not be searched: ", conditionMessage(e), call. = FALSE)
        NULL
      })

    if (!is.null(se_ppi)){
      se <- se_ppi
    }
  }

  ppi_results <- get_PPIs(se, comparison)

  # The analysis is not stopped if there are no PPIs.
  if (length(ppi_results) == 0){
    warning("No PPIs were obtained for any comparison",
            if (length(ppi_failures) > 0) paste0(": ", paste(ppi_failures, collapse = " | ")), call. = FALSE)
  }

  ####################
  # SAVING PPI TABLES
  ####################

  # Interactions downloaded from STRING and the table of each protein are saved as tsv
  for (nm in names(ppi_results)){
    r    <- ppi_results[[nm]]
    base <- file.path(tables_dir, "PPIs", gsub("[^A-Za-z0-9._-]", "_", nm))

    # Proteins without PPIs have no interactions (NULL): only their GO terms and HPP information are saved
    if (!is.null(r$interactors_table)){
      utils::write.table(r$interactions, paste0(base, "_interactions.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      utils::write.table(r$network, paste0(base, "_network.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      utils::write.table(r$interactors_table, paste0(base, "_table.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
    }
    if (!is.null(r$GO_term)){
      utils::write.table(r$GO_term, paste0(base, "_GO_terms.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
    }
    if (!is.null(r$HPP_portal_info)){
      utils::write.table(r$HPP_portal_info, paste0(base, "_HPP_portal_info.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }

  all_ppi_tables <- do.call(rbind, lapply(names(ppi_results), function(nm){
    if (is.null(ppi_results[[nm]]$interactors_table)) return(NULL)
    cbind(Comparison = ppi_results[[nm]]$comparison, ppi_results[[nm]]$interactors_table)
  }))
  if (!is.null(all_ppi_tables)){
    utils::write.table(all_ppi_tables, file.path(tables_dir, "PPIs_all.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
  }

  ########################
  # DRAWING PPI NETWORKS
  ########################

  ppi_svgs <- ppi_networks(se, dir = file.path(pics_dir, "PPIs"), comparison = comparison)

  ###################
  # REPORTING RESULT
  ###################

  # The template is copied to a temporary folder because the installed package folder can be read-only
  template <- system.file("template", "summary.Rmd", package = "PROA")
  if (template == ""){
    stop("Template 'summary.Rmd' not found in inst/template/ of the PROA package")
  }
  tmp_template <- file.path(tmp_dir, "summary.Rmd")
  file.copy(template, tmp_template)

  html_file <- file.path(tmp_dir, "functional_analysis.html")

  rmarkdown::render(tmp_template,
                    output_file = html_file,
                    params = list(se = se,
                                  show_ora = show_ora,
                                  show_gsea = show_gsea,
                                  tracking = include_tracking,
                                  non_annotated = non_annotated,
                                  ppi = ppi_results,
                                  ppi_svgs = ppi_svgs,
                                  plot_report = plot_report,
                                  ppi_failures = ppi_failures,
                                  comparison = comparison,
                                  kegg_svgs = kegg_svgs,
                                  n_terms = n_terms),
                    envir = new.env(), # New enviroment to run the Rmd R chunks
                    quiet = TRUE
  )

  ###############
  # ZIPPING
  ###############

  # zip contains functional_analysis.html, the pics/ folder (one subfolder per annotation and PPIs)
  # and the tables/ folder
  dir.create(export_dir, showWarnings = FALSE, recursive = TRUE)
  zip_file <- file.path(normalizePath(export_dir), "functional_analysis.zip")

  zip::zip(zip_file, files = c("functional_analysis.html", "pics", "tables"), root = tmp_dir)

  success <- TRUE
  message("The result is saved in ", zip_file)

  # se_track (with everything that was calculated) is returned as attribute, it must not be lost
  attr(zip_file, "se_track") <- se

  return(invisible(zip_file))
}