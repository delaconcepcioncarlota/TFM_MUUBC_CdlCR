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
#' The report shows the tables and plots of each functional annotation (ORA or GSEA result) and the KEGG coloured pathways
#' (the most significant ones, see `n_kegg_maps`). The rest of the plots of an annotation (dotplot, cnetplot, emapplot...) are not
#' generated here: they can be made with [plot_all_enrichment()], that is an independent function.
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
#' @param GSEA_results named list with the GSEA results (gseaResult) of all the comparisons, with the `se_track` attribute.
#'   At least one of `ORA_results` and `GSEA_results` is needed.
#' @param comparison comparisons to analyse (`"ALL"`, all of them).
#' @param export_dir folder where the zip file is saved. By default (`getwd()`), the working directory. If the folder
#' does not exist it is created.
#' @param file_name name of the zip file and of the html report, without extension. If `NULL` (the default),
#' `"functional_analysis"` is used. If the name has the extension `.zip` or `.html` it is removed.
#' @param include_tracking if `TRUE` the steps of `se_track` are shown at the end of the report.
#' @param n_terms number of terms shown in each plot.
#' @param n_kegg_maps number of KEGG pathways (or MKEGG modules) shown in the report for each result (5 by default): the ones with the
#' lowest adjusted p-value that could be drawn. It cannot be higher than `n_terms`, the number of maps that are drawn.
#' @param n_ppi_proteins number of proteins of the PPIs result of each comparison: the proteins with PPIs and,
#' if there are less than `n_ppi_proteins`, the most relevant ones without PPIs (with their GO terms and, if the species is
#' Homo sapiens, their PE and FE of the HPP Portal).
#' @param DO_ont ontology of [DOSE::enrichDO()] / [DOSE::gseDO()] used for the Disease Ontology enrichment, which tells to which
#' diseases the proteins of the data set are associated: `"HDO"` (the default, Human Disease Ontology) or `"HPO"` (Human Phenotype
#' Ontology). It is only done for *Homo sapiens* (for any other species it is skipped with a warning). The ORA analysis uses the
#' same genes, universe and cut-offs as the GO (or WikiPathways) ORA result of the comparison, and the GSEA analysis the same ranked
#' list as the GO (or WikiPathways) GSEA result. It is only done for the analyses (ORA / GSEA) that are given. The results are saved in
#' `metadata(se_track)$results` as `DO_ORA_<comparison>` and `DO_GSEA_<comparison>`.
#' @param palette colour palette of the KEGG pathway maps (`NULL`, the default colours). A vector of at least two
#' colours (`c("#e06663", "#327eba")`) or the name of a RColorBrewer palette (`"Blues"`, `"RdBu"`) or of a
#' [grDevices::hcl.colors()] palette (`"viridis"`). It colours the KEGG pathway maps (`pathways_graphs()`).
#' @section Font of the report:
#' The report uses the Montserrat font if it is installed in the computer that opens the html (it is not downloaded),
#' and the default sans-serif font of the system if not. To use another font, set it before the call:
#' `options(PROA.font = "Lato")`.
#'
#' @param hpp_table table downloaded from the HPP Portal with the FE scores (see [HPP_portal_info()]).
#'
#' @return Invisibly, the path of the zip file (`<export_dir>/<file_name>.zip`, by default `functional_analysis.zip`) with the
#' report `<file_name>.html`. The plots and the tables are inside the html (they can be exported from it).
#' The updated `se_track` is in `attr(x, "se_track")`: do `se_track <- attr(x, "se_track")` to keep it.
#'
#' Review: Publication-ready and specialized views (34) and Reproducibility record (35)
#'
#' Add a button to download pics from the HTML
#'
#' @export

functional_analysis <- function(ORA_results = NULL, GSEA_results = NULL, comparison = "ALL",
                                export_dir = getwd(), file_name = NULL, include_tracking = FALSE,
                                n_terms = 10, n_ppi_proteins = 5, n_kegg_maps = 5, DO_ont = "HDO",
                                palette = NULL, hpp_table = getOption("PROA.hpp_table")){

  #########
  # CHECKS
  #########
  turquoise <- crayon::make_style("#529296")

  if (!rmarkdown::pandoc_available()){
  stop("Pandoc is needed to generate the report and it was not found. It is included with RStudio. ",
       "Otherwise install it from https://pandoc.org/installing.html")
  }

  if (!is.numeric(n_ppi_proteins) || length(n_ppi_proteins) != 1 || n_ppi_proteins < 1){
    stop("'n_ppi_proteins' must be a number greater than 0")
  }

  # Number of KEGG maps shown in the report
  if (!is.numeric(n_kegg_maps) || length(n_kegg_maps) != 1 || is.na(n_kegg_maps) || n_kegg_maps < 1){
    stop("'n_kegg_maps' must be a number greater than 0")
  }
  if (n_kegg_maps > n_terms){
    warning("'n_kegg_maps' (", n_kegg_maps, ") is higher than 'n_terms' (", n_terms, "), the number of maps that are drawn: ",
            "at most ", n_terms, " will be shown", call. = FALSE)
  }

  # DO_ont: HDO (default) or HPO
  # "MPO" (Mouse Phenotype Ontology) is not allowed: it is for Mus musculus and the Disease Ontology enrichment is only done for
  # Homo sapiens because of the failures of the enrichDO() / gseDO() functions of DOSE with other species (see the FIX ME of the DISEASE
  # ONTOLOGY ENRICHMENT block)
  if (!is.character(DO_ont) || length(DO_ont) != 1 || is.na(DO_ont)){
    stop("'DO_ont' must be \"HDO\" or \"HPO\"")
  }
  DO_ont <- toupper(DO_ont)
  if (identical(DO_ont, "MPO")){
    stop("'DO_ont' = \"MPO\" (mouse) is not available: the Disease Ontology enrichment is only done for Homo sapiens (\"HDO\" or \"HPO\")")
  }
  if (!(DO_ont %in% c("HDO", "HPO"))){
    stop("'DO_ont' must be \"HDO\" or \"HPO\"")
  }

  # export_dir: if it is NULL the working directory is used
  if (is.null(export_dir)){
    export_dir <- getwd()
  }
  if (!is.character(export_dir) || length(export_dir) != 1 || is.na(export_dir) || !nzchar(export_dir)){
    stop("'export_dir' must be a single folder path")
  }

  # file_name: NULL -> "functional_analysis". The extension (.zip / .html) is removed and the characters that
  # are not valid in a file name are replaced by "_"
  if (is.null(file_name)){
    file_name <- "functional_analysis"
  } else {
    if (!is.character(file_name) || length(file_name) != 1 || is.na(file_name) || !nzchar(trimws(file_name))){
      stop("'file_name' must be NULL or a single non-empty character")
    }
    file_name <- sub("\\.(zip|html)$", "", trimws(file_name), ignore.case = TRUE)
    file_name <- gsub("[^A-Za-z0-9._ -]", "_", file_name)
    if (!nzchar(file_name)){
      stop("'file_name' is not valid")
    }
  }

  if (is.null(ORA_results) && is.null(GSEA_results)){
    stop("'ORA_results' or 'GSEA_results' must be given")
  }
  inputs <- list(ORA = ORA_results, GSEA = GSEA_results)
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
  # NULL if no ortholog was used. If there is one, the KEGG maps are drawn with the identifiers and the species of the ortholog
  orth <- .ortholog_info(se)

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

  # identical() because 'comparison' can be a vector (comparison == "ALL" would give a vector in 'if')
  if (identical(comparison, "ALL")){
    comparison <- unique(DEPs_df$Comparison)
  }

  # Index of the results: name, analysis (ORA / GSEA), db, ontology and comparison
  enr_index <- parse_enrichment_names(names(enrichment_data))
  enr_index <- enr_index[enr_index$comparison %in% comparison, , drop = FALSE]

  if (nrow(enr_index) == 0){
    stop("No ORA / GSEA result matches the comparisons")
  }

  show_ora  <- "ORA" %in% enr_index$analysis
  show_gsea <- "GSEA" %in% enr_index$analysis

  # Only the comparisons that have results are analysed
  comparison <- intersect(comparison, unique(enr_index$comparison))

  ##############################
  # DISEASE ONTOLOGY ENRICHMENT
  ##############################

  # clusterProfiler: only Homo sapiens. enrichDO() and gseDO() document organism = "hsa" and "mmu", but there is an open issue in the
  # clusterProfiler repository about gseDO() failing with organism = "mmu" (https://github.com/YuLab-SMU/clusterProfiler/issues/778),
  # and how DOSE builds the annotation of mouse could not be checked

  # Each element is a list(result, analysis, ontology, comparison). The list is saved in se_track, not the result alone, so the
  # functions that read the enrichResult / gseaResult objects of se_track (PPIs, relevance of the proteins) do not use the diseases
  do_results <- list()
  specie     <- .species_of(se)

  if (!identical(specie, "Homo sapiens")){
    warning("The Disease Ontology enrichment is only done for Homo sapiens (species of the data: ",
            if (is.null(specie)) "not found" else paste0("'", specie, "'"), "): skipped", call. = FALSE)
  } else {

    for (comp in comparison){
      for (a in intersect(c("ORA", "GSEA"), unique(enr_index$analysis[enr_index$comparison == comp]))){

        message("Disease Ontology enrichment (", DO_ont, ", ", a, ") of the comparison ", comp)

        # The genes and the cut-offs are the ones of the GO (or WikiPathways) result of the comparison: they use EntrezIDs
        src_idx <- enr_index[enr_index$analysis == a & enr_index$comparison == comp & enr_index$db %in% c("GO", "WP"), , drop = FALSE]
        src     <- if (nrow(src_idx) > 0) enrichment_data[[src_idx$name[1]]] else NULL
        d_comp  <- DEPs_df[DEPs_df$Comparison == comp, , drop = FALSE]
        entrez  <- function(x){
          x <- unique(unlist(strsplit(as.character(x), ";", fixed = TRUE)))
          x[!is.na(x) & nzchar(x)]
        }

        res_do <- tryCatch({

          if (a == "ORA"){

            genes    <- if (!is.null(src)) as.character(src@gene) else character(0)
            universe <- if (!is.null(src)) as.character(src@universe) else character(0)
            # Without a source result (or if its IDs are not EntrezIDs) the DEPs table is used
            if (length(genes) == 0 || !all(grepl("^[0-9]+$", genes))){
              genes    <- entrez(d_comp$EntrezID[d_comp$Change %in% c("Up", "Down")])
              universe <- entrez(d_comp$EntrezID)
            }

            args <- list(gene = genes, ont = DO_ont, organism = "hsa",
                         pvalueCutoff = if (!is.null(src)) src@pvalueCutoff else 0.05,
                         pAdjustMethod = if (!is.null(src)) src@pAdjustMethod else "BH",
                         qvalueCutoff = if (!is.null(src)) src@qvalueCutoff else 0.2,
                         readable = FALSE)
            if (length(universe) > 0) args$universe <- universe

            do.call(DOSE::enrichDO, args)

          } else {

            gene_list <- if (!is.null(src)) src@geneList else numeric(0)
            if (length(gene_list) == 0 || !all(grepl("^[0-9]+$", names(gene_list)))){
              gene_list <- stats::setNames(d_comp$logFC, d_comp$EntrezID)
              gene_list <- gene_list[!is.na(names(gene_list)) & !grepl(";", names(gene_list), fixed = TRUE) &
                                       !duplicated(names(gene_list)) & !is.na(gene_list)]
              gene_list <- sort(gene_list, decreasing = TRUE)
            }

            DOSE::gseDO(geneList = gene_list, ont = DO_ont, organism = "hsa",
                        pvalueCutoff = if (!is.null(src)) src@params$pvalueCutoff else 0.05,
                        pAdjustMethod = if (!is.null(src)) src@params$pAdjustMethod else "BH",
                        verbose = FALSE)
          }
        }, error = function(e){
          # No interactive questions: if a package is missing the user is told how to install it
          warning("Disease Ontology enrichment (", a, ") of '", comp, "' failed: ", conditionMessage(e),
                  ". If the message says that a package is missing, install it with BiocManager::install(\"<package>\")",
                  call. = FALSE)
          NULL
        })

        if (is.null(res_do)){
          message("No Disease Ontology result for ", comp, " (", a, ")")
          next
        }

        nm_do <- paste0("DO_", a, "_", comp)
        item  <- list(result = res_do, analysis = a, ontology = DO_ont, comparison = comp)

        if (nm_do %in% names(S4Vectors::metadata(se)$results)){
          # The result of a previous run is replaced (the step is already recorded)
          se_metadata <- S4Vectors::metadata(se)
          se_metadata$results[[nm_do]] <- item
          S4Vectors::metadata(se) <- se_metadata
        } else {
          se <- add_results(se, new_result = item, transformation = nm_do, from = NULL,
                            params = list(comparison = comp, analysis = a, ontology = DO_ont, species = specie))
        }
        do_results[[nm_do]] <- item
      }
    }
  }

  ##################
  # TEMPORARY FOLDER
  ##################

  # Everything is built in a temporary folder and only the zip (with the html) is left in export_dir.
  # pics/ is only a working folder: the svg of the KEGG maps and of the PPI networks are embedded in the html
  # If something fails, the folder is NOT deleted (the path is shown) so the plots already made are not lost
  tmp_dir    <- file.path(tempdir(), paste0("functional_analysis_", format(Sys.time(), "%Y%m%d%H%M%S")))
  pics_dir   <- file.path(tmp_dir, "pics")
  dir.create(pics_dir, recursive = TRUE)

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
    # With an ortholog the enrichment was made with its identifiers, so the logFC (the one of the protein of the data) is named with them
    if (!is.null(orth)) id_col <- .orth_col(id_col)

    if (!all(c(id_col, "logFC") %in% names(DEPs_df))){
      warning("DEPs has no '", id_col, "' or 'logFC' column, genes will not be coloured", call. = FALSE)
      return(NULL)
    }

    # The name of the comparison can have the ortholog species at the end (it is removed to find it in DEPs)
    fc_data <- DEPs_df[DEPs_df$Comparison %in% c(comp, .report_strip_species(comp, orth$species_full)), ]
    fc      <- stats::setNames(fc_data$logFC, fc_data[[id_col]])
    # Several proteins can have the same ortholog: the one with the largest |logFC| is kept
    if (!is.null(orth)) fc <- fc[order(-abs(fc))]
    fc[!is.na(names(fc)) & names(fc) != "" & !duplicated(names(fc))]
  }

  # Identifiers of the ortholog to translate the proteins of the maps to genes (NULL without ortholog)
  orth_annotations <- if (is.null(orth)) NULL 
                      else .annotation_table(NULL, orth)[, c("Protein.IDs", "Gene.Names", "EntrezID"), drop = FALSE]
  # Species used to find the KEGG organism: the ortholog, if there is one
  kegg_specie <- if (is.null(orth)) specie 
                 else orth$species

  # Only the KEGG / MKEGG maps are drawn here (the plot_all_enrichment() plots are not part of the report). One folder per result inside pics/
  palette_cols <- .palette_colours(palette)
  kegg_svgs    <- list()       # svg of the n_kegg_maps most significant pathways of each KEGG / MKEGG result (named with the ID of the term)
  kegg_plots   <- list()       # the same plots (ggplot) of each result, for the interactive version of the report

  kegg_rows <- which(vapply(enr_index$name, function(nm) isTRUE(.res_ontology(enrichment_data[[nm]]) %in% c("KEGG", "MKEGG")), logical(1)))

  for (i in kegg_rows){
    nm  <- enr_index$name[i]
    res <- enrichment_data[[nm]]

    # Every functional analysis is separated by a line, with its name in bold
    message("\n", strrep("-", 60))
    message("Drawing the KEGG maps of ", crayon::bold(nm))

    fc <- fc_for(res, enr_index$comparison[i])
    if (is.null(fc) || length(fc) == 0 || nrow(as.data.frame(res)) == 0){
      warning("[", nm, "] the KEGG maps could not be drawn: there is no logFC or no enriched terms", call. = FALSE)
      next
    }

    # KEGG code of the organism. The one of the IDs of the pathways or, for the modules, the one of the species
    kegg_org <- .kegg_organism(as.data.frame(res)$ID, kegg_specie)
    if (is.null(kegg_org)){
      warning("[", nm, "] the KEGG maps could not be drawn: the KEGG code of the organism '", kegg_specie, "' was not found", call. = FALSE)
      next
    }

    kegg_dir <- file.path(pics_dir, gsub("[^A-Za-z0-9._-]", "_", nm))
    drawn <- tryCatch(
      pathways_graphs(res, fc, se, n_terms = n_terms, palette = palette_cols, output_dir = kegg_dir,
                      comparison = enr_index$comparison[i], organism = kegg_org, protein_annotations = orth_annotations),
      error = function(e){
        warning("[", nm, "] the KEGG maps could not be drawn (error): ", conditionMessage(e), call. = FALSE)
        NULL
      })

    # The maps update se_track (pathway tables and record of the run)
    if (!is.null(attr(drawn, "se_track"))){
      se <- attr(drawn, "se_track")
    }
    if (length(drawn) == 0) next

    # pathways_graphs() saves one svg per pathway (named after its ID) in the folder of the result
    kegg_res   <- as.data.frame(res)
    kegg_res   <- kegg_res[order(kegg_res$p.adjust), , drop = FALSE]
    kegg_files <- file.path(kegg_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", kegg_res$ID), ".svg"))
    names(kegg_files) <- kegg_res$ID
    kegg_files <- kegg_files[file.exists(kegg_files)]
    # The n_kegg_maps most significant ones that were drawn (the ones that cannot be drawn are not there, so the next ones are shown)
    if (length(kegg_files) > 0){
      kegg_svgs[[nm]] <- utils::head(kegg_files, n_kegg_maps)
    }
    # The plots of those pathways (named with their ID), in the same order
    kegg_ids <- utils::head(kegg_res$ID[kegg_res$ID %in% names(drawn)], n_kegg_maps)
    if (length(kegg_ids) > 0){
      kegg_plots[[nm]] <- stats::setNames(lapply(kegg_ids, function(id){
        p <- drawn[[id]]
        attr(p, "pathway_id") <- id
        p
      }), kegg_ids)
    }
  }

  ################
  # SEARCHING PPIs
  ################

  # One search per comparison. The functions receive se and return the updated se, so the results
  # of all the comparisons are kept in the same object (metadata$results)
  non_annotated <- list()
  ppi_failures  <- character(0)

  # Runs one function of the search; if it fails the analysis goes on and the failure is reported
  run_step <- function(se_in, label, comp, fun, ...){
    out <- tryCatch(fun(se_in, comparison = comp, ...),
                    error = function(e){
                      ppi_failures <<- c(ppi_failures, paste0(comp, " (", label, "): ", conditionMessage(e)))
                      warning(label, " of '", comp, "' could not be obtained: ", conditionMessage(e), call. = FALSE)
                      NULL
                    })
    if (is.null(out)) se_in else out
  }

  for (comp in comparison){

    message(crayon::bold("Searching PPIs of the comparison ", turquoise(comp)))

    se <- run_step(se, "Relevance of the proteins", comp, relevance_significant_proteins,
                   analyses = names(enrichment_data))

    rel_df <- S4Vectors::metadata(se)$results[[paste0("relevance_", comp)]]
    if (is.null(rel_df)){
      next
    }
    non_annotated[[comp]] <- rel_df

    # The proteins are the ones that protein_interactors() selects; the other functions work on the same proteins
    se <- run_step(se, "PPIs", comp, protein_interactors, n_proteins = n_ppi_proteins)

    selected <- unique(vapply(.selected_entries(se, comp), function(x) as.character(x$protein), character(1)))
    if (length(selected) == 0){
      next
    }

    se <- run_step(se, "GO terms", comp, protein_GO_terms, peptide_codes = selected)
    se <- run_step(se, "HPP information", comp, protein_HPP_info, peptide_codes = selected, hpp_table = hpp_table)
    se <- run_step(se, "AlphaFun", comp, protein_AlphaFun, peptide_codes = selected, hpp_table = hpp_table)
  }

  ppi_results <- get_PPIs(se, comparison)

  # If there are not PPIs, the code does not stop - the analysis finishes and the report says it.
  if (length(ppi_results) == 0){
    warning("No PPIs were obtained for any comparison",
            if (length(ppi_failures) > 0) paste0(": ", paste(ppi_failures, collapse = " | ")), call. = FALSE)
  }

  ########################
  # DRAWING PPI NETWORKS
  ########################

  ppi_svgs <- ppi_networks(se, dir = file.path(pics_dir, "PPIs"), comparison = comparison)

  #####################################
  # DRAWING THE KEGG PATHWAYS SHARED
  #####################################

  # If the protein and some interactor of the data belong to the same KEGG pathway or module (they do not have to be enriched), the
  # pathway is drawn (the 3 with more interactors at most) in pics/PPIs_KEGG/. pathways_graphs() does not draw the pathways that have
  # almost no direct interactions between the proteins of the data (e.g. metabolic maps): for them the report only says that they are shared
  shared_kegg_svgs  <- list()   # Static vesion to export
  shared_kegg_plots <- list()   # Interactive version of the report
  for (nm in names(ppi_results)){
    r  <- ppi_results[[nm]]
    sh <- r$shared_KEGG
    if (is.null(sh) || nrow(sh) == 0) next

    ids    <- unique(utils::head(sh$ID, 3))
    d_comp <- DEPs_df[DEPs_df$Comparison == r$comparison, , drop = FALSE]
    # With an ortholog the proteins are named with the accession of the ortholog (the logFC is the one of the protein of the data)
    fc     <- stats::setNames(d_comp$logFC, if (is.null(orth)) d_comp$Protein.IDs else d_comp$Ortholog.Protein.IDs)
    if (!is.null(orth)) fc <- fc[order(-abs(fc))]
    fc     <- fc[!is.na(names(fc)) & names(fc) != "" & !duplicated(names(fc)) & !is.na(fc)]
    # KEGG code of the organism of the shared pathways
    kegg_org <- .kegg_organism(ids, kegg_specie)
    if (is.null(kegg_org)){
      warning("The KEGG pathways shared by ", r$gene, " and its interactors could not be drawn: the KEGG code of the organism '",
              kegg_specie, "' was not found", call. = FALSE)
      next
    }
    dir_k  <- file.path(pics_dir, "PPIs_KEGG", gsub("[^A-Za-z0-9._-]", "_", paste(r$comparison, r$gene, sep = "_")))

    drawn <- tryCatch(
      pathways_graphs(ids, logFC = fc, se_track = se, output_dir = dir_k, comparison = r$comparison,
                      palette = palette, store = FALSE, verbose = FALSE,
                      organism = kegg_org, protein_annotations = orth_annotations),
      error = function(e){
        warning("The KEGG pathways shared by ", r$gene, " and its interactors could not be drawn: ", conditionMessage(e), call. = FALSE)
        NULL
      })

    if (length(drawn) > 0) shared_kegg_plots[[nm]] <- drawn[intersect(ids, names(drawn))]

    files <- file.path(dir_k, paste0(gsub("[^A-Za-z0-9_.-]", "_", ids), ".svg"))
    names(files) <- ids
    files <- files[file.exists(files)]
    if (length(files) > 0) shared_kegg_svgs[[nm]] <- files
  }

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

  # Font of the report: Montserrat by default. It is not downloaded, it is only used if it is installed in the computer
  # that opens the html (if not, the default sans-serif font of the system is used). To use another one, set it with
  # options before running the function, for example: options(PROA.font = "Lato")
  font <- getOption("PROA.font", "Montserrat")

  # The html has the name given in file_name (by default functional_analysis.html)
  html_name <- paste0(file_name, ".html")
  html_file <- file.path(tmp_dir, html_name)

  # The report reads everything it can from se_track: the failures of the PPI search are kept in its metadata
  se_metadata <- S4Vectors::metadata(se)
  se_metadata["ppi_failures"] <- list(ppi_failures)
  se_metadata["shared_kegg_svgs"] <- list(shared_kegg_svgs)
  S4Vectors::metadata(se) <- se_metadata

  rmarkdown::render(tmp_template,
                    output_file = html_file,
                    params = list(se = se,
                                  show_ora = show_ora,
                                  show_gsea = show_gsea,
                                  tracking = include_tracking,
                                  ppi_svgs = ppi_svgs,
                                  comparison = comparison,
                                  kegg_svgs = kegg_svgs,
                                  kegg_plots = kegg_plots,
                                  n_kegg_maps = n_kegg_maps,
                                  shared_kegg_plots = shared_kegg_plots,
                                  n_terms = n_terms,
                                  font = font),
                    envir = new.env(), # New enviroment to run the Rmd R chunks
                    quiet = TRUE
  )

  ###############
  # ZIPPING
  ###############

  # zip contains only <file_name>.html (the plots and the tables are inside it).
  # It is saved in export_dir (by default the working directory) as <file_name>.zip
  dir.create(export_dir, showWarnings = FALSE, recursive = TRUE)
  zip_file <- file.path(normalizePath(export_dir), paste0(file_name, ".zip"))
  zip_error <- NA_character_

  zip_files <- html_name
  zipped <- tryCatch({ zip::zip(zip_file, files = zip_files, root = tmp_dir); TRUE },
                     error = function(e) { zip_error <<- conditionMessage(e); FALSE })
  
  # If the zip cannot be written it is retried with a timestamp in the name
  if (!zipped){
    zip_file_2 <- file.path(normalizePath(export_dir),
                            paste0(file_name, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"))
    zipped <- tryCatch({ zip::zip(zip_file_2, files = zip_files, root = tmp_dir); TRUE },
                       error = function(e) FALSE)

    # If it still fails, se_track is returned anyway with a warning
    if (zipped){
      warning("'", zip_file, "' could not be written (", zip_error, "). Is it open in another program? ",
              "It was saved as '", zip_file_2, "' instead", call. = FALSE)
      zip_file <- zip_file_2
    }
  }

  success <- zipped
  if (zipped){
    message("The result is saved in ", zip_file)
  } else {
    warning("The zip could not be written in '", export_dir, "' (", zip_error, "). The generated files are in '",
            tmp_dir, "'. Check that you have write permission, that the folder is not synchronised/locked ",
            "(OneDrive...) and that no file with that name is open", call. = FALSE)
    zip_file <- tmp_dir
  }

  # se_track (with everything that was calculated) is returned as attribute, it must not be lost
  attr(zip_file, "se_track") <- se

  return(invisible(zip_file))
}


# Memory of .kegg_organism(): the KEGG organisms are searched once per species (each search is a call to the KEGG API)
.kegg_org_cache <- new.env(parent = emptyenv())

#' KEGG code of the organism of some KEGG terms
#'
#' If the IDs are pathways (`hsa04110`), the code is the one they carry. If they are modules (`M00002`), it is searched from the
#' scientific name of the species with [clusterProfiler::search_kegg_organism()].
#'
#' @param ids IDs of the KEGG pathways or modules.
#' @param specie scientific name of the species (the ortholog, if there is one).
#'
#' @return The KEGG code (`"hsa"`), or `NULL` if it was not found.
#'
#' @keywords internal

.kegg_organism <- function(ids, specie = NULL){

  # Pathways carry the code of the organism
  ids      <- as.character(ids)
  prefixes <- unique(sub("[0-9]{5}$", "", ids[grepl("^[a-z]{3,4}[0-9]{5}$", ids)]))
  if (length(prefixes) == 1) return(prefixes)

  # Modules: the code is searched by the scientific name
  if (is.null(specie) || length(specie) != 1 || is.na(specie) || !nzchar(specie)) return(NULL)
  if (!is.null(.kegg_org_cache[[specie]])) return(.kegg_org_cache[[specie]])
  if (identical(specie, "Homo sapiens")) return("hsa")

  code <- tryCatch(clusterProfiler::search_kegg_organism(specie, by = "scientific_name")$kegg_code, error = function(e) NULL)
  if (length(code) == 0) return(NULL)

  .kegg_org_cache[[specie]] <- code[1]
  code[1]
}
