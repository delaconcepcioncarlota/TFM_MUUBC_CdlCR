# calling_enrichr_functions.R

# This file will manage the over-representation analysis (ORA) with the different annotations
#'
#' ORA of ONE comparison with any annotation
#'
#' @param data data.frame with the data of one comparison and a `Change` column
#' @param se_track the SummarizedExperiment where the result is saved 
#' @param annot annotation obtained with get_annotation()
#' @param ... arguments passed to the enrichment function (pvalueCutoff, pAdjustMethod, qvalueCutoff...)
#'
#' @return The enrichment result, with the updated SummarizedExperiment in its attribute `se_track`.
#'   `NULL`, with a warning, if there is no enrichment. In that case, the `se_track` is not updated.
#' @keywords internal
#' @noRd
.run_ora <- function(data, se_track, annot, ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.list(annot), annot$onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))
  
  # The comparison is the one of the table
  comp <- .get_comparison(data)
  
  # Genes and universe of this comparison, with the identifiers of the annotation
  sel <- .select_genes(data, annot)
  
  ############
  # ENRICHMENT
  ############
  
  if (annot$onto == "GO"){
    
    res <- clusterProfiler::enrichGO(gene = sel$gene, 
                                     OrgDb = annot$orgdb, 
                                     keyType = annot$keyType, 
                                     ont = annot$subont, 
                                     universe = sel$universe, ...)
    
  } else {
    
    # For KEGG, MKEGG, WP and PC the annotation is a gson object (or TERM2GENE and TERM2NAME given by the user). 
    if (!is.null(annot$gson)){
      res <- clusterProfiler::enricher(gene = sel$gene, universe = sel$universe, gson = annot$gson, ...)
      
      if (!is.null(res)){
        res@ontology <- annot$gson@gsname
        res@organism <- annot$gson@species
      }
    } else {
      res <- clusterProfiler::enricher(gene = sel$gene, universe = sel$universe, 
                                       TERM2GENE = annot$TERM2GENE, 
                                       TERM2NAME = if (is.null(annot$TERM2NAME)) NA 
                                       else annot$TERM2NAME, ...)
    }
  }
  
  ########
  # SAVING
  ########
  
  # The keytype is set before saving, so the copy of the result in the se_track has it too (NULL: no enrichment)
  if (!is.null(res)){
    res <- .set_result_keytype(res, annot)
  }
  
  # The subontology is part of the name of the result only for GO
  return(.save_result(se_track, res, annot, comp, annot$onto, 
                      specification = if (annot$onto == "GO") annot$subont))
}


# Internal function -> genes and universe of ONE comparison, with the identifiers of the annotation
# (the table of identifiers is made once in get_annotation)

.select_genes <- function(data, annot){
  
  stopifnot(is.data.frame(data), all(c("Protein.IDs", "Change") %in% names(data)),
            is.list(annot), is.data.frame(annot$id_map))
  
  d   <- data
  map <- annot$id_map
  
  universe <- unique(map$id[map$Protein.IDs %in% d$Protein.IDs])
  gene     <- unique(map$id[map$Protein.IDs %in% d$Protein.IDs[which(d$Change %in% c("Up", "Down"))]])
  
  return(list(universe = universe, gene = gene))
}

# Internal function : to save the result of an enricher ORA or of GSEA in the se_track

.save_result <- function(se_track, res, annot, comp, annotation, specification = NULL, 
                         method = "ORA", extra_params = NULL, from = "DEPs"){
  
  # return NULL if there is no enrichment and add_results does not accept NULL
  if (is.null(res)){
    warning(annotation, if (!is.null(specification)) paste0(" ", specification), 
            ": no ", if (method == "ORA") "enrichment" else method, " result for ", comp, call. = FALSE)
    return(NULL)
  }
  
  ort <- annot$ortholog
  
  res_name <- .res_names(method = method, annot = annotation, specification = specification, comparison = comp,
                         ortholog = !is.null(ort), ortholog_sp = if (is.null(ort)) NULL else ort$orth_candidate)
  
  # Name given, name used and whether the synonym of g:Profiler was needed
  sp_info <- annot$species_info
  
  params <- list(annotation_source = annot$source_info,
                 species_input = sp_info$species_input,
                 species_used = sp_info$species,
                 species_name_changed = sp_info$name_changed,
                 ortholog_search = ort$ortholog_search,
                 ortholog_sp = if (is.null(ort)) NULL else ort$orth_candidate, 
                 tax_level = ort$tax_level,
                 conserved = ort$conserved, 
                 loss_rate = ort$loss_rate)
  
  # Parameters that are specific of the method
  params <- c(params, extra_params)
  
  
  if (annotation == "PC"){
    pc_info <- attr(annot$gson, "pc_info", exact = TRUE)
    params  <- c(params, list(pc_version  = pc_info$pc_version,
                              pc_url      = pc_info$pc_url,
                              pc_accessed = pc_info$pc_accessed,
                              pc_file     = annot$pc_file,
                              pc_md5      = if (!is.null(annot$pc_file)) unname(tools::md5sum(annot$pc_file)) else NULL))
  }
  
  res_track <- add_results(se_track, res, res_name, from = from, params = params, record_step = TRUE)
  
  attr(res, "se_track") <- res_track
  return(res)
}


#' Table of the data with the genes of the ortholog, saved as a step of the se_track (internal)
#'
#' Only if an ortholog was used. The table is saved once, in the step `found_ortholog`, for all the annotations (the ortholog is the
#' same for all of them). It has all the columns of `data` (logFC, adj.P.Val...) and the new columns `Ortholog.Protein.IDs` (UniProt),
#' `Ortholog.Gene.Names` and `Ortholog.EntrezID` (the ones of the ortholog of each protein, `NA` if it has none). The table is saved as the
#' result `ortholog_accessions` (`metadata(se_track)$results$ortholog_accessions`), and the step `found_ortholog` has only the parameters of the search.
#' The table is only saved in the metadata, because the functional analysis already returns its results for the genes of the ortholog.
#'
#' @param se_track the SummarizedExperiment object.
#' @param data the table of the analysis (all the comparisons).
#' @param orth what `find_shared_ortholog()` returns, or `NULL` if no ortholog was used.
#' @return The SummarizedExperiment object, with the new step if an ortholog was used.
#' @keywords internal
#' @noRd
.add_ortholog_step <- function(se_track, data, orth){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.data.frame(data), "Protein.IDs" %in% names(data), is.null(orth) || is.list(orth))
  
  # Only if an ortholog was used
  if (is.null(orth)){
    return(se_track)
  }
  
  stopifnot(all(c("pairs", "orth_candidate", "ortholog_search") %in% names(orth)))
  
  ##########################
  # TABLE WITH THE ORTHOLOG
  ##########################
  
  found_ortholog <- data
  
  # The attribute se_track is not copied inside the step
  attr(found_ortholog, "se_track") <- NULL
  
  # The same pairs that were used to build the identifiers of the annotations (one ortholog per protein)
  idx <- match(found_ortholog$Protein.IDs, orth$pairs$input_gene)
  found_ortholog$Ortholog.Protein.IDs <- orth$pairs$ortholog_uniprot[idx]
  found_ortholog$Ortholog.Gene.Names  <- orth$pairs$ortholog_gene[idx]
  found_ortholog$Ortholog.EntrezID    <- orth$pairs$ortholog_entrez[idx]
  
  ############
  # SAVING STEP
  ############
  
  step <- "found_ortholog"
  
  # If the step is already there with the same table (a second analysis of the same object), nothing is done.
  old <- metadata(se_track)$results[["ortholog_accessions"]]
  if (!is.null(old) && !is.null(metadata(se_track)$steps[[step]]) && identical(old, found_ortholog)){
    return(se_track)
  }
  
  from <- if ("DEPs" %in% SummarizedExperiment::assayNames(se_track)) "DEPs" else SummarizedExperiment::assayNames(se_track)[1]
  
  params <- list(ortholog_search    = orth$ortholog_search,
                 species_input      = orth$species_input,
                 input_annotation   = orth$input_annotation,
                 identifiers        = orth$id_cols,
                 ortholog_sp        = orth$orth_candidate,
                 route              = orth$route,
                 tax_level          = orth$tax_level,
                 conserved          = orth$conserved,
                 loss_rate          = orth$loss_rate,
                 available_species  = orth$available_species,
                 versions           = orth$versions)
  
  # Only the ParaSite route has a bridge (OrgDb used, g:Profiler IDs, size of the bridge...)
  if (!is.null(orth$bridge)){
    params$bridge <- orth$bridge
  }
  
  metadata(se_track) <- add_steps(se = se_track, step = step, from = from, params = params)
  
  se_track <- add_results(se = se_track, new_result = found_ortholog, transformation = "ortholog_accessions", record_step = FALSE)
  
  return(se_track)
}


#' Gene symbols of a species to UniProt accessions
#' 
#' Each symbol is mapped to one entry: evidence at protein level first, then reviewed entries, then the first accession 
#' (so the result is reproducible).
#'
#' @param symbols character vector with the gene symbols.
#' @param taxid taxonomy ID of the species (a single value).
#' @param only_experimental if `TRUE` (default), only the entries with evidence 
#'   at protein level are kept, so the symbols without it are not in the result.
#'
#' @return A data.frame with `symbol`, `uniprot` (the accession chosen for the symbol) and `reviewed` (`TRUE` if that entry is 
#'   reviewed). One row per symbol found.
#'
#' @noRd
.symbols_to_uniprot <- function(symbols, taxid, only_experimental = TRUE){
  
  stopifnot(is.character(symbols), length(taxid) == 1,
            is.logical(only_experimental), length(only_experimental) == 1)
  
  res <- .quiet(UniProt.ws::mapUniProt(from = "Gene_Name", to = "UniProtKB",
                                       columns = c("accession", "reviewed", "protein_existence"),
                                       query = list(taxId = taxid, ids = symbols)))
  names(res) <- make.names(names(res))
  
  experimental <- grepl("protein level", res$Protein.existence, ignore.case = TRUE)
  reviewed     <- grepl("^reviewed", res$Reviewed, ignore.case = TRUE)
  
  if (only_experimental){
    res          <- res[experimental, ]
    reviewed     <- reviewed[experimental]
    experimental <- experimental[experimental]
  }
  
  ord      <- order(res$From, -(2 * experimental + reviewed), res$Entry)
  res      <- res[ord, ]
  reviewed <- reviewed[ord]
  one      <- !duplicated(res$From)
  
  return(data.frame(symbol   = res$From[one],
                    uniprot  = res$Entry[one],
                    reviewed = reviewed[one],
                    stringsAsFactors = FALSE))
}

#' UniProt accessions to Entrez IDs
#' 
#' @param uniprot character vector with the UniProt accessions.
#' @return A data.frame with `uniprot` and `entrez`. A protein can have several rows (several Entrez IDs), and
#'   several proteins can share one Entrez ID. The accessions that are not mapped are not in the result.
#' @keywords internal
#' @noRd
.uniprot_to_entrez <- function(uniprot){
  
  stopifnot(is.character(uniprot))
  
  # Mapping
  res <- .quiet(UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = "GeneID", query = uniprot))
  
  return(data.frame(uniprot = res$From, entrez = as.character(res$To), stringsAsFactors = FALSE))
}

#' Save the latest version of Pathway Commons (internal)
#'
#' Reads the latest version of Pathway Commons in memory and saves it as a GSON object in an .rds file. 
#' The address and the date are saved with it, in the attribute `pc_info`, in order to save the version in the se_track.
#'
#' @param file_name path of the .rds file WITHOUT the extension.
#' @return `NULL`, invisibly. The file `<file_name>.rds` is created.
#' @keywords internal
#' @noRd
.download_PC_data <- function (file_name){
  
  # clusterProfiler function is used
  url <- clusterProfiler:::get_pc_gmtfile()
  stopifnot("There is not a unique file of Pathway Commons in the latest version" = length(url) == 1)
  
  pcdata <- clusterProfiler::read.gmt.pc(url, output = "gson")
  attr(pcdata, "pc_info") <- .pc_info(url)
  
  saveRDS(pcdata, paste0(file_name, ".rds"))
  
  invisible(NULL)
}

#' Version of Pathway Commons from the address of its file
#'
#' @param url address of the file.
#' @return A list with `pc_version`, `pc_url` and `pc_accessed` (today's date).
#' @noRd
.pc_info <- function(url){
  
  version <- unique(sub(".*/(v[0-9]+)/[^/]*$", "\\1", url))
  
  return(list(pc_version  = if (length(version) == 1 && grepl("^v[0-9]+$", version)) version else NA_character_,
              pc_url      = paste(url, collapse = ";"),
              pc_accessed = as.character(Sys.Date())))
}


#' Load a saved version of Pathway Commons (internal)
#'
#' @param file_name path of the .rds file WITHOUT the extension.
#' @return The GSON object saved by `.download_PC_data()`.
#' @noRd
.load_PC_data <- function(file_name){
  pcdata <- readRDS(paste0(file_name, ".rds"))
  return (pcdata)
}

#' Comparison of the data of an enricher
#'
#' @param data data.frame of one comparison, with the column Comparison.
#' @return The name of the comparison. It stops if there is none or more than one.
#' @noRd
.get_comparison <- function(data){
  stopifnot(is.data.frame(data), "Comparison" %in% names(data))
  comp <- unique(as.character(data$Comparison))
  if (length(comp) != 1){
    stop("The data has to be of ONE comparison, and its column Comparison has ", length(comp), " value(s): ", 
         paste(comp, collapse = ", "), call. = FALSE)
  }
  return(comp)
}



##########
# helper for get annotation ID
###########

#' Set the type of identifier of an enrichment result (internal)
#'
#' Shared by `GSEA_analysis()` and `ORA_analysis()`. `clusterProfiler::GSEA()` and `enricher()` leave the
#' slot `keytype` as `"UNKNOWN"` when the annotation is given as TERM2GENE or GSON, and some functions
#' (for example `setReadable(keyType = "auto")`) read it. For GO (`enrichGO()` / `gseGO()`) the slot is already set
#' by clusterProfiler, so it is respected. For the other annotations the type is taken from the annotation.
#'
#' @param res Result of `GSEA` or of an ORA function (`gseaResult` or `enrichResult`).
#' @param annot Annotation, as returned by `get_annotation()`.
#' @return `res` with the slot `keytype` set (`"ENTREZID"`, `"SYMBOL"` or `"UNIPROT"`). If it cannot be
#'   decided it is returned unchanged, with a warning. The attributes of `res` are kept.
#' @keywords internal
#' @noRd
.set_result_keytype <- function(res, annot) {

  ###############
  # CHECKING ARGS
  ###############

  if (!methods::.hasSlot(res, "keytype")) {
    warning("The result has no 'keytype' slot (class: ", paste(class(res), collapse = ", "),
            "): it was not set.", call. = FALSE)
    return(res)
  }

  ###################
  # SELECTING KEYTYPE
  ###################

  # For GO the keytype is already in the slot @keytype of the result (enrichGO / gseGO set it), so it is not
  # taken from annot$id_type any more (it is 'ENTREZ', not 'ENTREZID', and that gave the warning)
  if (annot$onto == "GO") {
    current <- as.character(res@keytype)

    if (length(current) == 1 && !is.na(current) && nzchar(current) && toupper(current) != "UNKNOWN") {
      return(res)
    }

    # Only if the slot is empty: the keytype that was used in enrichGO() / gseGO()
    keytype <- as.character(annot$keyType)[1]
  } else {
    keytype <- switch(annot$onto,
                      WP = "ENTREZID",
                      PC = "SYMBOL",
                      as.character(annot$id_type)[1])
  }

  # The names of keytype of AnnotationDbi are used (the same in the whole package)
  keytype <- toupper(keytype)

  # 'ENTREZ' (id_type of the annotation) is the same as 'ENTREZID'
  if (length(keytype) == 1 && !is.na(keytype) && keytype == "ENTREZ") {
    keytype <- "ENTREZID"
  }

  if (length(keytype) != 1 || is.na(keytype) || !(keytype %in% c("ENTREZID", "SYMBOL", "UNIPROT"))) {
    warning("The keytype of ", annot$onto, " could not be decided ('", paste(keytype, collapse = ", "),
            "'): it was not set.", call. = FALSE)
    return(res)
  }

  ###############
  # SETTING IT
  ###############

  res@keytype <- keytype
  methods::validObject(res)

  return(res)
}


#' Record the parameters of an enrichment analysis in the se_track (internal)
#'
#' Common step of `ORA_analysis()` and `GSEA_analysis()`. It records what the user gives to the function that is NOT 
#' of clusterProfiler (original species, comparisons, ontologies, subontologies...) in the step `enrichment_analysis`. The step 
#' is the same for both methods: `params` has one list for each method (`ORA` and `GSEA`) with one element for each run, so a 
#' previous run is never lost. The results have their own steps (see `.save_result()`).
#'
#' @param se_track the SummarizedExperiment object.
#' @param method `"ORA"` or `"GSEA"`.
#' @param params named list with the parameters of this run.
#' @return The updated se_track.
#' @keywords internal
#' @noRd
.add_enrichment_step <- function(se_track, method, params){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(method %in% c("ORA", "GSEA"), is.list(params), !is.null(names(params)))
  
  step <- "enrichment_analysis"
  
  # The analysis starts from the DEPs
  stopifnot("The assay 'DEPs' was not found in the se_track" = "DEPs" %in% SummarizedExperiment::assayNames(se_track))
  
  ###############
  # SAVING STEP
  ###############
  
  se_metadata <- S4Vectors::metadata(se_track)
  
  if (is.null(se_metadata$steps[[step]])){
    # First run: the step is created with add_steps()
    S4Vectors::metadata(se_track) <- add_steps(se = se_track, step = step, from = "DEPs", 
                                               params = stats::setNames(list(list(params)), method))
  } else {
    # The step already exists (another run, or the other method): the run is added, nothing is replaced
    se_metadata$steps[[step]]$params[[method]] <- c(se_metadata$steps[[step]]$params[[method]], list(params))
    S4Vectors::metadata(se_track) <- se_metadata
  }
  
  return(se_track)
}
