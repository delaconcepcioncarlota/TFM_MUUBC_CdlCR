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

# Internal function -> to save the result of an enricher in the se_track (the same for every annotation)

.save_result <- function(se_track, res, annot, comp, annotation, specification = NULL){
  
  # enrichGO, enrichKEGG... return NULL if there is no enrichment and add_results does not accept NULL
  if (is.null(res)){
    warning(annotation, if (!is.null(specification)) paste0(" ", specification), 
            ": no enrichment result for ", comp, call. = FALSE)
    return(NULL)
  }
  
  ort <- annot$ortholog
  
  res_name <- .res_names(method = "ORA", annot = annotation, specification = specification, comparison = comp,
                         ortholog = !is.null(ort), ortholog_sp = if (is.null(ort)) NULL else annot$organism)
  
  params <- list(ortholog_sp = if (is.null(ort)) NULL else annot$organism, 
                 tax_level = ort$tax_level,
                 conserved = ort$conserved, 
                 loss_rate = ort$loss_rate)
  

  if (annotation == "PC"){
    pc_info <- attr(annot$gson, "pc_info", exact = TRUE)
    params  <- c(params, list(pc_version  = pc_info$pc_version,
                              pc_url      = pc_info$pc_url,
                              pc_accessed = pc_info$pc_accessed,
                              pc_file     = annot$pc_file,
                              pc_md5      = if (!is.null(annot$pc_file)) unname(tools::md5sum(annot$pc_file)) else NULL))
  }
  
  res_track <- add_results(se_track, res, res_name, from = "DEPs", params = params, record_step = TRUE)

  attr(res, "se_track") <- res_track
  return(res)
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