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
  
  # .get_pc_gson la deja en el atributo pc_info de annot$gson, 
  # y annot$pc_file es el .rds guardado, si se uso uno (fixed_pc_version).
  if (annotation == "PC"){
    pc_info <- attr(annot$gson, "pc_info", exact = TRUE)
    params  <- c(params, list(pc_version  = pc_info$pc_version,
                              pc_url      = pc_info$pc_url,
                              pc_accessed = pc_info$pc_accessed,
                              pc_file     = annot$pc_file,
                              pc_md5      = if (!is.null(annot$pc_file)) unname(tools::md5sum(annot$pc_file)) else NULL))
  }
  
  res_track <- add_results(se_track, res, res_name, from = "DEPs", params = params, record_step = TRUE)
  
  # FIX ME: esquema del se_track. Se devuelve el propio resultado y el se_track va en su atributo: attr(res, "se_track"). Se pone DESPUES de
  # guardar el resultado en el se_track, para que la copia guardada dentro del SE no lleve el atributo. NULL si no hay resultado.
  attr(res, "se_track") <- res_track
  return(res)
}

#' KEGG and MKEGG enrichment analysis function
#'
#' @param data data.frame with the data of one comparison (Protein names and Change)
#' @param se_track the SummarizedExperiment where the result is saved.
#' @param organism scientific name of the species of the data (listed 
#' in https://www.genome.jp/kegg/catalog/org_list.html)
#' @param keyType gene / protein symbol ('kegg', 'ncbi-geneid', 'ncbi-proteinid' or 'uniprot')
#' @param ... arguments passed to enrichKEGG() and enrichMKEGG()
#' 
#' @return The enrichment result, with the updated SummarizedExperiment in its attribute `se_track`.
#'   `NULL`, with a warning, if there is no enrichment. In that case, the `se_track` is not updated.
#'   
#' @export
kegg_enricher <- function(data, se_track, organism, keyType = "uniprot", 
                          method = c("KEGG", "MKEGG"), ...){
  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))

  comp <- .get_comparison(data)
  
  method <- match.arg(method)
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_available <- kegg_species(organism)
  use_ortholog <- is.null(specie_available)
  
  ortholog_sp    <- NULL
  conserved_data <- NULL
  loss_rate_orth <- NULL
  tax_level      <- NULL
  
  if (use_ortholog){
    
    ortholog_res <- find_ortholog(data, organism, method)

    if (is.null(ortholog_res)){
    stop("KEGG analysis cannot be carried out. There is no annotation data for the species, nor for any ortholog.")
    }
    
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- ortholog_res$orth_candidate
      organism <- ortholog_sp # If an ortholog is needed
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      
      if (anyDuplicated(pairs$input_gene) > 0){
        warning("Some proteins have more than one ortholog; only the first one is kept")
        pairs <- pairs[!duplicated(pairs$input_gene), ]
      }
      
      combined_df <- merge(data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To keep the non-associated proteins
    }
  }
  
  organism_kegg_info <- clusterProfiler::search_kegg_organism(organism, 
                                                              by = "scientific_name", 
                                                              ignore.case = TRUE)
  organism_kegg_code <- organism_kegg_info$kegg_code
  stopifnot(length(organism_kegg_code) == 1)
  
  
  ####################
  # CALLING enrichKEGG
  ####################
  
  base_df <- if (use_ortholog) combined_df 
             else data
  
  id_col  <- if (use_ortholog) "ortholog_gene" 
             else "Protein.IDs"
  
  universe <- unique(na.omit(base_df[[id_col]])) 
  gene     <- unique(na.omit(base_df[[id_col]][which(base_df$Change %in% c("Up", "Down"))]))
  
  if (use_ortholog){
    # With an ortholog the IDs must be UniProt (keyType "uniprot")
    stopifnot(keyType == "uniprot")
    # The universe and the genes are converted with the same table, 
    # so every gene is also in the universe 
    # Universe genes that do not match any UniProt entry will be lost
    map      <- .symbols_to_uniprot(universe, .get_taxid(organism))
    universe <- unique(map$uniprot)
    gene     <- unique(map$uniprot[map$symbol %in% gene])
  }
  
  enrich_fun <- if (method == "KEGG") clusterProfiler::enrichKEGG 
                else clusterProfiler::enrichMKEGG
  
  res <- enrich_fun(gene = gene, organism = organism_kegg_code, 
                    keyType = keyType, universe = universe, ...)
  
  # If there is no enrichment result, NULL will be returned
  if (is.null(res)){
    warning("KEGG: no enrichment result for ", comp, call. = FALSE)
    return(NULL)
  }
  
  res_name <- .res_names(method = "ORA", annot = method, comparison = comp,
                         ortholog = use_ortholog, ortholog_sp = ortholog_sp)
  
  res_track <- add_results(se_track, res, res_name, from = "DEPs",
                           params = list(ortholog_sp = ortholog_sp, tax_level = tax_level,
                                         conserved = conserved_data, loss_rate = loss_rate_orth),
                           record_step = TRUE)
  
  attr(res, "se_track") <- res_track
  return(res)
}


#' GO enrichment analysis function
#'
#' @param data data.frame with the data of one comparison (gene symbols and Change)
#' @param se_track the SummarizedExperiment where the result is saved
#' @param organism scientific name of the species of the data
#' @param ont subontology for GO (BP, MF, CC).
#' @param ... arguments passed to enrichGO()
#'  
#' @return The enrichment result, with the updated SummarizedExperiment in its attribute `se_track`.
#'   `NULL`, with a warning, if there is no enrichment. In that case, the `se_track` is not updated.
#' 
#' @export
go_enricher <- function(data, se_track, organism, keyType, ont, ...){  
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(length(organism) == 1, !is.na(organism))
  
  comp <- .get_comparison(data)  

  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_db <- go_species(organism)
  use_ortholog <- is.null(specie_db)
  
  ortholog_sp    <- NULL
  conserved_data <- NULL
  loss_rate_orth <- NULL
  tax_level      <- NULL
  
  if (use_ortholog){
    
    ortholog_res <- find_ortholog (data, organism, "GO")

    if (is.null(ortholog_res)){
      stop("GO analysis cannot be carried out. There is no annotation data for the species, nor for any ortholog.")
    }
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- (ortholog_res$orth_candidate)
      specie_db <- go_species(ortholog_sp)
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      
      if (anyDuplicated(pairs$input_gene) > 0){
        warning("Some proteins have more than one ortholog; only the first one is kept", call. = FALSE)
        pairs <- pairs[!duplicated(pairs$input_gene), ]
      }
      
      combined_df <- merge(data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To keep the non-associated proteins
    }
  }
  
  stopifnot("There is no OrgDb package for the species" = is.character(specie_db) && length(specie_db) == 1)
  if (!requireNamespace(specie_db, quietly = TRUE)){
    stop("Package ", specie_db, " is not installed: BiocManager::install(\"", specie_db, "\")", call. = FALSE)
  }
  orgdb <- getExportedValue(specie_db, specie_db)
  
  
  ####################
  # CALLING enrichGO
  ####################
  
  base_df  <- if (use_ortholog) combined_df 
              else data
  id_col   <- if (use_ortholog) "ortholog_gene" 
              else "Gene.Names"
  universe <- unique(na.omit(base_df[[id_col]]))
  gene     <- unique(na.omit(base_df[[id_col]][which(base_df$Change %in% c("Up", "Down"))]))
  
  
  GO_res <- clusterProfiler::enrichGO(gene = gene, 
                     OrgDb = orgdb, 
                     keyType = keyType, 
                     ont = ont, 
                     universe = universe, ...)
  
  #################
  # SAVING RESULTS
  #################
  
  if (is.null(GO_res)){
    warning("GO ", ont, ": no enrichment result for ", comp, call. = FALSE)
    return(NULL)
  }
  
  res_name <- .res_names(method = "ORA", annot = "GO", specification = ont, comparison = comp,
                         ortholog = use_ortholog, ortholog_sp = ortholog_sp)
  
  res_track <- add_results(se_track, GO_res, res_name, from = "DEPs",
                           params = list(ortholog_sp = ortholog_sp, tax_level = tax_level,
                                         conserved = conserved_data, loss_rate = loss_rate_orth),
                           record_step = TRUE)

  attr(GO_res, "se_track") <- res_track
  return(GO_res)

}

#' WikiPathways enrichment analysis
#'
#' @param data data.frame with the data of ONE comparison (columns Protein.IDs and Change)
#' @param se_track the SummarizedExperiment where the result is saved
#' @param organism scientific name of the species of the data (listed in get_wp_organisms())
#' @param ... arguments passed to enrichWP()
#' 
#' @return The enrichment result, with the updated SummarizedExperiment in its attribute `se_track`.
#'   `NULL`, with a warning, if there is no enrichment. In that case, the `se_track` is not updated.
#' 
#' @export
wp_enricher <- function(data, se_track, organism, ...){
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  comp <- .get_comparison(data)
  
  ###############################
  # CHECKING SPECIE AND ORTHOLOG
  ###############################
  
  specie_available <- wp_species(organism)
  use_ortholog <- is.null(specie_available)
  
  ortholog_sp    <- NULL
  conserved_data <- NULL
  loss_rate_orth <- NULL
  tax_level      <- NULL
  
  if (use_ortholog){
    
    ortholog_res <- find_ortholog(data, organism, "WP")
    
    if (is.null(ortholog_res)){
      stop("WP analysis cannot be carried out. There is no annotation data for the species, nor for any ortholog.")
    }
    else {
      ortholog_df <- ortholog_res$orth_df
      ortholog_sp <- ortholog_res$orth_candidate
      organism <- ortholog_sp # If an ortholog is needed
      conserved_data <- ortholog_res$conserved
      loss_rate_orth <- ortholog_res$loss_rate
      tax_level <- ortholog_res$tax_level
      
      pairs <- unique(ortholog_df[,c("input_gene", "ortholog_gene")])
      
      if (anyDuplicated(pairs$input_gene) > 0){
        warning("Some proteins have more than one ortholog; only the first one is kept", call. = FALSE)
        pairs <- pairs[!duplicated(pairs$input_gene), ]
      }
      
      combined_df <- merge(data, pairs,
                           by.x = "Protein.IDs",
                           by.y = "input_gene",
                           all.x = TRUE) # To keep the non-associated proteins
    }
  }
  
  
  ####################
  # CALLING enrichWP
  ####################
  
  base_df <- if (use_ortholog) combined_df
             else data
  sig     <- which(base_df$Change %in% c("Up", "Down"))
  
  if (use_ortholog){
    sym_universe <- unique(na.omit(base_df$ortholog_gene))
    sym_gene     <- unique(na.omit(base_df$ortholog_gene[sig]))
    map          <- .symbols_to_uniprot(sym_universe, .get_taxid(organism))
    up_universe  <- unique(map$uniprot)
    up_gene      <- unique(map$uniprot[map$symbol %in% sym_gene])
  } 
  
  else {
    up_universe  <- unique(na.omit(base_df$Protein.IDs))
    up_gene      <- unique(na.omit(base_df$Protein.IDs[sig]))
  }
  
  ent      <- .uniprot_to_entrez(up_universe)
  universe <- unique(ent$entrez)
  gene     <- unique(ent$entrez[ent$uniprot %in% up_gene])
  
  WP_res <- clusterProfiler::enrichWP(gene = gene, 
                     organism = organism, 
                     universe = universe, ...)
  
  if (is.null(WP_res)){
    warning("WP: no enrichment result for ", comp, call. = FALSE)
    return(NULL)
  }
  
  res_name <- .res_names(method = "ORA", annot = "WP", comparison = comp,
                         ortholog = use_ortholog, ortholog_sp = ortholog_sp)
  
  res_track <- add_results(se_track, WP_res, res_name, from = "DEPs",
                           params = list(ortholog_sp = ortholog_sp, 
                                         tax_level = tax_level, conserved = conserved_data, 
                                         loss_rate = loss_rate_orth),
                           record_step = TRUE)
 
  attr(WP_res, "se_track") <- res_track
  return(WP_res)
  
}

#' Pathway Commons enrichment analysis function (only Homo sapiens)
#'
#' @param data data.frame of ONE comparison with the columns Protein.IDs (keyType "uniprot") or Gene.Names (keyType "hgnc"), 
#'   and Change (Up, Down or No change)
#' @param se_track the SummarizedExperiment where the result is tracked (see kegg_enricher)
#' @param keyType "hgnc" (the IDs are taken from Gene.Names) or "uniprot" (from Protein.IDs)
#' @param pc_data FALSE until the Pathway Commons version was saved (see save_pc_version). It is returned in the attribute
#'   `pc_data` of the result, to give it to the next call
#' @param save_pc_version if TRUE, the current Pathway Commons data are downloaded and saved
#'   in file_path (.rds) with .download_PC_data(). FALSE by default
#' @param fixed_pc_version if TRUE, the Pathway Commons data are read from file_path (.rds) with
#'   .load_PC_data() instead of downloading the latest version. FALSE by default
#' @param file_path path of the .rds file WITHOUT the extension. Needed if save_pc_version or
#'   fixed_pc_version is TRUE
#' @param ... arguments passed to enrichPC() (and then to enricher())
#'
#' @return The result of clusterProfiler::enrichPC(), with the updated SummarizedExperiment in its attribute `se_track`
#'   and `pc_data` in the attribute `pc_data`. `NULL`, with a warning, if there is no enrichment. In that case, the
#'   `se_track` is not updated.
#'
#' @details The step saved in the `se_track` has the version of Pathway Commons that was used (`pc_version`, `pc_url` and
#'   `pc_accessed`) and, if a saved version is used (`fixed_pc_version`), the file and its md5.
#'
#' @export
pc_enricher <- function(data, se_track, keyType = c("hgnc", "uniprot"), pc_data = FALSE,
                        save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL, ...){
  
  ###############
  # CHECKING ARGS
  ###############

  keyType <- match.arg(keyType)
  
  if (keyType == "uniprot"){
    warning("keyType 'uniprot': the Pathway Commons file read by enrichPC seems 
            to have HGNC symbols, so the UniProt IDs may not match", call. = FALSE)
  }
  
  stopifnot(is.data.frame(data),
            inherits(se_track, "SummarizedExperiment"),
            is.logical(save_pc_version), length(save_pc_version) == 1, !is.na(save_pc_version),
            is.logical(fixed_pc_version), length(fixed_pc_version) == 1, !is.na(fixed_pc_version))
  
  comp <- .get_comparison(data)

  # Both options need the path of the .rds file
  if (save_pc_version || fixed_pc_version){
    stopifnot("file_path has to be given when save_pc_version or fixed_pc_version is TRUE" =
                is.character(file_path) && length(file_path) == 1 && !is.na(file_path))
  }
  
  ######################
  # PATHWAY COMMONS DATA
  ######################
  
  # Download the data only in the first call of pc_enricher
  if (save_pc_version && isFALSE(pc_data)){
    .download_PC_data(file_path)
    pc_data <- TRUE
  }
  
  pcdata <- NULL
  
  if (fixed_pc_version){
    if (!file.exists(paste0(file_path, ".rds"))){
      stop("The file '", paste0(file_path, ".rds"), "' does not exist,
           create it with save_pc_version = TRUE", call. = FALSE)
    }
    pcdata <- .load_PC_data(file_path)
  }
  
  #################
  # SELECTING GENES
  #################
  
  id_col <- switch(keyType,
                   uniprot = "Protein.IDs",
                   hgnc    = "Gene.Names")
  
  stopifnot(all(c(id_col, "Change") %in% colnames(data)))
  
  base_df <- data
  
  universe <- unique(na.omit(base_df[[id_col]])) # 
  gene     <- unique(na.omit(base_df[[id_col]][which(base_df$Change %in% c("Up", "Down"))]))
  
  ##################
  # CALLING enrichPC
  ##################
  
  if (fixed_pc_version){
    # enrichPC downloads the latest version automatically
    PC_res <- clusterProfiler::enricher(gene, gson = pcdata, universe = universe, ...)
    
    if (!is.null(PC_res)){
      PC_res@ontology <- pcdata@gsname
      PC_res@organism <- pcdata@species
    }
  } else {
    PC_res <- clusterProfiler::enrichPC(gene, universe = universe, ...)
  }
  
  ################
  # SAVING RESULTS
  ################
  
  if (is.null(PC_res)){
    warning("PC doesn't return any enrichment", call. = FALSE)
    return(NULL)
  }
  
  res_name  <- .res_names(method = "ORA", annot = "PC", comparison = comp)
  
  pc_file <- if (fixed_pc_version) paste0(file_path, ".rds") 
             else NULL
  
  # The version of Pathway Commons that was used: with fixed_pc_version, the one saved with the .rds file (.download_PC_data);
  # if not, the latest one, which is the one that enrichPC downloads
  pc_info <- if (fixed_pc_version) attr(pcdata, "pc_info", exact = TRUE) 
             else .pc_info(clusterProfiler:::get_pc_gmtfile())
  
  res_track <- add_results(se_track, PC_res, res_name, from = "DEPs",
                           params = list(keyType     = keyType, 
                                         pc_version  = pc_info$pc_version,
                                         pc_url      = pc_info$pc_url,
                                         pc_accessed = pc_info$pc_accessed,
                                         pc_file     = pc_file,
                                         pc_md5      = if (fixed_pc_version) unname(tools::md5sum(pc_file)) else NULL),
                           record_step = TRUE)
  
  attr(PC_res, "se_track") <- res_track
  attr(PC_res, "pc_data")  <- pc_data
  return(PC_res)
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
  
  res <- UniProt.ws::mapUniProt(from = "Gene_Name", to = "UniProtKB",
                                columns = c("accession", "reviewed", "protein_existence"),
                                query = list(taxId = taxid, ids = symbols))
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
  res <- UniProt.ws::mapUniProt(from = "UniProtKB_AC-ID", to = "GeneID", query = uniprot)
  
  return(data.frame(uniprot = res$From, entrez = res$To, stringsAsFactors = FALSE))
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