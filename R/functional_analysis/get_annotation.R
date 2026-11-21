# get_annotation.R

get_annotation <- function(data, specie, onto, subont = NA_character_, keyType = NULL,
                           TERM2GENE = NULL, TERM2NAME = NULL, need_gson = FALSE, entrez_col = "EntrezID",
                           pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL)){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.data.frame(data), all(c("Protein.IDs", "Gene.Names") %in% names(data)),
            is.character(specie), length(specie) == 1, !is.na(specie),
            onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))
  
  if (onto == "GO"){
    stopifnot("subont has to be BP, MF or CC for GO" = subont %in% c("BP", "MF", "CC"),
              "keyType has to be SYMBOL, UNIPROT or ENTREZID for GO" = is.character(keyType) && length(keyType) == 1 &&
                keyType %in% c("SYMBOL", "UNIPROT", "ENTREZID"))
  }
  if (onto %in% c("KEGG", "MKEGG")){
    stopifnot("keyType has to be uniprot for KEGG and MKEGG" = identical(keyType, "uniprot"))
  }
  
  # Type of identifier of the annotation: it decides how the proteins are converted (see .build_id_map)
  id_type <- switch(onto,
                    GO   = c(SYMBOL = "symbol", UNIPROT = "uniprot", ENTREZID = "entrez")[[keyType]],
                    KEGG = ,
                    MKEGG = "uniprot",
                    WP   = "entrez",
                    PC   = "symbol")
  
  #######################
  # SPECIES AND ORTHOLOGS
  #######################
  
  available <- species_in_db(specie, onto)
  organism  <- specie       # species whose annotation is used
  ortholog  <- NULL
  pairs     <- NULL
  
  if (is.null(available)){
    
    # Pathway Commons only has Homo sapiens, there is no ortholog search for it
    if (onto == "PC"){
      stop("PC annotation analysis just can be carry out with Homo sapiens", call. = FALSE)
    }
    
    warning("The specie ", specie, " was not founded on ", onto, " annotation dataset. ",
            "An ortholog will be searched", call. = FALSE)
    
    orth      <- .get_orthologs(data, specie, onto)
    pairs     <- orth$pairs
    ortholog  <- orth$result
    organism  <- ortholog$orth_candidate
    available <- species_in_db(organism, onto)      # the annotation of the ortholog
  }
  
  ############
  # ANNOTATION
  ############
  
  gson  <- NULL
  orgdb <- NULL
  
  if (onto == "GO"){
    # go_species() gives the name of the OrgDb package
    stopifnot("There is no OrgDb package for the species" = is.character(available) && length(available) == 1)
    if (!requireNamespace(available, quietly = TRUE)){
      stop("Package ", available, " is not installed: BiocManager::install(\"", available, "\")", call. = FALSE)
    }
    orgdb <- getExportedValue(available, available)
    
    # FIX ME: check if gson_GO spread the annotations of the parental terms. (GSEA needs gson) 
    if (need_gson && is.null(TERM2GENE)){
      gson <- clusterProfiler::gson_GO(orgdb, keyType, subont)
    }
    
  } else if (is.null(TERM2GENE)){
    
    gson <- switch(onto,
                   KEGG  = ,
                   MKEGG = {
                     kegg_info <- clusterProfiler::search_kegg_organism(organism, by = "scientific_name", 
                                                                        ignore.case = TRUE)
                     stopifnot("The species has not a unique KEGG organism code" = length(kegg_info$kegg_code) == 1)
                     # Using gson_KEGG avoid download the annotation on each enrichKEGG call 
                     clusterProfiler::gson_KEGG(kegg_info$kegg_code, onto, "uniprot")
                   },
                   WP    = clusterProfiler::gson_WP(available),
                   PC    = .get_pc_gson(pc_options))
  }
  
  #############
  # IDENTIFIERS
  #############
  
  # If EntrezID doesnt exist, it been converted now from UniProt data
  id_map <- .build_id_map(data, pairs, id_type, organism, entrez_col)
  
  return(list(onto      = onto,
              subont    = subont,
              specie    = specie,
              organism  = organism,
              ortholog  = ortholog,
              gson      = gson,
              orgdb     = orgdb,
              TERM2GENE = TERM2GENE,
              TERM2NAME = TERM2NAME,
              keyType   = keyType,
              id_type   = id_type,
              id_map    = id_map))
}

# Internal function -> to search the ortholog of the species (find_ortholog) and its pairs protein - ortholog gene

.get_orthologs <- function(data, specie, onto){
  
  ortholog_res <- find_ortholog(data, specie, onto)
  
  if (is.null(ortholog_res)){
    stop(onto, " analysis can not be carry out. ",
         "There not exist annotation data for the species neither ortholog.", call. = FALSE)
  }
  
  pairs <- unique(ortholog_res$orth_df[, c("input_gene", "ortholog_gene")])
  
  if (anyDuplicated(pairs$input_gene) > 0){
    warning("Some proteins have more than one ortholog, only the first one is kept", call. = FALSE)
    pairs <- pairs[!duplicated(pairs$input_gene), ]
  }
  
  return(list(result = ortholog_res, pairs = pairs))
}


# Internal function -> table that converts each protein of the data into the identifier(s) of the annotation
#
# id_type: "symbol", "uniprot" or "entrez". With an ortholog (pairs is not NULL) the symbols are
# the ones of the ortholog, converted to UniProt with .symbols_to_uniprot() if the annotation needs it.

.build_id_map <- function(data, pairs = NULL, id_type = c("symbol", "uniprot", "entrez"), organism, entrez_col = "EntrezID"){
  
  id_type <- match.arg(id_type)
  
  # One row per protein
  d <- unique(data[, c("Protein.IDs", "Gene.Names")])
  d <- d[!duplicated(d$Protein.IDs), ]
  
  m <- data.frame(Protein.IDs = d$Protein.IDs, 
                  symbol      = if (is.null(pairs)) d$Gene.Names 
                  else pairs$ortholog_gene[match(d$Protein.IDs, pairs$input_gene)],
                  stringsAsFactors = FALSE)
  
  # UniProt accessions (they are the ones of the data, or the ones of the ortholog)
  if (id_type != "symbol"){
    if (is.null(pairs)){
      m$uniprot <- m$Protein.IDs
    } else {
      up        <- .symbols_to_uniprot(unique(stats::na.omit(m$symbol)), .get_taxid(organism))
      m$uniprot <- up$uniprot[match(m$symbol, up$symbol)]
    }
  }
  
  out <- switch(id_type,
                symbol  = data.frame(Protein.IDs = m$Protein.IDs, id = m$symbol, stringsAsFactors = FALSE),
                uniprot = data.frame(Protein.IDs = m$Protein.IDs, id = m$uniprot, stringsAsFactors = FALSE),
                entrez  = {
                  if (is.null(pairs) && !is.null(entrez_col) && entrez_col %in% names(data)){
                    # The Entrez IDs that the loading function already made (a protein can have several, separated by ;)
                    d2    <- unique(data[, c("Protein.IDs", entrez_col)])
                    parts <- strsplit(as.character(d2[[entrez_col]]), ";", fixed = TRUE)
                    data.frame(Protein.IDs = rep(d2$Protein.IDs, lengths(parts)), 
                               id = trimws(unlist(parts)), stringsAsFactors = FALSE)
                  } else {
                    ent <- .uniprot_to_entrez(unique(stats::na.omit(m$uniprot)))
                    # A protein can have several Entrez IDs, and several proteins can have the same one
                    merged <- merge(m[, c("Protein.IDs", "uniprot")], ent, by = "uniprot")
                    data.frame(Protein.IDs = merged$Protein.IDs, id = merged$entrez, stringsAsFactors = FALSE)
                  }
                })
  
  out <- out[!is.na(out$id) & nzchar(out$id), ]
  return(unique(out))
}


# Internal function -> taxonomy ID of a species (UniProt) moved and modified from find_ortholog.R file

.get_taxid <- function(organism){
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  res <- UniProt.ws::queryUniProt(query = paste0('organism_name:"', organism, '"'),
                                  fields = c("accession", "organism_id"), n = 1)
  
  if (is.null(res) || nrow(res) == 0){
    stop("No taxonomy ID was found in UniProt for '", organism, "'", call. = FALSE)
  }
  
  return(as.character(res[["Organism..ID."]][1]))
}


# Internal function -> Pathway Commons annotation as a gson object (the same options as pc_enricher had)
#
# save_pc_version: the current version is downloaded and saved in file_path (.rds) - fixed_pc_version: the version
# saved in file_path is used - none: the latest version is downloaded (as enrichPC does)


.get_pc_gson <- function(pc_options){
  
  stopifnot(is.list(pc_options))
  
  save_pc   <- isTRUE(pc_options$save_pc_version)
  fixed_pc  <- isTRUE(pc_options$fixed_pc_version)
  file_path <- pc_options$file_path
  
  if (save_pc || fixed_pc){
    stopifnot("file_path has to be given when save_pc_version or fixed_pc_version is TRUE" =
                is.character(file_path) && length(file_path) == 1 && !is.na(file_path))
  }
  
  if (save_pc){
    .download_PC_data(file_path)
  }
  
  if (save_pc || fixed_pc){
    if (!file.exists(paste0(file_path, ".rds"))){
      stop("The file '", paste0(file_path, ".rds"), "' does not exist, create it with save_pc_version = TRUE", 
           call. = FALSE)
    }
    return(.load_PC_data(file_path))
  }
  
  url <- clusterProfiler:::get_pc_gmtfile()
  stopifnot("There is not a unique file of Pathway Commons in the latest version" = length(url) == 1)
  
  pcdata <- clusterProfiler::read.gmt.pc(url, output = "gson")
  attr(pcdata, "pc_info") <- .pc_info(url)
  
  return(pcdata)
}
