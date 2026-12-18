# get_annotation.R

#' Annotation of one database for the species of the data, obtained once
#'
#' It does the work that every comparison needed in ORA and GSEA: it checks if the species has annotation, searches an ortholog
#' if it has not, gets the annotation data and builds the table that converts each protein into the identifier of the annotation.
#' `ORA_analysis()` and `GSEA_analysis()` call it once for each annotation (and subontology), not once for each comparison.
#'
#' @details If the species is not in the annotation, its name in g:Profiler (`orthogene::map_species()`, e.g. *Pyricularia oryzae*
#' for *Magnaporthe oryzae*) is tried. If it is not found either, the function returns `NULL` with a warning (the annotation is skipped).
#' If `orth` is given (the ortholog shared by all the annotations, see `find_shared_ortholog()`), the annotation of the ortholog is used
#' for all the databases and the proteins are converted to the genes of the ortholog (not for Pathway Commons, which only has *Homo sapiens*).
#'
#'   The identifier that each annotation needs, and where it comes from:
#'
#'   * GO: `keyType` `"SYMBOL"` uses `Gene.Names`, `"UNIPROT"` uses `Protein.IDs` and `"ENTREZID"` uses the column given in
#'     `entrez_col`.
#'   * KEGG and MKEGG: UniProt accessions (`Protein.IDs`).
#'   * WP: Entrez IDs.
#'   * PC: gene symbols (`Gene.Names`).
#'
#' @param data data.frame with the proteins, in the columns `Protein.IDs`, `Gene.Names` and `EntrezID`. It can have all the 
#' comparisons: the ortholog and the identifiers are chosen with all the proteins given.
#' @param specie scientific name of the species of the data, e.g. `"Homo sapiens"`.
#' @param onto supported annotations are `"GO"`, `"KEGG"`, `"MKEGG"`, `"WP"` and `"PC"`.
#' @param subont subontology, only for GO: `"BP"`, `"MF"` or `"CC"`. `NA` for the others.
#' @param keyType type of identifier. For GO: `"SYMBOL"`, `"UNIPROT"` or `"ENTREZID"`. For KEGG and MKEGG: `"uniprot"`.
#'   `NULL` for WP and PC.
#' @param TERM2GENE,TERM2NAME annotation given by the user. If `TERM2GENE` is given, no annotation is downloaded for KEGG, 
#'   MKEGG, WP and PC, and the species is not checked in the annotation (the identifiers of the data are used as they are).
#' @param need_gson if `TRUE`, GO is also obtained as a gson object. GSEA uses it, so that it has one path for all the
#'   annotations; ORA with GO uses the OrgDb.
#' @param entrez_col name of the column of `data` with the Entrez IDs that the loading function made (default `"EntrezID"`). 
#' With an ortholog the Entrez IDs are the ones of the ortholog (`orth$pairs$ortholog_entrez`) and the column is not used.
#' @param pc_options only for `"PC"`: a list with:
#' * `save_pc_version` (download the latest version of Pathway Commons and save it in `file_path`), 
#' * `fixed_pc_version` (use the version saved in `file_path`) 
#' * `file_path` (path of the .rds file WITHOUT the extension). By default the latest version is downloaded.
#' @param strain strain of the species, only for GO and for the species that have several in the table of OrgDb (e.g. `"K12"` or `"Sakai"` for 
#'   *Escherichia coli*, see [go_species()]). `NA` (default) if it has none. It is not used if `orth` is given.
#' @param orth `NULL` (default) or the ortholog shared by all the annotations: what `find_shared_ortholog()` returns (a list with 
#'   `orth_candidate`, `annotation_names` and `pairs`, at least). `ORA_analysis()` and `GSEA_analysis()` search it once for all the
#'   annotations and subontologies.
#' @param sp_res `NULL` (default) or the `sp_res` returned by a previous call with the same species and annotation (the search of
#'   the species in the annotation, see `.resolve_species()`), so that the user is informed once for all the subontologies of GO. 
#'   It is not used if `orth` is given.
#'
#' @return `NULL`, with a warning, if the species is not in the annotation and there is no `orth`, unless `TERM2GENE` is
#'   given for KEGG, MKEGG, WP or PC. Otherwise, a list with:
#'
#'   * `onto`, `subont`, `keyType`, `TERM2GENE`, `TERM2NAME`: the arguments, as they were given.
#'   * `specie`: the species of the data. `organism`: the species whose annotation is used (the same, its synonym in g:Profiler,
#'     or its ortholog).
#'   * `ortholog`: `orth` (what `find_shared_ortholog()` returns), or `NULL` if the species has annotation.
#'   * `gson`: the annotation as a GSON object (`NULL` for GO, unless `need_gson = TRUE`, or if `TERM2GENE` was given).
#'   * `orgdb`: the OrgDb object (only for GO).
#'   * `id_type`: `"symbol"`, `"uniprot"` or `"entrez"`.
#'   * `id_map`: data.frame that converts each protein into the identifier of the annotation (see `.build_id_map()`).
#'   * `pc_file`: the saved version of Pathway Commons that was used (`NULL` if it was the latest one).
#'   * `source_info`: where the annotation comes from and its version (see `.annotation_source_info()`). It is saved in the se_track with each result.
#'   * `pairs`: data.frame with `input_gene` (the accession), `ortholog_gene`, `ortholog_uniprot` and `ortholog_entrez`, one row per protein 
#'     (`NULL` if the species has annotation). It is the table used to build `id_map`.
#'   * `sp_res`: the search of the species in the annotation, to be given to the next call of the same ontology (see `sp_res`).
#'   * `species_info`: list with `species_input` (the name given), `species` (the name that was found in the annotation) and
#'     `name_changed` (`TRUE` if the synonym of g:Profiler was needed). It is saved in the se_track with each result.
#'
#' @examples
#' \donttest{
#' prot <- data.frame(Protein.IDs = c("P01042", "P98174"),
#'                    Gene.Names  = c("KNG1", "FGD1"),
#'                    EntrezID    = c("3827", "2245"))
#' annot <- get_annotation(prot, "Homo sapiens", "WP")
#' annot$id_type      # "entrez"
#' annot$id_map       # each protein with its Entrez ID (taken from the column EntrezID)
#' }
#'
#' @export
get_annotation <- function(data, specie, onto, subont = NA_character_, keyType = NULL,
                           TERM2GENE = NULL, TERM2NAME = NULL, need_gson = FALSE, entrez_col = "EntrezID",
                           pc_options = list(save_pc_version = FALSE, fixed_pc_version = FALSE, file_path = NULL),
                           orth = NULL, sp_res = NULL, strain = NA){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.data.frame(data), all(c("Protein.IDs", "Gene.Names") %in% names(data)),
            is.character(specie), length(specie) == 1, !is.na(specie),
            onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"),
            length(strain) == 1, is.na(strain) || is.character(strain),
            is.null(orth) || (is.list(orth) && all(c("orth_candidate", "pairs", "annotation_names") %in% names(orth))),
            is.null(sp_res) || (is.list(sp_res) && all(c("hit", "species", "species_mapped") %in% names(sp_res))))
  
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
  
  # With an ortholog (shared by all the annotations), the annotation of the ortholog is used and the species of the data is not looked for
  if (!is.null(orth)){
    
    # Pathway Commons only has Homo sapiens, there is no ortholog search for it
    if (onto == "PC"){
      stop("PC annotation analysis just can be carry out with Homo sapiens", call. = FALSE)
    }
    
    organism  <- orth$orth_candidate
    ortholog  <- orth
    pairs     <- orth$pairs
    available <- switch(onto,
                        GO    = orth$annotation_names$GO_package,    # name of the OrgDb package
                        KEGG  = ,
                        MKEGG = orth$annotation_names$KEGG_code,     # organism code of KEGG
                        WP    = orth$annotation_names$WP)
    sp_res    <- list(hit = available, species = organism, species_input = specie, name_changed = FALSE, species_mapped = NA_character_)
    
  } else {
    
    # The species is looked for with the given name and, if it is not found, with its name in g:Profiler (synonym).
    # If the user gives TERM2GENE, the annotation does not depend on the species, 
    # so it is not checked and the identifiers of the data are used as they are
    skip_check <- !is.null(TERM2GENE) && onto != "GO"
    
    if (skip_check){
      sp_res <- list(hit = NULL, species = specie, species_input = specie, name_changed = FALSE, species_mapped = NA_character_)
    } else if (is.null(sp_res)){
      sp_res <- .resolve_species(specie, onto, strain)
    }
    available <- sp_res$hit
    organism  <- sp_res$species       # species whose annotation is used (the given name, or its synonym)
    ortholog  <- NULL
    pairs     <- NULL
    
    # If the species is not in the annotation, a warning is given and NULL is returned, so the caller (ORA_analysis, GSEA_analysis)
    # can skip this annotation. The ortholog is searched by the caller (ortholog_search), not here
    if (is.null(available) && !skip_check){
      warning("The species ", specie, " was not found in ", onto, " annotation",
              if (!is.na(sp_res$species_mapped)) paste0(" (neither with this name nor as '", sp_res$species_mapped, "', its name in g:Profiler)"),
              call. = FALSE)
      return(NULL)
    }
  }
  
  #############
  # IDENTIFIERS
  #############
  
  # The Entrez IDs of the species itself are the ones of the loading function. With an ortholog they are
  # the ones of the ortholog (found in find_shared_ortholog()), because they are the ones of another species
  id_map <- .build_id_map(data, pairs, id_type, entrez_col)
  
  ############
  # ANNOTATION
  ############
  
  gson  <- NULL
  orgdb <- NULL
  
  if (onto == "GO"){
    # go_species() gives the name of the OrgDb package
    stopifnot("There is no OrgDb package for the species" = is.character(available) && length(available) == 1)
    # A missing OrgDb package is not installed by the function: it warns, with the way to install it, and the annotation is skipped
    if (!requireNamespace(available, quietly = TRUE)){
      warning("Package ", available, " is not installed, so GO can not be analysed for this species. ",
              "Install it with BiocManager::install(\"", available, "\")", call. = FALSE)
      return(NULL)
    }
    orgdb <- getExportedValue(available, available)
    
    # Not every OrgDb has the same key type. The one that has more of the identifiers of the data is used
    if (!(keyType %in% AnnotationDbi::keytypes(orgdb))){
      candidates <- intersect(switch(id_type, symbol = c("SYMBOL", "COMMON", "ALIAS", "ORF"), uniprot = "UNIPROT", entrez = "ENTREZID"),
                              AnnotationDbi::keytypes(orgdb))
      overlap    <- vapply(candidates, function (k) sum(id_map$id %in% AnnotationDbi::keys(orgdb, keytype = k)), numeric(1))
      stopifnot("None of the identifiers of the data is in the OrgDb of the species" = length(overlap) > 0 && max(overlap) > 0)
      keyType    <- names(overlap)[which.max(overlap)]
    }
    
    # gson_GO spreads the annotations to the parental terms (using GOALL) and gives the same terms, set sizes and ORA p-values
    # as the OrgDb (checked in decisions.md)
    if (need_gson && is.null(TERM2GENE)){
      gson <- clusterProfiler::gson_GO(orgdb, keyType, subont)
    }
    
  } else if (is.null(TERM2GENE)){
    
    gson <- switch(onto,
                   KEGG  = ,
                   MKEGG = {
                     # With an ortholog the KEGG code is already known (it is unique, see .get_available_all())
                     kegg_code <- if (!is.null(orth)) available else {
                       kegg_info <- clusterProfiler::search_kegg_organism(organism, by = "scientific_name", 
                                                                          ignore.case = TRUE)
                       stopifnot("The species has not a unique KEGG organism code" = length(kegg_info$kegg_code) == 1)
                       kegg_info$kegg_code
                     }
                     # FIX ME: new. It is shown which database is being downloaded (KEGG pathways or MKEGG modules)
                     message("Downloading ", onto, " annotation (", if (onto == "KEGG") "pathways" else "modules", ") for '", kegg_code, "'")
                     # Using gson_KEGG avoid download the annotation on each enrichKEGG call 
                     clusterProfiler::gson_KEGG(kegg_code, onto, "uniprot")
                   },
                   WP    = clusterProfiler::gson_WP(available),
                   PC    = .get_pc_gson(pc_options))
  }
  
  # The saved version of Pathway Commons that was used (NULL if it was the latest one)
  pc_file <- if (onto == "PC" && isTRUE(pc_options$fixed_pc_version)) paste0(pc_options$file_path, ".rds")
  
  # Where the annotation comes from and its version, to be saved in the se_track with each result
  source_info <- .annotation_source_info(onto, 
                                         orgdb_pkg = if (onto == "GO") available,
                                         gson = gson, 
                                         user_annotation = !is.null(TERM2GENE) && onto != "GO",
                                         organism_code = if (onto %in% c("KEGG", "MKEGG") && is.null(TERM2GENE)) kegg_code)
  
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
              id_map    = id_map,
              pc_file   = pc_file,
              source_info = source_info,
              sp_res    = sp_res,
              species_info = if (is.null(orth)) sp_res[c("species", "species_input", "name_changed")]
              else list(species = organism, species_input = specie, name_changed = FALSE),
              pairs     = pairs))
}

#' Where an annotation comes from and its version (internal)
#'
#' @param onto `"GO"`, `"KEGG"`, `"MKEGG"`, `"WP"` or `"PC"`.
#' @param orgdb_pkg name of the OrgDb package (only for GO).
#' @param gson GSON object of the annotation (its slots `gsname`, `version` and `accessed_date`, `NA` if the object has not them).
#' @param user_annotation `TRUE` if the annotation is the `TERM2GENE` of the user.
#' @param organism_code organism code of KEGG (only for KEGG and MKEGG).
#' @return A list with the source, the version (version of the package for GO; version and date of access of the GSON object for the 
#'   others), the date and time of this call and, if it is known, the code of the organism.
#' @keywords internal
#' @noRd
.annotation_source_info <- function(onto, orgdb_pkg = NULL, gson = NULL, user_annotation = FALSE, organism_code = NULL){
  
  accessed <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  
  if (user_annotation){
    return(list(source = "TERM2GENE given by the user", accessed = accessed))
  }
  
  if (onto == "GO"){
    return(list(source = "OrgDb package", package = orgdb_pkg, 
                version = tryCatch(as.character(utils::packageVersion(orgdb_pkg)), error = function (e) NA_character_),
                accessed = accessed))
  }
  
  # FIX ME: the slots gsname, version and accessed_date are the ones of the GSON class; if one does not exist it is NA
  gslot <- function (x){
    tryCatch({
      v <- methods::slot(gson, x)
      if (length(v) == 0) NA_character_ else as.character(v)[1]
    }, error = function (e) NA_character_)
  }
  
  list(source        = switch(onto, KEGG = "KEGG", MKEGG = "KEGG (modules)", WP = "WikiPathways", PC = "Pathway Commons"),
       organism_code = organism_code,
       gsname        = gslot("gsname"),
       version       = gslot("version"),
       accessed_date = gslot("accessed_date"),
       accessed      = accessed)
}


#' Ortholog of the species and the pairs protein - ortholog gene
#'
#' FIX ME: not used by get_annotation() anymore (see find_shared_ortholog()). It is kept for ortholog_search = "closestSpecies".
#'
#' @param data data.frame with the proteins (column `Protein.IDs`).
#' @param specie scientific name of the species of the data.
#' @param onto supported annotations are `"GO"`, `"KEGG"`, `"MKEGG"` and `"WP"` (there is no ortholog search for `"PC"`).
#' @return A list with:
#'
#'   * `result`: what [find_ortholog()] returns.
#'   * `pairs`: data.frame with `input_gene` (the accession) and `ortholog_gene`. One row per protein: if a protein has
#'     several orthologs, only the first one is kept, with a warning.
#' @keywords internal
#' @noRd
.get_orthologs <- function(data, specie, onto){
  
  ortholog_res <- find_ortholog(data, specie, onto)
  
  if (is.null(ortholog_res)){
    stop(onto, " analysis can not be carry out. ",
         "There not exist annotation data for the species neither ortholog.", call. = FALSE)
  }
  
  pairs <- unique(ortholog_res$orth_df[, c("input_gene", "ortholog_gene")])
  
  if (anyDuplicated(pairs$input_gene) > 0){
    warning("Some proteins have more than one ortholog; only the first one is kept", call. = FALSE)
    pairs <- pairs[!duplicated(pairs$input_gene), ]
  }
  
  return(list(result = ortholog_res, pairs = pairs))
}


# FIX ME: Hides the progress indicators that UniProt.ws prints (its functions have no argument to switch them off).
# Output and messages are sunk to a temporary file and restored on exit, even if the call fails
.quiet <- function(expr){
  tmp <- tempfile()
  con <- file(tmp, open = "wt")
  sink(con, type = "output")
  sink(con, type = "message")
  on.exit({
    sink(type = "message")
    sink(type = "output")
    close(con)
    unlink(tmp)
  })
  force(expr)
}


#' Table that converts each protein into the identifier(s) of the annotation
#'
#' With an ortholog the identifiers are the ones of the ortholog (`pairs`), already obtained by `find_shared_ortholog()`.
#'
#' @param data data.frame with `Protein.IDs`, `Gene.Names` and the column of `entrez_col` (`EntrezID`). The Entrez column is
#'   not needed if an ortholog is used.
#' @param pairs `NULL` (the species itself) or the `pairs` of `find_shared_ortholog()` (an ortholog is used): `input_gene` (`Protein.IDs`), 
#'   `ortholog_gene` (symbol), `ortholog_uniprot` and `ortholog_entrez`.
#' @param id_type `"symbol"`, `"uniprot"` or `"entrez"`.
#' @param entrez_col name of the column with the Entrez IDs of the loading function (see [get_annotation()]). It has to exist,
#'   unless an ortholog is used.
#' @return A data.frame with `Protein.IDs` and `id`. One row per protein and identifier, without missing values. A protein can 
#'   have several identifiers and several proteins can share one.
#' @keywords internal
#' @noRd
.build_id_map <- function(data, pairs = NULL, id_type = c("symbol", "uniprot", "entrez"), entrez_col = "EntrezID"){
  
  id_type <- match.arg(id_type)
  
  # One row per protein
  d <- unique(data[, c("Protein.IDs", "Gene.Names")])
  d <- d[!duplicated(d$Protein.IDs), ]
  
  # An ortholog: the identifiers are the ones of the ortholog, one for each protein
  if (!is.null(pairs)){
    
    col <- switch(id_type, symbol = "ortholog_gene", uniprot = "ortholog_uniprot", entrez = "ortholog_entrez")
    out <- data.frame(Protein.IDs = d$Protein.IDs, 
                      id          = as.character(pairs[[col]][match(d$Protein.IDs, pairs$input_gene)]), 
                      stringsAsFactors = FALSE)
    
    out <- out[!is.na(out$id) & nzchar(out$id), ]
    return(unique(out))
  }
  
  out <- switch(id_type,
                symbol  = data.frame(Protein.IDs = d$Protein.IDs, id = d$Gene.Names, stringsAsFactors = FALSE),
                uniprot = data.frame(Protein.IDs = d$Protein.IDs, id = d$Protein.IDs, stringsAsFactors = FALSE),
                entrez  = {
                  
                  stopifnot("data has not the column of Entrez IDs (entrez_col): the loading functions make it" = 
                              is.character(entrez_col) && length(entrez_col) == 1 && entrez_col %in% names(data))
                  
                  # A protein can have several, separated by ;
                  d2    <- unique(data[, c("Protein.IDs", entrez_col)])
                  parts <- strsplit(as.character(d2[[entrez_col]]), ";", fixed = TRUE)
                  data.frame(Protein.IDs = rep(d2$Protein.IDs, lengths(parts)), 
                             id = trimws(unlist(parts)), stringsAsFactors = FALSE)
                })
  
  out <- out[!is.na(out$id) & nzchar(out$id), ]
  return(unique(out))
}


#' Taxonomy ID of a species (internal)
#'
#' @param organism scientific name of the species.
#'
#' @return The taxonomy ID, as a character, of the first result of UniProt for that name (for a species with strains, it can
#'   be the one of a strain). It stops if UniProt gives none.
#'
#' @keywords internal
#' @noRd
.get_taxid <- function(organism){
  
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism))
  
  # The first entry of the species can have the ID of the species but the strain one could be needed.
  # The ID that most reviewed entries have is taken.
  res <- tryCatch(.quiet(UniProt.ws::queryUniProt(query = paste0('organism_name:"', organism, '" AND reviewed:true'),
                                                  fields = c("accession", "organism_id"), n = 200)),
                  error = function (e) NULL)
  
  if (!is.null(res) && nrow(res) > 0){
    return(names(sort(table(as.character(res[["Organism..ID."]])), decreasing = TRUE))[1])
  }
  
  # Without reviewed entries: the first entry
  res <- .quiet(UniProt.ws::queryUniProt(query = paste0('organism_name:"', organism, '"'),
                                         fields = c("accession", "organism_id"), n = 1))
  
  if (is.null(res) || nrow(res) == 0){
    stop("No taxonomy ID was found in UniProt for '", organism, "'", call. = FALSE)
  }
  
  return(as.character(res[["Organism..ID."]][1]))
}


#' Pathway Commons annotation as a GSON object
#'
#' The same options that `pc_enricher()` had. The current version is downloaded and saved in `file_path`
#' (`save_pc_version`), the version saved in `file_path` is used (`fixed_pc_version`), or, with none of them, the latest
#' version is downloaded.
#'
#' @param pc_options list with `save_pc_version`, `fixed_pc_version` and `file_path` (path of the .rds file WITHOUT the extension).
#' @return The GSON object with the pathways of Pathway Commons (genes as HGNC symbols). Its attribute `pc_info` has the 
#'   address, the version and the date, so the version can be recorded in the se_track.
#' @keywords internal
#' @noRd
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
