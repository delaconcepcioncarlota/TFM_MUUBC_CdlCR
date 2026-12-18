# available_species.R

# Species that have annotation in the databases asked (GO, WP and KEGG) at the same time (available_all). They are the ones whose
# annotation can be used for all the databases of an analysis, so they are the candidates of ortholog_search = "sameSpecies".

# Nothing is kept between calls: what is downloaded (species of g:Profiler, of the databases, list of organisms of KEGG, lineages...) 
# is passed from one function to the next as an argument (see the attribute "gprofiler_species" of .get_available_all()) and it is 
# deleted when the analysis ends. There is no cache.


#' Species that have annotation in the databases asked
#'
#' The species that have annotation in GO, WikiPathways and KEGG at the same time (or in the databases of `sources`). It needs internet 
#' (Bioconductor, WikiPathways, KEGG, g:Profiler and UniProt). Everything is downloaded in every call.
#'
#' @param sources databases that have to have the species: any of `"GO"`, `"KEGG"` and `"WP"`. All of them by default.
#'
#' @return A data.frame with one row per species and the names and codes that each database uses (see `.get_available_all()`).
#'
#' @export
get_available_species <- function(sources = c("GO", "KEGG", "WP")){
  
  out <- .get_available_all(sources)
  attr(out, "gprofiler_species") <- NULL
  
  return(out)
}


#' Species with annotation in the databases asked at the same time (internal)
#'
#' GO and WP have their own table of species (`.available_go()` and `.available_wp()`), obtained only when they 
#' are asked. They are crossed by the name of the species in g:Profiler, so synonyms are the same species (e.g. *Canis familiaris* 
#' in GO and *Canis lupus familiaris* in WP). KEGG is only checked for those species (`.available_kegg()`): the candidates
#' have to have ONE organism code before they compete, otherwise the analysis would fail after the search. Only if KEGG is the only database asked, the
#' species of g:Profiler are checked.
#'
#' @param sources databases that have to have the species: any of `"GO"`, `"KEGG"` and `"WP"` (KEGG also stands for MKEGG).
#' @return A data.frame with one row per species and the columns `key` (lower case name used to cross the tables), `gprofiler` (name in
#'   g:Profiler, `NA` if it is not known, and then it can not be used as ortholog), `name` (the name in g:Profiler or, if there is
#'   none, the first one of the databases) and the ones of the databases asked: `go_name`, `go_package` and `go_strains` (GO), 
#'   `wp_name` (WP), `kegg_name` and `kegg_code` (KEGG). The table of species of g:Profiler that was used is in its attribute
#'   `gprofiler_species`, so the next functions do not download it again (see `.available_gp()`).
#' @keywords internal
#' @noRd
.get_available_all <- function(sources = c("GO", "KEGG", "WP")){
    
    ###############
    # CHECKING ARGS
    ###############

    stopifnot(is.character(sources))

    sources <- intersect(c("GO", "KEGG", "WP"), sources)
    stopifnot("sources has to have GO, KEGG or WP" = length(sources) > 0)

    # Downloaded once and passed to every function that needs it
    gp <- .gprofiler_species()

    ###################
    # GO AND WP TABLES
    ###################

    others <- setdiff(sources, "KEGG")

    tabs <- lapply(others, function (s){
        switch(s, GO = .available_go(gp),  
                  WP = .available_wp(gp))
    })

    out <- if (length(tabs) > 0) tabs[[1]] 
           else NULL
    # Getting common species
    for (tab in tabs[-1]){
        out <- merge(out, tab[, setdiff(names(tab), "gprofiler"), drop = FALSE], by = "key")
    }

    ########
    # KEGG
    ########

    if ("KEGG" %in% sources){
        kegg <- .available_kegg(pool = out, gp = gp)
        
        out <- if (is.null(out)) kegg 
            else merge(out, kegg[, c("key", "kegg_name", "kegg_code")], by = "key")
    }

    ##########
    # NAMES
    ##########

    # The name in g:Profiler is the one used for UniProt and for the results. Without it, the first one that there is
    out$name <- out$gprofiler
    for (col in c("wp_name", "go_name", "kegg_name")){
        if (col %in% names(out)){
        out$name <- ifelse(is.na(out$name), out[[col]], out$name)
        }
    }

    out <- out[, c("key", "gprofiler", "name", setdiff(names(out), c("key", "gprofiler", "name"))), drop = FALSE]
    rownames(out) <- NULL

    # The attribute added
    attr(out, "gprofiler_species") <- gp

    return(out)
}


#' Table of species of g:Profiler used to obtain the species available (internal)
#'
#' @param available data.frame returned by `.get_available_all()`.
#' @return The table of species of g:Profiler saved in its attribute. If it does not have it, it is downloaded.
#' @keywords internal
#' @noRd
.available_gp <- function(available){
  
  gp <- attr(available, "gprofiler_species", exact = TRUE)
  
  if (is.null(gp)){
    gp <- .gprofiler_species()
  }
  
  return(gp)
}


#' Species with GO annotation (internal)
#'
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @return A data.frame with `go_name`, `go_package` (OrgDb package; the first one if the species has several strains, as an ortholog
#'   the strain does not matter), `go_strains` (the strains separated by ";", empty if there is none), `gprofiler` and `key`.
#' @keywords internal
#' @noRd
.available_go <- function(gp){

  # The only call that shows the warnings of Bioconductor, so they appear once in each analysis
  go <- .go_available_table(warn = TRUE)
  sp <- unique(go$species)

  out <- data.frame(go_name    = sp,
                    go_package = vapply(sp, function (s) go$package[go$species == s][1], character(1), USE.NAMES = FALSE),
                    go_strains = vapply(sp, function (s) paste(stats::na.omit(go$strain[go$species == s]), collapse = ";"),
                                        character(1), USE.NAMES = FALSE),
                    gprofiler  = .to_gprofiler(sp, gp),
                    stringsAsFactors = FALSE)
  out$key <- .make_key(out$go_name, out$gprofiler)

  return(out[!duplicated(out$key), , drop = FALSE])
}


#' Species with WikiPathways annotation (internal)
#'
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @return A data.frame with `wp_name`, `gprofiler` and `key`.
#' @keywords internal
#' @noRd
.available_wp <- function(gp){

  wp_names <- unique(clusterProfiler::get_wp_organisms())

  out <- data.frame(wp_name   = wp_names,
                    gprofiler = .to_gprofiler(wp_names, gp),
                    stringsAsFactors = FALSE)
  out$key <- .make_key(out$wp_name, out$gprofiler)

  return(out[!duplicated(out$key), , drop = FALSE])
}


#' Species with KEGG annotation (internal)
#'
#' Only the species of `pool` are looked for in the list of organisms of KEGG (`list/genome`, one call) and only the ones 
#' with ONE organism code are kept (`get_annotation()` needs a unique one). The complete name is looked for first and, if it is not there and a 
#' name has two words, the binomial name.
#'
#' @param pool `NULL` or a data.frame with the species to check: `key` and any of `gprofiler`, `go_name` and `wp_name` (the names that the species 
#'   has in the other databases). If it is `NULL`, the species of g:Profiler are checked.
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @return A data.frame with `key`, `gprofiler`, `kegg_name` and `kegg_code`, one row per species of `pool` that has ONE organism code.
#' @keywords internal
#' @noRd
.available_kegg <- function(pool = NULL, gp = .gprofiler_species()){
  
  # One call to KEGG (the pause of .get_res() keeps the limit of 3 calls per second)
  orgs_kegg     <- .get_org_lists("https://rest.kegg.jp/list/genome")
  kegg          <- .get_KEGG_species(orgs_kegg, length(orgs_kegg))
  kegg$full     <- tolower(trimws(kegg$species))
  kegg$binomial <- .binomial(kegg$species)
  
  # The species to look for
  if (is.null(pool)){
    gp_names <- unique(as.character(gp$scientific_name))
    pool     <- data.frame(key = tolower(gp_names), gprofiler = gp_names, stringsAsFactors = FALSE)
  }
  stopifnot(is.data.frame(pool), "key" %in% names(pool))
  
  name_cols <- intersect(c("gprofiler", "go_name", "wp_name"), names(pool))
  
  hits <- lapply(seq_len(nrow(pool)), function (i){
    
    names_sp <- unique(tolower(trimws(stats::na.omit(c(pool$key[i], unlist(pool[i, name_cols]))))))
    
    h <- kegg[kegg$full %in% names_sp, , drop = FALSE]
    
    # Only if the complete name is not in KEGG (strains) and the name has two words (not hybrids), the binomial name is used
    two_words <- names_sp[lengths(strsplit(names_sp, " +")) == 2]
    if (nrow(h) == 0 && length(two_words) > 0){
      h <- kegg[kegg$binomial %in% two_words, , drop = FALSE]
    }
    h
  })
  n_codes <- vapply(hits, nrow, integer(1))
  
  # Species with several organism codes in KEGG
  several <- pool$key[n_codes > 1]
  if (length(several) > 0){
    warning("These species have several organism codes in KEGG, so they are not used as ortholog: ", 
            paste0(several, " (", n_codes[match(several, pool$key)], " codes)", collapse = ", "), call. = FALSE)
  }
  
  keep <- n_codes == 1
  out  <- data.frame(key       = pool$key[keep],
                     gprofiler = if ("gprofiler" %in% names(pool)) pool$gprofiler[keep] else NA_character_,
                     kegg_name = vapply(hits[keep], function (h) as.character(h$species[1]), character(1)),
                     kegg_code = vapply(hits[keep], function (h) as.character(h$kegg_code[1]), character(1)),
                     stringsAsFactors = FALSE)
  
  return(out[!duplicated(out$key), , drop = FALSE])
}


#' Is the species a bacterium? (internal)
#'
#' The lineage of the species is asked to UniProt (lineage_ids) and it is looked for the taxonomy ID of Bacteria (2).
#'
#' @param species scientific name of the species.
#' @return `TRUE` or `FALSE`. If UniProt gives no lineage, `FALSE` with a warning .
#' @keywords internal
#' @noRd
.is_bacteria <- function(species){

  stopifnot(is.character(species), length(species) == 1, !is.na(species))

  lineage <- tryCatch(.quiet(UniProt.ws::queryUniProt(query = paste0('organism_name:"', species, '"'),
                                                      fields = c("accession", "organism_id", "lineage_ids"), n = 1)),
                      error = function (e) NULL)

  ids <- tryCatch(.get_taxIDs(lineage)$taxid, error = function (e) NULL)

  if (is.null(ids)){
    warning("The lineage of '", species, "' was not obtained from UniProt, so it is not known if it is a bacterium. ",
            "It is treated as if it were not", call. = FALSE)
    return(FALSE)
  }

  # taxonomy ID of Bacteria
  return("2" %in% ids)
}


#' Is the species in the species available? (internal)
#'
#' @param specie scientific name of the species.
#' @param available data.frame returned by `.get_available_all()`.
#' @return `TRUE` or `FALSE`. The name is compared as it is, as its synonym and as its name in g:Profiler, with all the names of the table.
#'   The strain does not matter.
#' @keywords internal
#' @noRd
.species_in_available <- function(specie, available){

  stopifnot(is.character(specie), length(specie) == 1, !is.na(specie), is.data.frame(available))

  sp   <- .apply_synonyms(specie)
  keys <- tolower(c(specie, sp, .to_gprofiler(sp, .available_gp(available))))
  keys <- keys[!is.na(keys)]

  cols  <- intersect(c("key", "name", "gprofiler", "go_name", "wp_name", "kegg_name"), names(available))
  known <- tolower(unlist(available[cols], use.names = FALSE))

  return(any(keys %in% known))
}


#' Names that g:Profiler does not know and their synonym (internal)
#'
#' `orthogene::map_species()` does not resolve old names (*Canis familiaris* is not found in g:Profiler). Add here the ones that
#' appear in the checks of the species. 
#' FIX ME if another specie has to be added
#' @return Named character vector: names = the name that is not found, values = the name that is used instead.
#' @keywords internal
#' @noRd
.species_synonyms <- function(){
  c("Canis familiaris" = "Canis lupus familiaris")
}

.apply_synonyms <- function(x){
  syn <- .species_synonyms()
  ifelse(x %in% names(syn), unname(syn[x]), x)
}

# Binomial name in lower case: the two first words
.binomial <- function(x){
  tolower(sub("^([^ ]+ +[^ ]+).*", "\\1", trimws(x)))
}

# Lower case name used to cross the tables of the databases: the one in g:Profiler or, if it is not known, the own one
.make_key <- function(name, gprofiler){
  tolower(ifelse(is.na(gprofiler), name, gprofiler))
}


#' Species of g:Profiler (internal)
#'
#' @return The table of `orthogene::all_species(method = "gprofiler")` as a data.frame. It is downloaded in every call, so the functions
#'   that need it receive it as an argument. It stops if it can not be obtained.
#' @keywords internal
#' @noRd
.gprofiler_species <- function(){

  sp <- tryCatch(suppressMessages(orthogene::all_species(method = "gprofiler", verbose = FALSE)),
                 error = function (e) NULL)

  if (is.null(sp) || NROW(sp) == 0){
    stop("The species of g:Profiler could not be obtained (orthogene::all_species). Check the internet connection", call. = FALSE)
  }

  return(as.data.frame(sp))
}


#' Versions of what was downloaded or used to search the ortholog (internal)
#'
#' @param gp table of species of g:Profiler (`.gprofiler_species()`), where the version is.
#' @return A list with the version of the species table of g:Profiler (column `version`), the versions of the
#'   packages `orthogene`, `UniProt.ws` and `clusterProfiler`, the version of Bioconductor and the date and time. `NA` for what can not be known.
#'   It is saved in the se_track, in the step `finded_ortholog`.
#' @keywords internal
#' @noRd
.cloud_versions <- function(gp){

  pkg_version <- function (p) tryCatch(as.character(utils::packageVersion(p)), error = function (e) NA_character_)

  list(gprofiler_version = if (is.data.frame(gp) && "version" %in% names(gp)) paste(unique(as.character(gp$version)), collapse = ";") else NA_character_,
       orthogene         = pkg_version("orthogene"),
       UniProt.ws        = pkg_version("UniProt.ws"),
       clusterProfiler   = pkg_version("clusterProfiler"),
       bioconductor      = tryCatch(as.character(BiocManager::version()), error = function (e) NA_character_),
       accessed          = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
}


#' Name of the species in g:Profiler (internal)
#'
#' The name is looked for in the table of species of g:Profiler (scientific name and display name) and, if it is not there,
#' with `orthogene::map_species()`, after changing the known synonyms.
#'
#' @param x character vector with scientific names.
#' @param gp table of species of g:Profiler (`.gprofiler_species()`). It is downloaded if it is not given.
#' @return A character vector of the same length with the name in g:Profiler. `NA` where g:Profiler does not know the species.
#' @keywords internal
#' @noRd
.to_gprofiler <- function(x, gp = .gprofiler_species()){

  stopifnot(is.character(x))

  used <- .apply_synonyms(x)
  sci  <- tolower(gp$scientific_name)
  disp <- tolower(gp$display_name)

  vapply(used, function (sp){

    i <- match(tolower(sp), sci)
    if (is.na(i)){
      i <- match(tolower(sp), disp)
    }
    if (!is.na(i)){
      return(as.character(gp$scientific_name[i]))
    }

    res <- tryCatch(suppressMessages(orthogene::map_species(species = sp, method = "gprofiler", verbose = FALSE)),
                    error = function (e) NULL)
    res <- if (is.null(res) || length(res) == 0 || is.na(res[[1]])) NA_character_ else as.character(unname(res))[1]
    
    # map_species() can give a different species for a name it does not know (e.g. Escherichia coli -> Echinococcus oligarthrus)
    if (!is.na(res) && !.accept_mapped(sp, res)) NA_character_ else res
  }, character(1), USE.NAMES = FALSE)
}


#' Is the name that `orthogene::map_species()` gave a name of the same species? (internal)
#'
#' `map_species()` looks for the closest name, so for a species that g:Profiler does not have it can give another one. The name is accepted 
#' only if it has the same genus (e.g. *Plasmodium falciparum* -> *Plasmodium falciparum 3D7*) or the same epithet 
#' (*Magnaporthe oryzae* -> *Pyricularia oryzae*).
#'
#' @param query name given.
#' @param mapped name that `map_species()` gave.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
.accept_mapped <- function(query, mapped){
  
  q <- strsplit(tolower(trimws(query)),  " +")[[1]]
  m <- strsplit(tolower(trimws(mapped)), " +")[[1]]
  
  if (length(q) < 2 || length(m) < 2){
    return(FALSE)
  }
  
  return(identical(q[1], m[1]) || identical(q[2], m[2]))
}
