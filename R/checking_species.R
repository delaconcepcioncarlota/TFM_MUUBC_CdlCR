# checking_species.R
# This .R file will store functions to check if species are in annotation dataset

#' The lookups of [go_species()], [kegg_species()] and [wp_species()] in one function, so the analysis functions ask the
#' same question for every annotation. Pathway Commons only has *Homo sapiens*.
#'
#' @param species scientific name of the species, e.g. `"Homo sapiens"`.
#' @param onto annotations supported are `"GO"`, `"KEGG"`, `"MKEGG"`, `"WP"` and `"PC"`.
#' @param strain strain of the species, only for GO and for the species that have several (see [go_species()]). `NA` (default) if it has none.
#'
#' @return `NULL` if the species is not in the annotation. Otherwise, what its lookup returns:
#' 
#'  * for GO, the name of the OrgDb package
#'  * for KEGG and MKEGG, the table of organisms
#'  * for WP, the name of the species
#'  * for PC, the species.
#'
#' @family species checks
#'
#' @examples
#' species_in_db("Homo sapiens", "GO")        # "org.Hs.eg.db"
#' species_in_db("Homo sapiens", "PC")        # "Homo sapiens"
#' species_in_db("Mus musculus", "PC")        # NULL: Pathway Commons only has Homo sapiens
#' \donttest{
#' species_in_db("Homo sapiens", "KEGG")      # table of KEGG organisms
#' }
#'
#' @export
species_in_db <- function(species, onto, strain = NA){
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species),
            onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))
  
  switch(onto,
         GO    = go_species(species, strain),
         KEGG  = ,
         MKEGG = kegg_species(species),
         WP    = wp_species(species),
         PC    = if (tolower(species) == "homo sapiens") species else NULL)
}

#' Looks for the species in an annotation with its own name and, if it is not there, with its synonym
#'
#' First the species is looked for as it was given. If it is not in the annotation, its name is changed to the one
#' that `orthogene` (g:Profiler) uses (`orthogene::map_species()`, e.g. *Magnaporthe oryzae* -> *Pyricularia oryzae*)
#' and it is looked for again. Only if none of the two names is found, `hit` is `NULL` and an ortholog has to be searched.
#' The user is informed of each step: the name that was not found and, if the synonym is found, the name that is used.
#'
#' @param species scientific name of the species.
#' @param onto `"GO"`, `"KEGG"`, `"MKEGG"`, `"WP"` or `"PC"`.
#' @param strain strain of the species, only for GO and for the species that have several (see [go_species()]). `NA` if it has none.
#'
#' @return A list with:
#'
#'  * `hit`: what [species_in_db()] returns for the name that worked. `NULL` if none did.
#'  * `species`: the name that worked (the given one if none did).
#'  * `species_input`: the name given.
#'  * `name_changed`: `TRUE` if the synonym was needed.
#'  * `species_mapped`: the synonym that was tried (`NA` if there was none, or if the species was found with its own name).
#'
#' @keywords internal
#' @noRd
.resolve_species <- function(species, onto, strain = NA){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species),
            onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))
  
  ###########################
  # SEARCHING THE GIVEN NAME
  ###########################
  
  # The warning about several strains is shown again, it is not a "not found"
  warns <- character(0)
  hit   <- withCallingHandlers(species_in_db(species, onto, strain),
                               warning = function (w){
                                 warns <<- c(warns, conditionMessage(w))
                                 invokeRestart("muffleWarning")
                               })
  
  if (!is.null(hit)){
    for (w in warns) warning(w, call. = FALSE)
    return(list(hit = hit, species = species, species_input = species, name_changed = FALSE,
                species_mapped = NA_character_))
  }
  
  # A species with several strains needs the argument strain: it is an error, not a species that is not in the annotation
  several_strains <- grep("several strains", warns, value = TRUE)
  if (length(several_strains) > 0){
    stop(several_strains[1], call. = FALSE)
  }
  
  message("'", species, "' was not found in ", onto, " annotation with this name.")
  
  ###########################
  # SEARCHING THE SYNONYM
  ###########################
  
  # PC only has Homo sapiens data, so no synonym is searched for it
  mapped <- NULL
  if (onto != "PC"){
    mapped <- tryCatch(suppressMessages(orthogene::map_species(species = species, method = "gprofiler", verbose = FALSE)),
                       error = function (e) NULL)
    mapped <- if (length(mapped) > 0) as.character(unname(mapped))[1] else NULL
    
    # map_species() gives the closest name, which can be another species (Escherichia coli -> Echinococcus oligarthrus): see .accept_mapped()
    if (!is.null(mapped) && !is.na(mapped) && !.accept_mapped(species, mapped)){
      mapped <- NULL
    }
  }
  
  # Only if the name is a different one
  if (!is.null(mapped) && !is.na(mapped) && tolower(mapped) != tolower(species)){
    
    # Warnings of the second search are hidden, the messages of this function already say what happened
    hit <- suppressWarnings(species_in_db(mapped, onto, strain))
    
    if (!is.null(hit)){
      message("'", species, "' was found in ", onto, " annotation as '", mapped, "' (its name in g:Profiler). ",
              "This name is used.")
      return(list(hit = hit, species = mapped, species_input = species, name_changed = TRUE,
                  species_mapped = mapped))
    }
    
    # Not found with the synonym either: get_annotation() informs that an ortholog is searched
    return(list(hit = NULL, species = species, species_input = species, name_changed = FALSE,
                species_mapped = mapped))
  }
  
  ########################
  # NOT FOUND: ORTHOLOG
  ########################
  
  return(list(hit = NULL, species = species, species_input = species, name_changed = FALSE,
              species_mapped = NA_character_))
}

#' For Gene Ontology (GO) annotation 
#' 
#' Looks for the species in the table of the OrgDb packages that are supported for GO (availables in .go_orgdb_table()) and that are 
#' published in Bioconductor (`BiocManager::available()`, it is asked in every call; if Bioconductor can not be reached, the 
#' whole table is used). It does not check whether the package is installed.
#'
#' @param species scientific name of the species.
#' @param strain strain of the species, only for the ones that have several (e.g. `"K12"` or `"Sakai"` for *Escherichia coli*). 
#' `NA` (default) if the species has no strain.
#'
#' @return A character of length 1 with the name of the OrgDb package. `NULL`, with a warning, if the 
#'   species (or the strain) is not in the table, or if it has several strains and none was chosen.
#'
#' @family species checks
#'
#' @examples
#' go_species("Homo sapiens")                      # "org.Hs.eg.db"
#' go_species("Escherichia coli", strain = "K12")  # "org.EcK12.eg.db"
#' go_species("Ovis aries")                        # NULL, with a warning: it has no OrgDb in the table
#'
#' @export
go_species <- function(species, strain = NA){
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species))
  
  stopifnot(length(strain) == 1)
  
  if (!is.na(strain)){
    stopifnot(is.character(strain))
  }
  
  ###############
  # LOOKUP TABLE
  ###############
  
  # Table of the OrgDb packages that exist in Bioconductor (the complete table if Bioconductor can not be reached)
  orgdb_availables <- .go_available_table()
  
  # The name is written in the warnings as it was given
  species_given <- species
  species       <- tolower(species)
  
  ############
  # SEARCHING
  ############
  
  hit <- orgdb_availables[tolower(orgdb_availables$species) == species, ]
  
  # If there is a strain indicated and the specie strain is not NA
  if (!is.na(strain) && any(!is.na(hit$strain))){
    hit <- hit[which(tolower(hit$strain) == tolower(strain)), ]
  }
  
  ##########
  # RETURNS
  ##########
  if (nrow(hit) == 0){
    warning("The specie was not found. If the species indicated has a strain, search the help to indicate it well.")
    return(NULL)
  }
  
  if (nrow(hit) > 1){
    warning("The species ", species_given, " has several strains (", 
            paste(hit$strain, collapse = ", "), "). ",
            "Indicate one with the argument strain; see the help of go_species.")
    rownames(hit) <- NULL
    warning(hit)
    return(NULL)
  }
  
  return (hit$package)
}

#' For KEGG annotation 
#' 
#' Downloads the list of organisms of KEGG (`https://rest.kegg.jp/list/genome`) and looks for the species. It needs internet,
#' and it queries KEGG every time it is called (KEGG limits the queries to 3 per second). 
#' KEGG and MKEGG use the same organisms.
#'
#' @param species scientific name of the species, or its conventional name. 
#' The scientific name is searched at the beginning of the names of KEGG, 
#' so `"Escherichia coli"` finds all its strains.
#'
#' @return A data.frame with one row per organism found and the columns `kegg_id`, `kegg_code` (e.g. `"hsa"`), `species` 
#'   (scientific name) and `conventional_name`. `NULL` if there is none.
#'
#' @family species checks
#'
#' @examples
#' \donttest{
#' kegg_species("Homo sapiens")      # kegg_code "hsa"
#' kegg_species("Sus scrofa")        # kegg_code "ssc"
#' kegg_species("Zzzz zzzz")         # NULL
#' }
#'
#' @export

kegg_species <- function(species){
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species))
  
  ##############
  # DOWNLOADING
  ##############
  
  orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
  
  n <- length(orgs_kegg)
  
  ###########
  # CLEANING
  ###########
  
  orgs_df <- .get_KEGG_species(orgs_kegg, n)
  
  ############
  # SEARCHING
  ############
  
  finded <- startsWith(tolower(orgs_df$species), tolower(species)) |
    tolower(orgs_df$conventional_name) %in% tolower(species)
  
  ##########
  # RETURNS
  ##########
  
  if (length(which(finded)) > 0){
    return(orgs_df[which(finded), ])
  } else {
    return(NULL)
  }
}


#' Download the list of organisms of KEGG
#'
#' @param url address of the list, e.g. `"https://rest.kegg.jp/list/genome"`.
#' @return Character vector with one line per organism. It stops if the list is empty.
#' @keywords internal
#' @noRd
.get_org_lists <- function(url){
  
  # Checking args
  stopifnot(is.character(url), length(url)==1)
  
  # Downloading
  warn_msg <- NULL
  
  res <- .get_res(url)
  
  if (length(res) == 0){
    stop("The KEGG list downloaded from '", url, "' is empty", call. = FALSE)
  }
  
  return(res)
  
}

#' Clean the list of organisms of KEGG
#'
#' @param orgs_kegg lines of the list of KEGG (the output of `.get_org_lists()`).
#' @param n number of lines.
#' @return A data.frame with `kegg_id`, `kegg_code`, `species` and `conventional_name`.
#' @keywords internal
#' @noRd
.get_KEGG_species <- function(orgs_kegg, n){
  # Every kegg ID start with a T and its followed by 5 numbers ()
  kegg_ids <- as.character(rep(NA, n))
  m <- regexpr("^T[0-9]{5}", orgs_kegg)
  if (any(m != -1)){
    kegg_ids[m != -1] <- regmatches(orgs_kegg, m)}
  
  # Organism code (between the tab and the ";")
  kegg_codes <- as.character(rep(NA, n))
  m <- regexpr("\t[a-z]+;", orgs_kegg)
  if (any(m != -1)){
    kegg_codes[m != -1] <- gsub("[\t;]", "", regmatches(orgs_kegg, m))}
  
  # Scientific and conventional names
  full_name <- as.character(rep(NA, n))
  m <- regexpr("; .+$", orgs_kegg)
  if (any(m != -1)){
    full_name[m != -1] <- gsub("^; ", "", regmatches(orgs_kegg, m))}
  
  # Scientific name (before the brackets)
  scientific_name <- sub(" *\\(.*$", "", full_name)
  
  # Conventional name (between the brackets)
  conventional_name <- as.character(rep(NA, n))
  conv_name <- substring(full_name, nchar(scientific_name) + 1)
  conv_name <- gsub("^ *\\(|\\) *$", "", conv_name)
  
  has_conv <- which(conv_name != "")         
  if (length(has_conv) > 0){
    conventional_name[has_conv] <- conv_name[has_conv]
  }
  
  orgs_df <- data.frame("kegg_id" = kegg_ids,
                        "kegg_code"= kegg_codes,
                        "species"= scientific_name,
                        "conventional_name" = conventional_name)
  return(orgs_df)
}


#' For WikiPathways (WP) annotation 
#'  
#' Looks for the species in the organisms that WikiPathways supports (`clusterProfiler::get_wp_organisms()`). It needs 
#' internet.
#'
#' @param species scientific name of the species.
#'
#' @return A character of length 1 with the name of the species as WikiPathways writes it. `NULL` if it is not available.
#'
#' @family species checks
#'
#' @examples
#' \donttest{
#' wp_species("Homo sapiens")      # "Homo sapiens"
#' wp_species("Ovis aries")        # NULL
#' }
#'
#' @export
wp_species <- function(species){
  
  ###############
  #CHECKING ARGS
  ###############
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species))
  
  ####################
  # AVAILABLE SPECIES
  ####################
  
  wp_available_annotation <- clusterProfiler::get_wp_organisms()
  
  ############
  # SEARCHING
  ############
  
  hit <- wp_available_annotation[tolower(wp_available_annotation) == tolower(species)]
  
  ##########
  # RETURNS
  ##########
  
  if (length(hit) > 0){
    return(hit[1])
  } else {
    return(NULL)
  }
}

#' Get results from the APIs 
#' 
#' Reads a web address with a pause before every call (KEGG limitations) and with its own error message.
#'
#' @param url address to read.
#' @param reader function that reads it (`readLines` by default).
#' @param ... arguments passed to `reader`.
#' @param empty_on HTTP codes that mean "nothing found". `NULL` is returned instead of an error.
#' @param wait seconds to wait before the call (0.34 by default).
#' @return What `reader` gives, or `NULL` for the codes of `empty_on`.
#' @keywords internal
#' @noRd
.get_res <- function(url, reader = readLines, ..., empty_on = NULL, wait = 0.34){
  
  ###############
  # CHECKING ARGS
  ###############
  stopifnot(is.character(url), length(url) == 1, is.function(reader),
            is.numeric(wait), length(wait) == 1, wait >= 0)
  
  ###############
  # DOWNLOADING
  ###############
  
  Sys.sleep(wait)       # Always, before every call
  warn_msg <- NULL
  tryCatch(
    withCallingHandlers(
      expr = reader(url, ...),
      warning = function(w){
        warn_msg <<- conditionMessage(w)
        # The message is not displayed at this moment
        invokeRestart("muffleWarning")
      }),
    error = function(e){
      # empty_on: HTTP codes that mean "nothing found", returned as NULL instead of an error
      if (!is.null(empty_on) &&
          isTRUE(grepl(paste0("HTTP status was '(", paste(empty_on, collapse = "|"), ")"), warn_msg))){
        return(NULL)
      }
      stop("Could not download '", url, "'. ", conditionMessage(e),
           if (!is.null(warn_msg)) paste0(" (", warn_msg, ")"),
           call. = FALSE)
    })
}

#' Table of the OrgDb packages supported for GO 
#' 
#' @return A data.frame with `species`, `package` (name of the OrgDb package) and `strain` (`NA` if the species has no strain).
#' @keywords internal
#' @noRd
.go_orgdb_table<- function(){
  data.frame(
    species = c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", "Caenorhabditis elegans",
                "Canis familiaris", "Drosophila melanogaster", "Danio rerio",
                "Escherichia coli", "Escherichia coli", "Gallus gallus",
                "Heterorhabditis bacteriophora", "Homo sapiens", "Mus musculus", "Macaca mulatta",
                "Myxococcus xanthus", "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis"),
    package = c("org.Ag.eg.db", "org.At.tair.db", "org.Bt.eg.db", "org.Ce.eg.db",
                "org.Cf.eg.db", "org.Dm.eg.db", "org.Dr.eg.db",
                "org.EcK12.eg.db", "org.EcSakai.eg.db", "org.Gg.eg.db",
                "org.Hbacteriophora.eg.db", "org.Hs.eg.db", "org.Mm.eg.db", "org.Mmu.eg.db",
                "org.Mxanthus.db", "org.Pf.plasmo.db", "org.Pt.eg.db", "org.Rn.eg.db",
                "org.Sc.sgd.db", "org.Ss.eg.db", "org.Xl.eg.db"),
    strain  = c(NA, NA, NA, NA,
                NA, NA, NA,
                "K12", "Sakai", NA,
                NA, NA, NA, NA,
                "DK 1622", NA, NA, NA,
                NA, NA, NA),
    stringsAsFactors = FALSE)
}


#' OrgDb packages published in Bioconductor
#'
#' Asks Bioconductor for the OrgDb packages (`BiocManager::available("^org\\.")`). Nothing is kept: it is asked in every call.
#'
#' @param warn if `TRUE`, the warnings are shown. They are asked only by `.available_go()`, which is called once in each analysis, so
#'   they appear once and not in every call to Bioconductor.
#' @return A character vector with the names of the packages. `NULL`, with a warning if `warn = TRUE`, if `BiocManager` is not installed 
#'   or Bioconductor can not be reached.
#' @keywords internal
#' @noRd
.bioc_orgdb_packages <- function(warn = FALSE){
  
  stopifnot(is.logical(warn), length(warn) == 1, !is.na(warn))
  
  if (!requireNamespace("BiocManager", quietly = TRUE)){
    if (warn) warning("Package BiocManager is not installed, so the OrgDb packages of Bioconductor can not be checked. ",
            "Install it with install.packages(\"BiocManager\")", call. = FALSE)
    return(NULL)
  }
  
  pkgs <- tryCatch(suppressMessages(BiocManager::available("^org\\.")),
                   error = function (e) NULL)
  
  if (is.null(pkgs)){
    if (warn) warning("Bioconductor could not be reached, so the OrgDb table of PROA is used without checking it", call. = FALSE)
    return(NULL)
  }
  
  # FIX ME: the OrgDb packages of Bioconductor that are not in .go_orgdb_table() are not used (their species can be added there)
  extra <- setdiff(pkgs, .go_orgdb_table()$package)
  if (warn && length(extra) > 0){
    warning(length(extra), " OrgDb packages of Bioconductor are not in the table of PROA (.go_orgdb_table()), so they are not used: ",
            paste(extra, collapse = ", "), call. = FALSE)
  }
  
  return(pkgs)
}


#' Table of the OrgDb packages supported for GO that exist in Bioconductor
#'
#' @param warn passed to `.bioc_orgdb_packages()`.
#' @return `.go_orgdb_table()` without the packages that Bioconductor does not publish. The whole table if Bioconductor can not be asked.
#' @keywords internal
#' @noRd
.go_available_table <- function(warn = FALSE){
  
  tab  <- .go_orgdb_table()
  pkgs <- .bioc_orgdb_packages(warn = warn)
  
  if (is.null(pkgs)){
    return(tab)
  }
  
  return(tab[tab$package %in% pkgs, , drop = FALSE])
}
