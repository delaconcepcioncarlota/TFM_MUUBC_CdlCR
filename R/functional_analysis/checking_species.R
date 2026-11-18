# checking_species.R
#' This .R file will store functions to check if species are in annotation dataset
#' 
#' For GO species
#' 
#' @param species species to search (availables in .go_orgdb_table())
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
  
  orgdb_availables <- .go_orgdb_table()
  
  species <- tolower(species)
  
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
    warning("If the species indicated has a strain, search the help to indicate it well.")
    return(NULL)
  }
  
  if (nrow(hit) > 1){
    warning("The species ", species, " has several strains (", 
            paste(hit$strain, collapse = ", "), "). ",
            "Indicate one with the argument strain; see the help of go_species.")
    rownames(hit) <- NULL
    warning(hit)
    return(NULL)
  }
  
  return (hit$package)
}

#' Function for KEGG species
#' @param species species to search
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


# Internal function to control the KEGG annotation available species download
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

# Internal function to clean KEGG available species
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


# For WikiPathways (WP) annotation 

#' @param species species to get WP annotation

wp_species <- function(species){
  
  ###############
  #CHECKING ARGS
  ###############
  
  stopifnot(is.character(species), length(species) == 1, !is.na(species))
  
  ####################
  # AVAILABLE SPECIES
  ####################
  
  wp_available_annotation <- get_wp_organisms()
  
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

#' Internal function to get results from APIs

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

# To obtain GO supported species and strains
.go_orgdb_table<- function(){
  data.frame(
    species  = c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", "Caenorhabditis elegans",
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

