# cheking_species.R
#' This .R file will store functions to check if species are in annotation dataset
#' 
#' For GO species
#' 
#' @param specie specie to search
#' 
#' @export
go_species <- function(specie, strain = NULL){
  
  stopifnot(is.character(specie), length(specie) == 1, !is.na(specie))
  
  if (strain != NULL){
    stopifnot(is.character(strain), length(strain) == 1, !is.na(strain))
    }
  
  
  ###############
  # LOOKUP TABLE
  ###############
  
  orgdb_availables <- data.frame(
    specie  = c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", "Caenorhabditis elegans",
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
  
  specie <- tolower(specie)
  
  hit <- orgdb_availables[tolower(orgdb_availables$specie) == specie, ]
  
  if (nrow(hit) == 0){
    warning("If the specie indicated has a strain, search the help to indicate it well.")
    return(NULL)
  }
  else{
    rownames(hit) <- NULL
    return (hit)
  }
}


 
#' Function for KEGG species
#' @param specie specie to search
#' 
#' @export

kegg_species <- function(specie){
  
  stopifnot(is.character(specie), length(specie) == 1, !is.na(specie))
  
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
  finded <- grepl(tolower(specie), tolower(orgs_df$specie), fixed = TRUE) | 
    grepl(tolower(specie),tolower(orgs_df$conventional_name), fixed = TRUE)
  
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
  
  res <- tryCatch(
    withCallingHandlers(
      expr = readLines(url),
      warning = function(w){
        warn_msg <<- conditionMessage(w)
        # The message is not displayed on this moment
        invokeRestart("muffleWarning") 
      }),
    error = function (e){
      #FIX ME: si se van a poder ejecutar analisis para mas de una anotacion, poner warning no stop seguido de return NULL
      stop("Could not download '", url, "'. ", conditionMessage(e),
           if (!is.null(warn_msg)){
             paste0(" (", warn_msg, ")"),
            },call. = FALSE)
    })
  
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
                        "specie"= scientific_name,
                        "conventional_name" = conventional_name)
  return(orgs_df)
}


# For WikiPathways (WP) annotation 

wp_species <- function(specie){
  
  ###############
  #CHECKING ARGS
  ###############
  
  stopifnot(is.character(specie), length(specie) == 1, !is.na(specie))
  
  ####################
  # AVAILABLE SPECIES
  ####################
  wp_available_annotation <- get_wp_organisms()
  
  ####################
  # SEARCHING
  ####################
  
  if (specie %in% wp_available_annotation){
    return(specie)
  }
  else {
    return(NULL)
  }
  
}


