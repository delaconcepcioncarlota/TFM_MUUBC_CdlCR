# cheking_species.R
#' This .R file will store functions to check if species are in annotation dataset
#' 
#' Function for KEGG species
#' @param specie specie to search
#' 
#' @export

kegg_species <- function(specie){
  
  if (is.empty(orgs_kegg)){
    orgs_kegg <- get_kegg_org_list()
  }
  
  n <- length(orgs_kegg)
  
  ###############
  # CLEANING
  ###############
  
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
  
  ###############
  # SEARCHING
  ###############
  finded <- grepl(tolower(specie), tolower(orgs_df$specie), fixed = TRUE) | 
    grepl(tolower(specie),tolower(orgs_df$conventional_name), fixed = TRUE)
  
  if (length(which(finded)) > 0){
    return(orgs_df[which(finded), ])
  } else {
    return(NULL)
  }
}

get_kegg_org_list <- function(){
  return(readLines("https://rest.kegg.jp/list/genome"))
}