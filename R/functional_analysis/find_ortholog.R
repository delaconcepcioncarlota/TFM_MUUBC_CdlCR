# find_ortholog.R
#' File where the function to find orthologs where developed
#' 
#' @param species
#' @param annotation_db
#'
#' @export
find_ortholog <- function (data, species, annotation_db){
  
  ################
  # CHECKING ARGS
  ################
  
  stopifnot(!is.character(species), length(species)!=1)
  stopifnot(!(annotation_db %in% c("GO", "KEGG", "MKEGG", "WP")))
  
  ###########################
  # OBTAINING SPECIES LINEAGE
  ###########################
  
  species_lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', species, '"'),
                                                       fields = c("accession", "organism_id", "lineage_ids"),
                                                       n = 1),
                              error = function(e) NULL
                              )
  
  # Getting specie, genus, family, order, class and phylum for the given species
  species_taxIDs <- .get_taxIDs(species_lineage)
  
  ################################
  # OBTAINING CANDIDATES LINEAGES
  ################################
  
  # For GO annotation
  if (annotation_db == "GO"){
    candidates <- c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", 
                    "Caenorhabditis elegans", "Canis familiaris", 
                    "Drosophila melanogaster", "Danio rerio",
                    "Escherichia coli", "Escherichia coli", "Gallus gallus",
                    "Heterorhabditis bacteriophora", "Homo sapiens", 
                    "Mus musculus", "Macaca mulatta", "Myxococcus xanthus", 
                    "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                    "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis")
    
    lineage_candidates <- lapply(candidates, function (cnd){
      tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', cnd, '"'),
                                        fields = c("accession", "organism_id", "lineage_ids"),
                                        n = 1),
               error = function(e) NULL)})
    names(lineage_candidates) <- candidates
    
    
  }
  
  # For KEGG and MKEGG annotation
  
  if (annotation_db == "KEGG" | annotation_db == "KEGG"){
    
    # Obtaining KEGG and MKEGG candidates
    orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
    n <- length(orgs_kegg)
    
    candidates <- .get_KEGG_species(orgs_kegg, n)
    
    kegg_ranks <- c("species", "genus", "family", "order", "class", "phylum")
    
    ranks_supported <- data.frame(species_taxIDs[species_taxIDs$rank %in% kegg_ranks,])
    ranks_supported <- ranks_supported[nrow(ranks_supported):1,] # Re-orderer
    
    rings <- ranks_supported[ranks_supported$rank != "species", , drop = FALSE]
    
    common_rank <- NULL
    organisms   <- NULL
    i <- 1
    
    while (is.null(common_rank) && i <= nrow(rings)){
      url  <- paste0("https://rest.kegg.jp/list/genome/", rings$taxid[i])
      hits <- .get_res(url, empty_on = 404)
      
      if (length(hits) > 0){
        found <- .get_KEGG_species(hits, length(hits))
                                   
        # Removing the given species, level is informative only if other organisms remain
        found <- found[!startsWith(tolower(found$species), tolower(species)), , drop = FALSE]
        
        if (nrow(found) > 0){
          organisms <- found
        }
        if (organisms$species %in% candidates){
          # The organisms has KEGG anotation
          common_rank <- rings[i, ] # The level with other organisms founded
          
        }
      }
      i <- i + 1                                           
    }
  kegg_orths <- organisms[organisms$species %in% candidates$species,]
    
  }
  
  # For WP annotation
  if (annotation_db == "WP"){
    candidates <- get_wp_organisms()
    
    lineage_candidates <- lapply(candidates, function (cnd){
      tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', cnd, '"'),
                                        fields = c("accession", "organism_id", "lineage_ids"),
                                        n = 1),
               error = function(e) NULL)})
    names(lineage_candidates) <- candidates
  }
  
  ######################
  
  
  ######################
  # MAKING ASSOCIATIONS
  ######################
  
  orth_df <- orthogene::convert_orthologs(gene_df = data$data, 
                                          gene_input = “Gene.Names”, 
                                          gene_output = “columns”,
                                          output_col = “Orth.Gene.Names”, 
                                          input_species = specie, 
                                          output_species = orth_candidate, 
                                          non121_strategy = "drop_both_species", 
                                          method = “gprofiler”) 
  
  
  while (candidate == NULL){
    # Search in annotDB
    # The next closest organism
  }
  
  #Search the closest with the higher proteins conserved
  
  #########
  # RETURN
  #########
  
  
  
}


# Internal function -> to obtain TaxonomyIDs per level

.get_taxIDs <- function(lineage){
  
  taxs_lin <- lineage["Taxonomic.lineage..Ids."][[1]] # To get it as character
  
  levels <- strsplit(taxs_lin, ",\\s*")[[1]] # To get it as character

  taxid_rank <- data.frame(taxid = sub(" \\(.*", "", parts[[1]]),
                          rank  = regmatches(parts[[1]], regexec(".*\\((.*)\\)", parts[[1]]))[[1]][2])
}









