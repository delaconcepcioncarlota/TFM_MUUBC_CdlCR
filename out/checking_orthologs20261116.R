#' Checking the candidates of the ortholog search
#'
#' Which closest species with annotation (GO, KEGG and WP) finds .get_closest_orgs() for each species
#' SOURCES
source("./R/add_SE.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
#' LIBRARIES
library(UniProt.ws)
library(clusterProfiler)
library(orthogene)

#' Species to check
#' FIX ME: each species is a prediction; the result of this script is what says if it has candidates or not
species_to_check <- c("Magnaporthe oryzae", "Neurospora crassa", "Equus caballus", "Heterorhabditis bacteriophora")

#' 1. Candidates of each annotation (they are obtained once)

# For GO annotation
candidates_GO <- unique(.go_orgdb_table()$species)

# For KEGG and MKEGG annotation
orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
n <- length(orgs_kegg)
candidates_KEGG <- .get_KEGG_species(orgs_kegg, n)

# For WP annotation
candidates_WP <- clusterProfiler::get_wp_organisms()

candidates <- list(GO = candidates_GO, KEGG = candidates_KEGG$species, WP = candidates_WP)

#' 2. For each species: name in g:Profiler, rings and closest organisms of each annotation

results <- data.frame()

for (species_input in species_to_check){
  
  # FIX ME: map_species resolves synonyms (Magnaporthe oryzae -> Pyricularia oryzae)
  species <- tryCatch(suppressMessages(orthogene::map_species(species = species_input, method = "gprofiler", verbose = FALSE)),
                      error = function(e) NULL)
  
  if (is.null(species) || length(species) == 0 || is.na(species[[1]])){
    results <- rbind(results, data.frame(species = species_input, species_used = NA, annotation_db = NA, level = NA,
                                         n_found = NA, organisms = "not known by orthogene"))
    next
  }
  species <- as.character(unname(species))[1]
  
  #' 2.1. Rings of the species
  species_lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', species, '"'),
                                                       fields = c("accession", "organism_id", "lineage_ids"),
                                                       n = 1),
                              error = function(e) NULL
  )
  
  rings <- tryCatch(.get_rings(species_lineage), error = function(e) NULL)
  
  if (is.null(rings)){
    results <- rbind(results, data.frame(species = species_input, species_used = species, annotation_db = NA, level = NA,
                                         n_found = NA, organisms = "no lineage from UniProt"))
    next
  }
  
  #' 2.2. Closest organisms of each annotation
  for (annotation_db in names(candidates)){
    
    orths <- tryCatch(.get_closest_orgs(rings, candidates[[annotation_db]], species, annotation_db),
                      error = function(e) NULL)
    
    results <- rbind(results, data.frame(species = species_input,
                                         species_used = species,
                                         annotation_db = annotation_db,
                                         level = if (is.null(orths)) NA else attr(orths, "common_rank")$rank,
                                         n_found = if (is.null(orths)) 0 else length(orths),
                                         # FIX ME: only the first five are shown
                                         organisms = if (is.null(orths)) "" else paste(head(orths, 5), collapse = "; ")))
  }
}

#' 3. Results
results

# FIX ME: n_found = 0 and level = NA mean that no level of the lineage has candidates (find_ortholog would return NULL).
# The warnings of .get_closest_orgs() are shown above, after running the loop: check them with warnings()