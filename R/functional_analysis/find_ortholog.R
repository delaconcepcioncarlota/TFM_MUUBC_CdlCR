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
  
  stopifnot("species must be a single character string" = is.character(species) && length(species) == 1,
            "annotation_db must be one of GO, KEGG, MKEGG, WP" = length(annotation_db) == 1 &&
              annotation_db %in% c("GO", "KEGG", "MKEGG", "WP"))
  
  # The given species also has to be known by orthogene
  if (!(tolower(sub("^(\\S+\\s+\\S+).*$", "\\1", species)) %in%
        tolower(sub("^(\\S+\\s+\\S+).*$", "\\1", .get_orthogene_species())))){
    stop("'", species, "' is not known by orthogene (g:Profiler)", call. = FALSE)
  }
  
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
  
  # Lineage ranks availables
  
  ranks <- c("species", "genus", "family", "order", "class", "phylum")
  
  ranks_supported <- data.frame(species_taxIDs[species_taxIDs$rank %in% ranks,])
  ranks_supported <- ranks_supported[nrow(ranks_supported):1,] # Re-orderer
  
  rings <- ranks_supported[ranks_supported$rank != "species", , drop = FALSE]
  
  
  ################################
  # OBTAINING CANDIDATES LINEAGES
  ################################
  
  # For GO annotation
  if (annotation_db == "GO"){
    candidates_GO <- c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", 
                    "Caenorhabditis elegans", "Canis familiaris", 
                    "Drosophila melanogaster", "Danio rerio",
                    "Escherichia coli", "Escherichia coli", "Gallus gallus",
                    "Heterorhabditis bacteriophora", "Homo sapiens", 
                    "Mus musculus", "Macaca mulatta", "Myxococcus xanthus", 
                    "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                    "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis")
    
    # Closest organisms with GO annotation
    go_orths <- .get_closest_orgs(rings, candidates_GO, species, annotation_db)
  }
  
  # For KEGG and MKEGG annotation
  
  if (annotation_db %in% c("KEGG", "MKEGG")){
    
    # Obtaining KEGG and MKEGG candidates
    orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")
    n <- length(orgs_kegg)
    
    candidates_KEGG <- .get_KEGG_species(orgs_kegg, n)
    
    # Closest organisms with KEGG annotation (KEGG itself is asked for the organisms of each level)
    kegg_orths <- .get_closest_orgs(rings, candidates_KEGG$species, species, annotation_db)
    
  }
  
  # For WP annotation
  if (annotation_db == "WP"){
    candidates_WP <- get_wp_organisms()
    
    # Closest organisms with WP annotation
    wp_orths <- .get_closest_orgs(rings, candidates_WP, species, annotation_db)
    
  }
  
  ######################
  # MAKING ASSOCIATIONS
  ######################
  
  # Candidates of the annotation that is being used
  orths <- switch(annotation_db,
                  "GO"    = go_orths,
                  "KEGG"  = kegg_orths,
                  "MKEGG" = kegg_orths,
                  "WP"    = wp_orths)
  
  if (is.null(orths)){
    # Already warned with .get_closest_orgs()
    return(NULL)
  }
  
  # FIX ME: due to KEGG has high amount of annotated species, it's don't expected
  # that some specie doesn't have annotated db. Then, due to is not expected execute this function for KEGG;
  # manage high amount of candidates is not taken in count.
  
  orth_list <- list()
  conserved <- numeric(0)
  failed    <- character(0)
  n_genes   <- length(unique(data$data[["Gene.Names"]]))
  
  for (orth_candidate in orths){
    
    orth_df <- tryCatch(orthogene::convert_orthologs(gene_df = data$data, 
                                                     gene_input = "Protein.IDs", 
                                                     gene_output = "columns",
                                                     output_col = "Orth.Gene.Names", 
                                                     input_species = species, 
                                                     output_species = orth_candidate, 
                                                     non121_strategy = "drop_both_species", 
                                                     method = "gprofiler"),
                        error = function (e) NULL)
    
    if (is.null(orth_df) || nrow(orth_df) == 0){
      failed <- c(failed, orth_candidate)
      next
    }
    
    orth_list[[orth_candidate]] <- orth_df
    
    # FIX ME: check with names(orth_df) that Gene.Names is kept next to Orth.Gene.Names
    conserved[orth_candidate] <- length(unique(orth_df[["Gene.Names"]])) / n_genes
  }
  
  if (length(failed) > 0){
    warning("No orthologs were obtained for: ", paste(failed, collapse = ", "), call. = FALSE)
  }
  if (length(orth_list) == 0){
    warning("No orthologs could be obtained for any candidate of ", annotation_db, call. = FALSE)
    return(NULL)
  }
  
  #Search the closest with the higher proteins conserved
  best <- names(conserved)[which.max(conserved)]
  # FIX ME: which.max keeps the first one in case of a tie, decide the tiebreak (e.g. the closest in the lineage)
  
  #########
  # RETURN
  #########
  
  # FIX ME: decide what find_ortholog has to return
  return(list(orth_df = orth_list[[best]], orth_candidate = best,
              conserved = conserved, loss_rate = 1 - conserved[[best]]))
}


# Internal function -> to obtain the closest organisms with annotation, from the lowest level to the highest

.get_closest_orgs <- function(rings, candidates, species, annotation_db){
  
  ###############
  # CHECKING ARGS
  ###############
  stopifnot(is.data.frame(rings), all(c("taxid", "rank") %in% colnames(rings)),
            is.character(candidates), is.character(species), length(species) == 1,
            is.character(annotation_db), length(annotation_db) == 1)
  
  # To clean strains and candidates variable names
  binomial <- function (x) sub("^(\\S+\\s+\\S+).*$", "\\1", x)
  
  # Because KEGG annotation db has high amount of data and work with all each time takes too much time
  use_kegg <- annotation_db %in% c("KEGG", "MKEGG")
  n_failed <- 0
  
  # The given species cannot be its own relative, and repeated candidates are queried once
  candidates <- unique(candidates[which(!startsWith(tolower(candidates), tolower(species)))])
  
  # The candidates have to be known by orthogene, otherwise the conversion fails later
  kept <- candidates[which(tolower(binomial(candidates)) %in% tolower(binomial(.get_orthogene_species())))]
  if (!use_kegg && length(setdiff(candidates, kept)) > 0){
    message("Candidates not known by orthogene: ", paste(setdiff(candidates, kept), collapse = ", "))
  }
  candidates <- kept
  
  if (length(candidates) == 0){
    warning("None of the ", annotation_db, " candidates is known by orthogene", call. = FALSE)
    return(NULL)
  }
  
  #########################
  # RINGS OF THE CANDIDATES
  #########################
  
  cand_rings <- list()
  
  if (!use_kegg){
    cand_rings <- lapply(candidates, function(cnd){
      lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', cnd, '"'),
                                                   fields = c("accession", "organism_id", "lineage_ids"),
                                                   n = 1),
                          error = function(e) NULL)
      if (is.null(lineage) || NROW(lineage) == 0) return(NULL)
      tryCatch(.get_rings(lineage), error = function(e) NULL)
    })
    names(cand_rings) <- candidates
    n_failed <- n_failed + sum(vapply(cand_rings, is.null, logical(1)))
  }
  
  ###########################
  # CANDIDATES INSIDE A LEVEL
  ###########################
  
  # KEGG and MKEGG: KEGG lists its own organisms of the level (the candidates are all the KEGG organisms)
  # GO and WP: UniProt is asked if the candidates are inside the level
  
  .candidates_in_level <- function (taxid){
    
    if (use_kegg){
      hits <- .get_res(paste0("https://rest.kegg.jp/list/genome/", taxid), empty_on = 404)
      if (length(hits) == 0){
        return(character(0))
      }
      found <- .get_KEGG_species(hits, length(hits))$species
      found <- found[which(tolower(binomial(found)) %in% tolower(binomial(candidates)))]
      return(unique(binomial(found)))
    }
    
    rank_level <- rings$rank[rings$taxid == taxid]
    hits       <- character(0)
    
    for (cnd in names(cand_rings)){
      ring_cnd <- cand_rings[[cnd]]
      if (is.null(ring_cnd)) next
      if (any(ring_cnd$rank == rank_level & ring_cnd$taxid == taxid)){
        hits <- c(hits, cnd)
      }
    }
    return(hits)
  }

  ############
  # SEARCHING
  ############
  common_rank <- NULL
  organisms   <- NULL
  i <- 1
  
  while (is.null(common_rank) && i <= nrow(rings)){
    found <- .candidates_in_level(rings$taxid[i])
    
    if (length(found) > 0){
      common_rank <- rings[i, , drop = FALSE]     # The lowest level with candidates
      organisms   <- unique(found)
    }
    i <- i + 1
  }
  
  #########
  # RETURN
  #########
  
  # If some UniProt query failed
  if (n_failed > 0){
    warning(n_failed, " queries to UniProt failed, the search may be incomplete", call. = FALSE)
  }
  
  # If there arent any organism founded
  if (is.null(common_rank)){
    warning("No organism with ", annotation_db, " annotation was found close in the lineage of '",
            species, "'", call. = FALSE)
    return(NULL)
  }
  
  attr(organisms, "common_rank") <- common_rank   # The level where they were found
  return(organisms)
}


# Internal function -> to obtain TaxonomyIDs per level

.get_taxIDs <- function(lineage){
  
  if (is.null(lineage) || nrow(lineage) == 0){
    stop("No lineage was obtained from UniProt", call. = FALSE)
  }
  
  taxs_lin <- lineage["Taxonomic.lineage..Ids."][[1]] # To get it as character
  
  levels <- strsplit(taxs_lin, ",\\s*")[[1]] # To get it as character
  
  taxid_rank <- data.frame(taxid = sub(" \\(.*", "", levels),
                           rank  = vapply(regmatches(levels, regexec(".*\\((.*)\\)", levels)),
                                          function (m) m[2], character(1)),
                           stringsAsFactors = FALSE)
  
  # The lineage ends at the parent of the organism, so the organism itself is added
  taxid_rank <- rbind(taxid_rank,
                      data.frame(taxid = as.character(lineage[["Organism..ID."]][1]),
                                 rank  = "species",
                                 stringsAsFactors = FALSE))
  return(taxid_rank)
}


# FIX ME: find_ortholog() repeats this same filtering for the species, it could call .get_rings() instead

.get_rings <- function(lineage){
  
  ###############
  # GETTING RINGS
  ###############
  taxIDs <- .get_taxIDs(lineage)
  ranks  <- c("species", "genus", "family", "order", "class", "phylum")
  
  ranks_supported <- data.frame(taxIDs[taxIDs$rank %in% ranks, ])
  ranks_supported <- ranks_supported[nrow(ranks_supported):1, ]
  
  return(ranks_supported[ranks_supported$rank != "species", , drop = FALSE])
}


.get_orthogene_species <- function(){
  
  sp <- tryCatch(orthogene::all_species(method = "gprofiler", verbose = FALSE),
                 error = function (e) e)
  if (inherits(sp, "error")){
    stop("Could not get the species supported by orthogene: ", conditionMessage(sp), call. = FALSE)
  }
  
  col <- intersect(c("scientific_name", "scientific_name_formatted"), colnames(sp))[1]
  if (is.na(col)){
    stop("The table of species of orthogene has no scientific name column", call. = FALSE)
  }
  
  return(unique(as.character(sp[[col]])))
}