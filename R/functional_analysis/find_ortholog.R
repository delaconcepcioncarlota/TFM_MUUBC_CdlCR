# find_ortholog.R

#' Closest species with annotation and the orthologs of the proteins in it
#'
#' When the species of the data has no annotation in a database (GO, KEGG, MKEGG or WikiPathways), this function looks for the
#' closest species that has it and converts the proteins to their orthologs in that species.
#'
#' @details The candidates are the species that have annotation in the database. They are searched in the lineage of the given
#'   species (UniProt), from the lowest level (genus) to the highest (phylum). The search stops at the first level that has
#'   candidates known by `orthogene` (g:Profiler). Each of those candidates is converted with `orthogene::convert_orthologs()`
#'   (only one-to-one orthologs are kept), and the one that keeps the highest fraction of the proteins is chosen. It needs
#'   internet (UniProt, g:Profiler and for KEGG and WikiPathways, their own servers).
#'
#' @param data data.frame with the proteins, in the column `Protein.IDs` (UniProt accessions).
#' @param species scientific name of the species of the data. It has to be known by `orthogene`.
#' @param annotation_db supported annotation databases are `"GO"`, `"KEGG"`, `"MKEGG"` and `"WP"`.
#'
#' @return `NULL`, with a warning, if no ortholog could be obtained. Otherwise, a list with:
#'
#'   * `orth_df`: data.frame with the orthologs in the chosen species. `input_gene` is the accession of the data and
#'     `ortholog_gene` is the gene symbol in the chosen species (it also has other columns of `orthogene`).
#'   * `orth_candidate`: scientific name of the chosen species.
#'   * `conserved`: named numeric with the fraction of the proteins that has an ortholog in each candidate.
#'   * `loss_rate`: `1 - conserved` of the chosen species.
#'   * `tax_level`: data.frame with the taxonomy ID and the rank (genus, family, order, class or phylum) of the level where
#'     the candidates were found.
#'
#' @examples
#' \donttest{
#' proteins <- data.frame(Protein.IDs = c("P01042", "P98174", "P21291", "P23526"))
#' res <- find_ortholog(proteins, "Homo sapiens", "GO")
#' res$orth_candidate     # the closest species with GO annotation
#' res$conserved          # fraction of the proteins that each candidate keeps
#' head(res$orth_df)
#' }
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
  #FIX ME .get_orthogene_species
  # FIX ME: new. map_species() resolves synonyms (e.g. Magnaporthe oryzae -> Pyricularia oryzae), which the comparison of
  # binomial names with .get_orthogene_species() could not do. From here on, `species` is the name known by g:Profiler
  species_input <- species
  species_gp <- tryCatch(suppressMessages(orthogene::map_species(species = species, method = "gprofiler", verbose = FALSE)),
                         error = function (e) NULL)
  
  if (is.null(species_gp) || length(species_gp) == 0 || is.na(species_gp[[1]])){
    stop("'", species, "' is not known by orthogene (g:Profiler)", call. = FALSE)
  }
  
  # FIX ME: if map_species() finds several names (species and strains), the first one is taken
  species <- as.character(unname(species_gp))[1]
  if (!identical(tolower(species), tolower(species_input))){
    message("'", species_input, "' is known by orthogene package as '", species, "'")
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
  rings <- .get_rings(species_lineage)
  
  ################################
  # OBTAINING CANDIDATES LINEAGES
  ################################
  
  # For GO annotation
  if (annotation_db == "GO"){
    candidates_GO <- candidates_GO <- unique(.go_orgdb_table()$species)
    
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
    candidates_WP <- clusterProfiler::get_wp_organisms()
    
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
  rank_level <- attr(orths, "common_rank")
  
  if (is.null(orths)){
    # Already warned with .get_closest_orgs()
    return(NULL)
  }
  
  # Due to KEGG has high amount of annotated species, it's don't expected
  # that some specie doesn't have annotated db. Then, due to is not expected 
  # execute this function for KEGG, manage high amount of candidates is not taken in count.
  
  orth_list <- list()
  conserved <- numeric(0)
  failed    <- character(0)
  # FIX ME: new. Why each candidate failed (the error was hidden by tryCatch)
  errors    <- character(0)
  # FIX ME: new. NA or empty IDs make convert_orthologs() fail ("row names contain missing values")
  ids_full  <- unique(data[["Protein.IDs"]])
  ids_full  <- ids_full[!is.na(ids_full) & nzchar(trimws(ids_full))]
  n_genes   <- length(ids_full)
  
  # FIX ME: new. Protein groups ("G4NGG3;G4NGG4") are not recognised by g:Profiler: each accession is sent alone and, after the
  # conversion, it goes back to the group of the data, so the matching with Protein.IDs does not change
  groups    <- strsplit(ids_full, ";")
  lookup    <- data.frame(single = trimws(unlist(groups)), group = rep(ids_full, lengths(groups)), stringsAsFactors = FALSE)
  lookup    <- lookup[!duplicated(lookup$single) & nzchar(lookup$single), ]
  ids       <- lookup$single
  
  # FIX ME: new. Some species have several entries in g:Profiler with the same name (Magnaporthe oryzae: poryzae and moryzae, strain 70-15).
  # The IDs of the data only fit one of them, so all the names of the entries are tried
  gp_species <- orthogene::all_species(method = "gprofiler", verbose = FALSE)
  same_name  <- gp_species[tolower(gp_species$display_name) %in% tolower(c(species_input, species)) |
                             tolower(gp_species$scientific_name) %in% tolower(c(species_input, species)) |
                             tolower(gp_species$scientific_name_formatted) %in% tolower(c(species_input, species)), ]
  input_names <- unique(c(species_input, species, same_name$scientific_name, same_name$id))
  
  for (orth_candidate in orths){
    
    # FIX ME: new. The conversion is tried with the name given by the user and, if it gives nothing, with the name of map_species()
    orth_df <- NULL
    for (input_name in input_names){
      # FIX ME: new. verbose = FALSE: only the attempt that matches is reported (below)
      orth_df <- tryCatch(suppressMessages(orthogene::convert_orthologs(gene_df = ids,
                                                                        gene_output = "columns",
                                                                        input_species = input_name,
                                                                        output_species = orth_candidate,
                                                                        non121_strategy = "drop_both_species",
                                                                        method = "gprofiler",
                                                                        verbose = FALSE)),
                          error = function (e){
                            errors[orth_candidate] <<- paste(c(errors[orth_candidate][!is.na(errors[orth_candidate])], paste0("[", input_name, "] ", conditionMessage(e))), collapse = " ; ")
                            NULL
                          })
      if (!is.null(orth_df) && nrow(orth_df) > 0) break
    }
    
    if (is.null(orth_df) || nrow(orth_df) == 0){
      failed <- c(failed, orth_candidate)
      if (!(orth_candidate %in% names(errors))) errors[orth_candidate] <- "the conversion returned no rows"
      next
    }
    
    # The accessions go back to the protein groups of the data
    orth_df[["input_gene"]] <- lookup$group[match(orth_df[["input_gene"]], lookup$single)]
    orth_df <- orth_df[!is.na(orth_df[["input_gene"]]), ]
    orth_df[["input_species_name"]] <- input_name
    message("Orthologs in ", orth_candidate, " found with the name '", input_name, "': ",
            length(unique(orth_df[["input_gene"]])), " of ", n_genes, " proteins")
    orth_list[[orth_candidate]] <- orth_df
    
    conserved[orth_candidate] <- length(unique(orth_df[["input_gene"]])) / n_genes
  }
  
  if (length(failed) > 0){
    warning("No orthologs were obtained for: ", paste(failed, collapse = ", "),
            ". Reason: ", paste(unique(errors), collapse = " | "), call. = FALSE)
  }
  if (length(orth_list) == 0){
    warning("No orthologs could be obtained for any candidate of ", annotation_db, call. = FALSE)
    return(NULL)
  }
  
  # Search the closest with the higher proteins conserved
  # FIX ME: divergence analysis to select the nearest organism¿?
  best <- names(conserved)[which.max(conserved)]
  
  #########
  # RETURN
  #########
  
  return(list(orth_df = orth_list[[best]], 
              orth_candidate = best,
              conserved = conserved, 
              loss_rate = 1 - conserved[[best]],
              tax_level = rank_level))
}


#' Closest species with annotation
#'
#' Goes through the lineage of the species, from the lowest level to the highest, and returns the candidates that are in the 
#' first level that has any.
#'
#' @param rings data.frame with the `taxid` and the `rank` of the levels of the lineage, from the lowest to the highest 
#'   (see `.get_rings()`).
#' @param candidates character vector with the scientific names of the species that have annotation.
#' @param species scientific name of the species of the data. 
#' @param annotation_db `"GO"`, `"KEGG"`, `"MKEGG"` or `"WP"`.
#' @return A character vector with the species found. The level where they were found is in its attribute `common_rank` 
#'   (a data.frame of one row). `NULL`, with a warning, if there is none.
#' @keywords internal
#' @noRd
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
  candidates <- kept
  
  if (length(candidates) == 0){
    warning("None of the ", annotation_db, " candidates is known by orthogene package", call. = FALSE)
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

#' Taxonomy IDs of the lineage of a species (internal)
#' @param lineage data.frame given by `UniProt.ws::queryUniProt()`, with the columns `Taxonomic.lineage..Ids.` and 
#'   `Organism..ID.`.
#' @return A data.frame with the `taxid` and the `rank` of each level of the lineage, and the species itself in the last row. 
#'   It stops if there is no lineage.
#' @keywords internal
#' @noRd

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

#' Levels of the lineage used to look for relatives (internal)
#'
#' Keeps the genus, family, order, class and phylum (the ranks of the vector `ranks`), from the lowest to the highest. The species
#' itself is not included. `find_ortholog()` uses it for the species and `.get_closest_orgs()` for the candidates, so the ranks 
#' are defined in one place.
#' @param lineage data.frame given by `UniProt.ws::queryUniProt()` (see `.get_taxIDs()`).
#' @return A data.frame with the `taxid` and the `rank` of each level.
#' @keywords internal
#' @noRd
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


.get_orthogene_species <- function(){ # FIX ME AND try with orthogene::map_species to resolve synonyms 
  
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