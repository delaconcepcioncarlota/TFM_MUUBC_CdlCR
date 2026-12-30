# find_shared_ortholog.R

# Search of ONE ortholog species for all the annotations of an analysis (ortholog_search = "sameSpecies").

#' Check ortholog_search (internal)
#'
#' @param ortholog_search NULL (no ortholog is searched), "sameSpecies" or "closestSpecies".
#' @return `NULL` or the option (one of the two values).
#' @keywords internal
#' @noRd
.check_ortholog_search <- function(ortholog_search){

  if (is.null(ortholog_search)){
    return(NULL)
  }

  if (!is.character(ortholog_search) || length(ortholog_search) != 1 || is.na(ortholog_search) ||
      !(ortholog_search %in% c("sameSpecies", "closestSpecies"))){
    stop("ortholog_search has to be NULL, \"sameSpecies\" or \"closestSpecies\"", call. = FALSE)
  }

  return(ortholog_search)
}


#' Ortholog species shared by all the annotations of an analysis (internal)
#'
#' Common step of `ORA_analysis()` and `GSEA_analysis()`. If the species of the data is one of the species that have annotation in all the
#' databases asked (GO, WP and KEGG; `.get_available_all()`), nothing is searched and `NULL` is returned: each annotation uses the species
#' itself. If not, and `ortholog_search = "sameSpecies"`, the same ortholog is searched for all the annotations (`find_shared_ortholog()`).
#' Bacteria are not searched: their own annotations are used.
#'
#' @param data table of the analysis.
#' @param se_track SummarizedExperiment of the data (the input annotation is in `metadata(se_track)$params$annotation`).
#' @param specie scientific name of the species of the data.
#' @param ontology annotations of the analysis (after `.check_analysis_args()`).
#' @param keyType_GO identifier of GO (`"SYMBOL"`, `"UNIPROT"` or `"ENTREZID"`).
#' @param ortholog_search `NULL`, `"sameSpecies"` or `"closestSpecies"`.
#' @param TERM2GENE annotation given by the user. With it, no ortholog is searched: the identifiers of the data are used as they are.
#' @return `NULL` or what `find_shared_ortholog()` returns.
#' @keywords internal
#' @noRd
.get_shared_ortholog <- function(data, se_track, specie, ontology, keyType_GO, ortholog_search, TERM2GENE = NULL){

  ###############
  # CHECKING ARGS
  ###############

  # The annotations of the species itself (TERM2GENE) are used and the ones it has not are skipped
  if (is.null(ortholog_search) || !is.null(TERM2GENE)){
    return(NULL)
  }

  ###################################
  # SPECIES WITH ANNOTATION FOR ALL
  ###################################

  # Only the databases asked are taken into account (PC is not)
  sources <- .annotation_sources(ontology)

  if (length(sources) == 0){
    return(NULL)
  }

  available <- .get_available_all(sources)

  if (.species_in_available(specie, available)){
    return(NULL)
  }

  ##########
  # BACTERIA
  ##########

  # No ortholog is searched for bacteria (g:Profiler, the source of orthogene, has no bacteria). For now the analysis is
  # limited to the species of the table of OrgDb that are bacteria (Escherichia coli, with the argument strain) and to the databases
  # that have them. 
  # FIX ME: add a bacteria orthologs method 
  if (.is_bacteria(specie)){
    return(NULL)
  }

  ##########################
  # CLOSEST SPECIES
  ##########################

  if (ortholog_search == "closestSpecies"){
    # FIX ME: EN DESARROLLO. Here goes the search of the closest species whatever its annotation (it does not have to be the same
    # for all the annotations). find_ortholog() (one search for each annotation) can be the base
    stop("EN DESARROLLO: ortholog_search = \"closestSpecies\" is not implemented yet. Use \"sameSpecies\" or NULL", call. = FALSE)
  }

  ##########################
  # SAME SPECIES
  ##########################

  message(crayon::bold(paste0("The species ", specie, " does not have annotation in ", paste(sources, collapse = ", "),
                              " at the same time, so an ortholog that has it in all of them will be searched (ortholog_search = \"sameSpecies\")")))

  find_shared_ortholog(data, specie, id_cols = .annotation_id_cols(ontology, keyType_GO),
                       input_col = .input_annotation_col(se_track), ortholog_search = ortholog_search, available = available)
}


#' Databases of the annotations asked (internal)
#'
#' @param ontology annotations of the analysis.
#' @return Character vector with "GO", "KEGG" (also for MKEGG) and "WP", the ones that are asked. PC is not included.
#' @keywords internal
#' @noRd
.annotation_sources <- function(ontology){

  sources <- c(if ("GO" %in% ontology) "GO",
               if (any(c("KEGG", "MKEGG") %in% ontology)) "KEGG",
               if ("WP" %in% ontology) "WP")

  return(sources)
}


#' Columns of the data that each annotation needs to be searched as identifier (internal)
#'
#' @param ontology annotations of the analysis.
#' @param keyType_GO identifier of GO.
#' @return Unique column names among `Protein.IDs` (UniProt), `Gene.Names` (symbols) and `EntrezID`.
#' @keywords internal
#' @noRd
.annotation_id_cols <- function(ontology, keyType_GO = "ENTREZID"){

  cols <- character(0)

  if ("GO" %in% ontology){
    cols <- c(cols, switch(keyType_GO, SYMBOL = "Gene.Names", UNIPROT = "Protein.IDs", ENTREZID = "EntrezID"))
  }
  if (any(c("KEGG", "MKEGG") %in% ontology)){
    cols <- c(cols, "Protein.IDs")
  }
  if ("WP" %in% ontology){
    cols <- c(cols, "EntrezID")
  }
  if ("PC" %in% ontology){
    cols <- c(cols, "Gene.Names")
  }

  return(unique(cols))
}


#' Column of the input annotation of the data (internal)
#'
#' The loading functions save the annotation of the input identifiers in `metadata(se_track)$params$annotation`
#' (`"UniProt"`, `"Symbol"` or `"EntrezID"`). That column has an identifier for every protein, so it is the one the ortholog is searched with.
#'
#' @param se_track SummarizedExperiment of the data.
#' @return `"Protein.IDs"`, `"Gene.Names"` or `"EntrezID"`.
#' @keywords internal
#' @noRd
.input_annotation_col <- function(se_track){

  annotation <- S4Vectors::metadata(se_track)$params$annotation
  cols       <- c(UniProt = "Protein.IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")

  if (!is.character(annotation) || length(annotation) != 1 || !(annotation %in% names(cols))){
    warning("The input annotation was not found in metadata(se_track)$params$annotation (UniProt, Symbol or EntrezID): ",
            "Protein.IDs (UniProt) is used to search the ortholog", call. = FALSE)
    return("Protein.IDs")
  }

  return(cols[[annotation]])
}


#' Ortholog species for all the annotations of an analysis
#'
#' Looks for ONE species with annotation in GO, WikiPathways and KEGG (`.get_available_all()`) to which the proteins are converted, so the
#' enrichment of all the annotations is made over the same genes. The species with annotation for all that is in the lowest level
#' of the lineage of the species of the data is used (genus, family, order, class or phylum). If there are several in that level,
#' `orthogene::convert_orthologs()` (g:Profiler, only one-to-one orthologs) is run with each identifier needed by the annotations
#' asked and with all the entries of g:Profiler of the species of the data and of the candidate (the pair with the highest mean is kept),
#' and the species that keeps the highest mean fraction of the proteins is chosen. If a protein has several orthologs, the first is kept.
#'
#' @param data table with the proteins, in the columns `Protein.IDs`, `Gene.Names` and `EntrezID` (the ones of `id_cols`, at least).
#' @param species scientific name of the species of the data. It has to be known by `orthogene` (g:Profiler); if not, it stops. The species
#'   of WormBase ParaSite that are in the table of `orthogene` are handled by the ParaSite route when no entry of g:Profiler gives orthologs
#'   (tested with *Anisakis simplex*, whose ortholog is *Caenorhabditis elegans*). The others are left for next steps.
#' @param id_cols columns of `data` with the identifiers that the annotations asked need (`Protein.IDs`, `Gene.Names`, `EntrezID`).
#'   The mean of the fraction of proteins with ortholog is calculated with them.
#' @param input_col column of the input annotation of the data (it is the first one to give the ortholog of each protein,
#'   and it is also converted if it is not in `id_cols`).
#' @param ortholog_search only `"sameSpecies"` is available.
#' @param available species that have annotation in all the databases asked (`.get_available_all()` with those databases). The ortholog
#'   is searched among them.
#'
#' @return It stops if no ortholog can be obtained. Otherwise a list with:
#'
#'   * `orth_candidate`: name of the chosen species (the one used in the names of the results).
#'   * `orth_gprofiler`: its name in g:Profiler.
#'   * `annotation_names`: list with the name of the species in `GO` (and its OrgDb package, `GO_package`), `KEGG` (and its organism code, `KEGG_code`) and `WP`.
#'   * `conserved`: data.frame with, for each candidate of the level, the fraction of proteins with ortholog for each identifier and their mean.
#'   * `loss_rate`: 1 - mean of the chosen species.
#'   * `tax_level`: data.frame with the taxonomy ID and the rank of the level of the lineage where the candidates were found.
#'   * `pairs`: data.frame with one row per protein with ortholog: `input_gene` (`Protein.IDs` of the data), `ortholog_gene` (symbol),
#'     `ortholog_uniprot`, `ortholog_entrez` (the first one) and `via` (the column that gave the ortholog).
#'   * `route`: `"orthogene"` or, when orthogene gives no orthologs by name, `"ParaSite bridge"` (see .parasite_route()). With the second one, `bridge`
#'     is a list with what was used (OrgDb, g:Profiler IDs, size of the bridge...); it is `NULL` with the first.
#'   * `ortholog_specification`: list with `route`, `input` and `candidate` (the entries of g:Profiler used: `id`, `organism`, `scientific_name`
#'     and `version` of the database) and `entries_tested` (data.frame with the mean fraction of every pair of entries tried, candidate and input).
#'   * `ortholog_search`, `input_annotation` (`input_col`), `id_cols`, `species_input`, `species_gprofiler`, `available_species`.
#'   * `versions`: versions of what was used (see `.cloud_versions()`), to be saved in the se_track.
#'
#' @keywords internal
#' @noRd
find_shared_ortholog <- function(data, species, id_cols, input_col = "Protein.IDs", ortholog_search = "sameSpecies",
                                 available){

  ###############
  # CHECKING ARGS
  ###############

  stopifnot(is.data.frame(data), is.character(species), length(species) == 1, !is.na(species),
            is.character(id_cols), is.character(input_col), length(input_col) == 1,
            "only ortholog_search = \"sameSpecies\" is implemented" = identical(ortholog_search, "sameSpecies"),
            is.data.frame(available))

  # The input column goes first: it is the one that decides the ortholog of each protein
  cols    <- unique(c(input_col, id_cols))
  miss    <- setdiff(c("Protein.IDs", cols), names(data))
  if (length(miss) > 0){
    stop("Column(s) not found in the data: ", paste(miss, collapse = ", "), call. = FALSE)
  }

  # The mean is made with the identifiers of the annotations asked (the input one if there are none)
  score_cols <- if (length(id_cols) > 0) id_cols else input_col

  species_input <- species
  
  # The table of species of g:Profiler that was downloaded with `available` (it is not downloaded again)
  gp         <- .available_gp(available)
  species_gp <- .to_gprofiler(species, gp)

  if (is.na(species_gp)){
    stop("'", species, "' is not known by orthogene (g:Profiler)", call. = FALSE)
  }

  ###########################
  # OBTAINING SPECIES LINEAGE
  ###########################

  # The lineage is searched by taxonomy ID (from g:Profiler)
  
  gp_row   <- match(tolower(species_gp), tolower(gp$scientific_name))
  taxid_gp <- if (is.na(gp_row)) NA else gp$taxonomy_id[gp_row]

  lineage <- .query_lineage(taxid_gp, species_gp)
  
  # Genus, family, order, class and phylum of the species, from the lowest to the highest
  rings <- tryCatch(.get_rings(lineage), error = function (e) NULL)

  if (is.null(rings)){
    stop("No lineage was obtained from UniProt for '", species_gp, "'", call. = FALSE)
  }

  ##################################
  # CANDIDATES IN THE LOWEST LEVEL
  ##################################

  # The species itself cannot be its own ortholog, and the candidates have to be known by g:Profiler
  candidates <- available[!is.na(available$gprofiler) &
                            !(tolower(available$name) %in% tolower(c(species_input, species_gp))), , drop = FALSE]

  closest <- .closest_available(rings, candidates, gp)

  if (is.null(closest)){
    stop("No species with annotation in all the databases asked was found in the lineage of '", species_gp, "'. ",
         "Change the strategy to search the ortholog (ortholog_search)", call. = FALSE)
  }

  cands <- closest$candidates

  ############################
  # PROTEINS AND THEIR IDS
  ############################

  # One row per protein. A column can have several identifiers of a protein, separated by ";"
  prot   <- unique(data[, unique(c("Protein.IDs", cols)), drop = FALSE])
  prot   <- prot[!is.na(prot$Protein.IDs) & !duplicated(prot$Protein.IDs), , drop = FALSE]
  pieces <- lapply(cols, function (col){
    lapply(strsplit(as.character(prot[[col]]), ";", fixed = TRUE), function (p){ p <- trimws(p); unique(p[!is.na(p) & nzchar(p)]) })
  })
  names(pieces) <- cols

  ids_by_col <- lapply(pieces, function (p) unique(unlist(p)))

  if (all(lengths(ids_by_col) == 0)){
    stop("There are no identifiers in the columns ", paste(cols, collapse = ", "), " of the data", call. = FALSE)
  }

  ############################
  # ORTHOLOGS OF EACH CANDIDATE
  ############################

  # A species can have several entries in g:Profiler (one for each database, e.g. Caenorhabditis elegans has one of Ensembl and one of
  # WormBase ParaSite) and orthogene resolves a name to only one of them. So ALL the entries of the species of the data and of each candidate
  # are tried (it takes longer). For each candidate, the pair of entries with the highest mean fraction of proteins with ortholog is kept.
  input_names <- .input_species_names(species_input, species_gp, gp)
  input_ids   <- unique(c(.gp_ids(gp, input_names, taxid_gp), intersect(input_names, gp$id)))
  if (length(input_ids) == 0) input_ids <- input_names

  fractions <- matrix(0, nrow = nrow(cands), ncol = length(cols), dimnames = list(cands$name, cols))
  converted <- list()
  entries   <- list()      # pair of entries (input and candidate) kept for each candidate
  tested    <- list()      # mean fraction of every pair tried
  errors    <- character(0)

  for (i in seq_len(nrow(cands))){

    cand <- cands$name[i]
    cand_taxid <- gp$taxonomy_id[match(tolower(cands$gprofiler[i]), tolower(gp$scientific_name))]
    cand_ids   <- .gp_ids(gp, c(cands$gprofiler[i], cand), cand_taxid)
    if (length(cand_ids) == 0) cand_ids <- cands$gprofiler[i]

    best_mean <- -1
    converted[[cand]] <- list()

    for (cid in cand_ids){
      for (iid in input_ids){

        if (identical(cid, iid)) next

        fr   <- stats::setNames(numeric(length(cols)), cols)
        conv <- list()

        for (col in cols){

          ids <- ids_by_col[[col]]
          if (length(ids) == 0) next

          res <- .convert_ids(ids, iid, cid, numeric_ns = if (col == "EntrezID") "ENTREZGENE_ACC" else "")

          if (is.null(res$df)){
            errors <- c(errors, paste0(cand, " [", cid, " / ", iid, "] (", col, "): ", res$error))
            next
          }

          conv[[col]] <- res$df

          # Fraction of the proteins that have at least one identifier with ortholog
          fr[col] <- mean(vapply(pieces[[col]], function (p) any(p %in% res$df$input_gene), logical(1)))
        }

        m <- mean(fr[score_cols])
        tested[[length(tested) + 1]] <- data.frame(candidate = cand, candidate_entry = cid, input_entry = iid, mean = m,
                                                   stringsAsFactors = FALSE)

        # The pair with the highest mean is kept (with a tie, the first one)
        if (m > best_mean){
          best_mean <- m
          fractions[cand, ] <- fr
          converted[[cand]] <- conv
          entries[[cand]] <- c(input = iid, candidate = cid)
        }
      }
    }

    message("Orthologs in ", cand, ": ", paste0(cols, " ", round(100 * fractions[cand, ], 1), "%", collapse = ", "),
            " (mean of ", paste(score_cols, collapse = ", "), ": ", round(100 * mean(fractions[cand, score_cols]), 1), "%)")
  }

  mean_conserved <- rowMeans(fractions[, score_cols, drop = FALSE])
  tested         <- if (length(tested) > 0) do.call(rbind, tested) else
    data.frame(candidate = character(0), candidate_entry = character(0), input_entry = character(0), mean = numeric(0))

  ###################################
  # BRIDGE ROUTE (ONLY IF NEEDED)
  ###################################

  # Some species (e.g. Anisakis simplex, of WormBase ParaSite) are known by g:Profiler only with the identifiers of their genome, not with the
  # UniProt accessions of the data, so no entry gives orthologs. In that case the orthologs are searched from the genes of the candidate and
  # joined to the data with the UniProt accession that g:Profiler gives for each gene (see .parasite_route()).
  # The species that are not known by orthogene are not handled (see the help).
  route  <- "orthogene"
  bridge <- NULL
  ps     <- NULL

  if (max(mean_conserved) == 0){

    message(crayon::bold("orthogene gave no orthologs in any entry of g:Profiler, so the route of the species of WormBase ParaSite (bridge with the UniProt accessions) is tried"))

    ps <- tryCatch(.parasite_route(prot, cands, gp, taxid_gp, c(species_input, species_gp)),
                   error = function (e) list(fractions = NULL, error = conditionMessage(e)))

    if (is.null(ps$fractions) || max(ps$fractions) == 0){
      stop("No orthologs were obtained for any candidate (", paste(cands$name, collapse = ", "), "). ",
           if (length(errors) > 0) paste0("Reason: ", paste(utils::head(unique(errors), 3), collapse = " | "), ". "),
           if (!is.null(ps$error)) paste0("ParaSite route: ", ps$error, ". "),
           "Change the strategy to search the ortholog (ortholog_search)", call. = FALSE)
    }

    route          <- "ParaSite bridge"
    mean_conserved <- ps$fractions
  }

  if (is.null(ps)){
    conserved <- data.frame(candidate = cands$name, fractions, mean = unname(mean_conserved),
                            row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    # The bridge starts from the UniProt accessions (Protein.IDs), so only that column is measured
    conserved <- data.frame(candidate = cands$name, Protein.IDs = unname(mean_conserved), mean = unname(mean_conserved),
                            row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  }
  conserved <- conserved[order(-conserved$mean), , drop = FALSE]
  rownames(conserved) <- NULL

  # The highest mean; with a tie, the first one (the order of the table is the same every time)
  best <- cands[which.max(mean_conserved), , drop = FALSE]

  if (is.null(ps)){

    best_conv <- if (is.null(ps)) converted[[best$name]] else NULL

    ############################
    # ORTHOLOG OF EACH PROTEIN
    ############################

    # The input column gives the ortholog first; if the protein has none, the next column. If a protein has several, the first is kept
    prot_orth <- rep(NA_character_, nrow(prot))
    via       <- rep(NA_character_, nrow(prot))

    for (col in cols){

      df <- best_conv[[col]]
      if (is.null(df)) next

      first_hit <- vapply(pieces[[col]], function (p){
        h <- df$ortholog_gene[match(p, df$input_gene)]
        h <- h[!is.na(h) & nzchar(h)]
        if (length(h) > 0) h[1] else NA_character_
      }, character(1))

      take            <- is.na(prot_orth) & !is.na(first_hit)
      prot_orth[take] <- first_hit[take]
      via[take]       <- col
    }

    ###################################
    # UNIPROT AND ENTREZ OF THE ORTHOLOG
    ###################################

    # The symbols of the ortholog are converted with the same function of the loading functions (reviewed entries, with its progress bar)
    symbols <- unique(prot_orth[!is.na(prot_orth)])
  
    # The taxonomy ID of the ortholog is the one of g:Profiler. 
    # .get_taxid() (by name) is only used if g:Profiler has no ID
    taxid <- suppressWarnings(as.numeric(gp$taxonomy_id[match(tolower(best$gprofiler), tolower(gp$scientific_name))]))
    if (length(taxid) != 1 || is.na(taxid)){
      taxid <- suppressWarnings(as.numeric(.get_taxid(best$name)))
    }

    ann <- .annotate_groups(symbols, from = "Symbol", add = c("UniProt", "EntrezID"), taxId = taxid)$table

    # If a symbol has several accessions or Entrez IDs (separated by ";"), the first is kept
    first_piece <- function (x) sub(";.*$", "", x)
    idx         <- match(prot_orth, ann$Gene.Names)

    pairs <- data.frame(input_gene       = prot$Protein.IDs,
                        ortholog_gene    = prot_orth,
                        ortholog_uniprot = first_piece(ann$Protein.IDs[idx]),
                        ortholog_entrez  = first_piece(as.character(ann$EntrezID[idx])),
                        via              = via,
                        stringsAsFactors = FALSE)
    pairs <- pairs[!is.na(pairs$ortholog_gene), , drop = FALSE]
    rownames(pairs) <- NULL

  } else {

    ############################
    # ORTHOLOG OF EACH PROTEIN
    ############################

    # The bridge gives the gene of the ortholog; its symbol, Entrez ID and UniProt accession come from the OrgDb of the candidate
    # (UniProt is not asked)
    ps_best <- ps$results[[best$name]]
    ps_pairs <- .parasite_pairs(prot, ps_best, best)
    pairs    <- ps_pairs$pairs
    bridge   <- ps_pairs$info
  }

  ##########################
  # ORTHOLOG SPECIFICATION
  ##########################

  # The entries of g:Profiler that were used (organism, scientific name and version of the database), the route and every pair tried
  if (is.null(ps)){
    input_id     <- entries[[best$name]][["input"]]
    candidate_id <- entries[[best$name]][["candidate"]]
  } else {
    input_id     <- bridge$input_gprofiler
    candidate_id <- bridge$candidate_gprofiler
  }

  ortholog_specification <- list(route           = route,
                                 input           = .gp_entry(gp, input_id),
                                 candidate       = .gp_entry(gp, candidate_id),
                                 entries_tested  = tested)

  #########
  # RETURN
  #########

  # Names of the ortholog in each database (NA in the ones that were not asked)
  pick <- function (col) if (col %in% names(best)) best[[col]] else NA_character_

  return(list(orth_candidate    = best$name,
              orth_gprofiler    = best$gprofiler,
              annotation_names  = list(GO = pick("go_name"), GO_package = pick("go_package"), KEGG = pick("kegg_name"),
                                       KEGG_code = pick("kegg_code"), WP = pick("wp_name")),
              conserved         = conserved,
              loss_rate         = 1 - mean_conserved[[which.max(mean_conserved)]],
              tax_level         = closest$level,
              pairs             = pairs,
              ortholog_search   = ortholog_search,
              route             = route,
              bridge            = bridge,
              ortholog_specification = ortholog_specification,
              input_annotation  = input_col,
              id_cols           = id_cols,
              species_input     = species_input,
              species_gprofiler = species_gp,
              available_species = available$name,
              versions          = .cloud_versions(gp)))
}


#' Candidates in the lowest level of the lineage (internal)
#'
#' @param rings data.frame with `taxid` and `rank` of the levels of the lineage of the species, from the lowest to the highest
#'   (see `.get_rings()`).
#' @param candidates rows of `.get_available_all()` (column `name`) that can be the ortholog.
#' @param gp table of species of g:Profiler (`.gprofiler_species()`), to search the lineage of each candidate by its taxonomy ID. If it is
#'   NULL, the name is used.
#' @return `NULL` if there is none. Otherwise, a list with `candidates` (the rows of the ones in the lowest level that has any) and `level`
#'   (data.frame of one row with its `taxid` and `rank`).
#' @keywords internal
#' @noRd
.closest_available <- function(rings, candidates, gp = NULL){

  stopifnot(is.data.frame(rings), all(c("taxid", "rank") %in% names(rings)), is.data.frame(candidates))

  if (nrow(candidates) == 0){
    return(NULL)
  }

  # The taxonomy ID of each candidate comes from g:Profiler
  cand_taxid <- if (is.null(gp)) rep(NA, nrow(candidates)) 
                else gp$taxonomy_id[match(tolower(candidates$gprofiler), tolower(gp$scientific_name))]
  
  cand_rings <- Map(.get_candidate_rings, candidates$name, cand_taxid)
  names(cand_rings) <- candidates$name

  n_failed <- sum(vapply(cand_rings, is.null, logical(1)))
  if (n_failed > 0){
    warning(n_failed, " queries to UniProt failed, the search may be incomplete", call. = FALSE)
  }

  for (i in seq_len(nrow(rings))){

    in_level <- vapply(cand_rings, function (r) !is.null(r) && any(r$rank == rings$rank[i] & r$taxid == rings$taxid[i]), logical(1))

    if (any(in_level)){
      return(list(candidates = candidates[in_level, , drop = FALSE], level = rings[i, , drop = FALSE]))
    }
  }

  return(NULL)
}


#' Lineage of a species in UniProt (internal)
#'
#' The lineage is searched by taxonomy ID, because the name of g:Profiler can be different from the one of UniProt (e.g. "Schizosaccharomyces 
#' pombe 972h-" is "Schizosaccharomyces pombe (strain 972 / ATCC 24843)"). The name is only used if there is no ID or it gives nothing.
#' If UniProt answers an error (it is sometimes busy) the query is repeated after waiting, without messages.
#'
#' @param taxid taxonomy ID (`NA` if it is not known).
#' @param name scientific name of the species.
#' @param max_tries number of times each query is tried when UniProt answers an error.
#' @return The result of `UniProt.ws::queryUniProt()` (one row), or `NULL` if UniProt gave no lineage.
#' @keywords internal
#' @noRd
.query_lineage <- function(taxid = NA, name, max_tries = 3){
  
  # An error of UniProt (e.g. HTTP 429 or 400) is not the same as "UniProt has no entry": only the errors are tried again
  ask <- function(query){
    for (attempt in seq_len(max_tries)){
      failed <- FALSE
      out <- tryCatch(UniProt.ws::queryUniProt(query = query, fields = c("accession", "organism_id", "lineage_ids"), n = 1),
                      error = function (e){ failed <<- TRUE; NULL })
      if (!failed) return(out)
      if (attempt < max_tries) Sys.sleep(10 * attempt)
    }
    NULL
  }
  
  lineage <- NULL
  if (!is.na(taxid)){
    lineage <- ask(paste0("organism_id:", taxid))
  }
  if (is.null(lineage) || NROW(lineage) == 0){
    lineage <- ask(paste0('organism_name:"', name, '"'))
  }
  if (is.null(lineage) || NROW(lineage) == 0){
    return(NULL)
  }
  
  return(lineage)
}


#' Levels of the lineage of a candidate (internal)
#'
#' @param name scientific name of the candidate.
#' @param taxid taxonomy ID of the candidate (`NA` if it is not known: the name is used).
#' @return The result of `.get_rings()`, or `NULL` if UniProt gave no lineage.
#' @keywords internal
#' @noRd
.get_candidate_rings <- function(name, taxid = NA){

  lineage <- .query_lineage(taxid, name)

  if (is.null(lineage)){
    return(NULL)
  }

  return(tryCatch(.get_rings(lineage), error = function (e) NULL))
}


#' Names with which g:Profiler can know the species of the data (internal)
#'
#' Some species have several entries in g:Profiler with the same name (*Magnaporthe oryzae*: `poryzae` and `moryzae`, strain 70-15) and the
#' identifiers of the data only fit one of them, so all the names of the entries are tried.
#'
#' @param species_input name given by the user.
#' @param species_gp name in g:Profiler.
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @return A character vector with the names to try, in order.
#' @keywords internal
#' @noRd
.input_species_names <- function(species_input, species_gp, gp){

  wanted <- tolower(c(species_input, species_gp))

  same_name <- gp[tolower(gp$display_name) %in% wanted |
                    tolower(gp$scientific_name) %in% wanted |
                    tolower(gp$scientific_name_formatted) %in% wanted, ]

  return(unique(c(species_input, species_gp, same_name$scientific_name, same_name$id)))
}


#' Orthologs of a set of identifiers (internal)
#'
#' `orthogene::convert_orthologs()` with only one-to-one orthologs. Each name of `input_names` is tried until one gives results.
#'
#' @param ids character vector with the identifiers.
#' @param input_names names of the species of the identifiers to try (see `.input_species_names()`).
#' @param output_species name in g:Profiler of the species of the orthologs.
#' @param numeric_ns namespace of g:Profiler for identifiers that are only numbers (Entrez IDs): `"ENTREZGENE_ACC"`. Without it g:Profiler cannot 
#'   know what the numbers are and gives no orthologs. `""` (default) does not send it.
#' @return A list with `df` (data.frame with `input_gene` and `ortholog_gene`, one row per identifier; `NULL` if there are no orthologs) and `error`
#'   (why there are none).
#' @keywords internal
#' @noRd
.convert_ids <- function(ids, input_names, output_species, numeric_ns = ""){

  err <- character(0)

  for (nm in input_names){

    # Numeric_ns is passed by convert_orthologs() to g:Profiler (gorth) -> only if it is needed
    extra <- if (nzchar(numeric_ns)) list(numeric_ns = numeric_ns) 
             else list()
    
    df <- tryCatch(suppressMessages(do.call(orthogene::convert_orthologs,
                                            c(list(gene_df = ids,
                                                   gene_output = "columns",
                                                   input_species = nm,
                                                   output_species = output_species,
                                                   non121_strategy = "drop_both_species",
                                                   method = "gprofiler",
                                                   verbose = FALSE), extra))),
                   error = function (e){
                     err <<- c(err, paste0("[", nm, "] ", conditionMessage(e)))
                     NULL
                   })

    if (!is.null(df) && nrow(df) > 0){
      df <- as.data.frame(df)
      df <- df[!is.na(df$ortholog_gene) & nzchar(df$ortholog_gene), c("input_gene", "ortholog_gene"), drop = FALSE]
      df$input_gene <- as.character(df$input_gene)
      df <- df[!duplicated(df$input_gene), , drop = FALSE]

      if (nrow(df) > 0){
        return(list(df = df, error = NULL))
      }
    }
  }

  return(list(df = NULL, error = if (length(err) > 0) paste(err, collapse = " ; ") else "the conversion returned no rows"))
}


#' Entry of g:Profiler of an organism (internal)
#'
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @param id `id` of the entry (or a name, if it is not an id of the table).
#' @return A list with `id`, `organism` (name of the organism in g:Profiler), `scientific_name` and `version` (of the database, i.e. the
#'   assembly and its date). `NA` in what is not in the table.
#' @keywords internal
#' @noRd
.gp_entry <- function(gp, id){

  row <- match(id, gp$id)
  get <- function (col) if (is.na(row) || !(col %in% names(gp))) NA_character_ else as.character(gp[[col]][row])

  return(list(id = id, organism = get("display_name"), scientific_name = get("scientific_name"), version = get("version")))
}


#' Ids of g:Profiler of a species (internal)
#'
#' A species can have several entries in g:Profiler (*Caenorhabditis elegans*: `celegans` of Ensembl and `caelegprjna13758` of WormBase ParaSite).
#'
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @param names scientific names of the species.
#' @param taxid taxonomy ID (`NA` if it is not known).
#' @return Character vector with the `id` of the entries that have one of the names or the taxonomy ID.
#' @keywords internal
#' @noRd
.gp_ids <- function(gp, names, taxid = NA){

  by_name <- tolower(gp$scientific_name) %in% tolower(names) | tolower(gp$display_name) %in% tolower(names)
  by_tax  <- if (length(taxid) == 1 && !is.na(taxid)) (!is.na(gp$taxonomy_id) & as.character(gp$taxonomy_id) == as.character(taxid)) else FALSE

  return(unique(as.character(gp$id[by_name | by_tax])))
}


#' OrgDb package of a species (internal)
#'
#' It is looked for by name in `.go_orgdb_table()`, even if GO was not asked.
#'
#' @param names scientific names of the species (any of them).
#' @return The name of the package, `NA` if the table has none.
#' @keywords internal
#' @noRd
.orgdb_package <- function(names){

  tab <- .go_orgdb_table()
  pkg <- tab$package[tolower(tab$species) %in% tolower(names)]

  return(if (length(pkg) > 0) pkg[1] else NA_character_)
}


#' UniProt accessions of an organism in KEGG (internal)
#'
#' One call to KEGG (`conv/uniprot/<code>`); the pause of `.get_res()` keeps the limit of 3 calls per second.
#'
#' @param kegg_code organism code of KEGG (e.g. `"cel"`).
#' @return Character vector with the accessions that KEGG knows.
#' @keywords internal
#' @noRd
.kegg_uniprot <- function(kegg_code){

  stopifnot(is.character(kegg_code), length(kegg_code) == 1, !is.na(kegg_code))

  lines <- .get_res(paste0("https://rest.kegg.jp/conv/uniprot/", kegg_code))

  # Lines like "cel:CELE_xxx<tab>up:P12345"
  acc <- sub("^up:", "", sub("^[^\t]*\t", "", lines))

  return(unique(acc[nzchar(acc)]))
}


#' UniProt accession of the proteins that g:Profiler gives for some genes (internal)
#'
#' `gprofiler2::gconvert()` gives, for the genes of a ParaSite genome (`ASIM_...`) or their names, a description with the source of the
#' accession (`Source:UniProtKB/TrEMBL;Acc:A0A0M3JQU1`). The accession after `Acc:` is the one that joins the genome with the data.
#'
#' @param query identifiers of the genes of the genome (or their names).
#' @param organism id of g:Profiler of the genome (e.g. `"ansimpprjeb496"`).
#' @param chunk_size number of genes in each call.
#' @param max_tries number of times each call is tried if g:Profiler gives an error (silent retries).
#' @return A data.frame with `query` and `acc` (one row per gene that has accession, the first one).
#' @keywords internal
#' @noRd
.gconvert_acc <- function(query, organism, chunk_size = 1000, max_tries = 3){

  stopifnot(is.character(query), is.character(organism), length(organism) == 1)

  query  <- unique(query[!is.na(query) & nzchar(query)])
  chunks <- split(query, ceiling(seq_along(query) / chunk_size))

  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  pb <- progress::progress_bar$new(
    format     = paste0("  ", crayon::cyan("Searching UniProt accessions"), " in g:Profiler  [", crayon::green(":bar"), "] ",
                        crayon::yellow(":percent"), "  ", crayon::silver(":elapsedfull")),
    total      = max(length(chunks), 1),
    complete   = if (utf8) "\u2588" else "=",
    incomplete = if (utf8) "\u2591" else "-",
    clear      = FALSE,
    show_after = 0
  )
  pb$tick(0)

  out <- lapply(chunks, function (ch){

    res <- NULL
    for (attempt in seq_len(max_tries)){
      failed <- FALSE
      res <- tryCatch(suppressMessages(gprofiler2::gconvert(query = ch, organism = organism, target = "ENSG")),
                      error = function (e){ failed <<- TRUE; NULL })
      if (!failed) break
      if (attempt == max_tries) stop("g:Profiler (gconvert) did not answer after ", max_tries, " tries. Try again later.", call. = FALSE)
      Sys.sleep(5 * attempt)
    }

    pb$tick()

    if (is.null(res) || NROW(res) == 0) return(NULL)

    d   <- as.character(res$description)
    has <- !is.na(d) & grepl("Acc:", d, fixed = TRUE)

    data.frame(query = as.character(res$input)[has], acc = sub(".*Acc:([A-Za-z0-9]+).*", "\\1", d[has]), stringsAsFactors = FALSE)
  })

  out <- do.call(rbind, unname(out))
  if (is.null(out)){
    return(data.frame(query = character(0), acc = character(0), stringsAsFactors = FALSE))
  }

  return(out[!duplicated(out$query), , drop = FALSE])
}


#' Ortholog through the entries of WormBase ParaSite of g:Profiler (internal)
#'
#' Route for the species whose orthologs g:Profiler only gives inside the division of ParaSite (e.g. *Anisakis simplex* and *Caenorhabditis elegans*
#' of ParaSite). For each candidate that has an OrgDb package installed:
#'
#'  1. The genes of the candidate are the keys `ENSEMBL` of its OrgDb (WBGene for *C. elegans*).
#'  2. The entries of g:Profiler of the candidate and of the species of the data are tried with a sample of those genes
#'     (`.convert_ids()`) until a pair gives orthologs.
#'  3. With that pair, all the genes are converted in ONE call (the one-to-one filter of orthogene is applied to the whole set).
#'  4. The orthologs are converted with `gprofiler2::gconvert()`, whose description has the UniProt accession (`Acc:`): it is the bridge
#'     between the accessions of the data and the genes of the candidate. An accession that is repeated is not used.
#'  5. The fraction of proteins of the data that have an accession in the bridge is the score of the candidate.
#'
#' @param prot data.frame with one row per protein (column `Protein.IDs`, several accessions separated by ";").
#' @param cands rows of the candidates (`name`, `gprofiler`, and `go_name` and `kegg_code` if there are).
#' @param gp table of species of g:Profiler (`.gprofiler_species()`).
#' @param input_taxid taxonomy ID of the species of the data in g:Profiler.
#' @param input_names scientific names of the species of the data.
#' @param probe_n number of genes of the sample used to find the entries of g:Profiler that work.
#' @return A list with `fractions` (named numeric vector, 0 for the candidates that could not be used), `results` (list with the bridge of each
#'   candidate; `NULL` if it could not be used) and `error` (why the candidates could not be used, `NULL` if there is no reason to give).
#' @keywords internal
#' @noRd
.parasite_route <- function(prot, cands, gp, input_taxid, input_names, probe_n = 1000){

  ###############
  # CHECKING ARGS
  ###############

  stopifnot(is.data.frame(prot), "Protein.IDs" %in% names(prot), is.data.frame(cands), all(c("name", "gprofiler") %in% names(cands)),
            is.data.frame(gp))

  input_ids <- .gp_ids(gp, input_names, input_taxid)
  if (length(input_ids) == 0){
    stop("the species of the data has no entry in the table of g:Profiler", call. = FALSE)
  }

  pieces <- lapply(strsplit(as.character(prot$Protein.IDs), ";", fixed = TRUE),
                   function (p){ p <- trimws(p); unique(p[!is.na(p) & nzchar(p)]) })

  fractions <- stats::setNames(numeric(nrow(cands)), cands$name)
  results   <- stats::setNames(vector("list", nrow(cands)), cands$name)
  errors    <- character(0)

  ###############
  # CANDIDATES
  ###############

  for (i in seq_len(nrow(cands))){

    cand <- cands$name[i]

    # OrgDb of the candidate (it only gives the genes and converts the identifiers of the ortholog)
    pkg <- .orgdb_package(c(cand, if ("go_name" %in% names(cands)) cands$go_name[i]))

    if (is.na(pkg)){
      errors <- c(errors, paste0(cand, " has no OrgDb in the table of PROA (.go_orgdb_table())"))
      next
    }

    if (!requireNamespace(pkg, quietly = TRUE)){
      warning("Package ", pkg, " is not installed, so ", cand, " cannot be used in the ParaSite route. Install it with ",
              "BiocManager::install(\"", pkg, "\")", call. = FALSE)
      errors <- c(errors, paste0(pkg, " is not installed"))
      next
    }

    db <- getExportedValue(pkg, pkg)

    if (!("ENSEMBL" %in% AnnotationDbi::keytypes(db))){
      errors <- c(errors, paste0(pkg, " has no ENSEMBL keys"))
      next
    }

    genes <- AnnotationDbi::keys(db, keytype = "ENSEMBL")

    # Entries of g:Profiler of the candidate and of the species of the data that work together
    cand_taxid <- gp$taxonomy_id[match(tolower(cands$gprofiler[i]), tolower(gp$scientific_name))]
    cand_ids   <- .gp_ids(gp, c(cands$gprofiler[i], cand), cand_taxid)

    combos <- expand.grid(cand = cand_ids, input = input_ids, stringsAsFactors = FALSE)
    combos <- combos[combos$cand != combos$input, , drop = FALSE]

    sample_genes <- genes[unique(round(seq(1, length(genes), length.out = min(probe_n, length(genes)))))]

    pair <- NULL
    for (k in seq_len(nrow(combos))){
      probe <- .convert_ids(sample_genes, combos$cand[k], combos$input[k])
      if (!is.null(probe$df)){
        pair <- combos[k, , drop = FALSE]
        break
      }
    }

    if (is.null(pair)){
      errors <- c(errors, paste0("no entries of g:Profiler of ", cand, " and of the species of the data have orthologs"))
      next
    }

    # All the genes in ONE call: the one-to-one filter is global
    conv <- .convert_ids(genes, pair$cand, pair$input)

    if (is.null(conv$df)){
      errors <- c(errors, paste0(cand, ": ", conv$error))
      next
    }

    # Bridge: UniProt accession of each ortholog
    acc <- .gconvert_acc(conv$df$ortholog_gene, pair$input)

    bridge_tab <- data.frame(gene = conv$df$input_gene, ortholog = conv$df$ortholog_gene, stringsAsFactors = FALSE)
    bridge_tab$acc <- acc$acc[match(bridge_tab$ortholog, acc$query)]

    n_orthologs <- nrow(bridge_tab)
    bridge_tab  <- bridge_tab[!is.na(bridge_tab$acc), , drop = FALSE]
    n_accession <- nrow(bridge_tab)

    # An accession that is repeated does not identify a gene
    bridge_tab <- bridge_tab[!(bridge_tab$acc %in% bridge_tab$acc[duplicated(bridge_tab$acc)]), , drop = FALSE]
    rownames(bridge_tab) <- NULL

    hit          <- vapply(pieces, function (p) any(p %in% bridge_tab$acc), logical(1))
    fractions[i] <- mean(hit)

    message("Orthologs in ", cand, " (ParaSite route): Protein.IDs ", round(100 * fractions[i], 1), "%")

    results[[i]] <- list(bridge = bridge_tab, db = pkg, candidate_gprofiler = pair$cand, input_gprofiler = pair$input,
                         n_genes = length(genes), n_orthologs = n_orthologs, n_accession = n_accession, n_pairs = nrow(bridge_tab))
  }

  return(list(fractions = fractions, results = results, error = if (length(errors) > 0) paste(unique(errors), collapse = " | ") else NULL))
}


#' Ortholog of each protein with the bridge of the ParaSite route (internal)
#'
#' The gene of the ortholog is the one of the bridge (accession of the data); its symbol, Entrez ID and UniProt accession are read from the
#' OrgDb of the candidate (UniProt is not asked). If a gene has several accessions, one is kept: the first one that KEGG knows (if KEGG was
#' asked, a call to KEGG) and, if none, the first one. The number of genes with several accessions is saved.
#'
#' @param prot data.frame with one row per protein (column `Protein.IDs`).
#' @param res element of `.parasite_route()$results` of the chosen candidate.
#' @param best row of the chosen candidate (`kegg_code` is used if it has it).
#' @return A list with `pairs` (same columns as the orthogene route: `input_gene`, `ortholog_gene`, `ortholog_uniprot`, `ortholog_entrez`,
#'   `via`) and `info` (what is saved in the step: OrgDb, entries of g:Profiler, size of the bridge and genes with several accessions).
#' @keywords internal
#' @noRd
.parasite_pairs <- function(prot, res, best){

  stopifnot(is.data.frame(prot), is.list(res), is.data.frame(best))

  pieces <- lapply(strsplit(as.character(prot$Protein.IDs), ";", fixed = TRUE),
                   function (p){ p <- trimws(p); unique(p[!is.na(p) & nzchar(p)]) })

  # Gene of the ortholog of each protein (the first one if it has several accessions)
  gene <- vapply(pieces, function (p){
    h <- res$bridge$gene[match(p, res$bridge$acc)]
    h <- h[!is.na(h)]
    if (length(h) > 0) h[1] else NA_character_
  }, character(1))

  genes <- unique(gene[!is.na(gene)])
  db    <- getExportedValue(res$db, res$db)

  from_orgdb <- function (column, multi = "first"){
    suppressMessages(AnnotationDbi::mapIds(db, keys = genes, keytype = "ENSEMBL", column = column, multiVals = multi))
  }

  symbol   <- from_orgdb("SYMBOL")
  entrez   <- from_orgdb("ENTREZID")
  uniprots <- from_orgdb("UNIPROT", "list")

  # Accession that KEGG knows (only if KEGG was asked)
  kegg_acc <- NULL
  if ("kegg_code" %in% names(best) && !is.na(best$kegg_code)){
    kegg_acc <- tryCatch(.kegg_uniprot(best$kegg_code),
                         error = function (e){
                           warning("The accessions of KEGG could not be obtained, so the first accession of each gene is used: ",
                                   conditionMessage(e), call. = FALSE)
                           NULL
                         })
  }

  pick <- function (a){
    a <- unique(a[!is.na(a)])
    if (length(a) == 0) return(NA_character_)
    if (!is.null(kegg_acc) && any(a %in% kegg_acc)) return(a[a %in% kegg_acc][1])
    a[1]
  }

  uniprot  <- vapply(uniprots, pick, character(1))
  n_several <- sum(vapply(uniprots, function (a) length(unique(a[!is.na(a)])) > 1, logical(1)))

  symbol_of <- unname(symbol[gene])

  # If the OrgDb has no symbol for a gene, the id of the gene is used as its name
  pairs <- data.frame(input_gene       = prot$Protein.IDs,
                      ortholog_gene    = ifelse(is.na(symbol_of), gene, symbol_of),
                      ortholog_uniprot = unname(uniprot[gene]),
                      ortholog_entrez  = as.character(unname(entrez[gene])),
                      via              = ifelse(is.na(gene), NA_character_, "Protein.IDs"),
                      stringsAsFactors = FALSE)
  pairs <- pairs[!is.na(pairs$ortholog_gene), , drop = FALSE]
  rownames(pairs) <- NULL

  info <- list(orgdb                  = res$db,
               candidate_gprofiler    = res$candidate_gprofiler,
               input_gprofiler        = res$input_gprofiler,
               genes_of_candidate     = res$n_genes,
               orthologs              = res$n_orthologs,
               orthologs_with_acc     = res$n_accession,
               pairs_in_bridge        = res$n_pairs,
               genes_several_uniprot  = n_several,
               genes_with_ortholog    = length(genes),
               kegg_accession_checked = !is.null(kegg_acc))

  return(list(pairs = pairs, info = info))
}
