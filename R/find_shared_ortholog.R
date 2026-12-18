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

  warning("The species ", specie, " does not have annotation in ", paste(sources, collapse = ", "), " at the same time. ",
          "An ortholog that has it in all of them will be searched (ortholog_search = \"sameSpecies\")", call. = FALSE)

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
#' asked, and the species that keeps the highest mean fraction of the proteins is chosen. If a protein has several orthologs, the first is kept.
#'
#' @param data table with the proteins, in the columns `Protein.IDs`, `Gene.Names` and `EntrezID` (the ones of `id_cols`, at least).
#' @param species scientific name of the species of the data. It has to be known by `orthogene` (g:Profiler).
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

  lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', species_gp, '"'),
                                               fields = c("accession", "organism_id", "lineage_ids"), n = 1),
                      error = function (e) NULL)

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

  closest <- .closest_available(rings, candidates)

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

  input_names <- .input_species_names(species_input, species_gp, gp)

  fractions <- matrix(0, nrow = nrow(cands), ncol = length(cols), dimnames = list(cands$name, cols))
  converted <- list()
  errors    <- character(0)

  for (i in seq_len(nrow(cands))){

    cand <- cands$name[i]
    converted[[cand]] <- list()

    for (col in cols){

      ids <- ids_by_col[[col]]
      if (length(ids) == 0) next

      res <- .convert_ids(ids, input_names, cands$gprofiler[i])

      if (is.null(res$df)){
        errors <- c(errors, paste0(cand, " (", col, "): ", res$error))
        next
      }

      converted[[cand]][[col]] <- res$df

      # Fraction of the proteins that have at least one identifier with ortholog
      fractions[cand, col] <- mean(vapply(pieces[[col]], function (p) any(p %in% res$df$input_gene), logical(1)))
    }

    message("Orthologs in ", cand, ": ", paste0(cols, " ", round(100 * fractions[cand, ], 1), "%", collapse = ", "),
            " (mean of ", paste(score_cols, collapse = ", "), ": ", round(100 * mean(fractions[cand, score_cols]), 1), "%)")
  }

  mean_conserved <- rowMeans(fractions[, score_cols, drop = FALSE])

  conserved <- data.frame(candidate = cands$name, fractions, mean = unname(mean_conserved),
                          row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  conserved <- conserved[order(-conserved$mean), , drop = FALSE]
  rownames(conserved) <- NULL

  if (max(mean_conserved) == 0){
    stop("No orthologs were obtained for any candidate (", paste(cands$name, collapse = ", "), "). ",
         if (length(errors) > 0) paste0("Reason: ", paste(unique(errors), collapse = " | "), ". "),
         "Change the strategy to search the ortholog (ortholog_search)", call. = FALSE)
  }

  if (length(errors) > 0){
    warning("Some conversions gave no orthologs: ", paste(unique(errors), collapse = " | "), call. = FALSE)
  }

  # The highest mean; with a tie, the first one (the order of the table is the same every time)
  best      <- cands[which.max(mean_conserved), , drop = FALSE]
  best_conv <- converted[[best$name]]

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
  taxid   <- suppressWarnings(as.numeric(.get_taxid(best$name)))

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
#' @return `NULL` if there is none. Otherwise, a list with `candidates` (the rows of the ones in the lowest level that has any) and `level`
#'   (data.frame of one row with its `taxid` and `rank`).
#' @keywords internal
#' @noRd
.closest_available <- function(rings, candidates){

  stopifnot(is.data.frame(rings), all(c("taxid", "rank") %in% names(rings)), is.data.frame(candidates))

  if (nrow(candidates) == 0){
    return(NULL)
  }

  cand_rings <- lapply(candidates$name, .get_candidate_rings)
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


#' Levels of the lineage of a candidate (internal)
#'
#' @param name scientific name of the candidate.
#' @return The result of `.get_rings()`, or `NULL` if UniProt gave no lineage.
#' @keywords internal
#' @noRd
.get_candidate_rings <- function(name){

  lineage <- tryCatch(UniProt.ws::queryUniProt(query = paste0('organism_name:"', name, '"'),
                                               fields = c("accession", "organism_id", "lineage_ids"), n = 1),
                      error = function (e) NULL)

  if (is.null(lineage) || NROW(lineage) == 0){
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
#' @return A list with `df` (data.frame with `input_gene` and `ortholog_gene`, one row per identifier; `NULL` if there are no orthologs) and `error`
#'   (why there are none).
#' @keywords internal
#' @noRd
.convert_ids <- function(ids, input_names, output_species){

  err <- character(0)

  for (nm in input_names){

    df <- tryCatch(suppressMessages(orthogene::convert_orthologs(gene_df = ids,
                                                                 gene_output = "columns",
                                                                 input_species = nm,
                                                                 output_species = output_species,
                                                                 non121_strategy = "drop_both_species",
                                                                 method = "gprofiler",
                                                                 verbose = FALSE)),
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
