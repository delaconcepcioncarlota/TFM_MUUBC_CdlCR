# protein_functions.R
#
# Independent functions that add information about single proteins to `se_track`:
# protein_GO_terms(), protein_HPP_info() and protein_AlphaFun(). Every protein has one element in
# `metadata(se_track)$results` called `<comparison>_<GeneName>` (the same used by protein_interactors()).

#' Species of the se_track
#'
#' @param se_track the `se_track` object.
#' @param specie scientific name of the species, or `NULL` to take it from the steps (param `species_used`). If an ortholog was
#'   used (step `found_ortholog`), the species of the ortholog is taken (its first two words, the strain is not used).
#'
#' @return Scientific name of the species, or `NULL` if it was not found.
#'
#' @keywords internal

.species_of <- function(se_track, specie = NULL){

  # unname() to avoid the FALSE returned by identical caused by the named list returned by unlist()
  if (!is.null(specie)){
    return(unname(as.character(specie)[1]))
  }
  # With an ortholog, the species of the functional analysis is the one of the ortholog
  orth <- .ortholog_info(se_track)
  if (!is.null(orth)){
    return(orth$species)
  }
  sp <- unlist(lapply(S4Vectors::metadata(se_track)$steps, function(s) s$params$species_used))
  if (length(sp) > 0) unname(as.character(sp[1])) else NULL
}


#' Name used for a protein in the results
#'
#' @param gene gene name (the first one is used).
#' @param protein UniProt id, used if there is no gene name.
#'
#' @return Character, without characters that are not letters, numbers, `.`, `_` or `-`.
#'
#' @keywords internal

.gene_key <- function(gene, protein){

  key <- if (is.null(gene) || length(gene) == 0 || is.na(gene) || !nzchar(trimws(gene))) {
    trimws(strsplit(as.character(protein), ";", fixed = TRUE)[[1]][1])
  } else {
    trimws(strsplit(as.character(gene), ";", fixed = TRUE)[[1]][1])
  }
  gsub("[^[:alnum:]._-]", "_", key)
}


#' Name of the result of a protein
#'
#' @param comparison name of the comparison.
#' @param key result of `.gene_key()`.
#'
#' @return `<comparison>_<key>`.
#'
#' @keywords internal

.result_name <- function(comparison, key){
  paste0(comparison, "_", key)
}


#' Record a step replacing the previous one with the same name
#'
#' @param se_track the `se_track` object.
#' @param step name of the step.
#' @param from name of the previous step.
#' @param params list of parameters.
#'
#' @return The updated `se_track`.
#'
#' @keywords internal

.record_step <- function(se_track, step, from, params){

  se_metadata <- S4Vectors::metadata(se_track)
  if (step %in% names(se_metadata$steps)){
    se_metadata$steps[[step]] <- NULL
    S4Vectors::metadata(se_track) <- se_metadata
  }
  S4Vectors::metadata(se_track) <- add_steps(se = se_track, step = step, from = from, params = params)
  se_track
}


#' Save a result of a protein in se_track
#'
#' @param se_track the `se_track` object.
#' @param name name of the element of `metadata(se_track)$results` (`<comparison>_<GeneName>`).
#' @param field name of the field, or a vector with the path of a nested field (`c("HPP", "HPP_info")`).
#' @param value value to save.
#' @param protein,gene,comparison identification of the protein (saved when the element is created).
#' @param extra named list with other fields that identify the protein (e.g. `input_gene` and `ortholog`, see `.ortholog_extra()`),
#'   or `NULL`. They are saved (replaced if they exist) in the element.
#'
#' @return The updated `se_track`.
#'
#' @keywords internal

.set_protein_result <- function(se_track, name, field, value, protein, gene, comparison, extra = NULL){

  se_metadata <- S4Vectors::metadata(se_track)
  if (is.null(se_metadata$results)){
    se_metadata$results <- list()
  }

  entry <- se_metadata$results[[name]]
  if (is.null(entry)){
    entry <- list(protein = protein, gene = gene, comparison = comparison)
  }
  if (!is.null(extra)){
    for (field_name in names(extra)){
      entry[field_name] <- list(extra[[field_name]])
    }
  }

  if (length(field) == 1){
    entry[field] <- list(value)
  } else {
    sub <- entry[[field[1]]]
    if (is.null(sub)) sub <- list()
    sub[field[2]] <- list(value)
    entry[[field[1]]] <- sub
  }

  se_metadata$results[[name]] <- entry
  S4Vectors::metadata(se_track) <- se_metadata
  se_track
}


#' Results of the proteins saved in se_track
#'
#' @param se_track the `se_track` object.
#' @param comparison comparison to select (`NULL`, all of them).
#'
#' @return Named list with the elements of `metadata(se_track)$results` that belong to a protein (they have `protein` and
#'   `comparison`).
#'
#' @keywords internal

.selected_entries <- function(se_track, comparison = NULL){

  res <- S4Vectors::metadata(se_track)$results
  if (length(res) == 0){
    return(list())
  }

  is_protein <- vapply(res, function(x){
    is.list(x) && !is.data.frame(x) && !isS4(x) && all(c("protein", "comparison") %in% names(x))
  }, logical(1))
  res <- res[is_protein]

  if (!is.null(comparison)){
    res <- res[vapply(res, function(x) identical(as.character(x$comparison), comparison), logical(1))]
  }
  res
}


#' Proteins on which an independent function works
#'
#' The proteins are `peptide_codes` if they are given. Otherwise the proteins already selected by [protein_interactors()]
#' for the comparison are used, and if there are none, the `n_proteins` most relevant ones of
#' `results$relevance_<comparison>` (it is computed if it does not exist).
#'
#' @param se_track the `se_track` object.
#' @param comparison name of the comparison.
#' @param peptide_codes UniProt ids (`Protein.IDs` of the DEPs) or `NULL`.
#' @param n_proteins number of proteins taken from the relevance table.
#'
#' @return A list with `se_track` (it could be updated) and `proteins`: data.frame with `Protein.IDs` (the one of the data, the name
#'   of the protein), `Gene`, `EntrezID` and `Accession` (the UniProt accession). If an ortholog was used they are the ones of the
#'   ortholog (and `Input_gene` is the gene of the data; the species of the ortholog is in `attr(proteins, "ortholog_sp")`). The
#'   proteins without ortholog are removed (they are saved in the step `functional_analysis`, `wout_ortholog_prot`).
#'
#' @keywords internal

.target_proteins <- function(se_track, comparison, peptide_codes = NULL, n_proteins = 5){

  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment")
  }
  DEPs_data <- .get_DEPs(se_track)
  if (!is.character(comparison) || length(comparison) != 1 || !(comparison %in% DEPs_data$Comparison)){
    stop("'comparison' must be a single name present in 'DEPs$Comparison'")
  }
  if (!is.null(peptide_codes) && (!is.character(peptide_codes) || anyNA(peptide_codes))){
    stop("'peptide_codes' must be NULL or a character vector without NA")
  }

  if (!is.null(peptide_codes)){
    proteins <- unique(peptide_codes)
  } else {
    selected <- .selected_entries(se_track, comparison)
    if (length(selected) > 0){
      proteins <- unique(vapply(selected, function(x) as.character(x$protein), character(1)))
    } else {
      relevance_name <- paste0("relevance_", comparison)
      if (is.null(S4Vectors::metadata(se_track)$results[[relevance_name]])){
        se_track <- relevance_significant_proteins(se_track, comparison)
      }
      relevance <- S4Vectors::metadata(se_track)$results[[relevance_name]]
      proteins  <- utils::head(unique(as.character(relevance$Protein.IDs)), n_proteins)
    }
  }

  DEPs_comp <- DEPs_data[DEPs_data$Comparison == comparison, , drop = FALSE]
  rows      <- match(proteins, DEPs_comp$Protein.IDs)

  first <- function(x) trimws(vapply(strsplit(as.character(x), ";", fixed = TRUE),
                                     function(v) if (length(v) == 0) NA_character_ else v[1], character(1)))

  orth <- .ortholog_info(se_track)

  ####################################
  # PROTEINS OF THE DATA (no ortholog)
  ####################################

  if (is.null(orth)){
    out <- data.frame(Protein.IDs = proteins,
                      Gene = first(DEPs_comp$Gene.Names[rows]),
                      EntrezID = if ("EntrezID" %in% names(DEPs_comp)) first(DEPs_comp$EntrezID[rows]) else NA_character_,
                      Accession = first(proteins),
                      stringsAsFactors = FALSE)
    return(list(se_track = se_track, proteins = out))
  }

  ########################
  # PROTEINS WITH ORTHOLOG
  ########################

  # The gene, the EntrezID and the accession are the ones of the ortholog (the species of the functional analysis).
  known <- !is.na(rows)
  if (any(!known)){
    warning("These proteins are not in the comparison '", comparison, "' and are not used: ",
            paste(proteins[!known], collapse = ", "), call. = FALSE)
  }
  proteins <- proteins[known]
  rows     <- rows[known]

  out <- data.frame(Protein.IDs = proteins,
                    Gene = first(DEPs_comp$Ortholog.Gene.Names[rows]),
                    EntrezID = first(DEPs_comp$Ortholog.EntrezID[rows]),
                    Accession = first(DEPs_comp$Ortholog.Protein.IDs[rows]),
                    Input_gene = first(DEPs_comp$Gene.Names[rows]),
                    stringsAsFactors = FALSE)

  # The proteins without any identifier of an ortholog cannot be used: they are kept apart
  has_ortholog <- !(is.na(out$Accession) & is.na(out$Gene) & is.na(out$EntrezID))
  if (any(!has_ortholog)){
    wout     <- .without_ortholog(DEPs_comp[rows[!has_ortholog], , drop = FALSE])
    se_track <- .save_wout_ortholog(se_track, comparison, wout, merge = TRUE)
    warning(sum(!has_ortholog), " protein(s) without ortholog were not used (step 'functional_analysis', element 'wout_ortholog_prot'): ",
            paste(out$Protein.IDs[!has_ortholog], collapse = ", "), call. = FALSE)
    out <- out[has_ortholog, , drop = FALSE]
  }
  rownames(out) <- NULL
  attr(out, "ortholog_sp") <- orth$species_full

  list(se_track = se_track, proteins = out)
}


#' Fields of the result of a protein that identify its ortholog
#'
#' @param proteins output `proteins` of `.target_proteins()`.
#' @param i row of `proteins`.
#'
#' @return `NULL` if no ortholog was used. Otherwise, a list with `input_gene` and `ortholog` (see `.ortholog_extra()`).
#'
#' @keywords internal

.protein_extra <- function(proteins, i){

  if (!("Input_gene" %in% names(proteins))){
    return(NULL)
  }

  list(input_gene = proteins$Input_gene[i],
       ortholog = list(Protein.IDs = proteins$Accession[i],
                       Gene.Names = proteins$Gene[i],
                       EntrezID = proteins$EntrezID[i],
                       species = attr(proteins, "ortholog_sp")))
}


#' Progress bar of a search over proteins
#'
#' @param total number of ticks.
#' @param label text shown at the beginning of the bar.
#' @param verbose if `FALSE` nothing is shown.
#'
#' @return A function with one argument (the protein) that advances the bar.
#'
#' @keywords internal

.protein_bar <- function(total, label, verbose){

  if (!verbose){
    return(function(protein) invisible(NULL))
  }

  pb <- progress::progress_bar$new(
    format = paste0(crayon::cyan(label), " [:bar] ", crayon::bold(":current/:total"), " ",
                    crayon::silver(":protein")),
    total = max(total, 1), width = 70, clear = FALSE)

  function(protein){
    if (!pb$finished) pb$tick(tokens = list(protein = protein))
    invisible(NULL)
  }
}


#' Most specific GO terms of single proteins
#'
#' For each protein the most specific GO term of each subontology (BP, MF and CC) is searched: the one with the fewest annotated
#' genes (see [specific_GO_terms()]). It does not depend on the PPIs, the HPP Portal or AlphaFun, and it works for every
#' species with an OrgDb package.
#'
#' The proteins are `peptide_codes` if they are given; otherwise the ones selected by [protein_interactors()] for the
#' comparison, or, if there are none, the `n_proteins` most relevant ones (see [relevance_significant_proteins()]).
#'
#' @param se_track SummarizedExperiment with the assay "DEPs".
#' @param comparison name of the comparison.
#' @param peptide_codes UniProt ids (`Protein.IDs` of the DEPs) of the proteins, or `NULL`.
#' @param n_proteins number of proteins taken from the relevance table when there are no selected proteins.
#' @param n number of terms for each subontology (the `n` most specific ones).
#' @param OrgDb name of the OrgDb package (`NULL`, it is chosen from the species).
#' @param specie scientific name of the species (`NULL`, it is taken from the steps of `se_track`: `species_used`).
#' @param verbose if `TRUE` a progress bar is shown.
#'
#' @return The updated `se_track`. The table of each protein (columns `ONTOLOGY`, `ID`, `Description` and `n_genes`; one row
#'   per subontology with annotation) is in `metadata(se_track)$results[["<comparison>_<GeneName>"]]$GO`. For each protein the
#'   step `GO_terms_<comparison>_<GeneName>` records the protein, the comparison and the enrichment analyses of the
#'   comparison.
#'
#' @export

protein_GO_terms <- function(se_track, comparison, peptide_codes = NULL, n_proteins = 5, n = 1,
                             OrgDb = NULL, specie = NULL, verbose = TRUE){

  ################
  # CHECKING ARGS
  ################

  target   <- .target_proteins(se_track, comparison, peptide_codes, n_proteins)
  se_track <- target$se_track
  proteins <- target$proteins

  specie <- .species_of(se_track, specie)
  if (is.null(specie)){
    stop("'specie' is needed and it was not found in the steps of 'se_track'")
  }
  if (!is.numeric(n) || length(n) != 1 || n < 1){
    stop("'n' must be a positive number")
  }

  analyses <- .analyses_of(se_track, comparison)

  ####################
  # SEARCHING GO TERMS
  ####################

  tick <- .protein_bar(nrow(proteins), "GO terms", verbose)

  for (i in seq_len(nrow(proteins))){

    prot <- proteins$Protein.IDs[i]
    tick(prot)

    go_term <- tryCatch(specific_GO_terms(proteins$EntrezID[i], specie, OrgDb = OrgDb, n = n),
                        error = function(e){
                          warning("GO terms of '", prot, "' could not be obtained: ", conditionMessage(e), call. = FALSE)
                          NULL
                        })
    if (is.null(go_term)){
      next
    }

    key      <- .gene_key(proteins$Gene[i], prot)
    se_track <- .set_protein_result(se_track, .result_name(comparison, key), field = "GO", value = go_term,
                                    protein = prot, gene = proteins$Gene[i], comparison = comparison,
                                    extra = .protein_extra(proteins, i))

    se_track <- .record_step(se_track,
                             step = paste0("GO_terms_", comparison, "_", key),
                             from = "DEPs",
                             params = list(protein = prot,
                                           gene = proteins$Gene[i],
                                           comparison = comparison,
                                           analyses = analyses,
                                           specie = specie,
                                           n = n,
                                           OrgDb = OrgDb))
  }

  se_track
}


#' Names of the enrichment analyses of a comparison
#'
#' @param se_track the `se_track` object.
#' @param comparison name of the comparison.
#'
#' @return Character vector (empty if there are none).
#'
#' @keywords internal

.analyses_of <- function(se_track, comparison){

  res <- S4Vectors::metadata(se_track)$results
  if (length(res) == 0){
    return(character(0))
  }
  is_enrich <- vapply(res, function(x) methods::is(x, "enrichResult") || methods::is(x, "gseaResult"), logical(1))
  if (!any(is_enrich)){
    return(character(0))
  }
  index <- .parse_results_names(se_track, names(res)[is_enrich])
  index$name[index$comparison == comparison]
}


#' PE and FE of single proteins in the HPP Portal
#'
#' For each protein the PE (protein existence) and FE (function evidence) of the HPP Portal are searched (see
#' [HPP_portal_info()]). It only works for Homo sapiens: for any other species nothing is done. It does not depend on the PPIs,
#' the GO terms or AlphaFun. If an ortholog was used (step `found_ortholog`), the species is the one of the ortholog and the accession
#' that is searched is the one of the ortholog of each protein.
#'
#' The proteins are `peptide_codes` if they are given; otherwise the ones selected by [protein_interactors()] for the
#' comparison, or, if there are none, the `n_proteins` most relevant ones (see [relevance_significant_proteins()]).
#'
#' @param se_track SummarizedExperiment with the assay "DEPs".
#' @param comparison name of the comparison.
#' @param peptide_codes UniProt ids (`Protein.IDs` of the DEPs) of the proteins, or `NULL`.
#' @param n_proteins number of proteins taken from the relevance table when there are no selected proteins.
#' @param specie scientific name of the species (`NULL`, it is taken from the steps of `se_track`: `species_used`).
#' @param hpp_table path to a table already downloaded from the HPP Portal, or a data.frame (see [HPP_portal_info()]).
#' @param version version of the HPP Portal data.
#' @param verbose if `TRUE` a progress bar is shown.
#'
#' @return The updated `se_track`. The data.frame (`UniProt`, `PE`, `FE`) of each protein is in
#'   `metadata(se_track)$results[["<comparison>_<GeneName>"]]$HPP$HPP_info`. For each protein the step
#'   `HPP_info_<comparison>_<GeneName>` records the protein, the comparison and the enrichment analyses of the comparison.
#'
#' @export

protein_HPP_info <- function(se_track, comparison, peptide_codes = NULL, n_proteins = 5, specie = NULL,
                             hpp_table = getOption("PROA.hpp_table"), version = 3, verbose = TRUE){

  ################
  # CHECKING ARGS
  ################

  specie <- .species_of(se_track, specie)
  if (is.null(specie)){
    stop("'specie' is needed and it was not found in the steps of 'se_track'")
  }

  # The HPP Portal only has human proteins
  if (!identical(specie, "Homo sapiens")){
    if (verbose) message("The HPP Portal only has Homo sapiens proteins: it is not searched for '", specie, "'")
    return(se_track)
  }

  target   <- .target_proteins(se_track, comparison, peptide_codes, n_proteins)
  se_track <- target$se_track
  proteins <- target$proteins
  analyses <- .analyses_of(se_track, comparison)

  ###################
  # SEARCHING PE / FE
  ###################

  tick <- .protein_bar(nrow(proteins), "HPP Portal", verbose)

  for (i in seq_len(nrow(proteins))){

    prot      <- proteins$Protein.IDs[i]
    accession <- proteins$Accession[i]
    tick(prot)

    # With an ortholog the accession is the one of the ortholog (it can be NA if the ortholog has only a gene name or an Entrez ID)
    if (is.na(accession)){
      warning("'", prot, "' has no UniProt accession of its ortholog: its HPP information is not searched", call. = FALSE)
      next
    }

    info <- tryCatch(HPP_portal_info(accession, gene = proteins$Gene[i], hpp_table = hpp_table, version = version),
                     error = function(e){
                       warning("HPP information of '", prot, "' could not be obtained: ", conditionMessage(e), call. = FALSE)
                       NULL
                     })
    if (is.null(info)){
      next
    }

    key      <- .gene_key(proteins$Gene[i], prot)
    se_track <- .set_protein_result(se_track, .result_name(comparison, key), field = c("HPP", "HPP_info"), value = info,
                                    protein = prot, gene = proteins$Gene[i], comparison = comparison,
                                    extra = .protein_extra(proteins, i))

    se_track <- .record_step(se_track,
                             step = paste0("HPP_info_", comparison, "_", key),
                             from = "DEPs",
                             params = list(protein = prot,
                                           gene = proteins$Gene[i],
                                           comparison = comparison,
                                           analyses = analyses,
                                           specie = specie,
                                           version = version,
                                           hpp_table = if (is.character(hpp_table)) hpp_table else NULL))
  }

  se_track
}


#' Files of AlphaFun
#'
#' The functional annotations of AlphaFun are in the supplementary tables 1 to 3 of the article (xlsx files hosted in
#' PubMed Central: BP, MF and CC). They are downloaded the first time and kept in a folder, so they are not downloaded again.
#' A downloaded file is only accepted if it is an xlsx (a zip file): PubMed Central can answer with a web page instead of the file.
#'
#' @param dir folder where the files are kept. By default `options(PROA.alphafun_dir)` or the cache folder of the package.
#' @param download if `FALSE` the files are not downloaded, only the ones already in `dir` are returned.
#'
#' @return Named character vector with the path of each file that is available (`BP`, `MF`, `CC`).
#'   If any is missing, there is a warning with the addresses to download them by hand.
#'
#' @export

alphafun_files <- function(dir = getOption("PROA.alphafun_dir", tools::R_user_dir("PROA", "cache")),
                           download = TRUE){

  ################
  # CHECKING ARGS
  ################

  if (!is.character(dir) || length(dir) != 1 || is.na(dir) || !nzchar(dir)){
    stop("'dir' must be a single path")
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  files <- paste0("pr3c00678_si_00", 2:4, ".xlsx")
  urls  <- paste0("https://pmc.ncbi.nlm.nih.gov/articles/instance/11078154/bin/", files)
  paths <- stats::setNames(file.path(dir, files), c("BP", "MF", "CC"))

  # An xlsx is a zip file: it starts with "PK"
  is_xlsx <- function(f){
    file.exists(f) && file.size(f) > 4 && identical(readBin(f, "raw", 2), as.raw(c(0x50, 0x4b)))
  }

  ##############
  # DOWNLOADING
  ##############

  for (i in seq_along(paths)){
    if (is_xlsx(paths[[i]]) || !download){
      next
    }
    tryCatch(
      httr2::request(urls[i]) |> httr2::req_timeout(120) |> httr2::req_perform(path = paths[[i]]),
      error = function(e){
        warning("The file '", files[i], "' could not be downloaded: ", conditionMessage(e), call. = FALSE)
      })
    if (file.exists(paths[[i]]) && !is_xlsx(paths[[i]])){
      unlink(paths[[i]]) # it was a web page, not the file
    }
  }

  available <- vapply(paths, is_xlsx, logical(1))

  if (!all(available)){
    warning("These AlphaFun files are not available: ", paste(files[!available], collapse = ", "),
            ". Download them with a web browser from ", paste(urls[!available], collapse = " , "),
            " and save them in '", dir, "' (or set options(PROA.alphafun_dir = 'folder with the files'))",
            call. = FALSE)
  }

  paths[available]
}


#' Read an AlphaFun table
#'
#' @param path path of the xlsx file.
#'
#' @return data.frame with `Uniprot`, `Gene` and, if the file has term columns (BP and MF), a list-column `terms` with the
#'   GO ids and descriptions of each protein (data.frame with `ID` and `Description`). `Third` is the third column of the file (in
#'   the CC table, the name that AlphaFun gives to the protein, as it has no terms).
#'
#' @keywords internal

.read_alphafun <- function(path){

  raw <- suppressMessages(readxl::read_excel(path, col_names = FALSE, col_types = "text"))
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)

  # The first rows have a title: the header is the row with the UniProt accession
  header_row <- which(apply(raw, 1, function(r) any(grepl("^Uniprot", r, ignore.case = TRUE), na.rm = TRUE)))[1]
  if (is.na(header_row)){
    stop("The header with 'Uniprot AC' was not found in '", basename(path), "'")
  }
  header <- trimws(as.character(unlist(raw[header_row, ])))
  body   <- raw[-seq_len(header_row), , drop = FALSE]

  acc_col  <- grep("^Uniprot", header, ignore.case = TRUE)[1]
  gene_col <- grep("gene", header, ignore.case = TRUE)[1]
  prot_col <- grep("protein", header, ignore.case = TRUE)[1]

  # Term columns are named "1", "2"... in BP and MF
  term_cols <- which(grepl("^[0-9]+$", header))

  out <- data.frame(Uniprot = trimws(as.character(body[[acc_col]])),
                    Gene = if (is.na(gene_col)) NA_character_ else trimws(as.character(body[[gene_col]])),
                    Third = if (ncol(body) >= 3) trimws(as.character(body[[3]])) else NA_character_,
                    Protein = if (is.na(prot_col)) NA_character_ else trimws(as.character(body[[prot_col]])),
                    stringsAsFactors = FALSE)

  if (length(term_cols) > 0){
    out$terms <- lapply(seq_len(nrow(body)), function(r){
      x <- trimws(as.character(unlist(body[r, term_cols])))
      x <- x[!is.na(x) & grepl("^GO:[0-9]{7}", x)]
      data.frame(ID = substr(x, 1, 10), Description = trimws(substring(x, 11)), stringsAsFactors = FALSE)
    })
  }

  out[!is.na(out$Uniprot) & nzchar(out$Uniprot), , drop = FALSE]
}


#' AlphaFun annotation of single proteins
#'
#' AlphaFun (PubMed 38626392 is the article where it is described; its tables are read
#' with [alphafun_files()]) annotates the proteins by structural alignment. The function is only used for proteins with a poor
#' functional annotation, following the function evidence (FE) of the HPP Portal ([protein_HPP_info()]):
#' \itemize{
#'   \item PE other than 1: "not computed" (only PE1 proteins are searched).
#'   \item FE below 2 and some GO term: "not computed".
#'   \item FE below 2 and no GO term: AlphaFun is used.
#'   \item FE 3 or 4: AlphaFun is used.
#'   \item FE 2 or 5: "not computed".
#' }
#' If [protein_HPP_info()] was not run for a protein, it is run here. The GO terms are the ones saved by [protein_GO_terms()],
#' or, if there are none, they are searched here (nothing is saved). It only works for Homo sapiens.
#'
#' The terms of AlphaFun (BP and MF) are reduced to the most specific one (the one with the fewest annotated genes, see
#' [specific_GO_terms()]); all of them are also returned. The CC table has no terms, so `CC` is the name that AlphaFun gives to the protein.
#'
#' @param se_track SummarizedExperiment with the assay "DEPs".
#' @param comparison name of the comparison.
#' @param peptide_codes UniProt ids (`Protein.IDs` of the DEPs) of the proteins, or `NULL`.
#' @param n_proteins number of proteins taken from the relevance table when there are no selected proteins.
#' @param specie scientific name of the species (`NULL`, it is taken from the steps of `se_track`: `species_used`).
#' @param hpp_table,version see [protein_HPP_info()].
#' @param alphafun_dir folder of the AlphaFun files (see [alphafun_files()]).
#' @param OrgDb name of the OrgDb package (`NULL`, it is chosen from the species).
#' @param verbose if `TRUE` a progress bar is shown.
#'
#' @return The updated `se_track`. For each protein, `metadata(se_track)$results[["<comparison>_<GeneName>"]]$HPP$AlphaFun` is a
#'   list with `status` ("AlphaFun" or "not computed"), `reason`, `PE`, `FE`, `BP` and `MF` (data.frame with the most specific
#'   term, or `NULL`), `all_terms` (list with every BP and MF term) and `CC` (the name given by AlphaFun in its CC table, `NA` if the protein is not there). The step
#'   `AlphaFun_<comparison>_<GeneName>` records the protein, the comparison and the enrichment analyses of the comparison.
#'
#' @export

protein_AlphaFun <- function(se_track, comparison, peptide_codes = NULL, n_proteins = 5, specie = NULL,
                             hpp_table = getOption("PROA.hpp_table"), version = 3,
                             alphafun_dir = getOption("PROA.alphafun_dir", tools::R_user_dir("PROA", "cache")),
                             OrgDb = NULL, verbose = TRUE){

  ################
  # CHECKING ARGS
  ################

  specie <- .species_of(se_track, specie)
  if (is.null(specie)){
    stop("'specie' is needed and it was not found in the steps of 'se_track'")
  }
  if (!identical(specie, "Homo sapiens")){
    if (verbose) message("AlphaFun (and the HPP Portal it depends on) only has Homo sapiens proteins: nothing is done for '",
                         specie, "'")
    return(se_track)
  }
  for (pkg in c("readxl", "GO.db", "AnnotationDbi")){
    if (!requireNamespace(pkg, quietly = TRUE)){
      warning("Package '", pkg, "' is not installed: AlphaFun is not run. Install it with ",
              if (pkg == "readxl") "install.packages('readxl')" else paste0("BiocManager::install('", pkg, "')"), call. = FALSE)
      return(se_track)
    }
  }

  target   <- .target_proteins(se_track, comparison, peptide_codes, n_proteins)
  se_track <- target$se_track
  proteins <- target$proteins
  analyses <- .analyses_of(se_track, comparison)

  ##########################
  # HPP INFO (FE) OF PROTEINS
  ##########################

  # The only dependence: the FE of the HPP Portal. It is computed for the proteins that do not have it
  has_hpp <- vapply(seq_len(nrow(proteins)), function(i){
    e <- S4Vectors::metadata(se_track)$results[[.result_name(comparison, .gene_key(proteins$Gene[i], proteins$Protein.IDs[i]))]]
    !is.null(e$HPP$HPP_info)
  }, logical(1))
  if (any(!has_hpp)){
    se_track <- protein_HPP_info(se_track, comparison, peptide_codes = proteins$Protein.IDs[!has_hpp], specie = specie,
                                 hpp_table = hpp_table, version = version, verbose = verbose)
  }

  ###################
  # ALPHAFUN TABLES
  ###################

  files <- suppressWarnings(alphafun_files(alphafun_dir))
  if (length(files) < 3){
    alphafun_files(alphafun_dir, download = FALSE) # warning with the addresses
  }
  tables <- lapply(files, .read_alphafun)

  if (is.null(OrgDb)){
    OrgDb <- .orgdb_for(specie)
  }
  orgdb        <- getExportedValue(OrgDb, OrgDb)
  ancestor_map <- .go_ancestors()

  ################################
  # DECIDING AND SEARCHING ALPHAFUN
  ################################

  tick <- .protein_bar(nrow(proteins), "AlphaFun", verbose)

  for (i in seq_len(nrow(proteins))){

    prot      <- proteins$Protein.IDs[i]
    accession <- proteins$Accession[i]
    key       <- .gene_key(proteins$Gene[i], prot)
    name      <- .result_name(comparison, key)
    tick(prot)

    entry <- S4Vectors::metadata(se_track)$results[[name]]
    info  <- entry$HPP$HPP_info

    fe <- if (is.data.frame(info) && nrow(info) > 0) suppressWarnings(as.numeric(info$FE[1])) else NA_real_
    if (is.na(fe)){
      warning("FE of '", prot, "' is not available: AlphaFun is not computed for it", call. = FALSE)
      next
    }

    # GO terms: the saved ones, or searched without saving them
    go <- entry$GO
    if (is.null(go)){
      go <- tryCatch(specific_GO_terms(proteins$EntrezID[i], specie, OrgDb = OrgDb, n = 1), error = function(e) NULL)
    }
    has_go <- is.data.frame(go) && nrow(go) > 0

    pe <- if (is.data.frame(info) && nrow(info) > 0) suppressWarnings(as.numeric(info$PE[1])) else NA_real_
    
    # Only PE1 proteins are searched
    use_alphafun <- identical(pe, 1) && ((fe < 2 && !has_go) || fe %in% c(3, 4))
    reason <- if (!identical(pe, 1)){
      paste0("PE ", pe, " (only PE1 proteins are searched)")
    } else if (use_alphafun){
      if (fe < 2) "FE below 2 and no GO term" else paste0("FE ", fe)
    } else if (fe < 2){
      "FE below 2 but it has GO terms"
    } else {
      paste0("FE ", fe)
    }
    
    result <- list(status = if (use_alphafun) "AlphaFun" else "not computed",
                   reason = reason, PE = pe, FE = fe, BP = NULL, MF = NULL, all_terms = NULL, CC = NA)

    if (use_alphafun){
      all_terms <- list()
      for (ont in c("BP", "MF")){
        if (!(ont %in% names(tables))){
          next
        }
        row <- tables[[ont]][tables[[ont]]$Uniprot == accession, , drop = FALSE]
        if (nrow(row) == 0){
          next
        }
        terms <- row$terms[[1]]
        all_terms[[ont]] <- terms
        if (nrow(terms) > 0){
          top <- .specific_from_ids(terms$ID, ont, orgdb, ancestor_map, n = 1)
          top$Description <- terms$Description[match(top$ID, terms$ID)]
          result[ont] <- list(top)
        }
      }
      result["all_terms"] <- list(all_terms)
      # CC: the table has no terms, only the name that AlphaFun gives to the protein (third column)
      cc_row <- if ("CC" %in% names(tables)) tables[["CC"]][tables[["CC"]]$Uniprot == accession, , drop = FALSE] else NULL
      result$CC <- if (!is.null(cc_row) && nrow(cc_row) > 0) cc_row$Third[1] else NA_character_
    }

    se_track <- .set_protein_result(se_track, name, field = c("HPP", "AlphaFun"), value = result,
                                    protein = prot, gene = proteins$Gene[i], comparison = comparison,
                                    extra = .protein_extra(proteins, i))

    se_track <- .record_step(se_track,
                             step = paste0("AlphaFun_", comparison, "_", key),
                             from = paste0("HPP_info_", comparison, "_", key),
                             params = list(protein = prot,
                                           gene = proteins$Gene[i],
                                           comparison = comparison,
                                           analyses = analyses,
                                           specie = specie,
                                           FE = fe,
                                           status = result$status,
                                           files = unname(files),
                                           OrgDb = OrgDb))
  }

  se_track
}
