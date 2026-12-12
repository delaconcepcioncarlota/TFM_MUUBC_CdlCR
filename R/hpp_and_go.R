#' HPP information (PE and FE) of a human protein
#'
#' PE (protein existence) and FE (function evidence, 1 to 5) are read from the HPP Portal. The whole table of the portal is
#' downloaded once per session with [get_hpp_table()] (it is kept in memory) and the row of the accession is taken from it.
#' If the table cannot be read (the portal does not answer in `timeout` seconds, or the columns are not found), a single warning
#' is given, PE is searched in UniProt (`proteinExistence`) and FE is `NA`. In that case the table can be downloaded by hand from
#' the web of the portal (export as TXT) and given in `hpp_table`.
#'
#' @param accession UniProt accession (a single one).
#' @param gene gene name of the protein (a single one), only used to find the row if the accession is not in the table.
#' @param hpp_table path to a table (csv, tsv or txt) already downloaded from the HPP Portal, or a data.frame. If it is
#'   `NULL` (default) the table is downloaded from the portal. It can also be set with `options(PROA.hpp_table = ...)`.
#' @param version version of the HPP Portal data used when the portal is downloaded (see [get_hpp_table()]).
#'
#' @return data.frame with one row and the columns `UniProt`, `PE` and `FE`.
#'
#' @export

HPP_portal_info <- function(accession, gene = NULL, hpp_table = getOption("PROA.hpp_table"), version = 3){

  ################
  # CHECKING ARGS
  ################

  if (!is.character(accession) || length(accession) != 1 || is.na(accession) || !nzchar(accession)){
    stop("'accession' must be a single non-empty character")
  }
  accession <- trimws(strsplit(accession, ";", fixed = TRUE)[[1]][1])


  gene <- if (is.null(gene) || length(gene) != 1 || is.na(gene)) NULL else trimws(strsplit(as.character(gene), ";", fixed = TRUE)[[1]][1])

  ###########################
  # TABLE OF THE HPP PORTAL
  ###########################


  tab <- if (!is.null(hpp_table)) .read_hpp_table(hpp_table) else .hpp_whole_table(version)

  pe <- NA_character_
  fe <- NA_character_

  if (!is.null(tab)){
    row <- match(accession, tab$UniProt)

    if (is.na(row) && !is.null(gene)) row <- match(toupper(gene), toupper(tab$Gene))
    if (!is.na(row)){
      pe <- tab$PE[row]
      fe <- tab$FE[row]
    }
  }

  ###############
  # PE (UniProt)
  ###############

  # If the protein is not in the table, PE is searched in UniProt
  if (is.na(pe)){
    # UniProt REST API returns protein_existence and proteinExistence element
    pe <- tryCatch({
      response <- httr::GET(paste0("https://rest.uniprot.org/uniprotkb/", accession),
                            query = list(fields = "accession,protein_existence", format = "json"),
                            httr::accept_json())
      if (httr::http_error(response)){
        stop("UniProt error ", httr::status_code(response))
      }
      parsed <- jsonlite::fromJSON(httr::content(response, as = "text", encoding = "UTF-8"),
                                   simplifyVector = FALSE)
      # Only the number ("1: Evidence at protein level" -> "1") so it is the same as PE Score of the HPP table
      if (is.null(parsed$proteinExistence)) NA_character_
      else sub(":.*$", "", as.character(parsed$proteinExistence))
    }, error = function(e){
      warning("PE of '", accession, "' could not be obtained: ", conditionMessage(e), call. = FALSE)
      NA_character_
    })
  }

  data.frame(UniProt = accession, PE = pe, FE = fe, stringsAsFactors = FALSE)
}


# Tables of the HPP Portal kept in memory during the session (one per version)
.hpp_clock <- new.env(parent = emptyenv())


#' Whole table of the HPP Portal (downloaded only once per session)
#'
#' The table with all the proteins is downloaded with [get_hpp_table()] and kept in memory, so the portal is asked only once
#' (not once per protein). If it cannot be downloaded, `FALSE` is kept and the portal is not asked again in the session.
#' The time limit of each request is `getOption("PROA.hpp_timeout", 120)` seconds.
#'
#' @param version version of the portal data.
#'
#' @return data.frame with `UniProt`, `Gene`, `PE` and `FE` (or `NULL` if it could not be obtained).
#'
#' @keywords internal

.hpp_whole_table <- function(version = 3){

  # Now it is one request per session and a clear warning if it fails
  key <- paste0("whole_v", version)
  if (!is.null(.hpp_clock[[key]])){
    return(if (isFALSE(.hpp_clock[[key]])) NULL else .hpp_clock[[key]])
  }

  message("Downloading the table of the HPP Portal (once per session)")

  tab <- tryCatch({
    file <- get_hpp_table(version = version, destfile = tempfile(fileext = ".txt"),
                          timeout = getOption("PROA.hpp_timeout", 120))
    .read_hpp_table(file)
  }, error = function(e){
    warning("The table of the HPP Portal could not be downloaded: ", conditionMessage(e),
            ". FE is set to NA. Download the table by hand from https://hppportal.net (export as TXT) and give it with ",
            "options(PROA.hpp_table = \"path/to/table.txt\") or in 'hpp_table'", call. = FALSE)
    NULL
  })

  # FALSE is saved when it failed, so it is not tried again in the session
  .hpp_clock[[key]] <- if (is.null(tab)) FALSE else tab

  tab
}


#' Read the table of the HPP Portal
#'
#' @param hpp_table path or data.frame.
#'
#' @return data.frame with the columns `UniProt`, `Gene`, `PE` and `FE` (one row per UniProt accession),
#'   or `NULL` if the columns were not found.
#'
#' @keywords internal

.read_hpp_table <- function(hpp_table){

  tab <- hpp_table
  if (is.character(hpp_table)){
    if (!file.exists(hpp_table)){
      warning("'hpp_table' file not found: ", hpp_table, call. = FALSE)
      return(NULL)
    }
    tab <- utils::read.delim(hpp_table, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE, quote = "")
    # If it was not tab separated
    if (ncol(tab) == 1){
      tab <- utils::read.delim(hpp_table, sep = ",", stringsAsFactors = FALSE, check.names = FALSE, quote = "")
    }
  }

  # Columns of the HPP Portal export: "Uniprot", "GeneName", "PE Score" and "FE Score"
  acc_col  <- grep("uniprot|accession", names(tab), ignore.case = TRUE, value = TRUE)[1]
  gene_col <- grep("^gene.?name$|^gene$|symbol", names(tab), ignore.case = TRUE, value = TRUE)[1]
  fe_col   <- grep("^FE$|^FE[ _.]|function.?evidence|functional.?evidence", names(tab), ignore.case = TRUE, value = TRUE)[1]
  pe_col   <- grep("^PE$|^PE[ _.]|protein.?existence|protein.?evidence", names(tab), ignore.case = TRUE, value = TRUE)[1]

  if (is.na(acc_col) || is.na(fe_col)){
    warning("The columns with the UniProt accession and the FE score were not found in the HPP table. Columns: ",
            paste(names(tab), collapse = ", "), call. = FALSE)
    return(NULL)
  }

  out <- data.frame(UniProt = as.character(tab[[acc_col]]),
                    Gene = if (is.na(gene_col)) NA_character_ else trimws(as.character(tab[[gene_col]])),
                    PE = if (is.na(pe_col)) NA_character_ else as.character(tab[[pe_col]]),
                    FE = as.character(tab[[fe_col]]),
                    stringsAsFactors = FALSE)

  # The HPP table uses "N/A" when a transcript has no UniProt accession
  out$UniProt[toupper(trimws(out$UniProt)) %in% c("N/A", "NA", "")] <- NA_character_
  # HPP table adds "(unreviewed)" to the TrEMBL accessions. It should be removed to match the accessions of the proteins.
  out$UniProt <- sub("\\(.*\\)$", "", trimws(out$UniProt))
  # A row can have several accessions: one row is made for each one
  acc_list <- strsplit(out$UniProt, "[;, ]+")
  out <- out[rep(seq_len(nrow(out)), lengths(acc_list)), , drop = FALSE]
  out$UniProt <- trimws(unlist(acc_list))
  out <- out[!is.na(out$UniProt) & nzchar(out$UniProt) & !duplicated(out$UniProt), , drop = FALSE]
  rownames(out) <- NULL

  out
}


#' OrgDb package of a species
#' FIX ME: see how to use go_species on 20261209
#' @param specie scientific name of the species.
#'
#' @return Name of the OrgDb package.
#'
#' @keywords internal

.orgdb_for <- function(specie){

  orgdbs <- c("Homo sapiens" = "org.Hs.eg.db",
              "Mus musculus" = "org.Mm.eg.db",
              "Rattus norvegicus" = "org.Rn.eg.db",
              "Bos taurus" = "org.Bt.eg.db",
              "Sus scrofa" = "org.Ss.eg.db",
              "Gallus gallus" = "org.Gg.eg.db",
              "Danio rerio" = "org.Dr.eg.db",
              "Drosophila melanogaster" = "org.Dm.eg.db",
              "Caenorhabditis elegans" = "org.Ce.eg.db",
              "Saccharomyces cerevisiae" = "org.Sc.sgd.db",
              "Arabidopsis thaliana" = "org.At.tair.db")

  if (!(specie %in% names(orgdbs))){
    stop("No OrgDb package is defined for '", specie, "'. Give it in the argument 'OrgDb'")
  }

  unname(orgdbs[specie])
}


#' Least general GO term of a gene in each subontology
#'
#' For each subontology (BP, MF and CC) the GO terms annotated to the gene (`GO` of the OrgDb) are taken and the ones that
#' are ancestors of another annotated term are discarded (they are more general), so only the terms without a more specific
#' annotated descendant remain. If there are several, the one with the fewest annotated genes in the species is chosen
#' (e.g. for human ALDOC in MF, "fructose-bisphosphate aldolase activity" is chosen instead of "protein binding").
#'
#' @param entrez ENTREZ id of the gene (a single one).
#' @param specie scientific name of the species.
#' @param OrgDb name of the OrgDb package (`NULL`, it is chosen from `specie`).
#' @param n number of terms returned for each subontology (the `n` least general ones).
#'
#' @return data.frame with `ONTOLOGY` (BP, MF, CC), `ID`, `Description` and `n_genes` (number of genes of the species
#'   annotated to the term, including its descendants: the lower, the more specific). Subontologies without annotation
#'   are not in the table (zero rows if there are none).
#'
#' @export

specific_GO_terms <- function(entrez, specie, OrgDb = NULL, n = 1){

  ################
  # CHECKING ARGS
  ################

  entrez <- trimws(strsplit(as.character(entrez), ";", fixed = TRUE)[[1]][1])
  if (is.na(entrez) || !nzchar(entrez)){
    stop("'entrez' must be a non-empty ENTREZ id")
  }
  if (!is.numeric(n) || length(n) != 1 || n < 1){
    stop("'n' must be a positive number")
  }
  if (is.null(OrgDb)){
    OrgDb <- .orgdb_for(specie)
  }
  for (pkg in c(OrgDb, "GO.db", "AnnotationDbi")){
    if (!requireNamespace(pkg, quietly = TRUE)){
      stop("Package '", pkg, "' is not installed. Install it with BiocManager::install('", pkg, "')")
    }
  }
  orgdb <- getExportedValue(OrgDb, OrgDb)

  empty <- data.frame(ONTOLOGY = character(), ID = character(), Description = character(),
                      n_genes = integer(), stringsAsFactors = FALSE)

  ###################
  # ANNOTATED GO TERMS
  ###################

  annot <- suppressMessages(tryCatch(
    AnnotationDbi::select(orgdb, keys = entrez, keytype = "ENTREZID", columns = c("GO", "ONTOLOGY")),
    error = function(e) NULL))

  if (is.null(annot) || nrow(annot) == 0){
    return(empty)
  }
  annot <- unique(annot[!is.na(annot$GO) & !is.na(annot$ONTOLOGY), c("GO", "ONTOLOGY")])

  if (nrow(annot) == 0){
    return(empty)
  }

  ancestor_map <- .go_ancestors()

  ##############################
  # LEAF TERMS OF EACH SUBONTOLOGY
  ##############################

  chosen <- list()
  for (ont in c("BP", "MF", "CC")){
    ids <- unique(annot$GO[annot$ONTOLOGY == ont])
    if (length(ids) > 0){
      chosen[[ont]] <- .specific_from_ids(ids, ont, orgdb, ancestor_map, n)
    }
  }

  if (length(chosen) == 0){
    return(empty)
  }

  out <- do.call(rbind, chosen)

  ###############
  # DESCRIPTIONS
  ###############

  desc <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = out$ID, keytype = "GOID",
                                                 columns = "TERM"))
  out$Description <- desc$TERM[match(out$ID, desc$GOID)]
  rownames(out) <- NULL

  out[, c("ONTOLOGY", "ID", "Description", "n_genes")]
}


#' Ancestors of the GO terms of each subontology
#'
#' @return Named list (`BP`, `MF`, `CC`), each one a named list GO id -> ancestors. Computed once per session.
#'
#' @keywords internal

.go_ancestors <- function(){
  if (is.null(.hpp_clock[["go_ancestors"]])){
    .hpp_clock[["go_ancestors"]] <- list(BP = as.list(GO.db::GOBPANCESTOR),
                                         MF = as.list(GO.db::GOMFANCESTOR),
                                         CC = as.list(GO.db::GOCCANCESTOR))
  }
  .hpp_clock[["go_ancestors"]]
}


#' Most specific terms among a set of GO ids
#'
#' The terms that are ancestors of another term of `ids` are discarded; among the rest, the ones with the fewest genes
#' annotated in the OrgDb (including descendants) are chosen.
#'
#' @param ids GO ids of one subontology.
#' @param ont subontology ("BP", "MF" or "CC").
#' @param orgdb OrgDb object.
#' @param ancestor_map result of `.go_ancestors()`.
#' @param n number of terms returned.
#'
#' @return data.frame with `ONTOLOGY`, `ID` and `n_genes` (`n` rows at most).
#'
#' @keywords internal

.specific_from_ids <- function(ids, ont, orgdb, ancestor_map, n = 1){

  ids <- unique(ids)

  # Terms that are ancestors of another term are more general: discarded
  general <- unique(unlist(lapply(ids, function(id){
    anc <- ancestor_map[[ont]][[id]]
    anc[!is.na(anc) & anc != "all"]
  })))
  leaves <- setdiff(ids, general)
  if (length(leaves) == 0){
    leaves <- ids
  }

  # Number of genes annotated to each leaf (with their descendants): the fewer, the more specific
  sizes <- suppressMessages(tryCatch(
    AnnotationDbi::select(orgdb, keys = leaves, keytype = "GOALL", columns = "ENTREZID"),
    error = function(e) NULL))
  n_genes <- vapply(leaves, function(id){
    if (is.null(sizes)) NA_integer_ else length(unique(sizes$ENTREZID[sizes$GOALL == id]))
  }, integer(1))

  # Ties (or sizes not available): alphabetical order of the ID, so the result does not change between runs
  top <- utils::head(order(n_genes, leaves, na.last = TRUE), n)

  data.frame(ONTOLOGY = ont, ID = leaves[top], n_genes = unname(n_genes[top]), stringsAsFactors = FALSE)
}