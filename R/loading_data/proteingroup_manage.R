# proteingroup_manage.R

# Rules to manage the identification of the proteins and of the genes.
#
# They are used in the step processing_DEPs (through .manage_identification()), so the loading functions
# keep all the rows (also in raw_data) and the rest of the package (GSEA, ORA...) receives data where
# every row has an identification which is not ambiguous and does not have to manage it again.


# For now they are applied in processing_DEPs (the loaders do not discard anything) with .manage_identification(), which
# keeps a protein group only when all its accessions match exactly the same gene (and then keeps its first accession) and
# removes the rest of the protein groups. I have not run it: try the functions with small cases (the ones of your rules) before
# using it with real data.

#' A row is kept only if its identification is not ambiguous. The rules are:
#' \itemize{
#'   \item Without any gene name: discarded.
#'   \item One accession and one gene: kept.
#'   \item One accession and several genes (`multi_gene`): `"drop"` discards it and `"first"` keeps the
#'     first gene.
#'   \item Protein group (several accessions): kept only if all its accessions match exactly the same gene
#'     (the identification could be any of the isoforms), and then only its first accession is kept.
#'     If they match several genes, it is discarded.
#'   \item A group with an accession without gene name is discarded too: it cannot be known that all its
#'     accessions belong to the same gene.
#' }
#' A row has to pass the rule of the genes and the rule of the proteins.
#'
#' @param prot_sets List with one element per row, the unique accessions of the row.
#' @param gene_sets List with one element per row, the unique gene names of all its accessions.
#' @param n_unmapped Number of accessions of each row without any gene name (`NULL` = none).
#' @param multi_gene `"drop"` or `"first"`.
#'
#' @return A list with `keep` (logical, one per row), `reason` (why a row is not kept, `"kept"` if it is),
#'   `protein_ids` (the first accession of each row), `gene_names` (the genes of each row written with `;`,
#'   `NA` if there is no gene) and `one_gene_rows` (protein groups kept because all their accessions match
#'   one gene).
#' @keywords internal
#' @noRd
.resolve_identification <- function(prot_sets, gene_sets, n_unmapped = NULL,
                                    multi_gene = c("drop", "first")) {
  
  ###############
  # CHECKING ARGS
  ###############
  
  # The options have to be one of the allowed ones; the lists have the same length (one element per row)
  multi_gene <- match.arg(multi_gene)
  stopifnot(is.list(prot_sets), is.list(gene_sets), length(prot_sets) == length(gene_sets))
  
  # If it is not known how many accessions have no gene, it is assumed that none
  n <- length(prot_sets)
  if (is.null(n_unmapped)) n_unmapped <- rep(0L, n)
  stopifnot(length(n_unmapped) == n)
  
  # Number of accessions and of genes of each row
  n_prot <- lengths(prot_sets)
  n_gene <- lengths(gene_sets)
  
  ############
  # THE ROWS
  ############
  
  # Every row starts as "kept", the first rule that fails writes the reason
  reason <- rep("kept", n)
  reason[n_prot == 0]                    <- "no protein accession"
  reason[reason == "kept" & n_gene == 0] <- "no gene name"
  
  # Rows that are still candidates, and the ones with several genes or several accessions
  cand       <- reason == "kept"
  gene_multi <- cand & n_gene > 1
  prot_multi <- cand & n_prot > 1
  
  # Rule of the genes, rows with several different gene names
  fail_gene <- rep(FALSE, n)
  if (multi_gene == "drop") {
    fail_gene <- gene_multi
  }
  
  # Rule of the proteins: a protein group is kept only if all its accessions match exactly the same gene (and none of
  # them is without gene name)
  fail_prot <- prot_multi & (n_gene > 1 | n_unmapped > 0)
  
  # The reasons, from the most specific to the most general
  reason[fail_prot & n_gene > 1] <- "protein group with several genes"
  reason[fail_prot & n_gene <= 1 & n_unmapped > 0] <- "protein group with an accession without gene name"
  reason[reason == "kept" & fail_gene] <- "several genes (multi_gene = drop)"
  
  # A row is kept only if no rule discarded it
  keep <- reason == "kept"
  
  ###############
  # IDENTIFIERS
  ###############
  
  # First accession of each row (a protein group that is kept has only one gene, so its first accession is kept)
  protein_ids <- vapply(prot_sets, function(p) if (length(p)) p[1] else NA_character_, character(1))
  
  # Genes of each row written with ";" (only the first one with "first"), NA if there is no gene
  gene_names <- vapply(gene_sets, function(g) {
    if (multi_gene == "first") g <- g[seq_len(min(1L, length(g)))]
    paste(g, collapse = ";")
  }, character(1))
  gene_names[n_gene == 0] <- NA_character_
  
  # one_gene_rows record rows that could belong to any of their isoforms.
  list(keep          = keep,
       reason        = reason,
       protein_ids   = protein_ids,
       gene_names    = gene_names,
       one_gene_rows = keep & n_prot > 1)
}

#' Unique pieces of each cell (internal)
#'
#' Splits each text by `sep` and keeps, for each one, the unique non-empty pieces without spaces.
#' The order does not matter and a piece repeated in a cell counts once.
#'
#' @param x Character vector (one cell per row).
#' @param sep Separator.
#' @return A list with one character vector per row (it can be empty).
#' @keywords internal
#' @noRd
.pieces <- function(x, sep) {
  # For each cell: split, remove NA, remove spaces, remove empty pieces and repeated ones
  # Para cada celda: separar, quitar NA, quitar espacios, quitar trozos vacios y repetidos
  lapply(strsplit(as.character(x), sep, fixed = TRUE),
         function(p) { p <- trimws(p[!is.na(p)]); unique(p[nzchar(p)]) })
}

#' Remove the protein groups and manage the rows with several genes (internal)
#'
#' Step of processing_DEPs(). A protein group is kept only if all its accessions match exactly the same gene, and then 
#' only its first accession is kept; if not, it is removed. The rows without any gene name are removed too. The rows with 
#' one accession and several genes follow `multi_gene`: with `"drop"` (default) they are removed, and with `"first"` they are not lost: the table keeps only the 
#' first gene (and the first Entrez ID), and all the genes of those proteins are saved in the se_track as the result `1prot2multigene`. 
#' The rows removed are also removed from the SE object (the assay and the data have to keep the same rows), but the
#' loading function keeps them in its output and in `raw_data`, and the assays of the SE keep the original accessions and gene names.
#'
#' @param x data.frame with the data, as the loaders give it.
#' @param multi_gene `"drop"` (default) or `"first"`.
#' @param protein_col,gene_col,entrez_col Columns of `x` with the protein accessions, the gene names and the Entrez IDs
#'   (the three of them are needed: the loading functions make them).
#' @param names_sep Separator between identifiers inside one row.
#'
#' @return The same table with the rows removed and the SE object in its attribute `se_track`.
#'   The report is in `metadata(se_track)$identification`, it includes the protein groups that were kept with their first
#'   accession, `one_gene_groups`, and the proteins with one accession and several genes, if there are any, in 
#'   `metadata(se_track)$results[["1prot2multigene"]]` (one row per protein: `Protein.IDs`, `n_genes`,
#'   `all_genes`, `kept_gene`, `all_entrez` and `kept_entrez`).
#' @keywords internal
#' @noRd
.manage_identification <- function(x, 
                                   multi_gene = c("drop", "first"),
                                   protein_col = "Protein.IDs", gene_col = "Gene.Names", entrez_col = "EntrezID",
                                   names_sep = ";") {
  
  ###############
  # CHECKING ARGS
  ###############
  
  multi_gene <- match.arg(multi_gene)
  
  if (!is.data.frame(x)) {
    stop("`x` must be a data.frame (with the SummarizedExperiment in its attribute se_track)", call. = FALSE)
  }
  
  # The SE object is read
  se_track <- .get_se(x, "x")
  
  # The three columns needed have to exist (the loading functions make all of them)
  stopifnot("protein_col, gene_col and entrez_col have to be the name of a column" = 
              is.character(c(protein_col, gene_col, entrez_col)) && length(c(protein_col, gene_col, entrez_col)) == 3)
  missing_cols <- setdiff(c(protein_col, gene_col, entrez_col), names(x))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in x: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  
  # The rows of the data and of the SE object have to be the same to remove them from both
  if (nrow(se_track) != nrow(x)) {
    stop("`x` and its attribute `se_track` have not the same number of rows", call. = FALSE)
  }
  
  ################
  # THE ROWS KEPT
  ################
  
  # The accessions and the genes of each row, split by ";"
  prot_sets <- .pieces(x[[protein_col]], names_sep)
  gene_sets <- .pieces(x[[gene_col]], names_sep)
  
  # A protein group is kept only if all its accessions match exactly the same gene (with its first accession)
  ident <- .resolve_identification(prot_sets, gene_sets, n_unmapped = NULL, multi_gene = multi_gene)
  keep  <- ident$keep
  
  # If nothing is kept there is nothing to analyse
  if (!any(keep)) {
    stop("No row is kept: all the rows are protein groups, have no gene name or have several genes", call. = FALSE)
  }
  
  ##############################################
  # PROTEINS WITH ONE ACCESSION AND SEVERAL GENES
  ##############################################
  
  # A protein with several genes is not lost. The protein sequence can be coded by several genes. The table keeps only the first one 
  # (multi_gene = "first"), but all of them are saved in the se_track, in the result 1prot2multigene.
  # The "first" is the first one that the loading function wrote, not a biological criterion; and the first Entrez ID is 
  # not necessarily the one of the first gene (the loading function does not keep which gene each Entrez ID belongs to).
  
  # The rows kept with one accession and several genes
  multi_rows <- keep & lengths(prot_sets) == 1 & lengths(gene_sets) > 1
  
  # The first element of each text with ";" 
  first_of <- function(v) {
    vapply(.pieces(v, names_sep), function(p) if (length(p)) p[1] 
                                              else NA_character_, character(1) # NA if there is none
                                              )
  }
  
  # The table of these proteins, once per protein (the rows are repeated in every comparison)
  multi_table <- NULL
  if (any(multi_rows)) {
    multi_table <- data.frame(Protein.IDs = as.character(x[[protein_col]])[multi_rows],
                              n_genes     = lengths(gene_sets)[multi_rows],
                              all_genes   = vapply(gene_sets[multi_rows], paste, character(1), collapse = ";"),
                              kept_gene   = ident$gene_names[multi_rows],
                              all_entrez  = as.character(x[[entrez_col]])[multi_rows],
                              kept_entrez = first_of(x[[entrez_col]][multi_rows]),
                              stringsAsFactors = FALSE)
    multi_table <- unique(multi_table)
    rownames(multi_table) <- NULL
  }
  
  # The table keeps only the first Entrez ID too
  if (any(multi_rows)) {
    x[[entrez_col]] <- as.character(x[[entrez_col]])
    x[[entrez_col]][multi_rows] <- first_of(x[[entrez_col]][multi_rows])
  }
  
  ########
  # REPORT
  ########
  
  # The groups, once 
  groups_table <- unique(data.frame(Protein.IDs = as.character(x[[protein_col]]),
                                    Gene.Names  = as.character(x[[gene_col]]),
                                    reason      = ident$reason,
                                    stringsAsFactors = FALSE))
  
  # What was decided and what was removed, to be saved in the SE object
  identification <- list(
    params = list(multi_gene = multi_gene),
    n_rows = length(keep),
    n_rows_discarded = sum(!keep),
    n_rows_multi_gene = sum(multi_rows),
    n_proteins_multi_gene = if (is.null(multi_table)) 0L 
                            else nrow(multi_table),
    rows_by_reason = table(ident$reason),
    discarded_groups = groups_table[groups_table$reason != "kept", , drop = FALSE],
    # The protein groups that were kept because all their accessions match the same gene, with the accession that was kept
    one_gene_groups = unique(data.frame(Protein.IDs     = as.character(x[[protein_col]])[ident$one_gene_rows],
                                        kept_accession  = ident$protein_ids[ident$one_gene_rows],
                                        Gene.Names      = ident$gene_names[ident$one_gene_rows],
                                        stringsAsFactors = FALSE))
  )
  
  # Warning with how many rows were removed and why
  if (any(!keep)) {
    tab <- table(ident$reason[!keep])
    warning(sum(!keep), " row(s) (", round(100 * mean(!keep), 2), "% of the rows) removed: ",
            paste0(names(tab), " (", tab, ")", collapse = ", "),
            ". They are in metadata(se_track)$identification$discarded_groups", call. = FALSE)
  }
  
  # Message with the proteins that have one accession and several genes (kept)
  if (!is.null(multi_table)) {
    message(nrow(multi_table), " protein(s) (", sum(multi_rows), " rows) with one accession and several genes: ",
            "only the first gene is kept in the table; ",
            "all of them are saved in metadata(se_track)$results[[\"1prot2multigene\"]]")
  }
  
  # Message with the protein groups that match exactly one gene (kept with their first accession)
  if (any(ident$one_gene_rows)) {
    message(nrow(identification$one_gene_groups), " protein group(s) (", sum(ident$one_gene_rows), " rows) match exactly one gene: ",
            "only their first accession is kept; they are in metadata(se_track)$identification$one_gene_groups")
  }
  
  ##################
  # REMOVING THE ROWS
  ##################

  x <- x[keep, , drop = FALSE]
  x[[protein_col]] <- ident$protein_ids[keep]  # Only changes the protein groups that are kept, their first accession

  x[[gene_col]] <- ident$gene_names[keep]      # Only changes with multi_gene = "first" 

  rownames(x) <- NULL
  se_track <- se_track[keep, ]
  
  # The report is saved in the metadata of the SE object
  md <- S4Vectors::metadata(se_track)
  md$identification <- identification
  S4Vectors::metadata(se_track) <- md
  
  # The proteins with several genes are saved as a result of the se_track, so they can be read later:
  #   metadata(se_track)$results[["1prot2multigene"]]
  # If it was already saved, it is not saved again
  if (!is.null(multi_table) && !("1prot2multigene" %in% names(S4Vectors::metadata(se_track)$results))) {
    assay_from <- if ("DEPs" %in% SummarizedExperiment::assayNames(se_track)) "DEPs" 
                  else SummarizedExperiment::assayNames(se_track)[1]
    se_track   <- add_results(se = se_track, new_result = multi_table, transformation = "1prot2multigene", from = assay_from,
                              params = list(multi_gene = multi_gene, n_proteins = nrow(multi_table), n_rows = sum(multi_rows)),
                              record_step = TRUE)
  }
  
  # The table, with the SE object (already without the rows) in its attribute
  return(.set_se(x, se_track))
}
