# proteingroup_manage.R

# Rules to manage the identification of the proteins and of the genes.
#
# They are used in the step processing_DEPs (through .manage_identification() function), so the loading functions
# keep all the rows (also in raw_data) and the rest of the package (GSEA, ORA...) receives data where
# every row has an identification which is not ambiguous and does not have to manage it again.

# For now they are applied in processing_DEPs (the loaders do not discard anything) with .manage_identification(), which
# keeps a protein group only when all its accessions match exactly the same gene (and then keeps its first accession) and
# removes the rest of the protein groups. I have not run it: try the functions with small cases (the ones of your rules) before
# using it with real data.

#' A row is kept only if its identification is not ambiguous. The rules are:
#'
#'   * One accession without any gene name or Entrez ID: kept, with `NA` as gene name (less information is lost).
#'   * Protein group without any gene name: discarded.
#'   * One accession and one gene: kept.
#'   * One accession and several genes, but only one Entrez ID: kept, with the shortest gene name (the generic one; the
#'     others are taken as isoforms), with that Entrez ID. If there are several shortest, the first of them. `multi_gene` is not used.
#'   * One accession and several genes and several Entrez IDs (`multi_gene`): `"drop"` discards it and `"first"` keeps the
#'     first gene.
#'   * Protein group (several accessions): kept only if all its accessions match exactly the same gene
#'     (the identification could be any of the isoforms), and then only its first accession is kept.
#'     If they match several genes, it is discarded.
#'   * Protein group with an accession without gene name: kept if the gene name of the row (the one given) is the gene found for another
#'     accession (compared by position, e.g. `NA;GATD3` for `A0A0B4J2D5;P0DPI2` and the given gene `GATD3`). Then the accession that
#'     matches is kept, with the Entrez ID of that same position (`NA;8209` gives `8209`). If the genes found do not match the given one, or
#'     another accession has a different gene, it is discarded: it cannot be known that all its accessions belong to the same gene.
#'
#' A row has to pass the rule of the genes and the rule of the proteins.
#'
#' @param prot_sets List with one element per row, the unique accessions of the row.
#' @param gene_sets List with one element per row, the unique gene names of all its accessions.
#' @param entrez_sets List with one element per row, the unique Entrez IDs of the row (`NULL` = not used). A row with several
#'   Entrez IDs is handled as a row with several genes (same rule, `multi_gene`), as a gene with several Entrez IDs is ambiguous too.
#' @param n_unmapped Number of accessions of each row without any gene name (`NULL` = none).
#' @param gene_by_acc,entrez_by_acc Genes and Entrez IDs found for each accession of a row, by position: a list with one element per
#'   row, and in it one character vector per accession (empty if there is none). An element `NULL` means that the row has no
#'   information by position. `NULL` (default) = not used.
#' @param multi_gene `"drop"` or `"first"`.
#' @param use_protein `TRUE` (default) applies the rules of the accessions (protein groups). `FALSE` is for data whose input annotation 
#'   is not UniProt (`annotation = "EntrezID"` or `"Symbol"`): the accessions were obtained from the genes, so they are not protein groups 
#'   of the file, they can be missing or several for one gene, and only the rules of the genes are applied. The accessions are 
#'   not changed (they are written with `;`, `NA` if there is none).
#'
#' @return A list with `keep` (logical, one per row), `reason` (why a row is not kept, `"kept"` if it is),
#'   `protein_ids` (the first accession of each row), `gene_names` (the genes of each row written with `;`,
#'   `NA` if there is no gene, which is kept for a single accession), `one_gene_rows` (protein groups kept because all their accessions match
#'   one gene), `by_position` (protein groups kept because the accession that matches the given gene was chosen by position),
#'   `entrez_ids` and `entrez_from_pos` (the Entrez ID of the accession chosen by position, and the rows where it has to replace the one of the table).
#' @keywords internal
#' @noRd
.resolve_identification <- function(prot_sets, gene_sets, n_unmapped = NULL, entrez_sets = NULL,
                                    multi_gene = c("drop", "first"), use_protein = TRUE,
                                    gene_by_acc = NULL, entrez_by_acc = NULL) {
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.logical(use_protein), length(use_protein) == 1, !is.na(use_protein))
  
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
  
  # Several Entrez IDs count as several genes for the multi_gene and protein group rules (not for "no gene name")
  n_gene_names <- n_gene
  n_entrez     <- rep(NA_integer_, n)
  if (!is.null(entrez_sets)) {
    stopifnot(length(entrez_sets) == n)
    n_entrez <- lengths(entrez_sets)
    n_gene   <- pmax(n_gene, n_entrez)
  }
  stopifnot(is.null(gene_by_acc) || length(gene_by_acc) == n, is.null(entrez_by_acc) || length(entrez_by_acc) == n)
  
  ############
  # THE ROWS
  ############
  
  # Every row starts as "kept", the first rule that fails writes the reason
  reason <- rep("kept", n)
  if (use_protein) reason[n_prot == 0]   <- "no protein accession"
  
  # A row without gene name is discarded, except a single accession (no ";"), which is kept with NA as gene name.
  # The protein groups cannot be checked without genes, and with a gene as input (use_protein = FALSE) the gene is the identifier
  single_acc <- use_protein & n_prot == 1
  reason[reason == "kept" & n_gene_names == 0 & !single_acc] <- "no gene name"
  
  # Rows that are still candidates (a single accession without gene name is one of them), and the ones with several genes
  # or several accessions
  cand       <- reason == "kept"
  prot_multi <- cand & n_prot > 1
  
  # One accession with several gene names but only one Entrez ID: the gene is the shortest name (the generic one), so it is not ambiguous
  shortest_rows <- cand & use_protein & n_prot == 1 & n_gene_names > 1 & !is.na(n_entrez) & n_entrez == 1
  gene_multi    <- cand & n_gene > 1 & !shortest_rows
  
  # Protein group with an accession without gene name: it is kept if the given gene is the one found for another accession (by position)
  # and no other accession has a different gene. The first accession that matches is the one kept
  by_pos   <- rep(FALSE, n)
  pos_kept <- rep(NA_integer_, n)
  if (use_protein && !is.null(gene_by_acc)) {
    for (i in which(prot_multi & n_gene <= 1 & n_unmapped > 0)) {
      gb <- gene_by_acc[[i]]
      if (is.null(gb) || length(gb) != n_prot[i]) next
      has_given <- vapply(gb, function(z) any(z %in% gene_sets[[i]]), logical(1))
      other     <- vapply(gb, function(z) length(z) > 0 && !any(z %in% gene_sets[[i]]), logical(1))
      if (any(has_given) && !any(other)) {
        by_pos[i]   <- TRUE
        pos_kept[i] <- which(has_given)[1]
      }
    }
  }
  
  # Rule of the genes, rows with several different gene names
  fail_gene <- rep(FALSE, n)
  if (multi_gene == "drop") {
    fail_gene <- gene_multi
  }
  
  # Rule of the proteins: a protein group is kept only if all its accessions match exactly the same gene (and none of
  # them is without gene name)
  fail_prot <- use_protein & prot_multi & !by_pos & (n_gene > 1 | n_unmapped > 0)
  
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
  # (if use_protein = FALSE the accessions are not changed)
  # (a protein group chosen by position keeps the accession that matches the given gene)
  protein_ids <- vapply(seq_len(n), function(i) {
    p <- prot_sets[[i]]
    if (!length(p)) NA_character_ 
    else if (!use_protein) paste(p, collapse = ";")
    else if (by_pos[i]) p[pos_kept[i]]
    else p[1] 
  }, character(1))
  
  # Genes of each row written with ";" (only the first one with "first", the shortest one if the row has only one Entrez ID),
  # NA if there is no gene
  gene_names <- vapply(seq_len(n), function(i) {
    g <- gene_sets[[i]]
    if (shortest_rows[i]) g <- g[which.min(nchar(g))]
    else if (multi_gene == "first") g <- g[seq_len(min(1L, length(g)))]
    paste(g, collapse = ";")
  }, character(1))
  gene_names[n_gene_names == 0] <- NA_character_
  
  # Entrez ID of the accession chosen by position (NA if that accession has none); only if the loader saved the Entrez IDs by position
  entrez_ids      <- rep(NA_character_, n)
  entrez_from_pos <- rep(FALSE, n)
  if (!is.null(entrez_by_acc)) {
    for (i in which(by_pos)) {
      eb <- entrez_by_acc[[i]]
      if (is.null(eb) || length(eb) != n_prot[i]) next
      entrez_from_pos[i] <- TRUE
      if (length(eb[[pos_kept[i]]])) entrez_ids[i] <- eb[[pos_kept[i]]][1]
    }
  }
  
  # one_gene_rows record rows that could belong to any of their isoforms.
  list(keep            = keep,
       reason          = reason,
       protein_ids     = protein_ids,
       gene_names      = gene_names,
       one_gene_rows   = keep & n_prot > 1 & use_protein,
       by_position     = keep & by_pos,
       entrez_ids      = entrez_ids,
       entrez_from_pos = keep & entrez_from_pos)
}

#' One accession and one gene per row when the input is a gene (internal)
#'
#' Used by `.manage_identification()` when the input annotation is `"Symbol"` or `"EntrezID"`. The accessions of each gene come from
#' UniProt (saved by the loader by position in `Protein.IDs.by_input`), and the accession of the file (`Protein.IDs`), if there is one,
#' is used to choose. If the user gave the three columns nothing was searched: the accessions of the file are then the candidates of 
#' every gene of the row, and the gene is chosen with the same rules. The rules are the same as for protein groups, seen from the genes:
#' \itemize{
#'   \item One gene with one accession: kept.
#'   \item One gene with several accessions: if the accession of the file is one of them, that one is kept. If not, only the
#'     first one is kept, as they can be isoforms.
#'   \item Several genes and the accession of the file matches one or more of them: the first gene with that accession is kept, 
#'     with that accession.
#'   \item Several genes and only one accession for all of them: the first gene is kept, with that accession.
#'   \item Several genes and several accessions, with no match: removed.
#'   \item Several genes without any accession: removed.
#'   \item One gene without any accession: kept, with `NA` as accession.
#' }
#' The Gene.Names and EntrezID of the row are the ones of the gene that is kept.
#'
#' @param x data.frame with the data. 
#' @param pa `protein_annotations` table of the se_track.
#' @param annotation `"Symbol"` or `"EntrezID"`.
#' @param protein_col,gene_col,entrez_col Columns of `x`.
#' @param protein_in_file `TRUE` if the accessions of `x` come from the file (and can be used to choose), `FALSE` if they were obtained.
#' @param names_sep Separator between identifiers inside one row.
#'
#' @return A list with `keep`, `reason`, `protein_ids`, `gene_names`, `entrez_ids` (one value per row, `NA` if removed or if there
#'   is none), `n_input` (number of genes of each row) and `one_gene_rows` (always `FALSE`).
#' @keywords internal
#' @noRd
.resolve_gene_identification <- function(x, pa, annotation = c("Symbol", "EntrezID"),
                                         protein_col = "Protein.IDs", gene_col = "Gene.Names", entrez_col = "EntrezID",
                                         protein_in_file = FALSE, names_sep = ";") {
  
  ###############
  # CHECKING ARGS
  ###############
  
  annotation <- match.arg(annotation)
  n <- nrow(x)
  
  key_col_x  <- if (annotation == "Symbol") gene_col else entrez_col
  key_col_pa <- if (annotation == "Symbol") "Gene.Names" else "EntrezID"
  
  # The accessions of each gene come from UniProt (Protein.IDs.by_input); if they were not searched, the ones of the file are used
  has_by <- !is.null(pa) && "Protein.IDs.by_input" %in% names(pa)
  if (is.null(pa) || !(key_col_pa %in% names(pa)) || (!has_by && !protein_in_file)) {
    stop("The accessions of each gene are not in the se_track (`protein_annotations$Protein.IDs.by_input`) nor in the file", call. = FALSE)
  }
  
  ###########################
  # ACCESSIONS BY POSITION
  ###########################
  
  idx <- match(as.character(x[[key_col_x]]), as.character(pa[[key_col_pa]]))
  
  # From "P1|P2;P3" (one element per gene, "|" between accessions of a gene) to list(c("P1","P2"), "P3"); "NA" is no annotation
  by_input <- function(col) {
    v <- if (col %in% names(pa)) as.character(pa[[col]])[idx] else rep(NA_character_, n)
    lapply(strsplit(v, ";", fixed = TRUE), function(p) {
      if (all(is.na(p))) return(list())
      lapply(strsplit(p, "|", fixed = TRUE), function(z) z[!is.na(z) & z != "NA" & nzchar(z)])
    })
  }
  
  prot_by   <- by_input("Protein.IDs.by_input")
  gene_by   <- by_input("Gene.Names.by_input")
  entrez_by <- by_input("EntrezID.by_input")
  
  key_pieces    <- .pieces(x[[key_col_x]], names_sep)
  file_gene     <- .pieces(x[[gene_col]], names_sep)
  file_entrez   <- .pieces(x[[entrez_col]], names_sep)
  file_protein  <- if (protein_in_file) .pieces(x[[protein_col]], names_sep) else vector("list", n)
  
  # Value of the gene kept (position g) of the row i for a column: the one obtained from UniProt, or the one of the file
  pick <- function(by, file_pieces, i, g, k, col_name) {
    if (paste0(col_name, ".by_input") %in% names(pa)) {
      v <- if (length(by[[i]]) >= g && length(by[[i]][[g]])) by[[i]][[g]][1] else NA_character_
      return(v)
    }
    fp <- file_pieces[[i]]
    if (length(fp) == k) fp[g] else if (length(fp)) fp[1] else NA_character_
  }
  
  ######################
  # THE RULES, ROW BY ROW
  ######################
  
  keep    <- rep(TRUE, n)
  reason  <- rep("kept", n)
  protein <- rep(NA_character_, n)
  gene    <- rep(NA_character_, n)
  entrez  <- rep(NA_character_, n)
  n_input <- lengths(key_pieces)
  
  for (i in seq_len(n)) {
    keys <- key_pieces[[i]]
    k    <- length(keys)
    
    if (k == 0) { keep[i] <- FALSE; reason[i] <- "no gene name"; next }
    
    # Accessions of each gene (a gene without result has none) and the accession of the file, if there is one
    # (if they were not searched, the accessions of the file are the candidates of every gene of the row)
    P <- if (has_by) {
      lapply(seq_len(k), function(j) if (length(prot_by[[i]]) >= j) prot_by[[i]][[j]] else character(0))
    } else {
      rep(list(file_protein[[i]]), k)
    }
    all_p <- unique(unlist(P))
    f     <- if (length(file_protein[[i]])) file_protein[[i]][1] else NA_character_
    
    g <- 1L
    p <- NA_character_
    
    if (k == 1) {
      # One gene: the accession of the file if it is one of them, if not the first one (they can be isoforms)
      if (length(all_p)) p <- if (!is.na(f) && f %in% all_p) f else all_p[1]
      
    } else {
      with_f <- if (!is.na(f)) which(vapply(P, function(z) f %in% z, logical(1))) else integer(0)
      
      if (length(with_f) > 0) {
        # Several genes and the accession matches: the first gene with it
        g <- with_f[1]; p <- f
      } else if (length(all_p) == 1) {
        # Several genes, one accession for all of them: the first gene with it
        g <- which(vapply(P, function(z) all_p %in% z, logical(1)))[1]; p <- all_p
      } else if (length(all_p) > 1) {
        keep[i] <- FALSE; reason[i] <- "several genes and several accessions"; next
      } else {
        keep[i] <- FALSE; reason[i] <- "several genes without accession"; next
      }
    }
    
    protein[i] <- p
    gene[i]    <- if (annotation == "Symbol") keys[g] else pick(gene_by, file_gene, i, g, k, "Gene.Names")
    entrez[i]  <- if (annotation == "EntrezID") keys[g] else pick(entrez_by, file_entrez, i, g, k, "EntrezID")
  }
  
  list(keep = keep, reason = reason, protein_ids = protein, gene_names = gene, entrez_ids = entrez,
       n_input = n_input, one_gene_rows = rep(FALSE, n))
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
#' only its first accession is kept; if not, it is removed. A protein group without any gene name is removed too, but a single accession
#' without gene name (or Entrez ID) is kept, with `NA` as gene name. A protein group with an accession without gene name is kept if the 
#' given gene is the one found for another accession (by position): that accession and its Entrez ID are kept. The rows with 
#' one accession and several genes are kept with the shortest gene name if they have only one Entrez ID. If they have several, they follow `multi_gene`: 
#' with `"drop"` (default) they are removed, and with `"first"` they are not lost: the table keeps only the 
#' first gene (and the first Entrez ID). All the genes of those proteins are saved in the se_track as the result `1prot2multigene`. 
#' The rows removed are also removed from the SE object (the assay and the data have to keep the same rows), but the
#' loading function keeps them in its output and in `raw_data`, and the assays of the SE keep the original accessions and gene names.
#'
#' @param x data.frame with the data, as the loaders give it.
#' @param multi_gene `"drop"` (default) or `"first"`.
#' @param protein_col,gene_col,entrez_col Columns of `x` with the protein accessions, the gene names and the Entrez IDs
#'   (the three of them are needed: the loading functions make them).
#' @param names_sep Separator between identifiers inside one row.
#'
#' @details The protein group rules are applied when `metadata(se_track)$params$annotation` is `"UniProt"`. If it is `"Symbol"` or
#'   `"EntrezID"`, the rules of `.resolve_gene_identification()` are used instead (`multi_gene` is not used): one gene with several
#'   accessions keeps the accession of the file if it is one of them, and if not only the first (they can be isoforms); several genes keep
#'   the first gene that has the accession of the file (or the only accession all of them share); several genes with several accessions
#'   are removed. In both cases each row ends with one accession, one gene and one Entrez ID.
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
  
  # Input annotation of the loading function (objects without it are taken as UniProt). If it is not UniProt, the accessions were
  # obtained from the genes (they can be NA or several for one gene), so the rules of the protein groups are not applied
  annotation  <- S4Vectors::metadata(se_track)$params$annotation
  use_protein <- is.null(annotation) || identical(annotation, "UniProt")
  
  # The accessions of the table come from the file (and can be used to choose) unless the loader obtained them
  obtained        <- S4Vectors::metadata(se_track)$params$annotations_obtained
  protein_in_file <- !use_protein && !(protein_col %in% obtained)
  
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
  
  # Accessions without gene name in each row, read from the table by position saved by the loader ("Gene1;NA;Gene3" -> 1)
  # If the loader did not make this column (e.g. gene names read from the file) the rule is not applied
  # FIX ME on 20261209: be secure that every laoding function make that column (or not)
  pa <- S4Vectors::metadata(se_track)$protein_annotations
  
  # What the loader found for each accession of a row, by position ("NA;GATD3" -> list(character(0), "GATD3")): "|" separates the
  # several values of one accession and "NA" is no value. NULL for a row (or for all) without that information
  by_position <- function(col) {
    if (!(use_protein && !is.null(pa) && all(c("Protein.IDs", col) %in% names(pa)))) return(NULL)
    idx <- match(as.character(x[[protein_col]]), pa$Protein.IDs)
    lapply(strsplit(as.character(pa[[col]])[idx], ";", fixed = TRUE), function(p) {
      if (all(is.na(p))) return(NULL)
      lapply(strsplit(p, "|", fixed = TRUE), function(z) z[!is.na(z) & z != "NA" & nzchar(z)])
    })
  }
  gene_by_acc   <- by_position("Gene.Names.by_accession")
  entrez_by_acc <- by_position("EntrezID.by_accession")
  
  n_unmapped <- NULL
  if (!is.null(gene_by_acc)) {
    n_unmapped <- vapply(gene_by_acc, function(r) if (is.null(r)) 0L else sum(lengths(r) == 0L), integer(1))
  }
  
  # A protein group is kept only if all its accessions match exactly the same gene (with its first accession)
  # If the input is a gene (Symbol or EntrezID), one accession and one gene are chosen with the same rules, seen from the genes
  if (use_protein) {
    ident <- .resolve_identification(prot_sets, gene_sets, n_unmapped = n_unmapped, entrez_sets = .pieces(x[[entrez_col]], names_sep),
                                     multi_gene = multi_gene, use_protein = use_protein,
                                     gene_by_acc = gene_by_acc, entrez_by_acc = entrez_by_acc)
  } else {
    ident <- .resolve_gene_identification(x, S4Vectors::metadata(se_track)$protein_annotations, annotation = annotation,
                                          protein_col = protein_col, gene_col = gene_col, entrez_col = entrez_col,
                                          protein_in_file = protein_in_file, names_sep = names_sep)
  }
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
  # (if the annotation is not UniProt the number of accessions does not matter: they come from the genes)
  multi_rows <- if (use_protein) keep & lengths(prot_sets) == 1 & pmax(lengths(gene_sets), lengths(.pieces(x[[entrez_col]], names_sep))) > 1
  else keep & ident$n_input > 1
  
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
                              kept_entrez = if (use_protein) first_of(x[[entrez_col]][multi_rows]) else ident$entrez_ids[multi_rows],
                              stringsAsFactors = FALSE)
    multi_table <- unique(multi_table)
    rownames(multi_table) <- NULL
  }
  
  # The table keeps only the first Entrez ID too (if the input is a gene, the one of the gene that was kept)
  if (!use_protein) {
    x[[entrez_col]] <- ident$entrez_ids
  } else if (any(multi_rows)) {
    x[[entrez_col]] <- as.character(x[[entrez_col]])
    x[[entrez_col]][multi_rows] <- first_of(x[[entrez_col]][multi_rows])
  }
  
  # Protein groups kept by position: the Entrez ID of the accession that was kept
  if (use_protein && any(ident$entrez_from_pos)) {
    x[[entrez_col]] <- as.character(x[[entrez_col]])
    x[[entrez_col]][ident$entrez_from_pos] <- ident$entrez_ids[ident$entrez_from_pos]
  }
  
  ########
  # REPORT
  ########
  
  # The groups, once 
  groups_table <- unique(data.frame(Protein.IDs = as.character(x[[protein_col]]),
                                    Gene.Names  = as.character(x[[gene_col]]),
                                    reason      = ident$reason,
                                    stringsAsFactors = FALSE))
  
  # Gene name of each accession by position ("Gene1;NA;Gene3"), saved by the loader: it shows which accession was not mapped
  pa_cols <- grep("\\.by_accession$", names(S4Vectors::metadata(se_track)$protein_annotations), value = TRUE)
  if (length(pa_cols) > 0) {
    pa  <- S4Vectors::metadata(se_track)$protein_annotations
    idx <- match(groups_table$Protein.IDs, pa$Protein.IDs)
    for (cc in pa_cols) groups_table[[cc]] <- pa[[cc]][idx]
  }
  
  # What was decided and what was removed, to be saved in the SE object
  identification <- list(
    params = list(multi_gene = multi_gene, use_protein_rules = use_protein),
    n_rows = length(keep),
    n_rows_discarded = sum(!keep),
    n_rows_without_protein = if (use_protein) 0L else sum(keep & is.na(ident$protein_ids)),
    n_rows_multi_gene = sum(multi_rows),
    n_rows_without_gene = sum(keep & is.na(ident$gene_names)),
    n_rows_group_by_position = if (use_protein) sum(ident$by_position) else 0L,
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
            "only one gene is kept in the table (the shortest one if the protein has only one Entrez ID, if not the first one with multi_gene = \"first\"); ",
            "all of them are saved in metadata(se_track)$results[[\"1prot2multigene\"]]")
  }
  
  # Message with the single accessions kept without gene name (NA)
  if (use_protein && any(keep & is.na(ident$gene_names))) {
    message(sum(keep & is.na(ident$gene_names)), " row(s) with one accession kept without gene name (Gene.Names is NA)")
  }
  
  # Message with the protein groups kept because their given gene matches one accession (by position)
  if (use_protein && any(ident$by_position)) {
    message(sum(ident$by_position), " row(s) of protein groups with an accession without gene name kept: the accession that matches the gene name ",
            "was chosen (and its Entrez ID by position). They are in metadata(se_track)$identification$one_gene_groups")
  }
  
  # Message with the kept rows whose gene has no accession in UniProt (only with genes as input)
  if (!use_protein && any(keep & is.na(ident$protein_ids))) {
    message(sum(keep & is.na(ident$protein_ids)), " row(s) kept without accession: their gene has no reviewed UniProt entry (",
            "Protein.IDs is NA)")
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
  
  # The table with the SE object (already without the rows) in its attribute
  return(.set_se(x, se_track))
}
