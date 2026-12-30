# loading_common.R

# Functions shared by the loading functions (loading_spectronaut, loading_nadia...), so each one does not repeat the same code.

#' Query UniProt in chunks, with a coloured progress bar
#'
#' Maps the identifiers with `UniProt.ws::mapUniProt()` in chunks, so that a progress bar can advance, and it hides the bar that
#' `mapUniProt()` shows itself (a spinner that says "binding paginated requests"). That bar is made with the package progress,
#' which is turned off with its option progress_enabled only while `mapUniProt()` works, so the bar of this function is shown.
#'
#' @param query character vector with the identifiers to map.
#' @param from,to databases of UniProt, as in `UniProt.ws::mapUniProt()`, e.g. "UniProtKB_AC-ID" and "Gene_Name".
#' @param what what is being searched, to write it in the bar (e.g. "Gene.Names" or "EntrezID").
#' @param chunk_size number of identifiers in each query to UniProt (2000 by default). Each query has a fixed cost of its own, so
#'   a small size makes the bar smoother but the whole search slower. With `from = "Gene_Name"` it is never bigger than 500: UniProt gives
#'   an empty answer (or HTTP 400) to queries by gene name with 1000 identifiers or more.
#' @param taxId taxonomy ID to restrict the search (e.g. 9606). It is only used with `from = "Gene_Name"`, because a gene name
#'   is not unique among species. NULL (default) does not restrict it.
#' @param max_tries number of times a query is tried when UniProt answers a temporary error (HTTP 400, 429 or 5xx), waiting 30 seconds
#'   more after each failure (4 by default). The retries are silent: an error is only shown when all the tries fail.
#'
#' @return A data.frame with the columns From and To (all the chunks together). When the target is a UniProtKB database,
#'   `UniProt.ws::mapUniProt()` gives the accession in another column and it is copied to To. A warning is given if UniProt answers
#'   nothing for a whole chunk of identifiers.
#' @keywords internal
#' @noRd
.query_uniprot <- function(query, from, to, what, chunk_size = 2000, taxId = NULL, max_tries = 4){
  
  ###############
  # CHECKING ARGS
  ###############
  
  stopifnot(is.character(query), is.character(what), length(what) == 1,
            is.numeric(chunk_size), length(chunk_size) == 1, chunk_size >= 1,
            is.null(taxId) || (is.numeric(taxId) && length(taxId) == 1))
  
  empty <- data.frame(From = character(0), To = character(0), stringsAsFactors = FALSE)
  
  # Nothing to search
  if (length(query) == 0){
    return(empty)
  }
  
  # When the target is UniProtKB the accession is asked as a field
  extra_cols <- if (grepl("^UniProtKB", to)) "accession" else character(0)
  
  ###############
  # PROGRESS BAR
  ###############
  
  # To avoid errors
  if (from == "Gene_Name"){
    chunk_size <- min(chunk_size, 500)
  }
  
  chunks <- split(query, ceiling(seq_along(query) / chunk_size))
  n_empty <- 0
  
  # Blocks if the console shows UTF-8, plain characters if not
  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  
  pb <- progress::progress_bar$new(
    format     = paste0("  ", crayon::cyan("Searching :what"), " in UniProt  [", crayon::green(":bar"), "] ",
                        crayon::yellow(":percent"), "  ", crayon::silver(":elapsedfull")),
    total      = length(chunks),
    complete   = if (utf8) "█" else "=",
    incomplete = if (utf8) "░" else "-",
    clear      = FALSE,
    show_after = 0
  )
  pb$tick(0, tokens = list(what = what))     # shows the bar at 0%
  
  ##########
  # QUERIES
  ##########
  
  res <- lapply(chunks, function(chunk){
    
    # With Gene_Name the search can be restricted to one taxon
    chunk_query <- if (!is.null(taxId) && from == "Gene_Name") list(taxId = taxId, ids = chunk) else chunk
    
    # UniProt sometimes answers HTTP 400 (the same request works later), 429 (too many requests) or 5xx when it is busy.
    # The query is repeated after waiting (up to max_tries times). Any other error is raised at once
    for (attempt in seq_len(max_tries)){
      
      # The bar of mapUniProt is turned off only while it works, to be able to show the one of this function
      op <- options(progress_enabled = FALSE)
      out <- tryCatch(
        withCallingHandlers(
          UniProt.ws::mapUniProt(from = from, to = to, query = chunk_query, columns = extra_cols),
          warning = function(w) invokeRestart("muffleWarning")
        ),
        error   = function(e) e,
        finally = options(op)
      )
      
      if (!inherits(out, "error")) break
      
      temporary <- grepl("HTTP (400|429|5[0-9]{2})", conditionMessage(out))
      if (!temporary || attempt == max_tries) stop(out)
      
      # The retries are silent
      Sys.sleep(30 * attempt)
    }
    
    pb$tick(tokens = list(what = what))
    
    # Every target gives the same format: From and To
    if (is.null(out) || nrow(out) == 0){
      n_empty <<- n_empty + 1
      return(empty)
    }
    
    to_col <- if ("To" %in% names(out)) {
      "To"
    } else {
      acc <- intersect(c("Entry", "accession"), names(out))[1]
      if (is.na(acc)) setdiff(names(out), "From")[1] else acc
    }
    
    data.frame(From = as.character(out$From), To = as.character(out[[to_col]]), stringsAsFactors = FALSE)
  })
  
  res <- do.call(rbind, unname(res))
  rownames(res) <- NULL
  
  # An empty answer for a whole chunk is not an error of UniProt, but it can be a failure of the query: it is not hidden
  if (n_empty > 0){
    warning("UniProt gave no result for ", n_empty, " of ", length(chunks), " chunk(s) of ", what, " (", from, " to ", to, "). ",
            "If the identifiers should map, repeat the search with a smaller chunk_size", call. = FALSE)
  }
  
  return(res)
}


#' Valid names for the comparisons (internal)
#'
#' Whitespace around "/" is replaced by "-"; any other character that is not a letter, a number, ".", "_" or "-" is replaced by "."
#' (repeated dots are joined and the dots at the ends or next to a "-" are removed). If the result does not start with a letter, the
#' prefix "C." is added. For example "(6, Guy11) / (0, Guy11)" gives "C.6.Guy11-0.Guy11".
#'
#' @param x character vector with the names (use the unique ones).
#' @return A character vector of the same length with the new names. It stops if two different names end up being the same.
#' @keywords internal
#' @noRd
.fix_comparison_names <- function(x){
  fixed <- gsub("\\s*/\\s*", "-", x)
  fixed <- gsub("[^A-Za-z0-9_.-]+", ".", fixed)
  fixed <- gsub("\\.*-\\.*", "-", fixed)
  fixed <- gsub("\\.{2,}", ".", fixed)
  fixed <- gsub("^\\.+|\\.+$", "", fixed)
  fixed <- ifelse(grepl("^[A-Za-z]", fixed), fixed, paste0("C.", fixed))
  
  # Two different names cannot end up being the same one
  dup <- unique(fixed[duplicated(fixed)])
  if (length(dup) > 0){
    stop("Different comparison names give the same name after being modified: ", paste(dup, collapse = ", "), call. = FALSE)
  }
  fixed
}


#' Coverage table of the annotations (internal)
#'
#' Count and percentage of the identifiers that have each annotation. The names follow what is searched or given: <from>.Total,
#' Both, Only.<annotation> for each one and No.Match; with only one annotation, With.<annotation> and No.Match.
#'
#' @param n number of unique identifier groups.
#' @param from kind of the input identifiers ("UniProt", "Symbol" or "EntrezID").
#' @param add the other annotations that are counted (one or two).
#' @param has named list (names in `add`) with a logical vector for each one: which groups have it.
#' @param none logical vector, which groups have none of them.
#'
#' @return A data.frame with one row.
#' @keywords internal
#' @noRd
.coverage_summary <- function(n, from, add, has, none){
  pct <- function(x) sprintf("%d (%.2f%%)", sum(x), 100 * sum(x) / n)
  
  annotation_summary <- data.frame(n, check.names = FALSE)
  names(annotation_summary) <- paste0(from, ".Total")
  
  if (length(add) == 1){
    annotation_summary[[paste0("With.", add)]] <- pct(has[[add]])
  } else {
    annotation_summary$Both <- pct(Reduce(`&`, has))
    for (a in add){
      annotation_summary[[paste0("Only.", a)]] <- pct(has[[a]] & !Reduce(`&`, has[setdiff(add, a)]))
    }
  }
  annotation_summary$No.Match <- pct(none)
  annotation_summary
}


#' Annotations of a set of identifiers through UniProt
#'
#' Obtains, from identifiers of one kind (`from`), the other annotations asked in `add`. Each search has its own coloured
#' progress bar, which says what it is searching. UniProt accessions are mapped directly to gene names and Entrez IDs. Entrez IDs
#' and gene names are first mapped to UniProt accessions (reviewed entries, Swiss-Prot) and then to the other annotations.
#'
#' @param groups character vector with the identifiers of each row (several identifiers of a row separated by ";"). 
#'   The repeated ones are queried only once. Missing and empty values are not queried.
#' @param from kind of the identifiers in `groups`: "UniProt" (accessions), "EntrezID" or "Symbol" (gene names).
#' @param add annotations to obtain, any of "UniProt", "Symbol" and "EntrezID" (`from` itself cannot be in it).
#' @param taxId taxonomy ID of the species (9606, human, by default). It is only used when `from = "Symbol"`.
#' @param ... further arguments passed to `.query_uniprot()` (e.g. `chunk_size`).
#'
#' @return list with table (data.frame with one row per unique identifier group and the columns of the input annotation and of the 
#'   ones in `add`, named Protein.IDs, Gene.Names or EntrezID; several identifiers of a group separated by ";") and summary 
#'   (data.frame with the coverage: <from>.Total, Both, Only.<annotation> for each one searched and No.Match)
#'
#' @keywords internal
#' @noRd
.annotate_groups <- function(groups, from = c("UniProt", "EntrezID", "Symbol"),
                             add = c("Symbol", "EntrezID"), taxId = 9606, ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  from      <- match.arg(from)
  out_names <- c(UniProt = "Protein.IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")
  stopifnot(is.character(add), length(add) >= 1, all(add %in% names(out_names)), !any(add == from))
  add <- unique(add)
  
  # only reviewed entries (Swiss-Prot) are used to go from Entrez IDs or gene names to UniProt accessions.
  uniprot_target <- "UniProtKB-Swiss-Prot" #"UniProtKB" to include the unreviewed ones too
  
  # Empty identifiers are treated as missing
  groups <- as.character(groups)
  groups[!is.na(groups) & !nzchar(trimws(groups))] <- NA_character_
  
  # The pieces of each group, without spaces nor empty pieces
  split_ids <- function(x){
    lapply(strsplit(x, ";", fixed = TRUE), function(p){ p <- trimws(p); unique(p[nzchar(p)]) })
  }
  
  ########################
  # UNIQUE GROUPS AND IDS
  ########################
  
  # Unique groups (avoid repeating work in every comparison)
  unique_groups <- unique(groups[!is.na(groups)])
  
  if (length(unique_groups) == 0){
    stop("There are no ", from, " identifiers to annotate (all the values are missing or empty)", call. = FALSE)
  }
  
  # Unique identifiers
  ids <- unique(unlist(split_ids(unique_groups)))
  
  ###########
  # MAPPING
  ###########
  
  # Entrez IDs and gene names are first mapped to UniProt accessions
  acc_map <- NULL
  if (from == "EntrezID"){
    acc_map <- .query_uniprot(ids, from = "GeneID", to = uniprot_target, what = "UniProt IDs", ...)
  }
  if (from == "Symbol"){
    acc_map <- .query_uniprot(ids, from = "Gene_Name", to = uniprot_target, what = "UniProt IDs", taxId = taxId, ...)
  }
  
  # From the identifiers to the accessions to the other annotation (map with From = identifier and To = annotation)
  chain_maps <- function(map1, map2){
    empty <- data.frame(From = character(0), To = character(0), stringsAsFactors = FALSE)
    if (nrow(map1) == 0 || nrow(map2) == 0) return(empty)
    lookup <- split(map2$To, map2$From)
    to     <- lapply(split(map1$To, map1$From), function(acc) unique(unlist(lookup[acc], use.names = FALSE)))
    keep   <- lengths(to) > 0
    if (!any(keep)) return(empty)
    data.frame(From = rep(names(to)[keep], lengths(to)[keep]), To = as.character(unlist(to[keep], use.names = FALSE)),
               stringsAsFactors = FALSE)
  }
  
  # One progress bar for each kind of annotation, with its name
  target <- c(Symbol = "Gene_Name", EntrezID = "GeneID")
  what   <- c(UniProt = "UniProt IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")
  accs   <- if (is.null(acc_map)) NULL else unique(acc_map$To)
  
  maps <- list()
  for (a in add){
    maps[[a]] <- if (a == "UniProt"){
      acc_map
    } else if (from == "UniProt"){
      .query_uniprot(ids, from = "UniProtKB_AC-ID", to = target[[a]], what = what[[a]], ...)
    } else {
      chain_maps(acc_map, .query_uniprot(accs, from = "UniProtKB_AC-ID", to = target[[a]], what = what[[a]], ...))
    }
  }
  
  # Identifiers not mapped by any method
  unit <- c(UniProt = "UniProt ID(s)", Symbol = "gene name(s)", EntrezID = "Entrez ID(s)")[[from]]
  unmapped_ids <- setdiff(ids, Reduce(union, lapply(maps, function(m) m$From)))
  
  if (length(unmapped_ids) > 0){
    warning(length(unmapped_ids), " ", unit, " could not be mapped to ", paste(add, collapse = " nor "), ": ",
            .show_ids(unmapped_ids), call. = FALSE)
  }
  
  # The annotations of each group (all the ones of its identifiers), collapsed with ;
  collapse_by_group <- function(map){
    lookup <- split(map$To, map$From)
    vapply(split_ids(unique_groups), function(pg_ids){
      x <- unique(unlist(lookup[pg_ids], use.names = FALSE))
      x <- x[!is.na(x) & nzchar(x)]
      if (length(x)) paste(x, collapse = ";") else NA_character_
    }, character(1))
  }
  
  # The annotation of each identifier is also saved by position: "Gene1;NA;Gene3" for "P1;P2;P3".
  # NA is written where an identifier has no annotation (it is not counted in the collapsed columns, but it is recorded).
  # If one identifier has several annotations they are separated by "|".
  by_accession <- function(map){
    lookup <- split(map$To, map$From)
    vapply(split_ids(unique_groups), function(pg_ids){
      vals <- vapply(pg_ids, function(id){
        x <- unique(lookup[[id]])
        x <- x[!is.na(x) & nzchar(x)]
        if (length(x)) paste(x, collapse = "|") else "NA"
      }, character(1))
      paste(vals, collapse = ";")
    }, character(1))
  }
  
  # The column of the input annotation keeps its own name (each column has only one kind of annotation)
  key_col <- out_names[[from]]
  annotation_tbl <- data.frame(unique_groups, stringsAsFactors = FALSE)
  names(annotation_tbl) <- key_col
  for (a in add){
    annotation_tbl[[out_names[[a]]]] <- collapse_by_group(maps[[a]])
  }
  if (from == "UniProt"){
    # Gene name and Entrez ID of each accession: Gene.Names.by_accession, EntrezID.by_accession
    for (a in setdiff(add, "UniProt")){
      annotation_tbl[[paste0(out_names[[a]], ".by_accession")]] <- by_accession(maps[[a]])
    }
  } else {
    # Accessions (and the other annotations) of each gene or Entrez ID: Protein.IDs.by_input, ...
    by_maps <- maps
    by_maps[["UniProt"]] <- acc_map
    for (a in names(by_maps)){
      annotation_tbl[[paste0(out_names[[a]], ".by_input")]] <- by_accession(by_maps[[a]])
    }
  }
  
  ###########
  # COVERAGE
  ###########
  
  n <- nrow(annotation_tbl)
  
  has <- lapply(add, function(a) !is.na(annotation_tbl[[out_names[[a]]]]))
  names(has) <- add
  none <- Reduce(`&`, lapply(has, `!`))
  
  # Warnings
  group_unit <- c(UniProt = "protein group(s)", Symbol = "gene name group(s)", EntrezID = "Entrez ID group(s)")[[from]]
  
  if (any(none)){
    warning(sum(none), " ", group_unit, " without ", paste(add, collapse = " nor "), ": ",
            .show_ids(annotation_tbl[[key_col]][none]), call. = FALSE)
  }
  
  if (length(add) == 2){
    for (a in add){
      only_a <- has[[a]] & !has[[setdiff(add, a)]]
      if (any(only_a)){
        warning(sum(only_a), " ", group_unit, " mapped only to ", a, " (", round(100 * mean(only_a), 2), "%).", call. = FALSE)
      }
    }
  }
  
  # Summary table
  annotation_summary <- .coverage_summary(n, from, add, has, none)
  
  return(list(table = annotation_tbl, summary = annotation_summary))
}


#' Protein IDs, gene names and Entrez IDs of the rows of a table, from the annotation chosen
#'
#' Common step of the loading functions. The identifiers of the column of the input annotation are used as they are. 
#' The other two annotations are read from their columns if they are in the table, and only the ones that are not in it are 
#' obtained with `.annotate_groups()`. If the three of them are in the table nothing is searched, except the missing values (NA or empty) of
#' the columns of the table when the input is UniProt. Those rows are searched in UniProt and completed, the values of the user are never
#' changed. A value that is still missing is left as NA (the row is not removed here).
#'
#' @param raw data.frame read from the file.
#' @param annotation input annotation: "UniProt", "EntrezID" or "Symbol".
#' @param cols named character vector with the name of the column of each annotation in `raw`, with names UniProt, Symbol and EntrezID.
#' @param taxId taxonomy ID of the species, only used when `annotation = "Symbol"`.
#' @param ... further arguments passed to `.annotate_groups()` (and from it to `.query_uniprot()`).
#' @param symbol_required if TRUE and `annotation = "UniProt"`, the column of the gene names is compulsory (NADIA always has it).
#'
#' @return A list with:
#'   * values: vectors Protein.IDs, Gene.Names and EntrezID, one value per row of `raw`
#'   * derived: columns that were not in `raw` and were obtained
#'   * table: one row per unique input group, with the three columns; and the columns `Gene.Names.by_accession` and `EntrezID.by_accession`
#'   if they were searched, e.g. "Gene1;NA;Gene3". If only missing values were completed, they are NA for the groups that were not searched,
#'   * summary: coverage, as in .annotate_groups() function
#'   * filled: completed columns. Groups with missing values, groups completed and groups still missing. NULL if nothing was completed. 
#' @keywords internal
#' @noRd
.resolve_annotations <- function(raw, annotation, cols, taxId = 9606, symbol_required = FALSE, ...){
  
  ###############
  # CHECKING ARGS
  ###############
  
  out_names <- c(UniProt = "Protein.IDs", Symbol = "Gene.Names", EntrezID = "EntrezID")
  stopifnot(is.data.frame(raw), length(annotation) == 1, annotation %in% names(out_names), 
            setequal(names(cols), names(out_names)), is.logical(symbol_required), length(symbol_required) == 1)
  
  # A gene name is not unique among species: the species has to be known
  if (annotation == "Symbol" && (!is.numeric(taxId) || length(taxId) != 1 || is.na(taxId))){
    stop("`taxId` must be a single number (e.g. 9606 for human).", call. = FALSE)
  }
  
  # The column of the input annotation is compulsory 
  required <- cols[[annotation]]
  if (annotation == "UniProt" && symbol_required) required <- c(required, cols[["Symbol"]])
  
  missing_cols <- setdiff(required, names(raw))
  if (length(missing_cols) > 0){
    stop("Missing compulsory column(s) for annotation = '", annotation, "': ", paste(missing_cols, collapse = ", "),
         ". Columns found in the file: ", paste(names(raw), collapse = ", "), call. = FALSE)
  }
  
  ###########################################
  # WHAT IS IN THE FILE AND WHAT IS OBTAINED
  ###########################################
  
  groups <- as.character(raw[[cols[[annotation]]]])
  groups[!is.na(groups) & !nzchar(trimws(groups))] <- NA_character_
  
  others <- setdiff(names(out_names), annotation)
  
  # The columns that the user gives are kept as they are (they are not searched again); only the absent ones are obtained
  in_file <- others[cols[others] %in% names(raw)]
  add     <- setdiff(others, in_file)
  
  ###########
  # OBTAINING
  ###########
  
  add_call <- add
  
  if (length(add_call) > 0){
    message("annotation = '", annotation, "': ", paste(out_names[add_call], collapse = " and "), 
            " will be obtained from the ", annotation, " identifiers through UniProt.")
    annotation_data <- .annotate_groups(groups, from = annotation, add = add_call, taxId = taxId, ...)
    annotation_tbl  <- annotation_data$table
    annotation_summary <- annotation_data$summary
  } else {
    annotation_tbl <- data.frame(unique(groups[!is.na(groups)]), stringsAsFactors = FALSE)
    names(annotation_tbl) <- out_names[[annotation]]
    # Nothing was searched (the three annotations are in the file): the summary is made with the columns of the user
    annotation_summary <- NULL
  }
  
  ###################
  # FILLING THE GAPS
  ###################
  # Only with UniProt as input
  
  # The columns of the user are kept as they are, but their missing values (NA or empty) are searched in UniProt and completed.
  file_values <- lapply(in_file, function(a){
    v <- as.character(raw[[cols[[a]]]])
    v[!is.na(v) & !nzchar(trimws(v))] <- NA_character_
    v
  })
  names(file_values) <- in_file
  
  filled  <- list()
  gap_tbl <- NULL
  if (annotation == "UniProt" && length(in_file) > 0){
    gaps     <- lapply(file_values, function(v) !is.na(groups) & is.na(v))
    gap_cols <- names(gaps)[vapply(gaps, any, logical(1))]
    
    if (length(gap_cols) > 0){
      gap_groups <- unique(groups[Reduce(`|`, gaps[gap_cols])])
      message(paste(out_names[gap_cols], collapse = " and "), " with missing values in the file (", length(gap_groups), 
              " protein group(s)): they will be searched in UniProt. The values of the file are not changed.")
      
      gap_data <- .annotate_groups(gap_groups, from = "UniProt", add = gap_cols, taxId = taxId, ...)
      gap_tbl  <- gap_data$table
      found_in <- match(groups, gap_tbl[[out_names[["UniProt"]]]])
      
      for (a in gap_cols){
        nm        <- out_names[[a]]
        new_value <- gap_tbl[[nm]][found_in]
        fill_rows <- gaps[[a]] & !is.na(new_value)
        file_values[[a]][fill_rows] <- new_value[fill_rows]
        
        filled[[nm]] <- list(n_groups_with_gap    = length(unique(groups[gaps[[a]]])),
                             n_groups_filled      = length(unique(groups[fill_rows])),
                             groups_still_missing = unique(groups[gaps[[a]] & !fill_rows]))
        message(nm, ": ", filled[[nm]]$n_groups_filled, " of ", filled[[nm]]$n_groups_with_gap, " protein group(s) completed",
                if (length(filled[[nm]]$groups_still_missing) > 0) paste0("; ", length(filled[[nm]]$groups_still_missing),
                                                                           " stay NA (the rows are not removed here)") else "")
      }
    }
  }
  
  idx <- match(groups, annotation_tbl[[out_names[[annotation]]]])
  
  # One value per row for each of the three annotations 
  values <- list()
  for (a in names(out_names)){
    nm <- out_names[[a]]
    values[[nm]] <- if (a == annotation){
      groups
    } else if (a %in% add){
      annotation_tbl[[nm]][idx]
    } else {
      file_values[[a]]
    }
  }
  
  # Table with the three annotations, one row per unique input group (the ones read from the file are included)
  annotation_tbl <- data.frame(values[out_names], stringsAsFactors = FALSE)
  annotation_tbl <- annotation_tbl[!is.na(groups) & !duplicated(groups), , drop = FALSE]
  rownames(annotation_tbl) <- NULL
  
  # If nothing was searched, the summary counts what the user gave in the other two columns
  if (is.null(annotation_summary)){
    has  <- lapply(others, function(a) !is.na(annotation_tbl[[out_names[[a]]]]) & nzchar(annotation_tbl[[out_names[[a]]]]))
    names(has) <- others
    none <- Reduce(`&`, lapply(has, `!`))
    annotation_summary <- .coverage_summary(nrow(annotation_tbl), annotation, others, has, none)
  }
  
  # Columns by accession or by input identifier, they come from .annotate_groups()
  if (length(add_call) > 0){
    extra <- grep("\\.(by_accession|by_input)$", names(annotation_data$table), value = TRUE)
    for (e in extra){
      annotation_tbl[[e]] <- annotation_data$table[[e]][match(annotation_tbl[[out_names[[annotation]]]],
                                                              annotation_data$table[[out_names[[annotation]]]])]
    }
  }
  
  # The groups that were completed also have their columns by accession (NA for the groups that were not searched)
  if (!is.null(gap_tbl)){
    key <- out_names[["UniProt"]]
    for (e in grep("\\.by_accession$", names(gap_tbl), value = TRUE)){
      if (!(e %in% names(annotation_tbl))) annotation_tbl[[e]] <- NA_character_
      m <- match(annotation_tbl[[key]], gap_tbl[[key]])
      annotation_tbl[[e]][!is.na(m)] <- gap_tbl[[e]][m[!is.na(m)]]
    }
  }
  
  return(list(values = values, derived = unname(out_names[add]), table = annotation_tbl, summary = annotation_summary,
              filled = if (length(filled) > 0) filled else NULL))
}


#' Change column: Up, Down or No change
#'
#' Adds the column Change to a table of differential results. A protein is "Up" if its adjusted p-value is at most 
#' `adj.Pvalue` and its logFC is at least the value of `logFC`. It is "Down" if the adjusted p-value passes and its logFC is at most 
#' minus the value of `logFC`. Otherwise it is "No change" (also when logFC or adj.P.Val is NA). Both thresholds include their limit value.
#'
#' @param data data.frame with at least one row and the numeric columns logFC and adj.P.Val.
#' @param logFC threshold of the fold change (a single number). If it is negative, its absolute value is used, with a warning.
#' @param adj.Pvalue threshold of the adjusted p-value (a single number between 0 and 1).
#'
#' @return `data` with the new column Change ("Up", "Down" or "No change").
#' @keywords internal
#' @noRd
.get_change <- function(data, logFC, adj.Pvalue){
  
  #################
  # CHECKING INPUT
  #################
  
  # Check that data is a data.frame
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  
  # Check that data has at least one row
  if (nrow(data) == 0) {
    stop("`data` contains no rows.", call. = FALSE)
  }
  
  # Check that the compulsory columns are present
  required_cols <- c("logFC", "adj.P.Val")
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s) in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  
  # Check that the compulsory columns are numeric
  not_numeric <- required_cols[!vapply(data[required_cols], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    stop("Column(s) not numeric in `data`: ",
         paste(not_numeric, collapse = ", "), call. = FALSE)
  }
  
  # Check that logFC is a single, non-missing number
  if (!is.numeric(logFC) || length(logFC) != 1 || is.na(logFC)) {
    stop("`logFC` must be a single number.", call. = FALSE)
  }
  
  # If logFC is negative, its absolute value is used for both Up and Down
  if (logFC < 0) {
    warning("`logFC` is negative (", logFC, "). Its absolute value (", abs(logFC),
            ") will be used as threshold: proteins with logFC >= ", abs(logFC),
            " are Up and proteins with logFC <= -", abs(logFC), " are Down.",
            call. = FALSE)
    logFC <- abs(logFC)
  }
  
  # Check that adj.Pvalue is a single number between 0 and 1
  if (!is.numeric(adj.Pvalue) || length(adj.Pvalue) != 1 || is.na(adj.Pvalue) ||
      adj.Pvalue < 0 || adj.Pvalue > 1) {
    stop("`adj.Pvalue` must be a single number between 0 and 1.", call. = FALSE)
  }
  
  ###################
  # ASSIGNING CHANGE
  ###################
  
  # Row-wise conditions
  is_sig  <- !is.na(data$adj.P.Val) & data$adj.P.Val <= adj.Pvalue
  is_up   <- !is.na(data$logFC) & data$logFC >=  logFC
  is_down <- !is.na(data$logFC) & data$logFC <= -logFC
  
  data$Change <- "No change"
  data$Change[is_sig & is_up]   <- "Up"
  data$Change[is_sig & is_down] <- "Down"
  
  return(data)
}

#' Show the first identifiers of a vector
#'
#' Pastes the first `n` elements of `x`. If there are more, it says how many are left. It is used in the messages of the loading
#' functions.
#'
#' @param x vector with the identifiers.
#' @param n number of identifiers to show (20 by default).
#' @param sep separator between identifiers ("", "" by default).
#'
#' @return A single string. For example, `.show_ids(letters, 3)` gives "a, b, c, ... (+23 more)".
#' @keywords internal
#' @noRd
.show_ids <- function(x, n = 20, sep = ", ") {
  if (length(x) > n) {
    paste0(paste(x[seq_len(n)], collapse = sep), sep, "... (+", length(x) - n, " more)")
  } else {
    paste(x, collapse = sep)
  }
}
