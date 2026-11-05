# string_analysis.R
#'
#' Functional analysis of differentially expressed proteins through the STRING API
#'
#' Runs an over-representation analysis (ORA, `enrichment` endpoint), a
#' GSEA-like values/ranks analysis (`valuesranks_enrichment_submit` endpoint) or
#' both, and stores the outputs in `metadata(se)$results$STRING`
#' (`$ORA` and/or `$GSEA`). Figures and other outputs can be requested afterwards
#' from the identifiers / job stored in the result.
#'
#' Parameters
#' @param se SummarizedExperiment (e.g. `data$se_track`).
#' @param analysis `"ORA"`, `"GSEA"` or `c("ORA", "GSEA")`.
#' @param species NCBI/STRING taxon (e.g. 9606 for human).
#' @param de_table data.frame with one row per quantified protein. If `NULL`
#'   (default), `rowData(se)` is used.
#' @param id_col column of `de_table` with the protein identifiers. If `NULL`
#'   (default), the row names of `de_table` are used.
#' @param sig_col (ORA) name of a logical column of `de_table`; `TRUE` marks the
#'   differentially expressed proteins. Ignored if `ora_ids` is given.
#' @param ora_ids (ORA) character vector with the proteins to analyse, in the
#'   same namespace as `id_col`. Alternative to `sig_col`.
#' @param value_col (GSEA) name of the numeric column of `de_table` used as value
#'   (e.g. logFC or t statistic). The complete set of proteins is submitted.
#' @param background (ORA) `"quantified"` (default) uses every protein of
#'   `de_table` as background; `"none"` lets STRING use the whole proteome.
#' @param map_ids (GSEA) if `TRUE` (default) identifiers are mapped to STRING
#'   identifiers before submitting. ORA always maps them, because the background
#'   only accepts STRING identifiers.
#' @param api_key (GSEA) key obtained with [string_get_api_key()].
#' @param ge_fdr (GSEA) FDR threshold used by STRING to call terms significant
#'   (STRING default 0.01). It is a threshold on the results, not a filter of
#'   the input: the complete set of proteins is always submitted. `NULL`
#'   (default) lets STRING use its own default.
#' @param rank_direction (GSEA) value sent as `ge_enrichment_rank_direction`:
#'   it selects whether the enrichment is looked for at the top, at the bottom
#'   or at both ends of the ranked values. STRING only shows -1 in its example;
#'   the numeric coding is not documented. `NULL` (default) does not send it.
#' @param ora_args named list with extra parameters for `enrichment`
#'   (e.g. `list(max_fdr = 0.05, min_gene_count = 2)`).
#' @param gsea_args named list with extra parameters for the submit endpoint.
#' @param string_url STRING address. Use a version-specific one in production.
#' @param caller_identity identifier of the tool, sent to STRING.
#' @param chunk_size number of identifiers per mapping call.
#' @param poll_interval seconds between job status checks (GSEA).
#' @param poll_timeout minutes to wait for a GSEA job.
#' @param remove_job if `TRUE`, the job is removed from the api_key after
#'   downloading it. Links to the results stay accessible.
#' @param out_dir if not `NULL`, folder where the tables and the parameters are
#'   exported (a `STRING` subfolder is created).
#' @param overwrite if `TRUE`, an existing `$ORA` / `$GSEA` result is replaced.
#' @param assay_name assay on which the analysis is based (only recorded in the
#'   steps).
#' @param verbose print progress messages.
#'
#' @return `se` with the results (`metadata(se)$results$STRING`) and the steps
#'   (`STRING_ORA`, `STRING_GSEA`) recorded.

string_analysis <- function(se,
                            analysis,
                            species,
                            de_table = NULL,
                            id_col = NULL,
                            sig_col = NULL,
                            ora_ids = NULL,
                            value_col = NULL,
                            background = c("quantified", "none"),
                            map_ids = TRUE,
                            api_key = NULL,
                            ge_fdr = NULL,
                            rank_direction = NULL,
                            ora_args = list(),
                            gsea_args = list(),
                            string_url = "https://version-12-5.string-db.org",
                            caller_identity = "NADIA",
                            chunk_size = 500,
                            poll_interval = 30,
                            poll_timeout = 60,
                            remove_job = FALSE,
                            out_dir = NULL,
                            overwrite = FALSE,
                            assay_name = NULL,
                            verbose = TRUE){
  
  ###############
  # CHECKING ARGS
  ###############
  
  #If se is not a SummarizedExperiment
  if (!inherits(se, "SummarizedExperiment")){
    stop("'se' must be a SummarizedExperiment")
  }
  
  #If the analysis to run is not indicated
  if (missing(analysis)){
    stop("'analysis' is missing: use \"ORA\", \"GSEA\" or c(\"ORA\", \"GSEA\")")
  }
  
  #Only ORA and/or GSEA are allowed; both can be requested at the same time
  analysis <- unique(match.arg(analysis, c("ORA", "GSEA"), several.ok = TRUE))
  background <- match.arg(background)
  
  #If the species is missing or it is not a single value
  if (missing(species) || length(species) != 1 || is.na(species)){
    stop("'species' must be a single NCBI/STRING taxon identifier (e.g. 9606)")
  }
  
  #If the result is already carried out (checked before calling STRING, so no
  #time is lost if it has to stop)
  results_string <- S4Vectors::metadata(se)$results$STRING
  for (a in analysis){
    if (!is.null(results_string[[a]]) && !overwrite){
      stop("The '", a, "' result already exists in '", deparse(substitute(se))[1],
           "'. Use overwrite = TRUE to replace it")
    }
  }
  
  #If no table is given, the quantified proteins are taken from the rowData of se
  if (is.null(de_table)){
    de_table <- as.data.frame(SummarizedExperiment::rowData(se))
  }
  if (!is.data.frame(de_table) || nrow(de_table) == 0){
    stop("'de_table' must be a non-empty data.frame")
  }
  
  #Protein identifiers: from a column, or from the row names
  if (is.null(id_col)){
    ids_de <- rownames(de_table)
  } else {
    if (!(id_col %in% names(de_table))){
      stop("Column '", id_col, "' not found in 'de_table'")
    }
    ids_de <- as.character(de_table[[id_col]])
  }
  
  #Identifiers must exist and be unique (one row per protein)
  if (is.null(ids_de) || anyNA(ids_de) || anyDuplicated(ids_de)){
    stop("The protein identifiers of 'de_table' must be present and unique")
  }
  
  #Checks only needed for ORA
  if ("ORA" %in% analysis){
    
    #The proteins to analyse come from 'ora_ids' or from the logical column 'sig_col'
    if (is.null(ora_ids)){
      if (is.null(sig_col) || !(sig_col %in% names(de_table)) || !is.logical(de_table[[sig_col]])){
        stop("ORA needs 'ora_ids' or 'sig_col' (name of a logical column of 'de_table')")
      }
      ora_ids <- ids_de[which(de_table[[sig_col]])]
    }
    ora_ids <- unique(as.character(ora_ids))
    
    #STRING adds 10 proteins when only one is submitted, which distorts the ORA
    if (length(ora_ids) < 2){
      stop("ORA needs at least 2 proteins, but there are ", length(ora_ids))
    }
  }
  
  #Checks only needed for GSEA
  if ("GSEA" %in% analysis){
    
    #The api key is required to submit and follow the jobs
    if (is.null(api_key)){
      stop("GSEA needs an 'api_key'. Get it once with string_get_api_key() ",
           "(it is activated within 30 minutes)")
    }
    
    #The values used to rank the proteins must be numeric
    if (is.null(value_col) || !(value_col %in% names(de_table)) || !is.numeric(de_table[[value_col]])){
      stop("GSEA needs 'value_col' (name of a numeric column of 'de_table')")
    }
  }
  
  #If the output folder is not a single path
  if (!is.null(out_dir) && (!is.character(out_dir) || length(out_dir) != 1)){
    stop("'out_dir' must be a single path")
  }
  
  #############
  # MAPPING IDS
  #############
  
  #All the quantified proteins are mapped (they are the ORA background and the
  #GSEA input); the ORA proteins are added in case they are not in the table
  ids_to_map <- ids_de
  if ("ORA" %in% analysis){
    ids_to_map <- unique(c(ids_de, ora_ids))
  }
  
  #ORA always needs STRING identifiers (the background only accepts them);
  #GSEA only when map_ids = TRUE
  need_mapping <- ("ORA" %in% analysis) || isTRUE(map_ids)
  id_map <- NULL
  if (need_mapping){
    if (verbose) message("Mapping ", length(ids_to_map), " identifiers to STRING")
    id_map <- .string_map_ids(ids = ids_to_map, species = species, string_url = string_url,
                              caller_identity = caller_identity, chunk_size = chunk_size)
    if (verbose){
      message(length(unique(id_map$queryItem)), " of ", length(ids_to_map), " identifiers mapped")
    }
  }
  
  #STRING version and time of the call, to be recorded in the results
  string_version <- .string_version(string_url)
  called_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  se_new <- se
  
  #############
  # RUNNING ORA
  #############
  
  if ("ORA" %in% analysis){
    
    #STRING identifiers of the proteins to analyse
    input_map <- id_map[id_map$queryItem %in% ora_ids, , drop = FALSE]
    input_ids <- unique(input_map$stringId)
    
    #If almost none of the proteins could be mapped
    if (length(input_ids) < 2){
      stop("Less than 2 of the ORA proteins could be mapped to STRING")
    }
    
    #Background: all the quantified proteins (plus the input, so it is always
    #included), or the whole proteome if background = "none"
    background_ids <- NULL
    if (background == "quantified"){
      background_ids <- unique(c(id_map$stringId[id_map$queryItem %in% ids_de], input_ids))
    }
    
    #Calling the enrichment endpoint
    if (verbose) message("Running ORA (enrichment) with ", length(input_ids), " proteins")
    ora_table <- .string_run_ora(ids = input_ids, background_ids = background_ids,
                                 species = species, string_url = string_url,
                                 caller_identity = caller_identity, extra = ora_args)
    
    #Parameters used, saved in the result and in the steps
    ora_params <- list(species = species, background = background, ora_args = ora_args,
                       string_url = string_url, caller_identity = caller_identity)
    
    #Everything needed to reproduce the analysis or to ask STRING for figures later
    ora_result <- list(table = ora_table,
                       input = input_map,
                       background_ids = background_ids,
                       species = species,
                       string_version = string_version,
                       called_at = called_at,
                       params = ora_params,
                       note = paste("STRING recalculates the enrichment from the submitted proteins",
                                    "and only reports terms with raw p-value < 0.1"))
    
    ############
    # SAVING ORA
    ############
    
    #Adding the result and recording the step in the metadata of se
    se_new <- .string_store_result(se = se_new, analysis = "ORA", result = ora_result,
                                   from = assay_name, step_params = ora_params,
                                   overwrite = overwrite)
  }
  
  ##############
  # RUNNING GSEA
  ##############
  
  if ("GSEA" %in% analysis){
    
    #All the quantified proteins with their value; proteins without value are
    #removed, but no protein is filtered by significance (it would be an ORA)
    values <- data.frame(id = ids_de, value = de_table[[value_col]], stringsAsFactors = FALSE)
    values <- values[!is.na(values$value), , drop = FALSE]
    
    if (isTRUE(map_ids)){
      
      #Replacing the identifiers by the STRING ones; proteins that could not be
      #mapped are removed
      m <- id_map[match(values$id, id_map$queryItem), , drop = FALSE]
      values <- data.frame(id = m$stringId, input_id = values$id, value = values$value,
                           stringsAsFactors = FALSE)
      values <- values[!is.na(values$id), , drop = FALSE]
      
      #If several input identifiers share a STRING identifier, their mean is used
      if (anyDuplicated(values$id)){
        warning("Several input identifiers map to the same STRING identifier: their mean value is used")
        agg <- tapply(values$value, values$id, mean)
        values <- data.frame(id = names(agg), input_id = NA_character_,
                             value = as.numeric(agg), stringsAsFactors = FALSE)
      }
    } else {
      
      #Identifiers are submitted as they are
      values$input_id <- values$id
    }
    
    #If almost no protein is left
    if (nrow(values) < 2){
      stop("Less than 2 proteins with value could be used for GSEA")
    }
    
    #Submitting the job, waiting for it and downloading the results
    if (verbose) message("Running GSEA (values/ranks) with ", nrow(values), " proteins")
    gsea_run <- .string_run_gsea(values = values, species = species, api_key = api_key,
                                 ge_fdr = ge_fdr, rank_direction = rank_direction,
                                 extra = gsea_args, string_url = string_url,
                                 caller_identity = caller_identity,
                                 poll_interval = poll_interval, poll_timeout = poll_timeout,
                                 remove_job = remove_job, verbose = verbose)
    
    #Parameters used, saved in the result and in the steps
    gsea_params <- list(species = species, value_col = value_col, map_ids = map_ids,
                        ge_fdr = ge_fdr, rank_direction = rank_direction, gsea_args = gsea_args,
                        string_url = string_url, caller_identity = caller_identity)
    
    #The api_key is not stored: it identifies the user in STRING. The job
    #(network_id and links) is stored to ask STRING for figures later
    gsea_result <- list(table = gsea_run$table,
                        input = values,
                        job = gsea_run$job,
                        species = species,
                        string_version = if (is.na(gsea_run$job$string_version)) string_version else gsea_run$job$string_version,
                        called_at = called_at,
                        params = gsea_params)
    
    #############
    # SAVING GSEA
    #############
    
    #Adding the result and recording the step in the metadata of se
    se_new <- .string_store_result(se = se_new, analysis = "GSEA", result = gsea_result,
                                   from = assay_name, step_params = gsea_params,
                                   overwrite = overwrite)
  }
  
  ###########
  # EXPORTING
  ###########
  
  #Tables, inputs and information of the analyses carried out in this call
  if (!is.null(out_dir)){
    .string_export(results = S4Vectors::metadata(se_new)$results$STRING[analysis], out_dir = out_dir)
    if (verbose) message("Results exported to '", file.path(out_dir, "STRING"), "'")
  }
  
  return(se_new)
  
}


# string_get_api_key.R
#'
#' Requests the STRING API key needed for the values/ranks (GSEA) analysis
#'
#' The key is free and anonymous, it does not expire and, according to STRING, it
#' is activated within 30 minutes. Request it only once and keep it safe.
#'
#' Parameters
#' @param string_url STRING address.
#'
#' @return the api key (character).

string_get_api_key <- function(string_url = "https://version-12-5.string-db.org"){
  
  #Requesting the key
  res <- .string_request(paste0(string_url, "/api/json/get_api_key"), pause = 0)
  if (res$status >= 400){
    .string_stop(res, "STRING get_api_key")
  }
  
  #Showing STRING's note (the key takes some time to be activated)
  out <- .parse_json(res$text)
  message(if (is.null(out$note)) "Key obtained" else out$note)
  
  return(out$api_key)
}


# Internal helpers
#'
#' Not exported. All the calls to STRING go through `.string_request()`.

#Sends a request to STRING (POST if there is a body, GET otherwise) and returns
#the HTTP status and the body as text. Errors are not raised here, so each
#caller can decide what to do with them (e.g. 404 when nothing is resolved)
.string_request <- function(url, body = NULL, query = NULL, pause = 1){
  
  #Building the request
  req <- httr2::request(url)
  req <- httr2::req_timeout(req, 600)
  req <- httr2::req_error(req, is_error = function(resp) FALSE)
  if (!is.null(query)){
    req <- do.call(httr2::req_url_query, c(list(req), query))
  }
  if (!is.null(body)){
    req <- do.call(httr2::req_body_form, c(list(req), body))
  }
  
  #Sending it
  resp <- httr2::req_perform(req)
  
  #STRING asks for 1 second between calls
  Sys.sleep(pause)
  
  return(list(status = httr2::resp_status(resp), text = httr2::resp_body_string(resp)))
}

#Stops with the HTTP status and the beginning of the answer of STRING
.string_stop <- function(res, what){
  stop(what, " failed (HTTP ", res$status, "): ", substr(res$text, 1, 300), call. = FALSE)
}

#Reads a tab-separated answer into a data.frame (NULL if the answer is empty)
.parse_tsv <- function(text){
  if (!nzchar(trimws(text))){
    return(NULL)
  }
  utils::read.delim(text = text, quote = "", comment.char = "",
                    stringsAsFactors = FALSE, check.names = FALSE)
}

#Reads a JSON answer into a list
.parse_json <- function(text){
  out <- jsonlite::fromJSON(text, simplifyVector = FALSE)
  
  #STRING answers with a list of one element
  if (is.null(names(out)) && length(out) >= 1){
    out <- out[[1]]
  }
  return(out)
}

#Current version of STRING (NA if it cannot be obtained)
.string_version <- function(string_url){
  out <- tryCatch({
    res <- .string_request(paste0(string_url, "/api/json/version"), pause = 0)
    .parse_json(res$text)$string_version
  }, error = function(e) NA_character_)
  if (is.null(out)) NA_character_ else out
}

#Maps identifiers to STRING identifiers (best match of each one), in chunks
.string_map_ids <- function(ids, species, string_url, caller_identity, chunk_size){
  
  #Removing empty and repeated identifiers, and splitting them in chunks
  ids <- unique(as.character(ids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  chunks <- split(ids, ceiling(seq_along(ids) / chunk_size))
  
  #One call per chunk; echo_query = 1 adds the input identifier to the output
  mapped <- lapply(chunks, function(x){
    res <- .string_request(paste0(string_url, "/api/tsv/get_string_ids"),
                           body = list(identifiers = paste(x, collapse = "\r"),
                                       species = species, echo_query = 1,
                                       caller_identity = caller_identity))
    
    #404: none of the identifiers of the chunk could be resolved
    if (res$status == 404){
      return(NULL)
    }
    if (res$status >= 400){
      .string_stop(res, "STRING get_string_ids")
    }
    .parse_tsv(res$text)
  })
  
  #If nothing could be mapped
  mapped <- do.call(rbind, mapped)
  if (is.null(mapped) || nrow(mapped) == 0){
    stop("None of the identifiers could be mapped to STRING (species ", species, ")")
  }
  
  #Keeping the input identifier, the STRING identifier and the common name
  mapped <- mapped[, intersect(c("queryItem", "stringId", "preferredName"), names(mapped)), drop = FALSE]
  return(mapped)
}

#ORA: calls the enrichment endpoint and returns its table (one row per term)
.string_run_ora <- function(ids, background_ids, species, string_url, caller_identity, extra){
  
  #Parameters; add_scores = 1 also returns strength and signal. Extra parameters
  #given by the user are added (and can override the previous ones)
  body <- c(list(identifiers = paste(ids, collapse = "\r"), species = species,
                 add_scores = 1, caller_identity = caller_identity), extra)
  
  #Custom background (only STRING identifiers are accepted)
  if (!is.null(background_ids)){
    body$background_string_identifiers <- paste(background_ids, collapse = "\r")
  }
  
  res <- .string_request(paste0(string_url, "/api/tsv/enrichment"), body = body)
  if (res$status >= 400){
    .string_stop(res, "STRING enrichment")
  }
  
  #An ORA without enriched terms is a valid result
  tab <- .parse_tsv(res$text)
  if (is.null(tab)){
    return(data.frame())
  }
  
  #Numeric columns
  num_cols <- intersect(c("number_of_genes", "number_of_genes_in_background",
                          "p_value", "fdr", "strength", "signal"), names(tab))
  for (col in num_cols){
    tab[[col]] <- as.numeric(tab[[col]])
  }
  return(tab)
}

#GSEA: submits the job, waits for it and downloads its results
.string_run_gsea <- function(values, species, api_key, ge_fdr, rank_direction, extra,
                             string_url, caller_identity, poll_interval, poll_timeout,
                             remove_job, verbose){
  
  #####################
  # SUBMITTING JOB
  #####################
  
  #Input: one "identifier<TAB>value" pair per line, without header
  pairs <- paste(values$id, format(values$value, digits = 10, scientific = FALSE, trim = TRUE), sep = "\t")
  
  #Parameters; ge_fdr and rank_direction are only sent if the user gives them
  body <- c(list(api_key = api_key, identifiers = paste(pairs, collapse = "\n"),
                 species = species, caller_identity = caller_identity), extra)
  if (!is.null(ge_fdr)){
    body$ge_fdr <- ge_fdr
  }
  if (!is.null(rank_direction)){
    body$ge_enrichment_rank_direction <- rank_direction
  }
  
  res <- .string_request(paste0(string_url, "/api/json/valuesranks_enrichment_submit"), body = body)
  if (res$status >= 400){
    .string_stop(res, "STRING valuesranks_enrichment_submit")
  }
  
  #If STRING rejects the job (e.g. invalid or not yet activated api key)
  sub <- .parse_json(res$text)
  if (identical(sub$status, "error") || is.null(sub$job_id)){
    stop("STRING rejected the job: ", if (is.null(sub$message)) res$text else sub$message, call. = FALSE)
  }
  job_id <- sub$job_id
  if (verbose) message("Job submitted: ", job_id)
  
  #####################
  # WAITING FOR JOB
  #####################
  
  #The job is queued in STRING, so its status is checked until it finishes
  start <- Sys.time()
  repeat{
    res <- .string_request(paste0(string_url, "/api/json/valuesranks_enrichment_status"),
                           query = list(api_key = api_key, job_id = job_id))
    if (res$status >= 400){
      .string_stop(res, "STRING valuesranks_enrichment_status")
    }
    st <- .parse_json(res$text)
    status <- if (is.null(st$status)) NA_character_ else st$status
    if (verbose) message("Job ", job_id, ": ", status, " - ", if (is.null(st$message)) "" else st$message)
    
    #Finished
    if (identical(status, "success")){
      break
    }
    
    #Failed
    if (status %in% c("failed", "error")){
      stop("STRING job ", job_id, " failed: ", st$message, call. = FALSE)
    }
    
    #Too long: the job stays in STRING, so it can be retrieved later
    if (as.numeric(difftime(Sys.time(), start, units = "mins")) > poll_timeout){
      stop("Timeout waiting for STRING job ", job_id, ". It is still in STRING: check it later ",
           "with valuesranks_enrichment_status", call. = FALSE)
    }
    
    #Waiting before checking again
    Sys.sleep(poll_interval)
  }
  
  #####################
  # DOWNLOADING RESULTS
  #####################
  
  #Table with all the enriched terms of all the categories
  res <- .string_request(st$download_url)
  if (res$status >= 400){
    .string_stop(res, "STRING download of the enrichment results")
  }
  tab <- .parse_tsv(res$text)
  if (is.null(tab)){
    tab <- data.frame()
  }
  
  #Optionally removing the job from the api key (the results stay accessible)
  if (remove_job){
    .string_request(paste0(string_url, "/api/json/valuesranks_enrichment_remove"),
                    query = list(api_key = api_key, job_id = job_id))
  }
  
  #Information of the job; network_id is what STRING needs to draw its figures
  job <- list(job_id = job_id,
              network_id = sub("^.*networkId=([^&]+).*$", "\\1", st$graph_url),
              creation_time = if (is.null(st$creation_time)) NA_character_ else st$creation_time,
              string_version = if (is.null(st$string_version)) NA_character_ else st$string_version,
              page_url = st$page_url,
              download_url = st$download_url,
              graph_url = st$graph_url)
  
  return(list(table = tab, job = job))
}

#Adds a result to metadata(se)$results$STRING and records its step
.string_store_result <- function(se, analysis, result, from, step_params, overwrite){
  
  se_new <- se
  se_new_metadata <- S4Vectors::metadata(se_new)
  step <- paste0("STRING_", analysis)
  
  #If results (or STRING) does not exist yet
  if (!("results" %in% names(se_new_metadata))){
    se_new_metadata$results <- list()
  }
  if (!("STRING" %in% names(se_new_metadata$results))){
    se_new_metadata$results$STRING <- list()
  }
  
  #If the result is replaced, its step is recorded again
  if (overwrite && step %in% names(se_new_metadata$steps)){
    se_new_metadata$steps[[step]] <- NULL
  }
  
  #Adding the result; the other analysis (if any) is kept
  se_new_metadata$results$STRING[[analysis]] <- result
  S4Vectors::metadata(se_new) <- se_new_metadata
  
  #Recording the step
  S4Vectors::metadata(se_new) <- add_steps(se = se_new, step = step, from = from, params = step_params)
  
  return(se_new)
}

#Writes the tables and the information of each analysis in out_dir/STRING
.string_export <- function(results, out_dir){
  
  #Creating the folder
  folder <- file.path(out_dir, "STRING")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  #Writes a table as TSV
  write_tsv <- function(x, name){
    utils::write.table(x, file.path(folder, name), sep = "\t", quote = FALSE,
                       row.names = FALSE, na = "")
  }
  
  for (a in names(results)){
    r <- results[[a]]
    
    #Results table and input used
    write_tsv(r$table, paste0(a, "_results.tsv"))
    write_tsv(r$input, paste0(a, "_input.tsv"))
    
    #Information needed to reproduce the analysis
    info <- c(paste("analysis:", a),
              paste("species:", r$species),
              paste("string_version:", r$string_version),
              paste("called_at:", r$called_at),
              paste("string_url:", r$params$string_url))
    
    #GSEA: the job and its links (the api key is not written)
    if (!is.null(r$job)){
      info <- c(info, paste("job_id:", r$job$job_id), paste("network_id:", r$job$network_id),
                paste("page_url:", r$job$page_url), paste("download_url:", r$job$download_url),
                paste("graph_url:", r$job$graph_url))
    }
    writeLines(info, file.path(folder, paste0(a, "_info.txt")))
  }
  
  invisible(folder)
}