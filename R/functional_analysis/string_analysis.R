# string_analysis.R
#
# STRING analysis for PROA.
# API documentation: https://string-db.org/help/api/

# Internal state used to throttle the calls to the STRING API
.string_env <- new.env(parent = emptyenv())


#' STRING analysis of proteins (ORA or GSEA input)
#'
#' Maps the proteins to STRING identifiers and, for every protein set, queries the
#' STRING API (functional enrichment, PPI enrichment, network image, ...). The
#' results are stored in `se_track` and returned together with it.
#'
#' Two kinds of input are accepted (`input_type`):
#' * `"dep"` (ORA): table of statistical results (one row per protein and comparison).
#'   The protein sets are built with `p_cutoff`, `logFC_cutoff` and `regulation`.
#' * `"gsea"`: a clusterProfiler `gseaResult`. It holds both the annotations with
#'   their significance (`@result`) and the proteins associated to each annotation
#'   (`@geneSets`). The protein sets are ALL the proteins of every selected `pathway`
#'   that were found in the data (`@geneList`), significant or not.
#'
#' Every call writes one step per comparison, named `STRING_ORA_<comparison>` or
#' `STRING_GSEA_<comparison>`. If that step already exists in `se_track` (same method
#' and same comparison), it is overwritten together with the results and plots it saved.
#'
#' @param data Table to analyse (data.frame for `"dep"`, `gseaResult` for `"gsea"`).
#'   Its attribute `se_track` (a SummarizedExperiment) holds the previous steps.
#' @param species NCBI/STRING taxon identifier (e.g. 9606 for human).
#' @param input_type `"dep"` (default) or `"gsea"`.
#' @param regulation One or several of `"upreg"`, `"downreg"`, `"reg"` (up and down
#'   together) and `"all"` (every protein found, without filtering). Default: `"reg"`
#'   for `"dep"` and `"all"` for `"gsea"` (the only value available for `"gsea"`).
#'   If several are given, all of them are run.
#' @param comparison For `"dep"`: comparisons to analyse (`NULL` = all of them).
#'   For `"gsea"`: name of the comparison the GSEA was carried out on (required).
#' @param pathway Only for `input_type = "gsea"`. Character vector with one or
#'   several pathways (matched against the `ID` and `Description` columns).
#' @param p_column Column with the p-value used to select proteins: `"adj.P.Val"`
#'   (default) or `"P.Value"`. Only for `"dep"`.
#' @param p_cutoff p-value threshold (proteins with p-value < `p_cutoff`). Only for `"dep"`.
#' @param logFC_cutoff Absolute log2 fold change threshold (|logFC| >= `logFC_cutoff`).
#'   Only for `"dep"`.
#' @param max_proteins Maximum number of proteins (the most significant ones) used
#'   for the network (image and table). The enrichments always use the whole set.
#' @param required_score STRING interaction score threshold (0-1000).
#' @param network_type `"functional"` (default) or `"physical"`.
#' @param fdr_cutoff Only functional terms with FDR <= `fdr_cutoff` are returned.
#' @param outputs Outputs to compute. Mapping is always returned. Default:
#'   `c("enrichment", "ppi_enrichment", "network_image")`. Optional:
#'   `"network_table"`, `"enrichment_figure"` and `"link"`.
#' @param network_image_format `"image"` (PNG, default), `"highres_image"` (PNG) or `"svg"`.
#' @param figure_category STRING category of the enrichment figure (e.g. `"Process"`,
#'   `"Function"`, `"Component"`, `"KEGG"`, `"RCTM"`, `"WikiPathways"`).
#' @param n_terms Number of terms shown in the enrichment figure (up to 100).
#' @param output_dir If not `NULL`, tables and images are also written there.
#' @param string_url STRING address. Production code should use a versioned one
#'   (e.g. `"https://version-12-5.string-db.org"`).
#' @param use_stable_address If `TRUE`, once the STRING version is known its stable
#'   address is used for the rest of the calls.
#' @param assay_from Assay of `se_track` on which the analysis is applied (only
#'   recorded in the step).
#' @param caller_identity Name that identifies the tool in the STRING API.
#'
#' @return A list with the STRING results (`[[comparison]][[regulation]]` for
#'   `"dep"`, `[[comparison]][[pathway]]` for `"gsea"`). The updated `se_track` is
#'   stored in the attribute `"se_track"`: `attr(string_res, "se_track")`.

string_analysis <- function(data,
                            species,
                            input_type = c("dep", "gsea"),
                            regulation = NULL,
                            comparison = NULL,
                            pathway = NULL,
                            p_column = "adj.P.Val",
                            p_cutoff = 0.05,
                            logFC_cutoff = 1,
                            max_proteins = 100,
                            required_score = 400,
                            network_type = "functional",
                            fdr_cutoff = 0.05,
                            outputs = c("enrichment", "ppi_enrichment", "network_image"),
                            network_image_format = "image",
                            figure_category = "Process",
                            n_terms = 10,
                            output_dir = NULL,
                            string_url = "https://string-db.org",
                            use_stable_address = TRUE,
                            assay_from = NULL,
                            caller_identity = "PROA"){
  
  ###############
  # CHECKING ARGS
  ###############
  
  # Arguments the user has explicitly set (used to warn about ignored ones)
  set_regulation <- !is.null(regulation)
  set_cutoffs    <- !missing(p_cutoff) || !missing(logFC_cutoff) || !missing(p_column)
  set_pathway    <- !is.null(pathway)
  
  if (missing(data) || is.null(data)){
    stop("'data' is missing")
  }
  
  if (missing(species) || !is.numeric(species) || length(species) != 1 ||
      is.na(species) || species <= 0 || species != round(species)){
    stop("'species' must be a single NCBI/STRING taxon identifier (e.g. 9606 for human)")
  }
  species <- as.integer(species)
  
  #If input_type was not chosen, the default is "dep"
  if (identical(input_type, c("dep", "gsea"))){
    input_type <- "dep"
  }
  if (!is.character(input_type) || length(input_type) != 1 || !(input_type %in% c("dep", "gsea"))){
    stop("'input_type' must be one of: 'dep', 'gsea'")
  }
  
  #If regulation was not chosen, the default is "reg" (dep) or "all" (gsea)
  if (is.null(regulation)){
    regulation <- if (input_type == "gsea") "all" else "reg"
  }
  valid_regulation <- c("upreg", "downreg", "reg", "all")
  if (!is.character(regulation) || anyNA(regulation) || !all(regulation %in% valid_regulation)){
    stop("'regulation' must be one or several of: ", paste(valid_regulation, collapse = ", "))
  }
  regulation <- unique(regulation)
  
  if (!is.character(p_column) || length(p_column) != 1 || !(p_column %in% c("adj.P.Val", "P.Value"))){
    stop("'p_column' must be one of: 'adj.P.Val', 'P.Value'")
  }
  .check_number(p_cutoff, "p_cutoff", lower = 0, upper = 1, lower_open = TRUE)
  .check_number(logFC_cutoff, "logFC_cutoff", lower = 0)
  .check_number(max_proteins, "max_proteins", lower = 2, integer = TRUE)
  .check_number(required_score, "required_score", lower = 0, upper = 1000)
  .check_number(fdr_cutoff, "fdr_cutoff", lower = 0, upper = 1, lower_open = TRUE)
  .check_number(n_terms, "n_terms", lower = 1, upper = 100, integer = TRUE)
  
  if (!is.character(network_type) || length(network_type) != 1 || !(network_type %in% c("functional", "physical"))){
    stop("'network_type' must be one of: 'functional', 'physical'")
  }
  
  valid_outputs <- c("enrichment", "ppi_enrichment", "network_image", "network_table",
                     "enrichment_figure", "link")
  if (!is.character(outputs) || anyNA(outputs) || !all(outputs %in% valid_outputs)){
    stop("'outputs' must be a subset of: ", paste(valid_outputs, collapse = ", "))
  }
  outputs <- unique(outputs)
  
  if (!is.character(network_image_format) || length(network_image_format) != 1 ||
      !(network_image_format %in% c("image", "highres_image", "svg"))){
    stop("'network_image_format' must be one of: 'image', 'highres_image', 'svg'")
  }
  
  valid_categories <- c("Process", "Function", "Component", "Keyword", "KEGG", "RCTM", "HPO",
                        "MPO", "DPO", "WPO", "ZPO", "FYPO", "GWAS", "Hallmark", "Pfam", "SMART",
                        "InterPro", "PMID", "NetworkNeighborAL", "COMPARTMENTS", "TISSUES",
                        "DISEASES", "WikiPathways")
  if (!is.character(figure_category) || length(figure_category) != 1 || !(figure_category %in% valid_categories)){
    stop("'figure_category' must be one of: ", paste(valid_categories, collapse = ", "))
  }
  
  if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1 || is.na(output_dir))){
    stop("'output_dir' must be NULL or a single path")
  }
  if (!is.character(string_url) || length(string_url) != 1 || !grepl("^https?://", string_url)){
    stop("'string_url' must be a single URL starting with http:// or https://")
  }
  if (!is.logical(use_stable_address) || length(use_stable_address) != 1 || is.na(use_stable_address)){
    stop("'use_stable_address' must be TRUE or FALSE")
  }
  if (!is.character(caller_identity) || length(caller_identity) != 1 || !nzchar(caller_identity)){
    stop("'caller_identity' must be a single non-empty string")
  }
  
  #####################
  # CHECKING INPUT DATA
  #####################
  
  #se_track travels as an attribute of the data
  se_track <- attr(data, "se_track", exact = TRUE)
  if (is.null(se_track)){
    stop("'se_track' not found: 'data' must carry it as attr(data, \"se_track\")")
  }
  if (!methods::is(se_track, "SummarizedExperiment")){
    stop("'se_track' must be a SummarizedExperiment object")
  }
  
  detected_type <- .detect_input_type(data)
  
  if (is.na(detected_type)){
    stop("The input data is neither statistical results ('Protein.IDs', 'Comparison', 'logFC' ",
         "and the p-value columns) nor a GSEA result ('gseaResult' object)")
  }
  #The declared type must agree with the real content of the data
  if (detected_type != input_type){
    stop("'input_type' is '", input_type, "' but the data looks like a '", detected_type, "' input")
  }
  
  if (input_type == "dep"){
    
    required_cols <- c("Protein.IDs", "Comparison", "logFC", p_column)
    if (!all(required_cols %in% names(data))){
      stop("Missing columns in the data: ",
           paste(setdiff(required_cols, names(data)), collapse = ", "))
    }
    
    if (set_pathway){
      warning("'pathway' is only used when input_type = 'gsea': it will be ignored")
      pathway <- NULL
    }
    
    available_comparisons <- unique(as.character(data$Comparison))
    if (is.null(comparison)){
      comparison <- available_comparisons
    } else {
      if (!is.character(comparison) || anyNA(comparison)){
        stop("'comparison' must be a character vector")
      }
      if (!all(comparison %in% available_comparisons)){
        stop("Comparison(s) not found in the data: ",
             paste(setdiff(comparison, available_comparisons), collapse = ", "))
      }
      comparison <- unique(comparison)
    }
    
  } else {
    
    #The annotations with their significance and the proteins of each annotation are needed
    if (!isS4(data) || !all(c("result", "geneSets", "geneList") %in% methods::slotNames(data))){
      stop("input_type = 'gsea' needs the 'gseaResult' object (slots 'result', 'geneSets' and ",
           "'geneList'), not only the table of results: the proteins of each pathway are in 'geneSets'")
    }
    
    #Only "all" makes sense here: the whole pathway is analysed, significant proteins or not
    if (!identical(regulation, "all")){
      stop("For input_type = 'gsea' only regulation = 'all' is available (all the proteins of ",
           "the pathway found in the data)")
    }
    
    if (is.null(comparison) || !is.character(comparison) || length(comparison) != 1 ||
        is.na(comparison) || !nzchar(comparison)){
      stop("'comparison' must be a single name (the comparison the GSEA was carried out on) ",
           "when input_type = 'gsea'")
    }
    
    if (set_cutoffs){
      warning("'p_column', 'p_cutoff' and 'logFC_cutoff' are only used when input_type = 'dep': ",
              "they will be ignored")
    }
    
    gsea_df <- .gsea_to_df(data)
    for (col in c("ID", "Description")){
      if (!(col %in% names(gsea_df))){
        gsea_df[[col]] <- NA_character_
      }
    }
    if (!("ID" %in% names(.gsea_to_df(data)))){
      stop("The GSEA result needs the column 'ID' (it is the name of the gene sets in 'geneSets')")
    }
    
    #pathway is mandatory (and only meaningful) for GSEA inputs
    if (is.null(pathway)){
      stop("'pathway' is required when input_type = 'gsea'")
    }
    if (!is.character(pathway) || anyNA(pathway) || !all(nzchar(pathway))){
      stop("'pathway' must be a character vector without NA or empty values")
    }
    pathway <- unique(pathway)
    
    pathway_found <- vapply(pathway, function(p){
      any(gsea_df$ID == p, na.rm = TRUE) || any(gsea_df$Description == p, na.rm = TRUE)
    }, logical(1))
    if (!all(pathway_found)){
      stop("Pathway(s) not found in the GSEA result (in 'ID' nor 'Description'): ",
           paste(pathway[!pathway_found], collapse = ", "))
    }
    
    #ID of every selected pathway, and its proteins must exist in geneSets
    pathway_ids <- vapply(pathway, function(p){
      row <- which(gsea_df$ID == p | gsea_df$Description == p)
      if (length(row) > 1){
        warning("Pathway '", p, "' appears ", length(row), " times in the GSEA result: the first one is used")
      }
      as.character(gsea_df$ID[row[1]])
    }, character(1))
    gene_sets <- methods::slot(data, "geneSets")
    if (!all(pathway_ids %in% names(gene_sets))){
      stop("Pathway(s) without proteins in 'geneSets': ",
           paste(pathway[!(pathway_ids %in% names(gene_sets))], collapse = ", "))
    }
  }
  
  #######################
  # BUILDING PROTEIN SETS
  #######################
  
  units <- list()
  
  if (input_type == "dep"){
    
    data$.acc <- .first_accession(data$Protein.IDs)
    data <- data[!is.na(data$.acc), , drop = FALSE]
    
    if ("all" %in% regulation){
      # FIX ME: con regulation = "all" el conjunto es igual al fondo (todas las proteinas
      # cuantificadas), asi que el enriquecimiento de STRING frente a ese fondo no es informativo.
      message("regulation = 'all' uses every quantified protein as the set: its functional ",
              "enrichment against the same background is not informative")
    }
    
    for (cmp in comparison){
      
      cmp_df <- data[as.character(data$Comparison) == cmp, , drop = FALSE]
      cmp_df <- cmp_df[!is.na(cmp_df$logFC) & !is.na(cmp_df[[p_column]]), , drop = FALSE]
      
      #Background: every protein quantified in the comparison
      background <- unique(cmp_df$.acc)
      
      #Ranking: most significant first, ties by the largest |logFC|
      cmp_df <- cmp_df[order(cmp_df[[p_column]], -abs(cmp_df$logFC)), , drop = FALSE]
      significant <- cmp_df[cmp_df[[p_column]] < p_cutoff & abs(cmp_df$logFC) >= logFC_cutoff, , drop = FALSE]
      
      for (reg in regulation){
        
        selected <- switch(reg,
                           upreg   = significant[significant$logFC > 0, , drop = FALSE],
                           downreg = significant[significant$logFC < 0, , drop = FALSE],
                           reg     = significant,
                           all     = cmp_df)
        
        units[[length(units) + 1]] <- list(name = paste("STRING_ORA", .safe_name(cmp), reg, sep = "_"),
                                           step = paste("STRING_ORA", .safe_name(cmp), sep = "_"),
                                           comparison = cmp,
                                           regulation = reg,
                                           pathway = NA_character_,
                                           ids = unique(selected$.acc),
                                           background = background)
      }
    }
    
  } else {
    
    gene_list <- methods::slot(data, "geneList")
    gsea_background <- unique(names(gene_list))
    
    for (pw in pathway){
      
      # FIX ME: los IDs de geneSets/geneList son los del tipo de ID con el que se hizo el GSEA
      # (UniProt o simbolos). STRING resuelve ambos, pero no se pueden mezclar tipos en un set.
      pw_proteins <- intersect(gene_sets[[pathway_ids[[pw]]]], gsea_background)
      
      #Ranking: largest |ranking metric| first
      # FIX ME: el criterio para quedarse con las max_proteins de la red en GSEA es |geneList|.
      pw_proteins <- pw_proteins[order(-abs(gene_list[pw_proteins]))]
      
      units[[length(units) + 1]] <- list(name = paste("STRING_GSEA", .safe_name(comparison), .safe_name(pw), sep = "_"),
                                         step = paste("STRING_GSEA", .safe_name(comparison), sep = "_"),
                                         comparison = comparison,
                                         regulation = "all",
                                         pathway = pw,
                                         ids = pw_proteins,
                                         background = gsea_background)
    }
  }
  
  #Sets with less than 2 proteins cannot be analysed (STRING would expand a single protein by 10)
  skipped <- character(0)
  keep <- vapply(units, function(u) length(u$ids) >= 2, logical(1))
  for (u in units[!keep]){
    warning("Set '", u$name, "' has less than 2 proteins: skipped")
    skipped <- c(skipped, u$name)
  }
  units <- units[keep]
  
  if (length(units) == 0){
    stop("There are no protein sets with at least 2 proteins to analyse")
  }
  
  unit_names <- vapply(units, function(u) u$name, character(1))
  if (anyDuplicated(unit_names)){
    stop("Different comparisons/pathways produce the same name once cleaned: ",
         paste(unique(unit_names[duplicated(unit_names)]), collapse = ", "))
  }
  
  ###########################
  # CHECKING PREVIOUS RESULTS
  ###########################
  
  #Previous steps of the same method and comparison are overwritten, but anything else that
  #already uses the names must stop the analysis before calling the API
  se_check <- se_track
  for (step in unique(vapply(units, function(u) u$step, character(1)))){
    se_check <- .remove_string_step(se_check, step)
  }
  se_metadata <- S4Vectors::metadata(se_check)
  clashes <- c(intersect(unit_names, names(se_metadata$results)),
               intersect(c(paste0(unit_names, "_network"), paste0(unit_names, "_enrichment_figure")),
                         names(se_metadata$plots)))
  if (length(clashes) > 0){
    stop("These results/plots already exist in 'se_track' and do not belong to a previous ",
         "STRING step: ", paste(clashes, collapse = ", "))
  }
  
  ################
  # STRING VERSION
  ################
  
  string_version <- .string_request_tsv(string_url, "version", list(caller_identity = caller_identity))
  # FIX ME: las columnas string_version y stable_address las confirma un cliente de terceros
  # (rbioapi), no la documentacion oficial. Si no hay "stable_address" se sigue con string_url.
  if (use_stable_address && "stable_address" %in% names(string_version) &&
      nrow(string_version) > 0 && grepl("^https?://", string_version$stable_address[1])){
    string_url <- sub("/+$", "", string_version$stable_address[1])
  }
  message("STRING address: ", string_url)
  
  #######################
  # MAPPING TO STRING IDS
  #######################
  
  # Every protein (sets and backgrounds) is mapped once, and reused in every set
  all_ids <- unique(c(unlist(lapply(units, function(u) u$ids)),
                      unlist(lapply(units, function(u) u$background))))
  message("Mapping ", length(all_ids), " identifiers to STRING...")
  mapping <- .string_map_ids(all_ids, species, string_url, caller_identity)
  
  if (nrow(mapping) == 0){
    stop("None of the identifiers could be mapped to STRING (is 'species' = ", species, " correct?)")
  }
  
  #################
  # QUERYING STRING
  #################
  
  step_store <- list()
  string_res <- list()
  
  for (u in units){
    
    message("Analysing '", u$name, "' (", length(u$ids), " proteins)...")
    
    #Mapped proteins of the set, keeping the ranking
    mapped_u <- mapping[mapping$queryItem %in% u$ids, , drop = FALSE]
    mapped_u <- mapped_u[order(match(mapped_u$queryItem, u$ids)), , drop = FALSE]
    ids_all <- unique(mapped_u$stringId)
    
    if (length(ids_all) < 2){
      warning("Set '", u$name, "' has less than 2 proteins mapped to STRING: skipped")
      skipped <- c(skipped, u$name)
      next
    }
    
    ids_net <- utils::head(ids_all, max_proteins)
    if (length(ids_all) > length(ids_net)){
      message("  The network uses the ", length(ids_net), " first proteins of ", length(ids_all))
    }
    
    ids_background <- NULL
    if (!is.null(u$background)){
      ids_background <- unique(mapping$stringId[mapping$queryItem %in% u$background])
      ids_background <- union(ids_background, ids_all)
    }
    
    unit_out <- tryCatch(
      .string_query_set(ids_all = ids_all, ids_net = ids_net, ids_background = ids_background,
                        species = species, outputs = outputs, string_url = string_url,
                        required_score = required_score, network_type = network_type,
                        fdr_cutoff = fdr_cutoff, network_image_format = network_image_format,
                        figure_category = figure_category, n_terms = n_terms,
                        caller_identity = caller_identity),
      error = function(e){
        warning("Set '", u$name, "' failed and was skipped: ", conditionMessage(e))
        NULL
      })
    
    if (is.null(unit_out)){
      skipped <- c(skipped, u$name)
      next
    }
    
    unit_res <- c(list(mapping = mapped_u,
                       unmapped = setdiff(u$ids, mapped_u$queryItem),
                       n_proteins = c(input = length(u$ids), mapped = length(ids_all),
                                      network = length(ids_net),
                                      background = length(ids_background))),
                  unit_out$results,
                  unit_out$plots)
    
    if (!is.null(output_dir)){
      .string_save_files(unit_out, name = u$name, output_dir = output_dir,
                         network_image_format = network_image_format)
    }
    
    #What goes to se_track: tables as a result, images as plots
    step_store[[u$step]]$comparison <- u$comparison
    step_store[[u$step]]$results[[u$name]] <- c(list(mapping = mapped_u, unmapped = unit_res$unmapped),
                                                unit_out$results)
    if (!is.null(unit_out$plots$network_image)){
      step_store[[u$step]]$plots[[paste0(u$name, "_network")]] <- unit_out$plots$network_image
    }
    if (!is.null(unit_out$plots$enrichment_figure)){
      step_store[[u$step]]$plots[[paste0(u$name, "_enrichment_figure")]] <- unit_out$plots$enrichment_figure
    }
    
    if (input_type == "dep"){
      string_res[[u$comparison]][[u$regulation]] <- unit_res
    } else {
      string_res[[u$comparison]][[u$pathway]] <- unit_res
    }
  }
  
  if (length(step_store) == 0){
    stop("No protein set could be analysed with STRING")
  }
  
  ####################
  # SAVING IN se_track
  ####################
  
  se_new <- se_track
  
  params_used <- list(species = species, input_type = input_type,
                      method = if (input_type == "dep") "ORA" else "GSEA",
                      regulation = regulation,
                      pathway = if (input_type == "gsea") pathway else NULL,
                      p_column = p_column, p_cutoff = p_cutoff, logFC_cutoff = logFC_cutoff,
                      max_proteins = max_proteins, required_score = required_score,
                      network_type = network_type, fdr_cutoff = fdr_cutoff, outputs = outputs,
                      string_url = string_url, string_version = string_version,
                      skipped = skipped, date = Sys.time())
  
  for (step in names(step_store)){
    
    #Same method and same comparison: the previous step is overwritten, it must not fail
    if (step %in% names(S4Vectors::metadata(se_new)$steps)){
      message("Overwriting the previous step '", step, "' of 'se_track'")
    }
    se_new <- .remove_string_step(se_new, step)
    
    for (name in names(step_store[[step]]$results)){
      se_new <- add_results(se = se_new, new_result = step_store[[step]]$results[[name]],
                            transformation = name, record_step = FALSE)
    }
    for (name in names(step_store[[step]]$plots)){
      se_new <- add_plots(se = se_new, new_plot = step_store[[step]]$plots[[name]],
                          plot = name, record_step = FALSE)
    }
    
    #The saved names are recorded to be able to remove them if the step is overwritten
    params_step <- c(params_used,
                     list(comparison = step_store[[step]]$comparison,
                          saved = list(results = names(step_store[[step]]$results),
                                       plots = names(step_store[[step]]$plots))))
    
    S4Vectors::metadata(se_new) <- add_steps(se = se_new, step = step,
                                             from = assay_from, params = params_step)
  }
  
  ###########
  # RETURNING
  ###########
  
  attr(string_res, "se_track") <- se_new
  
  return(string_res)
}


################################################################################
# INTERNAL FUNCTIONS
################################################################################

# Checks a single number
.check_number <- function(x, name, lower = -Inf, upper = Inf, lower_open = FALSE, integer = FALSE){
  
  if (!is.numeric(x) || length(x) != 1 || is.na(x)){
    stop("'", name, "' must be a single number")
  }
  if (x < lower || x > upper || (lower_open && x == lower)){
    stop("'", name, "' must be ", if (lower_open) ">" else ">=", " ", lower,
         if (is.finite(upper)) paste0(" and <= ", upper) else "")
  }
  if (integer && x != round(x)){
    stop("'", name, "' must be an integer")
  }
  invisible(TRUE)
}


# Name without characters that are problematic in names (spaces, slashes...)
.safe_name <- function(x){
  gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x))
}


# First UniProt accession of every protein group ("P1;P2;P3" -> "P1")
.first_accession <- function(x){
  # FIX ME: de un protein group solo me quedo con el primer acceso. Ver
  # checking_protgroup_vs_uniprotids.csv para decidir si es lo correcto. Los sufijos de
  # isoforma (P12345-2) no se tocan porque no he verificado como los trata STRING.
  x <- trimws(sub(";.*$", "", as.character(x)))
  x[!nzchar(x)] <- NA_character_
  x
}


# Real type of the input data ("dep", "gsea" or NA)
.detect_input_type <- function(x){
  
  if (isS4(x) && all(c("result", "geneSets", "geneList") %in% methods::slotNames(x))){
    return("gsea")
  }
  if (is.data.frame(x)){
    if (all(c("NES", "core_enrichment") %in% names(x))){
      return("gsea")
    }
    if (all(c("Protein.IDs", "Comparison", "logFC") %in% names(x))){
      return("dep")
    }
  }
  NA_character_
}


# GSEA result table as data.frame (slot "result" of the gseaResult)
.gsea_to_df <- function(x){
  if (isS4(x)){
    return(as.data.frame(methods::slot(x, "result"), stringsAsFactors = FALSE))
  }
  as.data.frame(x, stringsAsFactors = FALSE)
}


# Proteins of the ranked list of the GSEA (NULL if it is not available)
.gsea_background <- function(x){
  if (isS4(x) && methods::.hasSlot(x, "geneList")){
    bg <- names(methods::slot(x, "geneList"))
    if (length(bg) > 0){
      return(unique(bg))
    }
  }
  NULL
}


# Waits (at least) one second between calls, as requested by STRING
.string_wait <- function(min_interval = 1){
  last <- .string_env$last_call
  if (!is.null(last)){
    elapsed <- as.numeric(difftime(Sys.time(), last, units = "secs"))
    if (elapsed < min_interval){
      Sys.sleep(min_interval - elapsed)
    }
  }
  invisible(NULL)
}


# POST request to the STRING API. Returns the httr2 response
.string_request <- function(string_url, output_format, method, params, ok_status = 200L){
  
  .string_wait()
  
  request_url <- paste(sub("/+$", "", string_url), "api", output_format, method, sep = "/")
  params <- params[!vapply(params, is.null, logical(1))]
  
  req <- httr2::request(request_url)
  req <- httr2::req_user_agent(req, "PROA")
  req <- do.call(httr2::req_body_form, c(list(req), params))
  req <- httr2::req_retry(req, max_tries = 3,
                          is_transient = function(resp) httr2::resp_status(resp) %in% c(429L, 500L, 502L, 503L, 504L))
  req <- httr2::req_error(req, is_error = function(resp) FALSE)
  
  resp <- httr2::req_perform(req)
  .string_env$last_call <- Sys.time()
  
  if (!(httr2::resp_status(resp) %in% ok_status)){
    stop("STRING API '", method, "' returned status ", httr2::resp_status(resp), ": ",
         substr(httr2::resp_body_string(resp), 1, 200))
  }
  resp
}


# TSV response as data.frame (empty data.frame if there is no content)
.string_parse_tsv <- function(resp){
  txt <- httr2::resp_body_string(resp)
  if (!nzchar(trimws(txt))){
    return(data.frame())
  }
  utils::read.delim(text = txt, sep = "\t", quote = "", comment.char = "",
                    stringsAsFactors = FALSE, check.names = FALSE)
}


# POST request whose response is a TSV table
.string_request_tsv <- function(string_url, method, params, ok_status = 200L){
  resp <- .string_request(string_url, "tsv", method, params, ok_status = ok_status)
  if (!(httr2::resp_status(resp) %in% 200L)){
    return(data.frame())
  }
  .string_parse_tsv(resp)
}


# Maps identifiers (UniProt accessions, gene names...) to STRING identifiers
.string_map_ids <- function(ids, species, string_url, caller_identity){
  
  # FIX ME: no he encontrado en la documentacion el maximo de identificadores por llamada a
  # get_string_ids, asi que se manda por bloques de 1000 (1 llamada por segundo).
  chunk_size <- 1000
  chunks <- split(ids, ceiling(seq_along(ids) / chunk_size))
  
  mapped <- lapply(chunks, function(chunk){
    # STRING answers 404 when none of the identifiers can be resolved
    .string_request_tsv(string_url, "get_string_ids",
                        list(identifiers = paste(chunk, collapse = "\r"), species = species,
                             echo_query = 1, caller_identity = caller_identity),
                        ok_status = c(200L, 404L))
  })
  mapped <- do.call(rbind, mapped[vapply(mapped, nrow, integer(1)) > 0])
  
  if (is.null(mapped)){
    return(data.frame(queryItem = character(0), stringId = character(0), stringsAsFactors = FALSE))
  }
  if (!all(c("queryItem", "stringId") %in% names(mapped))){
    stop("Unexpected response of STRING 'get_string_ids'")
  }
  mapped[!duplicated(mapped$queryItem), , drop = FALSE]
}


# Image of the response: grob for PNG, text for SVG; the raw content is kept
.string_image <- function(resp, format){
  
  if (format == "svg"){
    return(list(plot = httr2::resp_body_string(resp), raw = httr2::resp_body_raw(resp)))
  }
  raw <- httr2::resp_body_raw(resp)
  # FIX ME: el grob se guarda tal cual en se_track (necesita png y grid). Si prefieres otro
  # objeto para los plots (p. ej. ggplot2 o la imagen cruda) se cambia solo aqui.
  list(plot = grid::rasterGrob(png::readPNG(raw), interpolate = TRUE), raw = raw)
}


# All the STRING queries for one protein set
.string_query_set <- function(ids_all, ids_net, ids_background, species, outputs, string_url,
                              required_score, network_type, fdr_cutoff, network_image_format,
                              figure_category, n_terms, caller_identity){
  
  #################
  # PREPARING QUERY
  #################
  
  collapse_all <- paste(ids_all, collapse = "\r")
  collapse_net <- paste(ids_net, collapse = "\r")
  # FIX ME: la documentacion dice que los IDs de background se separan con "%0d". Comprobar
  # con una llamada real que se aplica (number_of_genes_in_background debe cambiar).
  collapse_bg <- if (is.null(ids_background)) NULL else paste(ids_background, collapse = "%0d")
  
  results <- list()
  plots <- list()
  raw <- list()
  
  #######################
  # FUNCTIONAL ENRICHMENT
  #######################
  
  if ("enrichment" %in% outputs){
    results$enrichment <- .string_request_tsv(
      string_url, "enrichment",
      list(identifiers = collapse_all, species = species, add_scores = 1, max_fdr = fdr_cutoff,
           background_string_identifiers = collapse_bg, caller_identity = caller_identity))
  }
  
  ################
  # PPI ENRICHMENT
  ################
  
  if ("ppi_enrichment" %in% outputs){
    results$ppi_enrichment <- .string_request_tsv(
      string_url, "ppi_enrichment",
      list(identifiers = collapse_all, species = species, required_score = required_score,
           background_string_identifiers = collapse_bg, caller_identity = caller_identity))
  }
  
  #########
  # NETWORK
  #########
  
  if ("network_table" %in% outputs){
    results$network_table <- .string_request_tsv(
      string_url, "network",
      list(identifiers = collapse_net, species = species, required_score = required_score,
           network_type = network_type, caller_identity = caller_identity))
  }
  
  if ("network_image" %in% outputs){
    resp <- .string_request(string_url, network_image_format, "network",
                            list(identifiers = collapse_net, species = species,
                                 required_score = required_score, network_type = network_type,
                                 hide_disconnected_nodes = 1, caller_identity = caller_identity))
    img <- .string_image(resp, network_image_format)
    plots$network_image <- img$plot
    raw$network_image <- img$raw
  }
  
  if ("link" %in% outputs){
    link <- .string_request_tsv(
      string_url, "get_link",
      list(identifiers = collapse_net, species = species, required_score = required_score,
           network_type = network_type, hide_disconnected_nodes = 1,
           caller_identity = caller_identity))
    results$link <- if ("url" %in% names(link) && nrow(link) > 0) link$url[1] else NA_character_
  }
  
  ###################
  # ENRICHMENT FIGURE
  ###################
  
  if ("enrichment_figure" %in% outputs){
    # FIX ME: enrichmentfigure no documenta el parametro de background, por lo que la figura
    # usa el proteoma completo y puede no coincidir con la tabla de enrichment.
    resp <- .string_request(string_url, "image", "enrichmentfigure",
                            list(identifiers = collapse_all, species = species,
                                 category = figure_category, number_of_term_shown = n_terms,
                                 max_fdr = fdr_cutoff, graph_type = "dotplot",
                                 caller_identity = caller_identity))
    img <- .string_image(resp, "image")
    plots$enrichment_figure <- img$plot
    raw$enrichment_figure <- img$raw
  }
  
  list(results = results, plots = plots, raw = raw)
}


# Writes the tables and the images of one protein set
.string_save_files <- function(unit_out, name, output_dir, network_image_format){
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (table in c("enrichment", "ppi_enrichment", "network_table")){
    if (!is.null(unit_out$results[[table]])){
      utils::write.table(unit_out$results[[table]],
                         file.path(output_dir, paste0(name, "_", table, ".tsv")),
                         sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
  
  if (!is.null(unit_out$raw$network_image)){
    extension <- if (network_image_format == "svg") "svg" else "png"
    writeBin(unit_out$raw$network_image, file.path(output_dir, paste0(name, "_network.", extension)))
  }
  if (!is.null(unit_out$raw$enrichment_figure)){
    writeBin(unit_out$raw$enrichment_figure, file.path(output_dir, paste0(name, "_enrichment_figure.png")))
  }
  invisible(NULL)
}


# Removes a STRING step of se_track together with the results and plots it saved
.remove_string_step <- function(se, step){
  
  se_metadata <- S4Vectors::metadata(se)
  old_step <- se_metadata$steps[[step]]
  
  if (is.null(old_step)){
    return(se)
  }
  
  for (name in old_step$params$saved$results){
    se_metadata$results[[name]] <- NULL
  }
  for (name in old_step$params$saved$plots){
    se_metadata$plots[[name]] <- NULL
  }
  se_metadata$steps[[step]] <- NULL
  
  S4Vectors::metadata(se) <- se_metadata
  se
}