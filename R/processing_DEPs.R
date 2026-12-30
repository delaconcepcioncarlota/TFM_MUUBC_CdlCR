# processing_DEPs.R

#' Process the differentially expressed proteins
#'
#' Takes the table returned by a loading function (NADIA, Spectronaut or generic), saves the DEPs as the assay `DEPs` of its
#' `se_track` and removes the rows without a valid identification (see `multi_gene`).
#'
#' @param loaded_data Differentially expressed proteins to be loaded in order to make a functional analysis
#' @param data_type Where the protein quantification data was obtained: `"NADIA"`, `"spectronaut"` or `"generic"` (data loaded with
#'   `loading_generic_DEPs()`). It has to match the name of the assay created by the loading function.
#' @param pattern_profiler If pattern profiler is already done (`FALSE` as default)
#' @param multi_gene What to do with the rows of one protein (accession) with several genes: 
#' 
#'  * `"drop"` (default) removes them.
#'  * `"first"` keeps the protein with its first gene (the table keeps only that gene), and 
#'   all its genes are saved in the se_track as the result `1prot2multigene`. 
#'  
#'  A protein group (several accessions) is kept only if all its accessions match exactly
#'  the same gene, and then only its first accession is kept; otherwise it is removed, and so are the rows without gene name
#' 
#' @return A data.frame with the differentially expressed proteins. The SummarizedExperiment is in its attribute `se_track`, with the
#'   new assay `DEPs`, the report of the removed rows in `metadata(se_track)$identification` and, if there are proteins with several
#'   genes, their genes in `metadata(se_track)$results[["1prot2multigene"]]`.
#' 
#' @export
processing_DEPs <- function (loaded_data,
                             data_type = NULL,
                             pattern_profiler = FALSE,
                             multi_gene = c("drop", "first")){
  
  #####################
  # CHECKING PARAMETERS
  #####################
  
  # Check that data type is given and is correct
  if (is.null(data_type) || !tolower(data_type) %in% c("nadia", "spectronaut", "generic")) {
    stop("Data type must be indicated: 'NADIA', 'spectronaut' or 'generic'")
  }
  
  multi_gene <- match.arg(multi_gene)

  if (!is.data.frame(loaded_data)){
    stop("loaded_data must be the table given by a loading function, with the SummarizedExperiment in its attribute se_track")
  }
  se_track <- .get_se(loaded_data, "loaded_data")
  
  #####################
  # EXTRACTING DEPs
  #####################
  
  # For any loading method DEPs
  if (data_type %in% assayNames(se_track)){
    
    DEPs_data <- assay(se_track, data_type)
    
    se_track <- add_assays(se = se_track, from = data_type, 
                           to = "DEPs", new_matrix = DEPs_data, 
                           params = list("data_type" = data_type,
                                         "pattern_profiler" = pattern_profiler))
    
    if (pattern_profiler == TRUE){
      # FIX ME: Check on 20261209 (with NADIA)
      raw <- S4Vectors::metadata(se_track)$raw_data
      
      if (is.null(raw$pattern_profiler)){
        stop("The loaded data has not the pattern profile carried out")
      }
      
      se_track <- add_results(se = se_track, 
                              new_result = raw$pattern_profiler, 
                              transformation = "pattern_profiler", 
                              from = "NADIA", 
                              params = if (is.null(raw$parameters)) NULL 
                              else raw$parameters[raw$parameters$step == "pattern_profiler", ])
    }
  }
  
  else {
    stop("The loaded data has no assay called '", data_type, "'. Use the data_type of the loading function you used ('NADIA', 'spectronaut' or 'generic').")
  }
  
  #####################
  # IDENTIFICATION
  #####################
  
  # A protein group is kept only if all its accessions match exactly the same gene (with its first accession), otherwise it is removed
  # (also other rows which don't pass the manage_identification requirements)
  # With multi_gene = "first", a protein with one accession and several genes is kept with its first gene; all its genes are saved in the se_track (1prot2multigene)
  DEPs_result <- .manage_identification(.set_se(DEPs_data, se_track), multi_gene = multi_gene)
  
  # Returning differentially expressed proteins (the table, with the SE object in its attribute se_track)
  return(DEPs_result)
  
}
