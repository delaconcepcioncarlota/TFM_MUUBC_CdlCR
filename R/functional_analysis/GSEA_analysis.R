# GSEA_analysis.R

#' @param data List with the elements data (all the proteins identified) 
#' and se_track (SummarizedExperiment).
#' @param comparison Comparison(s) on which the GSEA will be carried out
#' @param ontology One or more of "GO", "KEGG", "MKEGG", "WP" and "PC"
#' @param subontology Subontologies of GO: "BP", "MF" and/or "CC"
#' @param specie Species of the data
#' @param keyType_GO Identifier used to match the ranking with the GO annotation
#' @param keyType_KEGG Identifier used to match the ranking with KEGG: "uniprot" or "symbol"
#' @param PvalCutOff Cut-off of the adjusted p-value 
#' @param adjPvalMethod Method to adjust the p-values
#' @param ranking_method Column used to rank the proteins: "logFC" (default), "P.Value", "adj.P.Val" or "signed_Pval".
#' Just the ranking depends on it, genes and proteins keep the same scores.
#' @param multi_gene What is done with the rows with several gene names (get_gene_ranking)
#' @param multi_protein What is done with the protein groups with several accessions (get_gene_ranking)
#' @param repeated_genes What is done with the identifiers that appear several times (get_gene_ranking)
#' @param TERM2GENE Dataset of genes associated to terms. NULL as default, it is obtained from the annotation. 
#' @param TERM2NAME Dataset of names associated to the terms. NULL as default
#' @param kegg_link,kegg_list Files downloaded from KEGG (link/pathway/<org> and list/pathway/<org>). NULL as default
#' @param ... Other parameters passed to clusterProfiler::GSEA (minGSSize, maxGSSize, nPerm, eps, method...)
#' 
#' @return The same list given in data, with the results saved in metadata(se_track)$results
#' 
#' @export
GSEA_analysis <- function(data, comparison, ontology, subontology = c("BP", "MF", "CC"), 
                          specie, keyType_GO, keyType_KEGG = "uniprot",
                          PvalCutOff, adjPvalMethod, 
                          ranking_method = "logFC", multi_gene = "first", 
                          multi_protein = "split", repeated_genes = "MAX",
                          TERM2GENE = NULL, TERM2NAME = NULL, 
                          kegg_link = NULL, kegg_list = NULL, ...){
  
  ######################
  # CHECKING PARAMETERS
  ######################
  
  data_name <- deparse(substitute(data))[1]
  
  # Data should have $data and $se_track
  if (!is.list(data) || !all(c("data", "se_track") %in% names(data))){
    stop(data_name, " must be a list with the elements data and se_track", call. = FALSE)
  }
  if (!inherits(data$se_track, "SummarizedExperiment")){
    stop(data_name, "$se_track have to be an object of SummarizedExperiment class", call. = FALSE)
  }
  if (!is.data.frame(data$data)){
    stop(data_name, "$data have to be a data.frame. It is a ", class(data$data)[1], call. = FALSE)
  }
  
  # Comparison should appear on data$data$Comparison
  comparisons <- data$data$Comparison
  # All() because comparison can have several values
  if (!all(comparison %in% comparisons)){
    stop("Not valid comparison(s): ", paste(setdiff(comparison, comparisons), 
                                            collapse = ", "), call. = FALSE)
  }
  
  # $data should have all proteins which are identified, regardless of the significance and the FC
  # (the GSEA needs the ranking of all of them)
  original_df <- SummarizedExperiment::assay(data$se_track, SummarizedExperiment::assayNames(data$se_track)[1])
  
  for (comp in comparison){
    if (!(nrow(original_df[original_df$Comparison == comp, ]) == nrow(data$data[data$data$Comparison == comp, ]))){
      stop("Loaded data should have same dimensions as the original 
           data (ideally all identified proteins).", call. = FALSE)
    }
  }
  
  # Ontology should be %in% c("GO", "KEGG", "MKEGG", "WP", "PC")
  if (!all(ontology %in% c("GO", "KEGG", "MKEGG", "WP", "PC"))){
    stop("Ontology ", paste(ontology, collapse = ", "), " is not valid. 
         One of GO, KEGG, MKEGG, WP and PC is supported.", call. = FALSE)
  }
  
  # Subontology should be %in% c("BP", "MF", "CC")
  if ("GO" %in% ontology){
    if (!all(subontology %in% c("BP", "MF", "CC"))){
      stop("Subontology ", paste(subontology, collapse = ", "), " for GO annotation is not supported.", call. = FALSE)
    }
  }
  
  # keyType of KEGG: the ranking can be named with proteins or with genes
  if (any(c("KEGG", "MKEGG") %in% ontology)){
    if (!(length(keyType_KEGG) == 1 && keyType_KEGG %in% c("uniprot", "symbol"))){
      stop("keyType_KEGG should be uniprot or symbol", call. = FALSE)
    }
  }
  # keyType_GO depends on the GO annotation so, it will be checked when it is obtained
  
  # PvalCutOff should be positive
  if (PvalCutOff < 0){
    stop("CutOff should be positive", call. = FALSE)
  }
  
  # adjPvalMethod is controled by clusterProfiler::GSEA, so, does not be checked here
  
  # The ranking method
  if (!(ranking_method %in% c("logFC", "P.Value", "adj.P.Val", "signed_Pval"))){
    stop(ranking_method, " not in logFC, P.Value, adj.P.Val, signed_Pval", call. = FALSE)
  }
  
  # TERM2GENE should have at least two columns
  if (!is.null(TERM2GENE) && ncol(TERM2GENE) < 2){
    stop("TERM2GENE should have at least 2 columns", call. = FALSE)
  }
  
  # TERM2NAME should have just 2 columns
  if (!is.null(TERM2NAME) && ncol(TERM2NAME) != 2){
    stop("TERM2NAME should have just 2 columns", call. = FALSE)
  }
  
  # A TERM2GENE given directly belongs to one annotation
  if (!is.null(TERM2GENE) && (length(ontology) != 1 || ("GO" %in% ontology && length(subontology) != 1))){
    stop("TERM2GENE given directly can only be used with one ontology (and one subontology)", call. = FALSE)
  }
  
  # The other params will not be checked because they will pass to GSEA function and it manages it
  
  #########
  # SPECIE
  #########
  
  # If specie does not appear on each annotation DBs lists, 
  # an ortholog should be searched and notificated with a message
  
  # For GO
  if ("GO" %in% ontology){
    in_go <- go_species(specie)
    if (is.null(in_go)){
      warning("The specie ", specie, " was not founded on GO annotation dataset. ",
              "An ortholog will be searched", call. = FALSE)
    }
  }
  
  # For KEGG and MKEGG
  in_kegg <- NULL
  if ("KEGG" %in% ontology | "MKEGG" %in% ontology){
    in_kegg <- kegg_species(specie)
    if (is.null(in_kegg)){
      warning("The specie ", specie, " was not founded on KEGG or MKEGG annotation dataset. ",
              "An ortholog will be searched", call. = FALSE)
    }
  }
  
  # For WP
  if ("WP" %in% ontology){
    in_wp <- wp_species(specie)
    if (is.null(in_wp)){
      warning("The specie ", specie, " was not founded on WikiPathways annotation dataset. ",
              "An ortholog will be searched", call. = FALSE)
    }
  }
  
  # For PC (only Homo sapiens data)
  if ("PC" %in% ontology){
    if (specie != "Homo sapiens"){
      if (length(ontology) == 1){
        # If just PC annotation is given, the analysis can not be carry out
        stop("PC annotation analysis just can be carry out with Homo sapiens", call. = FALSE)
      } else {
        # If there are more annotations, a warning is shown and other annotations will be analyzed
        warning("The specie ", specie, " is not valid for Pathway Commons ",
                "annotation db. Only Homo sapiens is supported.", call. = FALSE)
        ontology <- setdiff(ontology, "PC")
      }
    }
  }
  
  ##########
  # RANKING
  ##########
  
  # The ranking only depends on the column of ranking_method: the data are ordered by it and the genes 
  # and the proteins keep the same scores. It is the same for every annotation, so all the comparisons 
  # are ranked once and saved in the SE object. If the SE object already has it, that one is used.
  saved_ranking <- S4Vectors::metadata(data$se_track)$results$gene_ranking
  
  if (is.null(saved_ranking)){
    tmp_ranking <- tryCatch(get_gene_ranking(data, ranking_method = ranking_method, 
                                             multi_gene = multi_gene, 
                                             multi_protein = multi_protein,
                                             repeated_genes = repeated_genes),
                            error = function (e) e)
    if (inherits(tmp_ranking, "error")){
      stop("The ranking could not be obtained: ", conditionMessage(tmp_ranking), call. = FALSE)
    }
    
    rankings      <- tmp_ranking$data
    data$se_track <- tmp_ranking$se_track
  } else {
    rankings <- saved_ranking
    
    used_method <- vapply(comparison, function (cc){
      m <- rankings[[cc]]$ranking_info$ranking_method
      if (is.null(m)) NA_character_ else m
    }, character(1))
    
    if (anyNA(used_method) || any(used_method != ranking_method)){
      stop("The ranking saved in ", data_name, "$se_track does not have all the comparisons ",
           "or it was made with another ranking_method", call. = FALSE)
    }
    message("The ranking saved in ", data_name, "$se_track is used")
  }
  
  ######################
  # ENRICHMENT ANALYSIS
  ######################
  
  # Ortholog search and conversion is realized on find_ortholog function (inside .get_annotation)
  
  for (onto in ontology){
    
    subs    <- if (onto == "GO") subontology else NA_character_
    keyType <- switch(onto, "GO" = keyType_GO, "KEGG" = keyType_KEGG, "MKEGG" = keyType_KEGG, NULL)
    
    for (subont in subs){
      
      # The annotation does not depend on the comparison: it is obtained once
      annot <- .get_annotation(onto = onto, subont = subont, specie = specie, keyType = keyType, 
                               data = data, TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME, 
                               kegg_link = kegg_link, kegg_list = kegg_list, kegg_info = in_kegg)
      
      # If there are more than one comparision to analyze
      for (comp in comparison){
        result <- .run_gsea(ranking_comp = rankings[[comp]], annot = annot, comp = comp, 
                            annotation = onto, subont = subont, se_track = data$se_track, 
                            pvalueCutoff = PvalCutOff, pAdjustMethod = adjPvalMethod, ...)
        
        # The se_track is updated each iteration to avoid lost the previous results 
        data$se_track <- result$se_track
      }
    }
  }
  
  return(data)
}


# Internal function -> to obtain the annotation (TERM2GENE and TERM2NAME) of the given annotation db.
# It returns the same structure for every annotation. If the species is not on the annotation db, 
# the ortholog is searched and the annotation of the ortholog is obtained

.get_annotation <- function(onto, subont = NA_character_, specie, keyType, data, 
                            TERM2GENE = NULL, TERM2NAME = NULL, 
                            kegg_link = NULL, kegg_list = NULL, kegg_info = NULL){
  
  ###############
  # CHECKING ARGS
  ###############
  stopifnot(onto %in% c("GO", "KEGG", "MKEGG", "WP", "PC"),
            is.character(specie), length(specie) == 1)
  
  # FIX ME: the annotations that are not implemented yet, each one will have its own block like KEGG
  if (onto == "MKEGG"){
    # get_kegg_geneset only gives pathways, not modules
    stop("GSEA for MKEGG is not implemented yet", call. = FALSE)
  }
  if (onto %in% c("GO", "WP", "PC")){
    stop("GSEA for ", onto, " is not implemented yet", call. = FALSE)
  }
  
  ######
  # KEGG
  ######
  
  # Identifier of TERM2GENE which is compared with the ranking
  id <- c(uniprot = "protein", symbol = "symbol")[[keyType]]
  
  ## TERM2GENE given directly
  if (!is.null(TERM2GENE)){
    
    if (all(c("term", "gene") %in% names(TERM2GENE))){
      t2g <- TERM2GENE[, c("term", "gene")]
    } else if ("term" %in% names(TERM2GENE) && id %in% names(TERM2GENE)){
      # The output of get_kegg_geneset()
      t2g <- kegg_term2gene(TERM2GENE, id = id)
    } else {
      t2g <- stats::setNames(TERM2GENE[, 1:2], c("term", "gene"))
    }
    
    t2n <- if (!is.null(TERM2NAME)) TERM2NAME else attr(TERM2GENE, "TERM2NAME")
    
    return(list(TERM2GENE = t2g, TERM2NAME = if (is.null(t2n)) NA else t2n, id = id,
                info = attr(TERM2GENE, "geneset_info"), orth = NULL, organism = specie))
  }
  
  ## The code of the organism on KEGG
  .kegg_code <- function (sp_info, sp_name){
    if (is.null(sp_info)) return(NA_character_)
    sp_info$kegg_code[tolower(sp_info$specie) == tolower(sp_name)][1]
  }
  org_name <- specie
  org_code <- .kegg_code(kegg_info, specie)
  
  ## If the species is not on KEGG, the ortholog which conserves more genes is used
  orth <- NULL
  if (is.na(org_code)){
    message("The specie ", specie, " is not on KEGG. Searching orthologs")
    
    orth <- find_ortholog(data = data, species = specie, annotation_db = "KEGG")
    if (is.null(orth)){
      stop("No ortholog with KEGG annotation was found for ", specie, call. = FALSE)
    }
    
    # The orthologs are searched with gene symbols
    if (id != "symbol"){
      warning("The orthologs are searched with gene symbols, keyType is changed to symbol", call. = FALSE)
      id <- "symbol"
    }
    
    org_name <- orth$orth_candidate
    org_code <- .kegg_code(kegg_species(org_name), org_name)
    
    # The files of another species would not be valid
    if (!is.null(kegg_link) || !is.null(kegg_list)){
      warning("kegg_link and kegg_list are ignored, they belong to ", specie, call. = FALSE)
      kegg_link <- NULL
      kegg_list <- NULL
    }
  }
  
  ## KEGG pathways. If kegg_link is NULL they are downloaded, TERM2NAME is in an attribute
  # FIX ME: check that conv_method = "uniprot_ws" works with species different from human
  T2G <- get_kegg_geneset(organism_code = org_code, 
                          kegg_link = kegg_link, 
                          kegg_list = kegg_list, 
                          id_type = id, 
                          conv_method = "uniprot_ws")
  
  t2g <- kegg_term2gene(T2G, id = id)
  t2n <- if (!is.null(TERM2NAME)) TERM2NAME else attr(T2G, "TERM2NAME")
  
  list(TERM2GENE = t2g, TERM2NAME = if (is.null(t2n)) NA else t2n, id = id, 
       info = attr(T2G, "geneset_info"), orth = orth, organism = org_name)
}


# Internal function -> GSEA for any annotation. It uses the ranking named with the identifier of the annotation

.run_gsea <- function(ranking_comp, annot, comp, annotation, subont = NA_character_, se_track, 
                      pvalueCutoff, pAdjustMethod, ...){
  
  ###############
  # CHECKING ARGS
  ###############
  stopifnot(is.list(ranking_comp), is.list(annot), is.character(comp), length(comp) == 1,
            all(c("TERM2GENE", "TERM2NAME", "id") %in% names(annot)))
  
  ########################
  # RANKING OF THE ID USED
  ########################
  
  ranking <- if (annot$id == "protein") ranking_comp$ranking_protein else ranking_comp$ranking
  if (is.null(ranking)){
    stop("The ranking of ", comp, " has not ", annot$id, " identifiers. ",
         "Check that the data have the column Protein.IDs and run get_gene_ranking again", call. = FALSE)
  }
  
  ###########
  # ORTHOLOGS
  ###########
  
  # The ranking has the genes of the ortholog
  if (!is.null(annot$orth)){
    in_col   <- intersect(c("input_gene", "Gene.Names"), colnames(annot$orth$orth_df))[1]
    out_col  <- intersect(c("Orth.Gene.Names", "ortholog_gene"), colnames(annot$orth$orth_df))[1]
    gene_map <- stats::setNames(annot$orth$orth_df[[out_col]], annot$orth$orth_df[[in_col]])
    
    ranking <- ranking[names(ranking) %in% names(gene_map)]
    names(ranking) <- unname(gene_map[names(ranking)])
  }
  
  ###########################
  # COMPARING PROTEIN OR GENE
  ###########################
  
  t2g <- unique(annot$TERM2GENE[!is.na(annot$TERM2GENE$gene), ])
  
  if (length(intersect(t2g$gene, names(ranking))) == 0){
    stop("No identifier of the ranking matches TERM2GENE (", annot$id, ")", call. = FALSE)
  }
  
  # The ranking has to be a numeric vector, sorted in decreasing order, with unique names
  ranking <- ranking[!is.na(ranking) & !is.na(names(ranking))]
  if (anyDuplicated(names(ranking))){
    stop("The ranking has repeated identifiers", call. = FALSE)
  }
  ranking <- sort(ranking, decreasing = TRUE)
  
  ######
  # GSEA
  ######
  
  analysis <- clusterProfiler::GSEA(geneList = ranking,
                                    TERM2GENE = t2g,
                                    TERM2NAME = annot$TERM2NAME,
                                    pvalueCutoff = pvalueCutoff, 
                                    pAdjustMethod = pAdjustMethod, 
                                    ...)
  
  #####################
  # SAVING IN SE OBJECT
  #####################
  
  res_name <- .res_names(method = "GSEA", annot = annotation, 
                         specification = if (is.na(subont)) NULL else subont,
                         comparison = comp,
                         ortholog = !is.null(annot$orth), 
                         ortholog_sp = if (is.null(annot$orth)) NULL else annot$organism)
  
  # Adding GSEA result to SE object metadata (the step is recorded with the same name)
  se_new <- add_results(se = se_track,
                        new_result = analysis,
                        transformation = res_name,
                        from = "gene_ranking",
                        params = list(comparison = comp,
                                      annotation = annotation,
                                      subontology = subont,
                                      organism = annot$organism,
                                      identifier = annot$id,
                                      n_genes_ranked = length(ranking),
                                      n_terms = length(unique(t2g$term)),
                                      pvalueCutoff = pvalueCutoff,
                                      pAdjustMethod = pAdjustMethod,
                                      annotation_source = if (is.null(annot$orth)) annotation else paste0("orthology:", annot$organism),
                                      loss_rate = if (is.null(annot$orth)) 0 else annot$orth$loss_rate,
                                      geneset_info = annot$info,
                                      ranking_info = ranking_comp$ranking_info))
  
  # Returning GSEA result and SE object
  list(data = analysis, 
       se_track = se_new)
}