# summary_helpers.R
#
# Internal functions used by the template of the html report (inst/template/summary.Rmd). They prepare the data
# (they do not write html, except the message of the ortholog), so the template only has to show them.
# They only read se_track without modifying it. They are not exported. 

############
# ORTHOLOGS
############

# Information about the ortholog used in the analysis, read from the steps of the results shown.
#
# `steps`: metadata(se_track)$steps.
# `enr_index`: data.frame of the results shown (columns `name` and `db`, and `ontology` for GO; see parse_enrichment_names()).
#
# Returns a list with:
#  - any:     TRUE if some result shown used an ortholog (`ortholog_sp` in the step of the result)
#  - by_db:   data.frame (db, species) with the ortholog of the databases that used one (NULL if none)
#  - species: unique ortholog species of the results shown
#  - message: html (alert) that says which species was used instead of the one of the data (NULL if no result used an ortholog)
#  - table:   data.frame (Annotation, Species of the data, Ortholog species, Taxonomic level) with one row per annotation, without the
#             columns without information (NULL if the steps of the results have no ortholog species)
.report_orthologs <- function(steps, enr_index){

  # Collapses a field into one text, NA if it is empty
  one_txt <- function(x){
    x <- unique(as.character(unlist(x)))
    x <- x[!is.na(x) & nzchar(x)]

    if (length(x) == 0) NA_character_ 
    else paste(x, collapse = ", ")
  }

  #######################
  # ORTHOLOG BY DATABASE
  #######################
  # One row per database, so only the databases that really used an ortholog are mentioned
  by_db <- do.call(rbind, lapply(unique(enr_index$name), function(nm){
    sp <- one_txt(steps[[nm]]$params$ortholog_sp)
    if (is.na(sp)) return(NULL)
    data.frame(db = enr_index$db[enr_index$name == nm][1], species = sp, stringsAsFactors = FALSE)
  }))
  if (!is.null(by_db)) by_db <- unique(by_db)
  species <- if (is.null(by_db)) character(0) 
             else unique(by_db$species)

  ##########
  # MESSAGE
  ##########
  # Species of the data (species_input) and the most similar one with annotation in all the databases required (ortholog_sp)
  message <- NULL
  if (length(species) > 0){

    # Steps of the results that used an ortholog
    used <- unique(enr_index$name[vapply(enr_index$name, function(nm) !is.na(one_txt(steps[[nm]]$params$ortholog_sp)), logical(1))])

    # Species of one field of those steps, in italics
    collapse_sp <- function(field){
      x <- unique(unlist(lapply(used, function(nm) steps[[nm]]$params[[field]])))
      x <- x[!is.na(x) & nzchar(x)]
      if (length(x) == 0) NA_character_ 
      else paste0("<em>", htmltools::htmlEscape(x), "</em>", collapse = ", ")
    }
    sp_input <- collapse_sp("species_input")
    sp_orth  <- collapse_sp("ortholog_sp")

    message <- paste0(
      "<div class='alert alert-info'>", # Opening warning cell
      if (is.na(sp_input)) "The species of the data" 
      else paste0("The species of the data (", sp_input, ")"),
      " has no annotation in all the databases required for the functional enrichment, so the most similar organism with annotation in all of them",
      if (is.na(sp_orth)) "" 
      else paste0(", ", sp_orth, ","),
      " was searched and used to carry out the enrichment analysis.</div>\n")
  }

  ######################
  # TABLE BY ANNOTATION
  ######################
  # Name shown for each annotation (GO with its subontology)
  label_ann <- function(i) ifelse(enr_index$db[i] == "GO", paste0("GO-", enr_index$ontology[i]), enr_index$db[i])

  # One row per result that used an ortholog
  tab <- do.call(rbind, lapply(seq_len(nrow(enr_index)), function(i){
    p  <- steps[[enr_index$name[i]]]$params
    sp <- one_txt(p$ortholog_sp)
    if (is.na(sp)) return(NULL)

    # Taxonomic level at which the ortholog was found
    lv <- tryCatch(if (is.data.frame(p$tax_level) && "rank" %in% names(p$tax_level)) one_txt(p$tax_level$rank) else NA_character_,
                   error = function(e) NA_character_)
    data.frame(Annotation = label_ann(i), `Species of the data` = one_txt(p$species_input), `Ortholog species` = sp,
               `Taxonomic level` = lv, check.names = FALSE, stringsAsFactors = FALSE)
  }))
  if (!is.null(tab)){
    tab <- unique(tab)
    # The columns without any information are not shown
    tab <- tab[, colSums(!is.na(tab)) > 0, drop = FALSE]
  }

  #########
  # RETURN
  #########
  list(any = length(species) > 0, by_db = by_db,
       species = species, message = message, table = tab)
}

######################
# COMPARISON NAMES
######################

# Removes the ortholog species from the end of a name ("<comparison>_Homo_sapiens" -> "<comparison>").
#
# `x`: name of the comparison.
# `species`: ortholog species (text with spaces, as saved in `ortholog_sp`; it can be NULL or NA).
.report_strip_species <- function(x, species){

  # Species are written with underscores at the end of the name
  for (sp in unique(species[!is.na(species) & nzchar(species)])){
    suffix <- paste0("_", gsub(" ", "_", sp, fixed = TRUE))
    if (!is.null(x) && endsWith(x, suffix)) x <- substr(x, 1, nchar(x) - nchar(suffix))
  }
  x
}

# Selects the results of the comparisons asked, given with or without the ortholog species at the end.
#
# `enr_index`: data.frame of the results (columns `name` and `comparison`; see parse_enrichment_names()).
# `comparison`: names of the comparisons asked.
# `steps`: metadata(se_track)$steps.
#
# Returns a logical vector with one value per row of `enr_index`.
.report_comparison_match <- function(enr_index, comparison, steps){

  # Name of each comparison without the ortholog species
  clean <- vapply(seq_len(nrow(enr_index)), function(i){
    sp <- unique(unlist(steps[[enr_index$name[i]]]$params$ortholog_sp))
    .report_strip_species(enr_index$comparison[i], sp)
  }, character(1))

  enr_index$comparison %in% comparison | clean %in% comparison
}

# Removes the results of the original species when the same annotation of the same comparison has a result of the ortholog species.
# The enrichment cannot be made on a species without annotation, so only the result saved for the ortholog is shown.
#
# `enr_index`: data.frame of the results (columns `name`, `analysis`, `db`, `ontology` and `comparison`; see parse_enrichment_names()).
# `steps`: metadata(se_track)$steps.
#
# Returns a logical vector with one value per row of `enr_index` (TRUE: the result is kept).
.report_keep_ortholog <- function(enr_index, steps){
  if (nrow(enr_index) == 0) return(logical(0))

  # Ortholog species of each result ("" if it was made with the species of the data)
  sp <- vapply(enr_index$name, function(nm){
    x <- unique(as.character(unlist(steps[[nm]]$params$ortholog_sp)))
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) "" else x[1]
  }, character(1))

  # Annotation and comparison (without the species) of each result
  clean <- vapply(seq_len(nrow(enr_index)), function(i) .report_strip_species(enr_index$comparison[i], sp[i]), character(1))
  key   <- paste(enr_index$analysis, enr_index$db, ifelse(is.na(enr_index$ontology), "", enr_index$ontology), clean, sep = "|")

  # The results of the data species are dropped only where there is a result of an ortholog
  sp != "" | !(key %in% key[sp != ""])
}

###############
# VENN DIAGRAM
###############

# Draws the Venn diagram of the proteins of the enriched terms only with the annotations that can be used. The ones that have at least
# one enriched term and, in these terms, at least one protein of `DEPs`. The diagram fails when some annotation has no
# terms (or its terms have no proteins of the data), so they are checked before calling enrichment_venn() function.
#
# `results`: named list of enrichResult / gseaResult objects (all the annotations of one comparison).
# `DEPs`, `comparison`: see enrichment_venn() function.
# `ortholog`, `steps`: only needed when the enrichment was made with an ortholog species.
#   `ortholog` is metadata(se_track)$results$ortholog_accessions (columns `Ortholog.Protein.IDs`, `Ortholog.Gene.Names` and `Ortholog.EntrezID`,
#   and `Comparison` and `Change` to select the proteins) and `steps` is metadata(se_track)$steps.
#   If the steps of `results` have `ortholog_sp`, the proteins compared are the ones of the ortholog species, taken from `ortholog` instead of `DEPs`.
# `min_sets`, `max_sets`: number of annotations that the diagram needs (the limits of venn_plot()).
# `...`: other arguments of enrichment_venn() (`interactive`, `max_items`, `click`, `title`...).
#
# Returns a list with:
#  - venn:     the list returned by enrichment_venn() (NULL if the diagram could not be made)
#  - used:     names of the results used
#  - left_out: names of the results not used (without enriched terms or without proteins of the data in them)
#  - reason:   text that says why `venn` is NULL (NULL if the diagram was made)
#  - error:    TRUE if the diagram could not be made because of an error (FALSE if there are only not enough annotations)
.report_venn <- function(results, DEPs, comparison = NULL, ortholog = NULL, steps = NULL, min_sets = 2, max_sets = 7, ...){

  # Results are handled by position, so the original names are kept to report which ones were used
  orig_names <- names(results)
  out <- function(venn = NULL, used = integer(0), reason = NULL, error = FALSE){
    list(venn = venn, used = orig_names[used], left_out = orig_names[setdiff(seq_along(orig_names), used)],
         reason = reason, error = error)
  }

  ####################
  # ORTHOLOG PROTEINS
  ####################
  # Species of the ortholog used in the enrichment of these results
  species <- unique(unlist(lapply(orig_names, function(nm) steps[[nm]]$params$ortholog_sp)))
  species <- species[!is.na(species) & nzchar(species)]
  args    <- list(...)

  # The proteins to compare are the ones of the ortholog species, so they are taken from the ortholog table
  if (length(species) > 0 && is.null(ortholog)){
    return(out(reason = "The Venn diagram could not be made: the table of ortholog proteins was not found in the results of the se_track", error = TRUE))
  }
  if (length(species) > 0){

    ortholog   <- as.data.frame(ortholog)
    needed_col <- c("Ortholog.Protein.IDs", "Ortholog.Gene.Names", "Ortholog.EntrezID")
    if (!all(needed_col %in% names(ortholog))){
      return(out(reason = paste0("The Venn diagram could not be made: the ortholog table needs the columns ",
                                 paste(needed_col, collapse = ", ")), error = TRUE))
    }

    # Name of the comparison without the species at the end
    clean <- .report_strip_species(comparison, species)

    # Significant proteins of the comparison that have an ortholog
    sel <- !is.na(ortholog$Ortholog.Protein.IDs)
    if ("Comparison" %in% names(ortholog) && !is.null(comparison)) sel <- sel & ortholog$Comparison %in% c(clean, comparison)
    if ("Change" %in% names(ortholog)) sel <- sel & ortholog$Change %in% c("Up", "Down")
    DEPs <- ortholog[sel, , drop = FALSE]
    if (nrow(DEPs) == 0){
      return(out(reason = "The Venn diagram could not be made: there are no significant proteins with ortholog in this comparison", error = TRUE))
    }

    # The identifiers of the ortholog species replace the ones of the data
    DEPs$Protein.IDs <- DEPs$Ortholog.Protein.IDs
    DEPs$Gene.Names  <- DEPs$Ortholog.Gene.Names
    DEPs$EntrezID    <- DEPs$Ortholog.EntrezID

    # The comparison is removed from the names of the sets, as enrichment_venn() does, because the proteins are already selected
    if (!is.null(comparison)){
      suffix <- paste0("_", comparison)
      has    <- endsWith(names(results), suffix)
      names(results)[has] <- substr(names(results)[has], 1, nchar(names(results)[has]) - nchar(suffix))
    }
    if (is.null(args$title)) args$title <- paste0("Proteins in enriched terms", if (!is.null(clean)) paste0(": ", clean))
    comparison <- NULL
  }

  # Calls enrichment_venn() with the proteins and the comparison already prepared
  call_venn <- function(res, ...){
    do.call(enrichment_venn, c(list(res, DEPs = DEPs, comparison = comparison), list(...)))
  }

  #######################
  # CHECKING ANNOTATIONS
  #######################
  # Annotations with at least one enriched term
  with_terms <- vapply(results, function(r) nrow(as.data.frame(r)) > 0, logical(1))
  kept <- which(with_terms)

  # Annotations with at least one protein of the data in their terms (probe without the interactive widget)
  if (length(kept) >= min_sets){
    probe <- tryCatch(call_venn(results[kept]), error = function(e) e)
    if (inherits(probe, "error")){
      return(out(used = kept, reason = paste0("The Venn diagram could not be made: ", conditionMessage(probe)), error = TRUE))
    }
    set_cols <- setdiff(names(probe$proteins), c("ID", "Gene.Names", "n_sets"))
    if (length(set_cols) == length(kept)){
      kept <- kept[colSums(probe$proteins[, set_cols, drop = FALSE]) > 0]
    }
  }

  # The diagram needs a minimum and a maximum of annotations
  n_used <- length(kept)
  if (n_used < min_sets || n_used > max_sets){
    return(out(used = kept, reason = paste0(
      "The Venn diagram needs between ", min_sets, " and ", max_sets,
      " annotations with proteins in enriched terms and there are ", n_used, ".")))
  }

  ###############
  # DRAWING VENN
  ###############
  # Diagram with the annotations that can be used
  venn <- tryCatch(do.call(call_venn, c(list(results[kept]), args)), error = function(e) e)
  if (inherits(venn, "error")){
    return(out(used = kept, reason = paste0("The Venn diagram could not be made: ", conditionMessage(venn)), error = TRUE))
  }
  if (is.null(venn$plot)){
    return(out(used = kept, reason = "The Venn diagram could not be made.", error = TRUE))
  }

  out(venn = venn, used = kept)
}

#################################
# bubblePlot OF TERMS BY COMPARISON
#################################

# Results of one analysis and GO subontology, with the ortholog species they were made with.
#
# `enr_index`, `analysis`, `subontology`, `steps`: see .report_bubblePlot() function.
#
# Returns the rows of `enr_index` with two new columns: `species` (ortholog species of the result, empty if none was used) and
# `label` (name of that species, or the species of the data if no ortholog was used).
.report_bubblePlot_rows <- function(enr_index, analysis = "ORA", subontology = "BP", steps = NULL){

  # Only the results of this analysis and subontology
  prefix <- paste0(analysis, "_GO_", subontology, "_")
  rows   <- enr_index[enr_index$analysis == analysis & startsWith(enr_index$name, prefix), , drop = FALSE]
  if (nrow(rows) == 0) return(rows)

  # Species used in each result
  txt <- function(x){
    x <- unique(as.character(unlist(x)))
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) "" else paste(x, collapse = ", ")
  }
  rows$species <- vapply(rows$name, function(nm) txt(steps[[nm]]$params$ortholog_sp), character(1))
  rows$label   <- vapply(seq_len(nrow(rows)), function(i){
    if (nzchar(rows$species[i])) return(rows$species[i])
    sp <- txt(steps[[rows$name[i]]]$params$species_input)
    if (nzchar(sp)) sp else "species of the data"
  }, character(1))
  rows
}

# Species groups with at least two comparisons, so there is something to compare in their bubblePlot.
# Results made with different species (for example the ortholog and the original one) are never in the same bubblePlot.
#
# Returns a data.frame (species, label), one row per group (zero rows if there is no bubblePlot to draw).
.report_bubblePlot_groups <- function(enr_index, analysis = "ORA", subontology = "BP", steps = NULL){
  rows <- .report_bubblePlot_rows(enr_index, analysis, subontology, steps)
  if (nrow(rows) == 0) return(data.frame(species = character(0), label = character(0), stringsAsFactors = FALSE))
  n    <- table(rows$species[!duplicated(rows[, c("species", "comparison")])])
  rows <- rows[!duplicated(rows$species) & rows$species %in% names(n)[n >= 2], c("species", "label"), drop = FALSE]
  rownames(rows) <- NULL
  rows
}

# Data of the bubblePlot of the enriched terms of one GO subontology in the done comparisons, for one type of analysis.
#
# `enr_index`: data.frame of the results shown (columns `name`, `analysis` and `comparison`; see parse_enrichment_names()).
# `results`: metadata(se_track)$results.
# `analysis`: "ORA" or "GSEA". Only the results of this analysis are used, so ORA and GSEA are never compared.
# `subontology`: GO subontology ("BP", "MF" or "CC").
# `n_terms`: number of terms taken from each comparison (the ones with the lowest adjusted p-value). The bubblePlot has the union of them.
# `max_chars`: maximum number of characters of the label of a term (the whole description is in the tooltip).
# `steps`: metadata(se_track)$steps. It is used to know the ortholog species of each result and to remove it from the name of the comparisons.
# `species`: ortholog species of the results to use ("" for the ones made without ortholog; see .report_bubblePlot_groups()). NULL uses all of them.
#
# The results used are the ones whose name starts with "<analysis>_GO_<subontology>_" (for example "ORA_GO_BP_"), whatever follows the name
# of the comparison (for example the ortholog species).
#
# Returns NULL if there are not at least two comparisons with enriched terms. If not, a list with:
#  - comparisons: names of the comparisons (columns of the plot). All the comparisons with a result are kept, also the ones without enriched terms
#  - terms:       data.frame (ID, Description, label) of the terms (rows of the plot), from the most to the least significant
#  - cells:       data.frame with one row per term and comparison (x, y, comparison, ID, Description, p.adjust, size, value). `value` is
#                 -log10(p.adjust) and `size` the number of genes of the term (`Count` in ORA, `setSize` in GSEA). Both are NA where the
#                 term is not enriched in that comparison
#  - empty:       names of the comparisons without enriched terms (empty columns of the plot)
.report_bubblePlot <- function(enr_index, results, analysis = "ORA", subontology = "BP", n_terms = 10, max_chars = 70, steps = NULL, species = NULL){

  ####################
  # SELECTING RESULTS
  ####################
  # One result per comparison, only of this analysis, subontology and species
  rows <- .report_bubblePlot_rows(enr_index, analysis, subontology, steps)
  if (!is.null(species)) rows <- rows[rows$species == species, , drop = FALSE]
  rows <- rows[!duplicated(rows$comparison), , drop = FALSE]
  if (nrow(rows) < 2) return(NULL)

  # Terms of each result ordered by significance

  tabs <- lapply(rows$name, function(nm){
    r <- results[[nm]]
    if (is.null(r)) return(NULL)
    d <- as.data.frame(r)
    if (!all(c("ID", "Description", "p.adjust") %in% names(d))) return(NULL)
    d$size <- if ("Count" %in% names(d)) as.numeric(d$Count) else if ("setSize" %in% names(d)) as.numeric(d$setSize) else NA_real_
    d[order(d$p.adjust), c("ID", "Description", "p.adjust", "size"), drop = FALSE]
  })

  # Name of each comparison without the ortholog species, if one was used
  labels <- vapply(seq_len(nrow(rows)), function(i){
    sp <- unique(unlist(steps[[rows$name[i]]]$params$ortholog_sp))
    .report_strip_species(rows$comparison[i], sp)
  }, character(1))
  names(tabs) <- labels
  tabs <- Filter(Negate(is.null), tabs)
  # At least two comparisons with enriched terms are needed, but the comparisons without terms stay as empty columns
  if (sum(vapply(tabs, nrow, integer(1)) > 0) < 2) return(NULL)

  ##################
  # SELECTING TERMS
  ##################
  # The most significant terms of each comparison (the union of them) and their descriptions
  ids  <- unique(unlist(lapply(tabs, function(d) utils::head(as.character(d$ID), n_terms))))
  desc <- vapply(ids, function(i){
    for (d in tabs){ k <- match(i, d$ID); if (!is.na(k)) return(as.character(d$Description[k])) }
    NA_character_
  }, character(1))

  # Significance of a term in a comparison, NA if it is not enriched there
  value <- function(i, d){
    k <- match(i, d$ID)
    if (is.na(k)) NA_real_ 
    else -log10(max(d$p.adjust[k], 1e-300))
  }

  # Terms ordered from the most to the least significant in any comparison
  best  <- vapply(ids, function(i) max(vapply(tabs, function(d) value(i, d), numeric(1)), na.rm = TRUE), numeric(1))
  ord   <- order(-best)
  ids   <- ids[ord]
  desc  <- unname(desc[ord])

  # Long descriptions are cut in the label
  terms <- data.frame(ID = ids, Description = desc,
                      label = ifelse(nchar(desc) > max_chars, paste0(substr(desc, 1, max_chars - 3), "..."), desc),
                      stringsAsFactors = FALSE)

  #################
  # BUILDING CELLS
  #################
  # One cell per term and comparison
  comps <- names(tabs)
  cells <- do.call(rbind, lapply(seq_along(comps), function(x){
    d <- tabs[[x]]
    data.frame(x = x - 1L, y = seq_along(ids) - 1L, comparison = comps[x], ID = ids, Description = desc,
               p.adjust = d$p.adjust[match(ids, d$ID)],
               size = d$size[match(ids, d$ID)],
               value = vapply(ids, value, numeric(1), d = d), stringsAsFactors = FALSE)
  }))

  list(comparisons = comps, terms = terms, cells = cells,
       empty = comps[vapply(tabs, nrow, integer(1)) == 0])
}

# JavaScript that writes the title of the two legends of the bubble plot (the -log10(adj. P-value) colour bar and the size of the bubbles).
# Highcharts has no option for the title of these legends, so they are written in the svg each time the plot is drawn.
#
# `size_label`: title of the legend of the size of the bubbles ("Gene Count" in ORA, "Set size" in GSEA).
#
# Returns a character with the function for htmlwidgets::onRender().
.report_bubble_js <- function(size_label = "Gene Count"){
  sprintf(paste0(
    "function(el, x){\n",
    "  var c = Highcharts.charts.filter(function(ch){ return ch && el.contains(ch.renderTo); })[0];\n",
    "  if (!c) return;\n",
    "  function draw(){\n",
    "    ['cbTitle', 'gcTitle'].forEach(function(k){ if (c[k]) { c[k].destroy(); c[k] = null; } });\n",
    "    var cont = c.container.getBoundingClientRect();\n",
    "    function pos(g){ var r = (g.element || g).getBoundingClientRect(); return {x: r.left - cont.left, y: r.top - cont.top}; }\n",
    "    var ca = c.colorAxis && c.colorAxis[0];\n",
    "    var cg = ca && ca.legendItem && (ca.legendItem.element ? ca.legendItem : ca.legendItem.group);\n",
    "    var bl = c.legend && c.legend.bubbleLegend;\n",
    "    var bg = bl && (bl.legendItem && bl.legendItem.element ? bl.legendItem : bl.legendGroup);\n",
    "    if (cg) { var q = pos(cg); c.cbTitle = c.renderer.text('-log10(adj. P-value)', q.x, q.y - 8).css({fontWeight: 'bold', fontSize: '11px'}).add(); }\n",
    "    if (bg) { var b = pos(bg); c.gcTitle = c.renderer.text('%s', b.x, b.y - 8).css({fontWeight: 'bold', fontSize: '11px'}).add(); }\n",
    "  }\n",
    "  Highcharts.addEvent(c, 'render', draw); draw();\n",
    "}"), size_label)
}
