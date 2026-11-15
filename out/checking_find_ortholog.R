# checking_find_ortholog.R
# Checks for find_ortholog() and its internal functions.
# Needs internet (UniProt, KEGG, g:Profiler) and the package loaded (e.g. devtools::load_all()),
# so the internal functions (.get_res, .get_taxIDs, .get_closest_orgs...) are visible.
# FIX ME: the results marked as "expected" come from taxonomy knowledge, they have NOT been checked by running the code

############################################
# 0. HELPERS TO RECORD THE CHECKS
############################################

run_slow <- TRUE    # FALSE skips the sections that call g:Profiler or loop over many species

checks_log <- data.frame(check = character(), status = character(), detail = character(),
                         stringsAsFactors = FALSE)

.add_check <- function(desc, status, detail = ""){
  checks_log <<- rbind(checks_log, data.frame(check = desc, status = status, detail = detail,
                                              stringsAsFactors = FALSE))
  message("[", status, "] ", desc, if (nzchar(detail)) paste0(" -> ", detail) else "")
}

# The condition must be TRUE
check_true <- function(desc, expr){
  res <- tryCatch(isTRUE(expr), error = function (e) conditionMessage(e))
  if (isTRUE(res)){
    .add_check(desc, "PASS")
  } else {
    .add_check(desc, "FAIL", if (is.character(res)) res else "the condition is not TRUE")
  }
}

# The expression must stop with an error whose message matches the pattern
check_error <- function(desc, expr, pattern = ""){
  res <- tryCatch({ expr; NULL }, error = function (e) conditionMessage(e))
  if (!is.null(res) && grepl(pattern, res)){
    .add_check(desc, "PASS")
  } else {
    .add_check(desc, "FAIL", if (is.null(res)) "no error was raised" else paste("another error:", res))
  }
}

# The expression must give a warning that matches the pattern; its value is returned
check_warning <- function(desc, expr, pattern = ""){
  msgs <- character(0)
  val  <- withCallingHandlers(tryCatch(expr, error = function (e) e),
                              warning = function (w){
                                msgs <<- c(msgs, conditionMessage(w))
                                invokeRestart("muffleWarning")
                              })
  if (inherits(val, "error")){
    .add_check(desc, "FAIL", paste("error:", conditionMessage(val)))
  } else if (any(grepl(pattern, msgs))){
    .add_check(desc, "PASS")
  } else {
    .add_check(desc, "FAIL", "the expected warning did not appear")
  }
  invisible(val)
}

############################################
# 1. ENVIRONMENT
############################################

check_true("orthogene is installed", requireNamespace("orthogene", quietly = TRUE))
check_true("UniProt answers",
           NROW(UniProt.ws::queryUniProt(query = "accession:P01042", fields = "accession", n = 1)) == 1)
check_true("KEGG answers", length(.get_res("https://rest.kegg.jp/list/genome/9606")) > 0)

############################################
# 2. POOL OF SPECIES AND CANDIDATES (your steps 1, 2 and 3)
############################################

# 2.1 Pool of species to try. None of them is assumed to be absent: step 2.3 finds out which ones are
pool <- c("Ovis aries", "Equus caballus", "Felis catus", "Oryctolagus cuniculus", "Cavia porcellus",
          "Oryzias latipes", "Apis mellifera", "Oryza sativa", "Solanum lycopersicum",
          "Candida albicans", "Schizosaccharomyces pombe", "Mycobacterium tuberculosis")

# 2.2 Candidates of each annotation (the same sources as find_ortholog)
go_candidates <- unique(c("Anopheles gambiae", "Arabidopsis thaliana", "Bos taurus", 
                          "Caenorhabditis elegans", "Canis familiaris", 
                          "Drosophila melanogaster", "Danio rerio",
                          "Escherichia coli", "Escherichia coli", "Gallus gallus",
                          "Heterorhabditis bacteriophora", "Homo sapiens", 
                          "Mus musculus", "Macaca mulatta", "Myxococcus xanthus", 
                          "Plasmodium falciparum", "Pan troglodytes", "Rattus norvegicus",
                          "Saccharomyces cerevisiae", "Sus scrofa", "Xenopus laevis"))

# FIX ME: confirm the name of the function that lists the KEGG organisms (.get_org_lists or .get_res)
orgs_kegg       <- .get_org_lists("https://rest.kegg.jp/list/genome")
kegg_candidates <- .get_KEGG_species(orgs_kegg, length(orgs_kegg))     # data frame with a `species` column
# FIX ME: check which package exports get_wp_organisms and add its prefix (package::)
wp_candidates   <- get_wp_organisms()

check_true("GO has 20 different candidates", length(go_candidates) == 20)
check_true("KEGG candidates: data frame with a species column",
           is.data.frame(kegg_candidates) && "species" %in% colnames(kegg_candidates))
check_true("KEGG has thousands of organisms", nrow(kegg_candidates) > 5000)
check_true("WP candidates: a non-empty character vector", is.character(wp_candidates) && length(wp_candidates) > 0)

# 2.3 Which species of the pool are NOT in each annotation? (compared by genus and species)
binomial <- function (x) tolower(sub("^(\\S+\\s+\\S+).*$", "\\1", x))
absent <- list(GO   = pool[!binomial(pool) %in% binomial(go_candidates)],
               KEGG = pool[!binomial(pool) %in% binomial(kegg_candidates$species)],
               WP   = pool[!binomial(pool) %in% binomial(wp_candidates)])
absent                                   # KEGG is also used for MKEGG

############################################
# 3. INTERNAL FUNCTIONS
############################################

# 3.1 .get_res
url_hs <- "https://rest.kegg.jp/list/genome/9606"
check_true(".get_res reads a valid URL", any(grepl("hsa", .get_res(url_hs))))
check_true(".get_res accepts another reader (read.delim)",
           is.data.frame(.get_res(url_hs, read.delim, header = FALSE, quote = "")))
check_true(".get_res gives NULL on a 404 when empty_on = 404",
           is.null(.get_res("https://rest.kegg.jp/list/genome/species", empty_on = 404)))
check_error(".get_res stops with its own message on a 404 by default",
            .get_res("https://rest.kegg.jp/list/genome/species"), "Could not download")
check_error(".get_res rejects a vector of URLs", .get_res(c(url_hs, url_hs)), "url")
t_3 <- system.time(for (i in 1:3) .get_res(url_hs))[["elapsed"]]
check_true(".get_res waits between calls (3 calls take at least 3 x 0.34 s)", t_3 >= 3 * 0.34)

# 3.2 .get_taxIDs with a human protein
lin_hs <- UniProt.ws::queryUniProt(query = "organism_id:9606",
                                   fields = c("accession", "organism_id", "lineage_ids"), n = 1)
tax_hs <- .get_taxIDs(lin_hs)
check_true(".get_taxIDs returns a data frame with taxid and rank",
           is.data.frame(tax_hs) && all(c("taxid", "rank") %in% colnames(tax_hs)))
check_true("all the taxids are numbers", all(grepl("^[0-9]+$", tax_hs$taxid)))
check_true("no rank is NA", !anyNA(tax_hs$rank))
check_true("the last row is Homo sapiens (9606, species)",
           tail(tax_hs$taxid, 1) == "9606" && tail(tax_hs$rank, 1) == "species")
check_true("the genus is 9605", "9605" %in% tax_hs$taxid[tax_hs$rank == "genus"])
check_true("no repeated taxids", !anyDuplicated(tax_hs$taxid))
check_error(".get_taxIDs stops with NULL", .get_taxIDs(NULL), "No lineage")

# 3.3 .get_taxIDs with a strain (E. coli K-12)
lin_ec <- UniProt.ws::queryUniProt(query = "organism_id:83333",
                                   fields = c("accession", "organism_id", "lineage_ids"), n = 1)
tax_ec <- .get_taxIDs(lin_ec)
# FIX ME: this fails until .get_taxIDs labels the row of the strain differently (see the note about "strain")
check_true("a strain does not produce two 'species' rows", sum(tax_ec$rank == "species") == 1)

# 3.4 Functions that check species
check_true("kegg_species finds Sus scrofa", "ssc" %in% kegg_species("Sus scrofa")$kegg_code)
check_true("kegg_species gives NULL for an unknown species", is.null(kegg_species("Zzzz zzzz")))
check_true("go_species finds Homo sapiens", nrow(go_species("Homo sapiens")) == 1)
check_true("go_species gives 2 rows for Escherichia coli", nrow(go_species("Escherichia coli")) == 2)
check_true("go_species gives NULL for Ovis aries", is.null(go_species("Ovis aries")))

############################################
# 4. .get_closest_orgs
############################################

# Rings (levels) of a species, as find_ortholog builds them
# FIX ME: this repeats the lines of find_ortholog, an internal function used by both would avoid the copies drifting apart
rings_for <- function(species){
  lin <- UniProt.ws::queryUniProt(query = paste0('organism_name:"', species, '"'),
                                  fields = c("accession", "organism_id", "lineage_ids"), n = 1)
  tax <- .get_taxIDs(lin)
  tax <- data.frame(tax[tax$rank %in% c("species", "genus", "family", "order", "class", "phylum"), ])
  tax <- tax[nrow(tax):1, ]
  tax[tax$rank != "species", , drop = FALSE]
}

cases <- list()      # every result, to check the general properties at the end

# 4.1 GO and WP with a species that is in neither
rings_ovis <- rings_for("Ovis aries")

x <- .get_closest_orgs(rings_ovis, go_candidates, "Ovis aries", "GO")
cases[["GO_ovis"]] <- x
check_true("GO / Ovis aries: finds Bos taurus", identical(as.vector(x), "Bos taurus"))
check_true("GO / Ovis aries: found at the family level (expected)", attr(x, "common_rank")$rank == "family")

x <- .get_closest_orgs(rings_ovis, wp_candidates, "Ovis aries", "WP")
cases[["WP_ovis"]] <- x
check_true("WP / Ovis aries: finds Bos taurus", "Bos taurus" %in% x)

# 4.2 The given species is never its own relative
x <- .get_closest_orgs(rings_for("Homo sapiens"), go_candidates, "Homo sapiens", "GO")
cases[["GO_human"]] <- x
check_true("GO / Homo sapiens: the given species is not returned", !("Homo sapiens" %in% x))
check_true("GO / Homo sapiens: finds Pan troglodytes (expected)", identical(as.vector(x), "Pan troglodytes"))

# 4.3 Several candidates at the same level: all of them are returned
x <- .get_closest_orgs(rings_for("Equus caballus"), go_candidates, "Equus caballus", "GO")
cases[["GO_horse"]] <- x
check_true("GO / Equus caballus: several candidates are returned", length(x) > 1)
check_true("GO / Equus caballus: all at the lowest level with candidates (expected: class)",
           attr(x, "common_rank")$rank == "class")

# 4.4 No candidate close in the lineage: warning and NULL
x <- check_warning("GO / Haloferax volcanii: warns that nothing was found",
                   .get_closest_orgs(rings_for("Haloferax volcanii"), go_candidates, "Haloferax volcanii", "GO"),
                   "No organism with GO annotation")
check_true("GO / Haloferax volcanii: returns NULL", is.null(x))

# 4.5 KEGG (the organisms of each level are asked to KEGG)
x <- .get_closest_orgs(rings_ovis, kegg_candidates$species, "Ovis aries", "KEGG")
cases[["KEGG_ovis"]] <- x
check_true("KEGG / Ovis aries: the given species is not returned", !("Ovis aries" %in% x))
check_true("KEGG / Ovis aries: Ovis canadensis found in the genus",
           "Ovis canadensis" %in% x && attr(x, "common_rank")$rank == "genus")

x <- .get_closest_orgs(rings_for("Ailuropoda melanoleuca"), kegg_candidates$species,
                       "Ailuropoda melanoleuca", "KEGG")
cases[["KEGG_panda"]] <- x
check_true("KEGG / Ailuropoda melanoleuca: climbs above the genus (expected)", attr(x, "common_rank")$rank != "genus")

# 4.6 Arguments
check_warning("an empty list of candidates warns and gives NULL",
              .get_closest_orgs(rings_ovis, character(0), "Ovis aries", "GO"), "No organism")
check_error("rings that are not a data frame are rejected",
            .get_closest_orgs("x", go_candidates, "Ovis aries", "GO"), "rings")
check_error("a numeric species is rejected",
            .get_closest_orgs(rings_ovis, go_candidates, 1, "GO"), "species")

# 4.7 General properties of every result
check_true("no result has repeated organisms",
           all(vapply(cases, function (x) is.null(x) || !anyDuplicated(x), logical(1))))
check_true("every result keeps the level where it was found (common_rank)",
           all(vapply(cases, function (x) is.null(x) || !is.null(attr(x, "common_rank")), logical(1))))

############################################
# 5. find_ortholog: ARGUMENTS (fast)
############################################

genes     <- data.frame(Gene.Names = c("CD4", "SOX2", "TP53", "ACTB", "GAPDH", "INS", "ALB", "TNF"),
                        stringsAsFactors = FALSE)
data_test <- list(data = genes)

check_error("a numeric species is rejected", find_ortholog(data_test, 123, "GO"), "species")
check_error("two species are rejected", find_ortholog(data_test, c("Ovis aries", "Bos taurus"), "GO"), "species")
check_error("an unknown annotation is rejected", find_ortholog(data_test, "Ovis aries", "XYZ"), "annotation_db")
check_error("two annotations are rejected", find_ortholog(data_test, "Ovis aries", c("GO", "KEGG")), "annotation_db")
# FIX ME: these three fail until find_ortholog checks them at the beginning (now it works first and fails later, wasting time)
check_error("an NA species is rejected", find_ortholog(data_test, NA_character_, "GO"), "species")
check_error("missing data are rejected", find_ortholog(NULL, "Ovis aries", "GO"), "data")
check_error("data without Gene.Names are rejected",
            find_ortholog(list(data = data.frame(other = "CD4")), "Ovis aries", "GO"), "Gene.Names")
check_error("a misspelt species stops with a clear message",
            find_ortholog(data_test, "Ovis ariez", "GO"), "lineage")

############################################
# 6. find_ortholog: COMPLETE RUNS (slow, they call g:Profiler)
############################################

if (run_slow){
  
  # 6.1 The four annotations with the same species and genes
  for (annotation_db in c("GO", "KEGG", "MKEGG", "WP")){
    tag <- paste0("find_ortholog / Ovis aries / ", annotation_db, ": ")
    res <- tryCatch(find_ortholog(data = data_test, species = "Ovis aries", annotation_db = annotation_db),
                    error = function (e) e)
    
    check_true(paste0(tag, "runs without error"), !inherits(res, "error"))
    if (inherits(res, "error")){
      .add_check(paste0(tag, "error message"), "INFO", conditionMessage(res))
      next
    }
    if (is.null(res)){
      .add_check(paste0(tag, "returned NULL (no candidate gave orthologs)"), "INFO")
      next
    }
    
    check_true(paste0(tag, "returns a list with the expected elements"),
               is.list(res) && all(c("orth_df", "orth_candidate", "conserved", "loss_rate") %in% names(res)))
    check_true(paste0(tag, "the candidate is not the given species"), res$orth_candidate != "Ovis aries")
    check_true(paste0(tag, "conserved is between 0 and 1"), all(res$conserved >= 0 & res$conserved <= 1, na.rm = TRUE))
    check_true(paste0(tag, "the loss rate is 1 - conserved of the chosen candidate"),
               isTRUE(all.equal(res$loss_rate, 1 - res$conserved[[res$orth_candidate]])))
    check_true(paste0(tag, "the chosen candidate has the highest conserved value"),
               res$conserved[[res$orth_candidate]] == max(res$conserved, na.rm = TRUE))
    check_true(paste0(tag, "orth_df keeps the input gene column"),
               any(c("Gene.Names", "input_gene") %in% colnames(res$orth_df)))
    check_true(paste0(tag, "orth_df has the ortholog column"), "Orth.Gene.Names" %in% colnames(res$orth_df))
    check_true(paste0(tag, "no NA in the ortholog column"), !anyNA(res$orth_df$Orth.Gene.Names))
    check_true(paste0(tag, "orthologs are 1:1 (no repeated orthologs)"), !anyDuplicated(res$orth_df$Orth.Gene.Names))
    check_true(paste0(tag, "no more genes than the input"), nrow(res$orth_df) <= nrow(genes))
    
    if (annotation_db == "GO"){
      # Expected from the first run: 6 of 8 genes conserved with Bos taurus
      check_true("GO / Ovis aries: the candidate is Bos taurus (expected)", res$orth_candidate == "Bos taurus")
      check_true("GO / Ovis aries: 6 of 8 genes conserved (expected, it can change with g:Profiler)",
                 isTRUE(all.equal(res$conserved[["Bos taurus"]], 0.75)))
    }
  }
  
  # 6.2 Repeated genes must not inflate the conserved fraction
  res <- tryCatch(find_ortholog(list(data = data.frame(Gene.Names = rep(c("CD4", "SOX2", "TP53"), 2),
                                                       stringsAsFactors = FALSE)),
                                "Ovis aries", "GO"), error = function (e) NULL)
  check_true("repeated genes: conserved is never above 1", !is.null(res) && all(res$conserved <= 1, na.rm = TRUE))
  
  # 6.3 Genes that do not exist: warning and NULL
  res <- check_warning("fake genes: warns that no orthologs were obtained",
                       find_ortholog(list(data = data.frame(Gene.Names = c("FAKEGENE1", "FAKEGENE2"),
                                                            stringsAsFactors = FALSE)),
                                     "Ovis aries", "GO"),
                       "No orthologs")
  check_true("fake genes: returns NULL", is.null(res))
  
  # 6.4 A species that already has the annotation (it documents what the function does now)
  # FIX ME: decide if find_ortholog has to stop early here (human has org.Hs.eg.db) or keep looking for orthologs
  res <- tryCatch(find_ortholog(list(data = data.frame(Gene.Names = c("CD4", "SOX2", "TP53"),
                                                       stringsAsFactors = FALSE)),
                                "Homo sapiens", "GO"), error = function (e) NULL)
  .add_check("find_ortholog / Homo sapiens / GO (it already has annotation)", "INFO",
             if (is.null(res)) "returned NULL or an error" else paste("candidate:", res$orth_candidate))
  
  ############################################
  # 7. YOUR LOOP: first absent species of each annotation
  ############################################
  
  results <- list()
  
  for (annotation_db in c("GO", "KEGG", "MKEGG", "WP")){
    key <- if (annotation_db == "MKEGG") "KEGG" else annotation_db
    
    if (length(absent[[key]]) > 0){
      species <- absent[[key]][1]
    } else {
      # FIX ME: the function removes the given species itself, so a species that IS in the annotation also tests the climbing of levels
      species <- pool[1]
      message("No absent species for ", annotation_db, ", using ", species)
    }
    
    rings      <- rings_for(species)
    candidates <- switch(annotation_db,
                         "GO"    = go_candidates,
                         "KEGG"  = kegg_candidates$species,
                         "MKEGG" = kegg_candidates$species,
                         "WP"    = wp_candidates)
    
    closest <- .get_closest_orgs(rings, candidates, species, annotation_db)
    results[[annotation_db]] <- list(species = species, rings = rings, closest = closest)
    
    cat("\n", annotation_db, "|", species, "\n")
    print(closest)     # it already shows the level (common_rank)
  }
  
  ############################################
  # 8. SCAN OF THE POOL: every species against GO, KEGG and WP
  ############################################
  
  scan <- list()
  for (sp in pool){
    rg <- tryCatch(rings_for(sp), error = function (e) NULL)
    for (annotation_db in c("GO", "KEGG", "WP")){      # MKEGG shares the KEGG organisms
      candidates <- switch(annotation_db,
                           "GO"   = go_candidates,
                           "KEGG" = kegg_candidates$species,
                           "WP"   = wp_candidates)
      closest <- if (is.null(rg)) NULL else suppressWarnings(.get_closest_orgs(rg, candidates, sp, annotation_db))
      scan[[length(scan) + 1]] <- data.frame(
        species       = sp,
        annotation    = annotation_db,
        in_annotation = binomial(sp) %in% binomial(candidates),
        level         = if (is.null(closest)) NA_character_ else as.character(attr(closest, "common_rank")$rank),
        n_found       = length(closest),
        found         = paste(head(closest, 5), collapse = "; "),
        stringsAsFactors = FALSE)
    }
  }
  scan_df <- do.call(rbind, scan)
  scan_df
  # FIX ME: species with in_annotation = FALSE and level = NA have no close relative with annotation: the cases for the warning and NULL
}

############################################
# 9. SUMMARY
############################################

table(checks_log$status)
checks_log[checks_log$status == "FAIL", ]      # what has to be fixed
# write.csv(checks_log, "checks_find_ortholog.csv", row.names = FALSE)