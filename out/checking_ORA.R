# SOURCES
# Functions developed for ORA analysis (and others needed)
source("./R/add_SE.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_data_generic_functions.R")
source("./R/processing_DEPs.R")
source("./R/functional_analysis/genesets/get_kegg_geneset.R")
source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
# LIBRARIES
library(SummarizedExperiment, UniProt.ws)
library(clusterProfiler, enrichplot, orthogene)

###############
# LOADING DATA
###############

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv")
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

#####################
# ALL THE COMPARISONS
#####################

d           <- spectronaut_DEPs$data
comparisons <- unique(d$Comparison)

setdiff(unique(d$Change), c("Up", "Down", "No change"))
table(d$Change, useNA = "ifany")

diag <- do.call(rbind, lapply(comparisons, function(comp){
  x <- d[d$Comparison == comp, ]
  data.frame(comparison         = comp,
             n_rows             = nrow(x),
             n_proteins         = length(unique(x$Protein.IDs)),
             n_repeated_proteins = sum(duplicated(x$Protein.IDs)),
             n_significant      = sum(x$Change %in% c("Up", "Down")),  # FIX ME: changed, significant = Up or Down
             stringsAsFactors   = FALSE)
}))

# A comparison with 0 significant proteins cannot be analysed with ORA, decide which comparisons enter
diag

###############################
# NAMES OF ALL THE COMBINATIONS
###############################

combos <- data.frame(annot         = c("GO", "GO", "GO", "KEGG", "MKEGG", "WP", "PC"),
                     specification = c("BP", "MF", "CC", NA, NA, NA, NA),
                     stringsAsFactors = FALSE)

grid <- expand.grid(comparison = comparisons, combo = seq_len(nrow(combos)),
                    ortholog = c(FALSE, TRUE), stringsAsFactors = FALSE)
grid$annot         <- combos$annot[grid$combo]
grid$specification <- combos$specification[grid$combo]

grid$res_name <- mapply(function(annot, specification, comparison, ortholog){
  .res_names(method = "ORA", annot = annot,
             specification = if (is.na(specification)) NULL else specification,
             comparison = comparison, ortholog = ortholog,
             ortholog_sp = if (ortholog) "Pan troglodytes" else NULL)
}, grid$annot, grid$specification, grid$comparison, grid$ortholog, USE.NAMES = FALSE)

# Expected 210 names (15 comparisons x 7 annotations or subontologies x 2), no NA and no duplicates
nrow(grid)
anyNA(grid$res_name)
anyDuplicated(grid$res_name)

# Names with spaces come from the ortholog species, decide if they have to be replaced
sum(grepl("\\s", grid$res_name))
head(grid$res_name[grid$ortholog], 3)

##############
# WRONG INPUTS
##############

# FIX ME: both calls must fail and show a message
tryCatch(.res_names("ORA", "GO", comparison = NA_character_), error = function(e) conditionMessage(e))
tryCatch(.res_names("ORA", "GO", comparison = comparisons[1], ortholog = TRUE), error = function(e) conditionMessage(e))

####################################
# LOOP WITH add_results, NO ANALYSIS
####################################

se_test <- spectronaut_DEPs$se_track
from    <- assayNames(se_test)[1]

for (comp in comparisons[1:3]){
  res_name <- .res_names(method = "ORA", annot = "KEGG", comparison = comp)
  se_test  <- add_results(se_test, new_result = data.frame(dummy = 1), transformation = res_name,
                          from = from, params = list(comparison = comp))
}

# Expected 3 different names, both in results and in steps
names(metadata(se_test)$results)
names(metadata(se_test)$steps)

# Repeating a name must only warn (add_results and add_steps) and keep 3 results
se_dup <- add_results(se_test, new_result = data.frame(dummy = 2), transformation = res_name,
                      from = from, params = list(comparison = comp))
length(metadata(se_dup)$results) == 3

##########################################
# REAL RUN, 2 COMPARISONS AND ONE ONTOLOGY
##########################################

# It can take time (g:Profiler, UniProt and KEGG are queried); fix the problems of ORA_analysis first
# Species is your variable with the species name
warns <- character(0)
species <- "Homo sapiens"
out <- tryCatch(
  withCallingHandlers(
    ORA_analysis(data = spectronaut_DEPs, comparison = comparisons[1:2],
                 ontology = "GO", subontology = "BP", specie = species, 
                 keyType_GO = "SYMBOL",
                 PvalCutOff = 0.05, adjPvalMethod = "BH", qvalCutOff = 0.2),
    warning = function(w){
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
  error = function(e) e)

if (inherits(out, "error")) print(conditionMessage(out))
warns
