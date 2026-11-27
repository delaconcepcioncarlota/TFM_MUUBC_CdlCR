# Script to rescue the non-term assoaciated proteins/genes and infer something about them

# SOURCES
# Functions developed for ORA analysis (and others needed)
source("./R/add_SE.R")
source("./R/functional_analysis/analysis_common.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_common.R")
source("./R/processing_DEPs.R")
source("./R/functional_analysis/get_annotation.R")
source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
# LIBRARIES
library(SummarizedExperiment)
library(UniProt.ws)
library(clusterProfiler)
library(enrichplot)
library(orthogene)
library(ggplot2)

###############
# LOADING DATA
###############

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC = 0.26, # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue = 0.05)

spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

comp <- "C.48H.50MTA-48H.0MTA"

# 1. Todas las ontologias de esta comparacion, en una sola llamada
ora_all <- ORA_analysis(data          = spectronaut_DEPs,
                        comparison    = comp,
                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                        subontology   = c("BP", "MF", "CC"),       # solo se usa con GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

ora_go_bp <- ora_all$`GO_BP_C.48H.50MTA-48H.0MTA`
ora_go_mf <- ora_all$`GO_MF_C.48H.50MTA-48H.0MTA`
ora_go_cc <- ora_all$`GO_CC_C.48H.50MTA-48H.0MTA`
ora_kegg <- ora_all$`KEGG_C.48H.50MTA-48H.0MTA`
ora_mkegg <- ora_all$`MKEGG_C.48H.50MTA-48H.0MTA`
ora_wp <- ora_all$`WP_C.48H.50MTA-48H.0MTA`
ora_pc <- ora_all$`PC_C.48H.50MTA-48H.0MTA`

# With ora_xx_xx$geneID I can access to each gene assoaciated to each term
# fixed true for separate exactly by /

ora_go_genes <- lapply(ora_go_bp$geneID, function(x) strsplit(x, "/", fixed = TRUE)[[1]])

ora_go_genes_unique <- unique(unlist(ora_go_genes))

###############
# DEPs OF THE COMPARISON
###############

signif_comp <- spectronaut_DEPs$Comparison == comp &
  spectronaut_DEPs$Change %in% c("Up", "Down") &
  !is.na(spectronaut_DEPs$EntrezID)

deps_comp <- spectronaut_DEPs[signif_comp, ]

# Genes of the DEPs: a row can have several IDs ("720;721"), so they are split first
genes_deps <- unique(unlist(strsplit(deps_comp$EntrezID, ";", fixed = TRUE)))

###############
# GENES NOT IN ANY ENRICHED GO BP TERM
###############

nonTerm_ORA_go_genes <- setdiff(genes_deps, ora_go_genes_unique)

length(genes_deps)            # should be 541 (as the ORA input)
length(nonTerm_ORA_go_genes)  # should be 331

###############
# ROWS OF spectronaut_DEPs FOR THOSE GENES (ALL COLUMNS)
###############

# A row is kept if any of its IDs is in the list
in_list <- vapply(strsplit(deps_comp$EntrezID, ";", fixed = TRUE),
                  function(ids) any(ids %in% nonTerm_ORA_go_genes),
                  logical(1))

rows_nonTerm <- deps_comp[in_list, ]

nrow(rows_nonTerm)

###############
# CHECKS
###############

# 1. Nothing should be left out: every gene of the list is found in the rows
setdiff(nonTerm_ORA_go_genes,
        unlist(strsplit(rows_nonTerm$EntrezID, ";", fixed = TRUE)))

# 2. The genes of the ORA input and your DEPs should be the same
setequal(genes_deps, ora_go_bp@gene)

# 3. Rows that share an Entrez ID (isoforms, or several proteins of the same gene)
sum(duplicated(rows_nonTerm$EntrezID))

# 4. Compound IDs left in the rows
rows_nonTerm$EntrezID[grepl(";", rows_nonTerm$EntrezID)]