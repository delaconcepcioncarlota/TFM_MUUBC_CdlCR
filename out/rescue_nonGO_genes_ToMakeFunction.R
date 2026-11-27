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
source("./R/loading_data/proteingroup_manage.R")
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
                        subontology   = c("BP", "MF", "CC"),       # used only for GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

ora_go_bp <- ora_all$'GO_BP_C.48H.50MTA-48H.0MTA'
ora_go_mf <- ora_all$'GO_MF_C.48H.50MTA-48H.0MTA'
ora_go_cc <- ora_all$'GO_CC_C.48H.50MTA-48H.0MTA'
ora_kegg <- ora_all$'KEGG_C.48H.50MTA-48H.0MTA'
ora_mkegg <- ora_all$'MKEGG_C.48H.50MTA-48H.0MTA'
ora_wp <- ora_all$'WP_C.48H.50MTA-48H.0MTA'
ora_pc <- ora_all$'PC_C.48H.50MTA-48H.0MTA'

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


## Search why the gene has not annotation, due to absence of annotation or due to non-significant term
###############
# 1. WITHOUT ANY GO ANNOTATION
###############

anot <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
                              keys    = nonTerm_ORA_go_genes,
                              columns = c("SYMBOL", "GO"),
                              keytype = "ENTREZID")

with_go <- unique(anot$ENTREZID[!is.na(anot$GO)])
no_go   <- setdiff(nonTerm_ORA_go_genes, with_go)

c(sin_GO = length(no_go), con_GO_no_enriquecido = length(with_go))

###############
# 2. ARE THEY IN OTHER ENRICHED TERMS? (MF, CC, KEGG, WP, PC)
###############

# FIX ME: the geneID of PC were symbols, those of GO_BP are Entrez
others <- list(GO_MF = ora_go_mf, GO_CC = ora_go_cc, KEGG = ora_kegg,
               MKEGG = ora_mkegg, WP = ora_wp, PC = ora_pc)

symbols_nonTerm <- unique(anot$SYMBOL[!is.na(anot$SYMBOL)])

found <- lapply(others, function(r){
  if (is.null(r) || nrow(as.data.frame(r)) == 0) return(character(0))
  g <- unique(unlist(strsplit(as.data.frame(r)$geneID, "/", fixed = TRUE)))
  # Entrez of the list, or symbol of the list
  unique(c(intersect(g, nonTerm_ORA_go_genes),
           anot$ENTREZID[anot$SYMBOL %in% g]))
})

sapply(found, length)

# Genes recovered by at least one other annotation
rescued <- unique(unlist(found))
length(rescued)

# Rows of the table for the rescued genes and for those still without term
rows_rescued <- rows_nonTerm[rows_nonTerm$EntrezID %in% rescued, ]
rows_lost    <- rows_nonTerm[!(rows_nonTerm$EntrezID %in% rescued), ]

c(rescatados = nrow(rows_rescued), sin_ningun_termino = nrow(rows_lost))
#' Q6ZSJ8  C.48H.50MTA-48H.0MTA   C1orf122   127687 -0.7035843 0.006285084 0.0337935425 Uncharacterized protein C1orf122      Down


#################################
# To analyse the Q6ZSJ8 protein
#################################

res <- get_string_partners("Q6ZSJ8", species = 9606,
                           required_score = 700, limit = 20, network_type = "functional")
head(res)
attr(res, "mapping")

########################################
# See if interactors appear on dataset
########################################

prot_iteractors <- res$preferredName_B
symbols_deps <- unique(unlist(strsplit(deps_comp$Gene.Names, ";", fixed = TRUE)))
appear <- prot_iteractors %in% symbols_deps
gene_appear <- prot_iteractors[appear]

spectronaut_DEPs[spectronaut_DEPs$Gene.Names == gene_appear,]

# It appear in GO?

ora_go_bp$Description

# FIX ME
for (descr in ora_go_bp$Description){
  genes <- ora_go_bp$geneID[ora_go_bp$Description == descr]
  g <- unique(unlist(strsplit(genes, "/", fixed = TRUE)))
  
  EntrezID_appear <- spectronaut_DEPs$EntrezID[spectronaut_DEPs$Gene.Names == gene_appear][1]

  if (EntrezID_appear %in% g){
    term <- ora_go_bp$ID[ora_go_bp$Description == gene_appear]
    print(term)
  }
}


