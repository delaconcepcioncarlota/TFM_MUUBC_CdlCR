# Checking why just CP show enriched terms
setwd("C:/Users/Proteomica/Desktop/TFM_Carlota/TFM_MUUBC_CdlCR")

source("./R/add_SE.R")
source("./R/loading_data/proteingroup_manage.R")
source("./R/loading_data/loading_common.R")
source("./R/loading_data/loading_spectronaut.R")
source("./R/loading_data/loading_nadia.R")
source("./R/processing_DEPs.R")
source("./R/functional_analysis/analysis_common.R")
source("./R/functional_analysis/ORA_analysis.R")
source("./R/functional_analysis/calling_enrichr_functions.R")
source("./R/functional_analysis/checking_species.R")
source("./R/functional_analysis/find_ortholog.R")
source("./R/functional_analysis/get_annotation.R")

library(SummarizedExperiment)
library(UniProt.ws)
library(clusterProfiler)
library(orthogene)
library(enrichR)

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC = 0.26, # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue = 0.05)
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")

comp   <- "C.48H.50MTA-48H.0MTA"
d_comp <- spectronaut_DEPs[spectronaut_DEPs$Comparison == comp, ]

## 1. Cuantas proteinas hay y cuantas son significativas (Up o Down)
table(d_comp$Change)
c(proteinas      = length(unique(d_comp$Protein.IDs)),
  significativas = length(unique(d_comp$Protein.IDs[d_comp$Change %in% c("Up", "Down")])))

## 2. Las anotaciones, una vez cada una
annots <- list(
  GO_BP = get_annotation(spectronaut_DEPs, "Homo sapiens", "GO",   "BP",         "ENTREZID"),
  KEGG  = get_annotation(spectronaut_DEPs, "Homo sapiens", "KEGG", NA_character_, "uniprot"),
  WP    = get_annotation(spectronaut_DEPs, "Homo sapiens", "WP"),
  PC    = get_annotation(spectronaut_DEPs, "Homo sapiens", "PC"))

## 3. Cobertura de identificadores: cuantos de tus genes existen en la anotacion
ids_de_la_anotacion <- function(a){
  if (!is.null(a$gson)) unique(a$gson@gsid2gene$gene)
  else AnnotationDbi::keys(a$orgdb, keytype = a$keyType)
}

cobertura <- do.call(rbind, lapply(names(annots), function(n){
  a   <- annots[[n]]
  sel <- .select_genes(d_comp, a)
  ids <- ids_de_la_anotacion(a)
  data.frame(anotacion = n, id_type = a$id_type,
             universo = length(sel$universe), universo_en_anotacion = sum(sel$universe %in% ids),
             genes    = length(sel$gene),     genes_en_anotacion    = sum(sel$gene %in% ids),
             row.names = NULL)
}))
cobertura

## 4. Los mejores terminos SIN umbrales (si hay terminos probados, aunque no pasen)

enrich_sin_umbral <- function(a, ...){
  s <- .select_genes(d_comp, a)
  if (a$onto == "GO") {
    clusterProfiler::enrichGO(s$gene, OrgDb = a$orgdb, keyType = a$keyType, ont = a$subont,
                              universe = s$universe, pvalueCutoff = 1, qvalueCutoff = 1, ...)
  } else {
    clusterProfiler::enricher(s$gene, universe = s$universe, gson = a$gson,
                              pvalueCutoff = 1, qvalueCutoff = 1, ...)
  }
}

sin_umbral <- lapply(annots, enrich_sin_umbral)   
lapply(sin_umbral, function(r)
  head(r@result[order(r@result$pvalue), c("Description", "pvalue", "p.adjust", "qvalue", "Count")], 5))

## 4b. Universo y genes efectivos (los que de verdad usa cada test)   
efectivo <- data.frame(
  anotacion         = names(sin_umbral),
  universo_efectivo = sapply(sin_umbral, function(r) if (is.null(r)) NA else length(r@universe)),
  genes_efectivos   = sapply(sin_umbral, function(r) if (is.null(r)) NA else length(r@gene)),
  row.names = NULL)
efectivo

## 5. MKEGG con modulos pequenos permitidos
mk <- get_annotation(spectronaut_DEPs, "Homo sapiens", "MKEGG", NA_character_, "uniprot")
r_mk <- enrich_sin_umbral(mk, minGSSize = 2)
if (!is.null(r_mk)) head(r_mk@result[order(r_mk@result$pvalue), c("Description", "pvalue", "p.adjust", "Count")], 5)

## 6. Contraste independiente de KEGG, sin tu tuberia de identificadores
split_ids  <- function(x) unique(unlist(strsplit(stats::na.omit(x), ";", fixed = TRUE)))
entrez_sig <- split_ids(d_comp$EntrezID[d_comp$Change %in% c("Up", "Down")])
entrez_all <- split_ids(d_comp$EntrezID)

kk <- clusterProfiler::enrichKEGG(entrez_sig, organism = "hsa", universe = entrez_all,
                                  pvalueCutoff = 1, qvalueCutoff = 1)
head(kk@result[order(kk@result$pvalue), c("Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust")], 5)
