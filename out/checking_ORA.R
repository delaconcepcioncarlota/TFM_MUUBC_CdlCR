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
source("./R/processing_DEPs.R")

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

# 1. Todas las ontologías de esta comparación, en una sola llamada
ora_all <- ORA_analysis(data          = spectronaut_DEPs,
                        comparison    = comp,
                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                        subontology   = c("BP", "MF", "CC"),       # solo se usa con GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

# 2. Qué ha salido (máximo 7: GO_BP, GO_MF, GO_CC, KEGG, MKEGG, WP y PC)
names(ora_all)

# 3. Número de términos enriquecidos de cada resultado
resumen <- data.frame(resultado = names(ora_all),
                      n_terminos = vapply(ora_all, function(r) nrow(as.data.frame(r)), integer(1)),
                      row.names = NULL)
resumen

# 4. La tabla de cada resultado
tablas <- lapply(ora_all, as.data.frame)
head(tablas[[1]])

# 5. Todo guardado en el se_track
se <- attr(ora_all, "se_track", exact = TRUE)
names(S4Vectors::metadata(se)$results)