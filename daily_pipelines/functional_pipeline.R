# 1. Reiniciar R antes de empezar (Session > Restart R)

# 2. Dependencias nuevas (solo la primera vez; readxl es nueva en Imports)
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
options(repos = BiocManager::repositories())   # CRAN + Bioconductor para esta sesión
BiocManager::install("NADIA")
# 3. Regenerar documentación y cargar el paquete

setwd("C:/Users/Proteomica/Desktop/TFM_Carlota/TFM_MUUBC_CdlCR")
#setwd("C:/Users/Administrador/Desktop/Master/UAM_MUBBC/CNB/Practicas/tfm_cdlcr/TFM_MUUBC_CdlCR")
devtools::document()
devtools::load_all()

# 4. Análisis
spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC = 0.26, # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue = 0.05)
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type = "spectronaut")

comp <- "C.48H.50MTA-48H.0MTA"

ora_all <- ORA_analysis(data          = spectronaut_DEPs,
                        comparison    = comp,
                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                        subontology   = c("BP", "MF", "CC"),       # used only for GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

functional_analysis(ORA_results = ora_all, comparison = comp)