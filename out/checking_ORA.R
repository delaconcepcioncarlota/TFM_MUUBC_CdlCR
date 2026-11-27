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

ora_go_bp <- ora_all$`GO_BP_C.48H.50MTA-48H.0MTA`
ora_go_mf <- ora_all$`GO_MF_C.48H.50MTA-48H.0MTA`
ora_go_cc <- ora_all$`GO_CC_C.48H.50MTA-48H.0MTA`
ora_kegg <- ora_all$`KEGG_C.48H.50MTA-48H.0MTA`
ora_mkegg <- ora_all$`MKEGG_C.48H.50MTA-48H.0MTA`
ora_wp <- ora_all$`WP_C.48H.50MTA-48H.0MTA`
ora_pc <- ora_all$`PC_C.48H.50MTA-48H.0MTA`
# semData cointains needed information to calculate the semantic similarity for a
# given specie and given ontology. Its created by GOSemSim::godata.
sem_bp <- GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP")
sem_mf <- GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "MF")
sem_cc <- GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "CC")

# puedo hacer similitud de GO con especies anotadas, puedo usar go_Specie o 
# teniendo en cuenta que esto ya se tendria que hbaer comprobado al cargar los datos, 
# seguir con la especie que se esta trabajando de la que el usuario ya está avisado.
# Para obtener elk annoDb, usar el go_species

go_bp_simpl <- clusterProfiler::simplify(ora_go_bp,
                                         cutoff     = 0.5,         
                                         by         = "p.adjust",  
                                         select_fun = min,
                                         measure    = "Wang",
                                         semData    = sem_bp)

go_mf_simpl <- clusterProfiler::simplify(ora_go_mf,
                                         cutoff     = 0.5,         
                                         by         = "p.adjust",  
                                         select_fun = min,
                                         measure    = "Wang",
                                         semData    = sem_mf)

go_cc_simpl <- clusterProfiler::simplify(ora_go_cc,
                                         cutoff     = 0.5,         
                                         by         = "p.adjust", 
                                         select_fun = min,
                                         measure    = "Wang",
                                         semData    = sem_cc)

# To check that simplify made some simplification, we check the nrows between
# complete and simplified object
# Number of terms before and after
data.frame(ontology = c("BP", "MF", "CC"),
           before = c(nrow(as.data.frame(ora_go_bp)),
                      nrow(as.data.frame(ora_go_mf)),
                      nrow(as.data.frame(ora_go_cc))),
           after  = c(nrow(as.data.frame(go_bp_simpl)),
                      nrow(as.data.frame(go_mf_simpl)),
                      nrow(as.data.frame(go_cc_simpl))))

# Due to there are simplifications, im going to check it with emapplot
# FIX ME POrque no funcionan
#enrichplot::emapplot(ora_go_bp)
#enrichplot::emapplot(go_bp_simpl)

#las rutas más significativas post simp
dotplot(ora_go_bp, showCategory = 15)
dotplot(go_bp_simpl, showCategory = 15)

# Simplifing other ontologies
kegg_simpl <- enrichplot::pairwise_termsim(ora_kegg)

enrichplot::treeplot(kegg_simpl, nCluster = 4)

enrichplot::emapplot(kegg_simpl)
enrichplot::emapplot(kegg_simpl,
                     showCategory   = 20,
                     nCluster       = 4) 
mkegg_simpl <- enrichplot::pairwise_termsim(ora_mkegg)
wp_simpl <- enrichplot::pairwise_termsim(ora_wp)
pc_simpl <- enrichplot::pairwise_termsim(ora_pc)

