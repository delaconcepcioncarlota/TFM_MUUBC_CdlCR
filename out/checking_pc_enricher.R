#' checking_pc_enricher
#' # FIX ME: test script for pc_enricher(), not part of the package; run it block by block
# FIX ME: needs clusterProfiler loaded, spectronaut_DEPs, and pc_enricher, .download_PC_data, .load_PC_data, .res_names and add_results available
# FIX ME: pvalueCutoff = 1 and qvalueCutoff = 1 are used to see all the tested gene sets and check the mechanics, not for real results

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(SummarizedExperiment)
})

#######
# SETUP
#######

d           <- spectronaut_DEPs$data
comparisons <- unique(d$Comparison)

# FIX ME: the second comparison has 412 significant proteins, so it is the one with the most chances of giving results
comp      <- comparisons[2]
data_comp <- list(data = d[d$Comparison == comp, ], se_track = spectronaut_DEPs$se_track)

nrow(data_comp$data)                                   # FIX ME: expected 7261
sum(data_comp$data$Change %in% c("Up", "Down"))        # FIX ME: expected 412

#############################################
# WHICH FILE AND WHICH IDS DOES enrichPC READ
#############################################

# FIX ME: downloads the Pathway Commons file (about 250 KB in v14)
clusterProfiler:::get_pc_gmtfile()                     # FIX ME: expected one URL
x <- clusterProfiler:::get_pc_data("data.frame")
head(unique(x$gene))                                   # FIX ME: symbols (hgnc) or accessions (uniprot)?
table(x$idtype)
table(x$datasource)

###################
# DO YOUR IDS MATCH
###################

# FIX ME: percentage of your IDs that exist in the Pathway Commons file
mean(unique(na.omit(d$Gene.Names)) %in% x$gene)        # FIX ME: hgnc route
mean(unique(na.omit(d$Protein.IDs)) %in% x$gene)       # FIX ME: uniprot route; expected near 0 if the file is hgnc

##################################
# pc_enricher WITHOUT SAVING, hgnc
##################################

res_default <- pc_enricher(data_comp, keyType = "hgnc", comp = comp,
                           pvalueCutoff = 1, qvalueCutoff = 1)

names(res_default)                                     # FIX ME: expected "data" "se_track"
class(res_default$data)                                # FIX ME: expected "enrichResult"
nrow(as.data.frame(res_default$data))
head(as.data.frame(res_default$data)[, c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust")], 5)
names(metadata(res_default$se_track)$results)          # FIX ME: expected "ORA_PC_<comparison>"

#####################################
# .download_PC_data AND .load_PC_data
#####################################

f <- file.path(tempdir(), "PC_test")

.download_PC_data(f)
file.exists(paste0(f, ".rds"))                         # FIX ME: expected TRUE
list.files(pattern = "gmt.gz")                         # FIX ME: expected the .gmt.gz left in the working directory

pcdata <- .load_PC_data(f)
class(pcdata)                                          # FIX ME: a GSON object
pcdata@gsname                                          # FIX ME: expected "Pathway Commons"
pcdata@species                                         # FIX ME: expected Homo sapiens

###############################################
# fixed_pc_version = TRUE GIVES THE SAME RESULT
###############################################

res_fixed <- pc_enricher(data_comp, keyType = "hgnc", comp = comp,
                         fixed_pc_version = TRUE, file_path = f,
                         pvalueCutoff = 1, qvalueCutoff = 1)

# FIX ME: expected TRUE in both, if the version of Pathway Commons did not change between the two downloads
identical(as.data.frame(res_default$data)$ID, as.data.frame(res_fixed$data)$ID)
all.equal(as.data.frame(res_default$data)$p.adjust, as.data.frame(res_fixed$data)$p.adjust)

res_fixed$data@ontology                                # FIX ME: expected "Pathway Commons"
res_fixed$data@organism

# FIX ME: the params saved with the result (keyType, pc_file and pc_md5)
steps <- metadata(res_fixed$se_track)$steps
steps[[length(steps)]]$params

#######################################################
# save_pc_version AND fixed_pc_version AT THE SAME TIME
#######################################################

f2 <- file.path(tempdir(), "PC_test2")

res_both <- pc_enricher(data_comp, keyType = "hgnc", comp = comp,
                        save_pc_version = TRUE, fixed_pc_version = TRUE, file_path = f2,
                        pvalueCutoff = 1, qvalueCutoff = 1)

file.exists(paste0(f2, ".rds"))                        # FIX ME: expected TRUE
nrow(as.data.frame(res_both$data))                     # FIX ME: expected the same number as res_default

##############
# WRONG INPUTS
##############

# FIX ME: the three calls must fail and show a message
tryCatch(pc_enricher(data_comp, "hgnc", comp, fixed_pc_version = TRUE),
         error = function(e) conditionMessage(e))                    # FIX ME: file_path has to be given
tryCatch(pc_enricher(data_comp, "hgnc", comp, save_pc_version = TRUE),
         error = function(e) conditionMessage(e))                    # FIX ME: file_path has to be given
tryCatch(pc_enricher(data_comp, "hgnc", comp, fixed_pc_version = TRUE,
                     file_path = file.path(tempdir(), "does_not_exist")),
         error = function(e) conditionMessage(e))                    # FIX ME: the file does not exist

#################
# keyType uniprot
#################

# FIX ME: expected a warning and, if the file has HGNC symbols, no match: add_results() then stops on a NULL result
warns <- character(0)

out_up <- tryCatch(
  withCallingHandlers(
    pc_enricher(data_comp, keyType = "uniprot", comp = comp, pvalueCutoff = 1, qvalueCutoff = 1),
    warning = function(w){
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
  error = function(e) conditionMessage(e))

warns
out_up

##########
# CLEANING
##########

# FIX ME: removes the .gmt.gz left by .download_PC_data in the working directory (it only deletes that file)
unlink(basename(clusterProfiler:::get_pc_gmtfile()))