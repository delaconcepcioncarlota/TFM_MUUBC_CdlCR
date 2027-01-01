# ad hoc analysis

################
# LOADING PROA
################

# FIX ME: PROA must be installed for the R version used by Rscript (R-4.6.1 here)
if (!requireNamespace("PROA", quietly = TRUE)) {
  stop("PROA is not installed for this R version. Install it with devtools::install(\"TFM_MUUBC_CdlCR-fixing_orthologs\", dependencies = TRUE, upgrade = FALSE)",
       call. = FALSE)
}
library(PROA)

################
# CHECKING ARGS
################


comparisons <- c("C.24H.10MTA-24H.0MTA",
                 "C.24H.50MTA-24H.0MTA",
                 "C.48H.10MTA-48H.0MTA",
                 "C.48H.50MTA-48H.0MTA")

out_dir  <- "adHoc_results" 
run_gsea <- FALSE       # TRUE also runs GSEA and its reports

dir_all <- file.path(out_dir, "all_comparisons")
dir_ind <- file.path(out_dir, "individual_comparisons")
dir.create(dir_all, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_ind, recursive = TRUE, showWarnings = FALSE)

#############################
# LOADING AND PROCESSING DEPs
#############################

spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                 logFC       = 0.26,  # as in https://doi.org/10.3390/cells15191720
                                 adj.Pvalue  = 0.05)
spectronaut_DEPs <- processing_DEPs(spect_raw, data_type = "spectronaut")

########################################
# ORA OF ALL COMPARISONS AND ANNOTATIONS
########################################

# One call: each annotation is downloaded once and shared by the four comparisons
ora_adHoc <- ORA_analysis(data          = spectronaut_DEPs,
                        comparison    = comparisons,
                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                        subontology   = c("BP", "MF", "CC"),   # used only for GO
                        specie        = "Homo sapiens",
                        PvalCutOff    = 0.05,
                        adjPvalMethod = "BH",
                        qvalCutOff    = 0.2)

# saveRDS keeps the whole object, including the se_track attribute
saveRDS(ora_adHoc, file.path(out_dir, "ora_adHoc"))

# Every comparison must appear in the names of the results
missing_comp <- comparisons[!vapply(comparisons, function(cmp) any(endsWith(names(ora_adHoc), cmp)),
                                    logical(1))]
if (length(missing_comp) > 0) {
  warning("No ORA results for: ", paste(missing_comp, collapse = ", "),
          ". Check the names of the comparisons with names(ora_adHoc)", call. = FALSE)
}

#######################################
# REPORT WITH ALL COMPARISONS (HEATMAP)
#######################################

funct_ora_adHoc <- functional_analysis(ORA_results = ora_adHoc,
                                     comparison  = comparisons,
                                     export_dir  = dir_all,
                                     file_name   = "res_ora_adHoc_comparisons")

###########################
# ONE REPORT PER COMPARISON
###########################

funct_ora_ind <- list()
for (cmp in comparisons) {
  # A failure in one comparison does not stop the others
  funct_ora_ind[[cmp]] <- tryCatch(
    functional_analysis(ORA_results = ora_adHoc,
                        comparison  = cmp,
                        export_dir  = dir_ind,
                        file_name   = paste0("res_ora_", gsub("[^A-Za-z0-9_.-]", "_", cmp))),
    error = function(e) {
      warning("functional_analysis failed for ", cmp, ": ", conditionMessage(e), call. = FALSE)
      NULL
    })
}

#############################
# OPTIONAL: GSEA, SAME SCHEME
#############################

if (run_gsea) {
  gsea_adHoc <- GSEA_analysis(data          = spectronaut_DEPs,
                            comparison    = comparisons,
                            ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                            subontology   = c("BP", "MF", "CC"),
                            specie        = "Homo sapiens",
                            PvalCutOff    = 0.05,
                            adjPvalMethod = "BH")
  saveRDS(gsea_adHoc, file.path(out_dir, "gsea_adHoc.rds"))
  
  funct_gsea_all <- functional_analysis(GSEA_results = gsea_adHoc,
                                        comparison   = comparisons,
                                        export_dir   = dir_all,
                                        file_name    = "res_gsea_adHoc_comparisons")
  
  funct_gsea_ind <- list()
  for (cmp in comparisons) {
    funct_gsea_ind[[cmp]] <- tryCatch(
      functional_analysis(GSEA_results = gsea_adHoc,
                          comparison   = cmp,
                          export_dir   = dir_ind,
                          file_name    = paste0("res_gsea_", gsub("[^A-Za-z0-9_.-]", "_", cmp))),
      error = function(e) {
        warning("functional_analysis (GSEA) failed for ", cmp, ": ", conditionMessage(e), call. = FALSE)
        NULL
      })
  }
}