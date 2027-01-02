# adHoc_analysis.R
# Run it from the root folder of the package (the one with DESCRIPTION):
#   Rscript checking_data/results/adHoc_analysis.R

################
# CHECKING ARGS
################

comparisons <- c("C.24H.10MTA-24H.0MTA",
                 "C.24H.50MTA-24H.0MTA",
                 "C.48H.10MTA-48H.0MTA",
                 "C.48H.50MTA-48H.0MTA")

out_dir        <- "adHoc_results"
run_gsea       <- FALSE   # TRUE also runs GSEA and its reports
reinstall_PROA <- TRUE    # TRUE: PROA is uninstalled and installed again from the source folder
# FIX ME: TRUE reuses adHoc_results/ora_adHoc if it exists (skips the ORA); FALSE repeats the whole ORA
reuse_ora      <- TRUE

# Pandoc is checked now so the script does not fail after the long steps
if (!requireNamespace("rmarkdown", quietly = TRUE) || !rmarkdown::pandoc_available()) {
  stop("Pandoc was not found. Set RSTUDIO_PANDOC or add it to the PATH before running this script",
       call. = FALSE)
}

dir_all <- file.path(out_dir, "all_comparisons")
dir_ind <- file.path(out_dir, "individual_comparisons")
dir.create(dir_all, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_ind, recursive = TRUE, showWarnings = FALSE)

#####################
# REINSTALLING PROA
#####################

if (reinstall_PROA) {
  
  if (!requireNamespace("devtools", quietly = TRUE)) {
    stop("'devtools' is not installed. Install it with install.packages(\"devtools\")", call. = FALSE)
  }
  
  # Root of the package: first folder, from the working directory upwards, with the DESCRIPTION of PROA
  find_pkg_root <- function(start = getwd()) {
    dir <- normalizePath(start, winslash = "/", mustWork = TRUE)
    repeat {
      desc <- file.path(dir, "DESCRIPTION")
      if (file.exists(desc) && identical(unname(read.dcf(desc, fields = "Package")[1, 1]), "PROA")) {
        return(dir)
      }
      parent <- dirname(dir)
      if (identical(parent, dir)) return(NULL)
      dir <- parent
    }
  }
  
  pkg_root <- find_pkg_root()
  if (is.null(pkg_root)) {
    stop("The DESCRIPTION of PROA was not found from '", getwd(),
         "'. Run the script from the root folder of the package", call. = FALSE)
  }
  
  # Uninstalling (from the library where it is installed)
  old <- find.package("PROA", quiet = TRUE)
  if (length(old) > 0) {
    message("Removing the installed PROA: ", old[1])
    remove.packages("PROA", lib = dirname(old[1]))
  }
  
  # Installing with the Suggests and without updating any package already installed
  message("Installing PROA from: ", pkg_root)
  if (requireNamespace("BiocManager", quietly = TRUE)) {
    options(repos = BiocManager::repositories())
  }
  devtools::install(pkg_root, dependencies = TRUE, upgrade = FALSE,
                    build_vignettes = FALSE, reload = FALSE)
}

library(PROA)
message("PROA ", as.character(utils::packageVersion("PROA")), " loaded from: ", find.package("PROA"))
message("Template of the report: ", system.file("template", "summary.Rmd", package = "PROA"))

#############################
# LOADING AND PROCESSING DEPs
#############################

ora_file      <- file.path(out_dir, "ora_adHoc")
use_saved_ora <- reuse_ora && file.exists(ora_file)

# The DEPs are only needed to compute the ORA or the GSEA
if (!use_saved_ora || run_gsea) {
  spect_raw <- loading_spectronaut("../Spectronaut_PLC_MTA_candidates_all.tsv",
                                   logFC       = 0.26,  # as in https://doi.org/10.3390/cells15191720
                                   adj.Pvalue  = 0.05)
  spectronaut_DEPs <- processing_DEPs(spect_raw, data_type = "spectronaut")
}

########################################
# ORA OF ALL COMPARISONS AND ANNOTATIONS
########################################

if (use_saved_ora) {
  message("Reading the saved ORA: ", ora_file)
  ora_adHoc <- readRDS(ora_file)
} else {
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
  saveRDS(ora_adHoc, ora_file)
}

# Every comparison must appear in the names of the results
missing_comp <- comparisons[!vapply(comparisons, function(cmp) any(endsWith(names(ora_adHoc), cmp)),
                                    logical(1))]
if (length(missing_comp) > 0) {
  warning("No ORA results for: ", paste(missing_comp, collapse = ", "),
          ". Check the names of the comparisons with names(ora_adHoc)", call. = FALSE)
}

#######################################
# REPORT WITH ALL COMPARISONS (bubblePlot)
#######################################

# A failure here does not stop the individual reports
funct_ora_adHoc <- tryCatch(
  functional_analysis(ORA_results = ora_adHoc,
                      comparison  = comparisons,
                      export_dir  = dir_all,
                      file_name   = "res_ora_adHoc_comparisons"),
  error = function(e) {
    warning("functional_analysis failed for all the comparisons: ", conditionMessage(e), call. = FALSE)
    NULL
  })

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
  
  funct_gsea_all <- tryCatch(
    functional_analysis(GSEA_results = gsea_adHoc,
                        comparison   = comparisons,
                        export_dir   = dir_all,
                        file_name    = "res_gsea_adHoc_comparisons"),
    error = function(e) {
      warning("functional_analysis (GSEA) failed for all the comparisons: ", conditionMessage(e), call. = FALSE)
      NULL
    })
  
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
