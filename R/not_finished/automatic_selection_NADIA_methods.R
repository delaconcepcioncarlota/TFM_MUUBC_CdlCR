## AUTOMATED NORMALIZATION AND IMPUTATION SELECTION

automatic_method_selections <- function(preproc_data, export_path = NULL) {
  
  # Create the output folders only if the user wants to save the metrics.
  # If export_path is not null, will be saved on a folder
  if (!is.null(export_path)) {
    norm_dir <- file.path(export_path, "norm_metrics")
    imp_dir  <- file.path(export_path, "imp_metrics")
    
    dir.create(norm_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(imp_dir,  recursive = TRUE, showWarnings = FALSE)
  } else { # If export_path is null, will not be saved on disc
    norm_dir <- NULL
    imp_dir  <- NULL
    
  }
  
  # Normalization metrics
  se_norm <- nm_prepare_se(preproc_data, verbose = FALSE)
  norm_metrics <- normalization_metrics(se_norm,
                                        methods = "all",
                                        output_dir = norm_dir)
  
  # Imputation metrics, computed on the data normalized with the best method
  se_imp <- im_prepare_se(preproc_data, norm_method = best_norm)
  imp_metrics <- imputation_metrics(se_imp,
                                    assay_name = best_norm,
                                    pattern = "from_data",
                                    output_dir = imp_dir)
  
  # Return the full metrics tables for normalization and imputation
  list(norm = norm_metrics$final_rank,
       imp  = imp_metrics$metrics_table)
}