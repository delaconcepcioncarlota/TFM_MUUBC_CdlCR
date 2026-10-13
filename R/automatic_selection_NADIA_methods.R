## AUTOMATED NORMALIZATION AND IMPUTATION SELECTION

automatic_method_selections <- function (export_path = NULL, preproc_data){
  
  
  
  #To store the data on export_path
  if (export_path != NULL) {
    # Normalization metrics
    
    se_norm <- nm_prepare_se(preproc_data, verbose = FALSE)
    
    norm_metrics <- normalization_metrics(se_norm, 
                                          methods = "all",
                                          output_dir = file.path(export_dir,"norm_metrics"))
    
    norm_method <- norm_metrics$final_rank
    
    # Imputation metrics
    
    se_imp <- im_prepare_se(preproc_data,
                            norm_method = norm_metrics$final_rank$Method[1])
    
    imp_metrics <- imputation_metrics(se_imp,
                                      assay_name = norm_metrics$final_rank$Method[1],
                                      pattern = "from_data",
                                      output_dir = file.path(export_dir,"imp_metrics"))
    
    imp_method <- imp_metrics$metrics_table
    
    return (list(norm = norm_method, 
                 imp = imp_method
    ))
  }
  
  #If the data should not be saved, export_path = NULL
  
  else {
    # Normalization metrics
    
    se_norm <- nm_prepare_se(preproc_data, verbose = FALSE)
    
    norm_metrics <- normalization_metrics(se_norm, 
                                          methods = "all",
                                          output_dir = export_path)
    
    norm_method <- norm_metrics$final_rank
    
    # Imputation metrics
    
    se_imp <- im_prepare_se(preproc_data,
                            norm_method = norm_metrics$final_rank$Method[1])
    
    imp_metrics <- imputation_metrics(se_imp,
                                      assay_name = norm_metrics$final_rank$Method[1],
                                      pattern = "from_data",
                                      output_dir = export_path)
    
    imp_method <- imp_metrics$metrics_table
    
    return (list(norm = norm_method, 
                 imp = imp_method
    ))
  }
  
  
}