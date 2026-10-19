#####################################################################

# Unifying Spectronaut input data into the same format through NADIA

#####################################################################

library(NADIA)

source("TFM_MUUBC_CdlCR/automatic_selection_NADIA_methods.R")

## If there's something whitout statistical analysis, NADIA will be use

## For NADIA output : duckDB

loading_nadia <- function(file_path) {
  nadia_db <- read_nadia(file_path)
  return (nadia_db)
}


## For spectronaut output -> to obtain a NADIA object
loading_spectronaut <- function(file_path, 
                                
                                #To indicate if the statistical analysis is done
                                spectronaut_stat_analyzed = FALSE,
                                
                                #Other parameters for preprocessing spectronaut not analyzed data
                                condition_order,
                                verbose_preprocess = FALSE,
                                
                                export_dir = NULL, #For the whole process 
                                
                                agg_coverage_run, agg_coverage_global, agg_mw, 
                                agg_cscore_runwise, timestamp_suffix, 
                                verbose_preprocess = FALSE, 
                                
                                #If not analyzed - the method selection will be automatic as default
                                manual_stat_analysis = FALSE,
                                statistical_comparisons = NULL,
                                verbose_process_proteomics = FALSE,
                                
                                # Other parameters for processing proteomics
                                min_reps_filter_ms = NULL,
                                min_groups_filter_ms = 1,
                                norm_method_ms = "cycloess",
                                cyclic_loess_method_ms = "fast",
                                cyclic_loess_iterations_ms = 3,
                                cyclic_loess_span_ms = 0.7,
                                batch_correct_ms = FALSE,
                                batch_column_ms = "Batch",
                                batch_algorithm_ms = "ComBat",
                                batch_ComBat_mode_ms = 1,
                                batch_covariates_ms = NULL,
                                batch_qualitycontrol_ms = FALSE,
                                imp_method_ms = "combo",
                                mar_method_ms = "Impseqrob",
                                mnar_method_ms = "min",
                                prop_na_mnar_ms = 0.51,
                                prop_present_mar_ms = 0.5,
                                min_present_mar_ms = 1,
                                require_n_conditions_ms = 1,
                                max_na_prop_ms = NULL,
                                method_args_ms = list(),
                                with_value_ms = NA_real_,
                                comparisons_ms = NULL,
                                control_ms = NULL,
                                logFC_threshold_ms = 0,
                                alpha_ms = 0.05,
                                eBayes_trend_ms = NULL,
                                eBayes_robust_ms = NULL,
                                de_method_ms = "limma",
                                covariate_df_ms = NULL,
                                covariate_column_ms = NULL,
                                bio_replicate_column_ms = NULL,
                                export_normalized_ms = TRUE,
                                export_imputed_ms = TRUE,
                                export_format_ms = "tsv",
                                export_volcano_ms = TRUE,
                                export_boxplot_ms = TRUE,
                                export_pca_ms = TRUE,
                                
                                # If pattern profiled is already done
                                pattern_profiled = FALSE,
                                
                                # If is not done, and the user wants to do it, parameters will be the default ones
                                manual_pattern_profile = FALSE,
                                
                                # Parameters for manual pattern profiler configuration
                                se_proc,
                                DEPs_results,
                                assay_name = NULL,
                                filter_mode = c("any", "all", "specific"),
                                alpha = 0.05,
                                comparison = NULL,
                                condition_order = NULL,
                                aggregate = c("median", "mean"),
                                c_range = 2:10,
                                auto_select_c = TRUE,
                                c = NULL,
                                selection_method = c("xb", "consensus", "elbow"),
                                min_membership = 0.25,
                                seed = 42,
                                seeds = c(42, 123, 456),
                                output_file = NULL,
                                verbose = TRUE,
                                
                                data_organism = NULL

                               ){
  
  # Checking parameters 
  for (param in list(
    list(val = spectronaut_stat_analyzed, name = "spectronaut_stat_analyzed"),
    list(val = manual_stat_analysis,      name = "manual_stat_analysis"),
    list(val = pattern_profiled,          name = "pattern_profiled"),
    list(val = manual_pattern_profile,    name = "manual_pattern_profile")
  )) {
    if (!is.logical(param$val) || is.na(param$val) || length(param$val) != 1) {
      stop("'", param$name, "' must be TRUE or FALSE, but received: ", deparse(param$val))
    }
  }
  
  # If export_path is not NULL, each step will be saved on one folder 
  if (!is.null(export_path)) {
    exporting_prepro <- file.path(export_path, "preprocess_spectronaut_data"),
    exporting_processed  <- file.path(export_path, "proteomics_processed_data"),
    exporting_pattern_profiler = file.path(export_dir, "pattern_profiler_data")
    
    
    dir.create(exporting_prepro, recursive = TRUE, showWarnings = TRUE)
    dir.create(exporting_processed,  recursive = TRUE, showWarnings = TRUE)
    dir.create(exporting_pattern_profiler,  recursive = TRUE, showWarnings = TRUE)
    
  } else { # If is NULL, nothing is saved to disk.
    
    exporting_prepro <- NULL,
    exporting_processed  <- NULL, 
    exporting_pattern_profiler = NULL
    
  }
  
  if (spectronaut_stat_analyzed == FALSE){
    
    # Calling to preprocess spectronaut NADIA function
    preproc_spectronaut_data <- preprocess_spectronaut(
                                      file_path = file_path,
                                      condition_order = condition_order,
                                      export_dir = exporting_prepro,
                                      agg_coverage_run = agg_coverage_run,
                                      agg_coverage_global = agg_coverage_global,
                                      agg_mw = agg_mw,
                                      agg_cscore_runwise = agg_cscore_runwise,
                                      timestamp_suffix = timestamp_suffix,
                                      verbose = verbose_preprocess)

    
    if (manual_stat_analysis == FALSE){
      # If the method selection will be selected automatically
      [normalization_autoselected_methods, 
       imputation_autoselected_methods] <- automatic_method_selections(
                                             preproc_data = preproc_spectronaut_data, 
                                             export_path = export_dir)
      
      # Calling to process_proteomics NADIA function
      processed_proteomics_data <- process_proteomics(
                    preprocessing = preproc_spectronaut_data,
                    export_dir = exporting_processed,
                    norm_method = normalization_autoselected_methods[[1]],
                    imp_method = "combo",
                    mar_method = imputation_autoselected_methods$Method[1],
                    mnar_method = imputation_autoselected_methods$Method[length(imputation_autoselected_methods)],
                    comparisons = statistical_comparisons,
                    verbose = verbose_process_proteomics)
    }
    else if (manual_stat_analysis == TRUE) { 
      # Calling to process_proteomics NADIA function when manual 
      # selection of parameters option is true
      processed_proteomics_data <- process_proteomics(
        preprocessing = preproc_spectronaut_data,
        export_dir = exporting_processed,
        min_reps_filter = min_reps_filter_ms,
        min_groups_filter = min_groups_filter_ms,
        norm_method = norm_method_ms,
        cyclic_loess_method = cyclic_loess_method_ms,
        cyclic_loess_iterations = cyclic_loess_iterations_ms,
        cyclic_loess_span = cyclic_loess_span_ms,
        batch_correct = batch_correct_ms,
        batch_column = batch_column_ms,
        batch_algorithm = batch_algorithm_ms,
        batch_ComBat_mode = batch_ComBat_mode_ms,
        batch_covariates = batch_covariates_ms,
        batch_qualitycontrol = batch_qualitycontrol_ms,
        imp_method = imp_method_ms,
        mar_method = mar_method_ms,
        mnar_method = mnar_method_ms,
        prop_na_mnar = prop_na_mnar_ms,
        prop_present_mar = prop_present_mar_ms,
        min_present_mar = min_present_mar_ms,
        require_n_conditions = require_n_conditions_ms,
        max_na_prop = max_na_prop_ms,
        method_args = method_args_ms,
        with_value = with_value_ms,
        comparisons = comparisons_ms,
        control = control_ms,
        logFC_threshold = logFC_threshold_ms,
        alpha = alpha_ms,
        eBayes_trend = eBayes_trend_ms,
        eBayes_robust = eBayes_robust_ms,
        de_method = de_method_ms,
        covariate_df = covariate_df_ms,
        covariate_column = covariate_column_ms,
        bio_replicate_column = bio_replicate_column_ms,
        export_normalized = export_normalized_ms,
        export_imputed = export_imputed_ms,
        export_format = export_format_ms,
        export_volcano = export_volcano_ms,
        export_boxplot = export_boxplot_ms,
        export_pca = export_pca_ms,
        verbose = verbose_process_proteomics
      )
    }
    }
  }
  
  
  ### FALTA TODA LA PARTE DE RE-ESTRUCTURAR EL SPECTRONAUT CON EL ANÁLISIS YA HECHO
  
  else {
    preproc_spectronaut_data 
    
  }
  
  if (pattern_profiled == FALSE){
    
    pattern_prof_spectronaut <- pattern_profiler_analysis(
      
      # FIX ME: poner argumentos
      
    )
    
    # Writing NADIA to homogeneus results
    
    write_nadia(spectronaut_loading,
                preproc_spectronaut_data,
                result = processed_proteomics_data,
                pattern_profiler = pattern_prof_spectronaut,
                overwrite = overwrite_nadia,
                verbose = verbose_nadia
    )
    
  }
  else {
    ## EXTRAER el pattern profile de los datos cargados. 
    #If spectronaut_stat_analysis is true, how im going to manage the pattern profile? Can the user input one with the NADIA format or is just able to make with NADIA? 
    
    # Writing NADIA to homogeneus results
    
    write_nadia(spectronaut_loading,
                preproc_spectronaut_data,
                result = processed_proteomics_data,
                pattern_profiler = NULL,
                overwrite = overwrite_nadia,
                verbose = verbose_nadia
                )
  }
}
  


# Parameters for process proteomics NADIA function

## For LFQ output
## For TMT output
## For DIANN output