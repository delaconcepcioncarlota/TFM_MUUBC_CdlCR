##############################
#Function to load NADIA data
##############################

loading_nadia <- function(nadia_path, file_format = NULL){

  valid_formats <- c("nadia", "tsv") # Valid formats for loading NADIA function

  #############################
  # CHECKING PATH AND EXTENSION
  #############################
  
  # Check that the path exists
  if (!file.exists(nadia_path)) {
    stop("The path does not exist: ", nadia_path, call. = FALSE)
  }
  
  # Check that the path is a file, not a directory
  if (dir.exists(nadia_path)) {
    stop("The path must be a file, not a directory: ", nadia_path, call. = FALSE)
  }
  
  # Check that there is read permission (mode = 4 -> read)
  if (file.access(nadia_path, mode = 4) != 0) {
    stop("No read permission for: ", nadia_path, call. = FALSE)
  }
  
  # Detect the real extension of the file and check that it is a valid one
  file_ext <- tolower(tools::file_ext(nadia_path))
  if (!file_ext %in% valid_formats) {
    stop("The file extension (.", file_ext, ") is not supported. ",
         "Expected one of: .", paste(valid_formats, collapse = ", ."), call. = FALSE)
  }
  
  if (is.null(file_format)) {
    # No format declared - use the one detected from the file extension
    file_format <- file_ext
  } else {
    # Format declared - must be a single valid value
    if (length(file_format) != 1) {
      stop("`file_format` must be a single value: 'nadia' or 'tsv'.", call. = FALSE)
    }
    file_format <- match.arg(file_format, choices = valid_formats)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }
  
  db <- list()
  
  db$data <- read_nadia(nadia_path)
  db$se_track <- SummarizedExperiment(assays = list("NADIA" = db$data$DEPs_results),
                                      metadata = list(data_type = "NADIA",
                                                      raw_data = db$data,
                                                      params = list(
                                                        "path" = nadia_path,
                                                        "file_format" = file_format
                                                      )))
  return(db)
  
  
}

