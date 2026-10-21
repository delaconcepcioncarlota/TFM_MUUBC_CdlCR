#####################################################################

# Loading Spectronaut DEPs input data

# Checking presence of compulsory columns: Protein.IDs, Comparison, Gene.Names, 
#                                          logFC, P.Value, adj.P.Val

# Column to be added: Change (Up/No Change/Down) depends on p-val threshold

#####################################################################

library(NADIA)

source("TFM_MUUBC_CdlCR/automatic_selection_NADIA_methods.R")


## Spectronaut output -> like-NADIA object
loading_spectronaut <- function(spectronaut_path, 
                                filtered = FALSE,
                                
                                # To filter data when filtered is FALSE
                                logFC = 1,
                                Qval = 0.05,
                                
                                file_format = "tsv" 
                                # FIX ME: cuando este acabada, poner csv u otros seps tb
                                ){
  valid_format="tsv"
  
  #############################
  # CHECKING PATH AND EXTENSION
  #############################
  
  # Check that the path exists
  if (!file.exists(spectronaut_path)) {
    stop("The path does not exist: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that the path is a file, not a directory
  if (dir.exists(spectronaut_path)) {
    stop("The path must be a file, not a directory: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that there is read permission (mode = 4 -> read)
  if (file.access(spectronaut_path, mode = 4) != 0) {
    stop("No read permission for: ", spectronaut_path, call. = FALSE)
  }
  
  # Check that the file extension matches the declared file_format
  file_ext <- tolower(tools::file_ext(spectronaut_path))
  if (file_ext != file_format) {
    stop("The file extension (.", file_ext, ") does not match file_format = '",
         file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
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
    file_format <- match.arg(file_format, choices = valid_format)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }
  
  spectronaut_raw = read.delim(spectronaut_path)
  
  
  
  
}
