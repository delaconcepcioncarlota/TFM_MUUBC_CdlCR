#####################################################################

# Loading Spectronaut DEPs input data

# Checking presence of compulsory columns: Protein.IDs, Comparison, Gene.Names, 
#                                          logFC, P.Value, adj.P.Val

# Column to be added: Change (Up/No Change/Down) depends on p-val threshold

#####################################################################

library(NADIA)

source("TFM_MUUBC_CdlCR/automatic_selection_NADIA_methods.R")


## For spectronaut output -> to obtain a NADIA object
loading_spectronaut <- function(spectronaut_path, file_format="tsv"){
  
  # Check that file_format has length 1 (only one format allowed).
  if (!missing(file_format) && length(file_format) != 1) {
    stop("`file_format` must be a single value: 'nadia' or 'tsv'.", call. = FALSE)
  }
  
  # Validate the file format argument ("tsv" by default)
  file_format <- match.arg(file_format)
  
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
  
  
  
}
