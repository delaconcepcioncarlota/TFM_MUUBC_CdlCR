##############################
#Function to load NADIA data
##############################

loading_nadia <- function(nadia_path, file_format){
  
  # Check that file_format has length 1 (only one format allowed).
  if (!missing(file_format) && length(file_format) != 1) {
    stop("`file_format` must be a single value: 'nadia' or 'tsv'.", call. = FALSE)
  }
  
  # Validate the file format argument ("nadia" by default)
  file_format <- match.arg(file_format)
  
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
  
  # Check that the file extension matches the declared file_format
  file_ext <- tolower(tools::file_ext(nadia_path))
  if (file_ext != file_format) {
    stop("The file extension (.", file_ext, ") does not match file_format = '",
         file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
  }
  
  
  db <- read_nadia(nadia_path)
  db
  
  
}7