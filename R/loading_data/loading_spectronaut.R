#####################################################################

# Loading Spectronaut DEPs input data

# Checking presence of compulsory columns: Protein.IDs, Comparison, Gene.Names, 
#                                          logFC, P.Value, adj.P.Val

# Column to be added: Change (Up/No Change/Down) depends on p-val threshold

#####################################################################

library(NADIA)
library(UniProt.ws) #To obtain gene names 

source("TFM_MUUBC_CdlCR/automatic_selection_NADIA_methods.R")


## Spectronaut output -> like-NADIA object
loading_spectronaut <- function(spectronaut_path, 
                                filtered = FALSE,
                                
                                # To filter data when filtered is FALSE
                                logFC = 1,
                                adj.Pvalue = 0.05,
                                
                                file_format = NULL
                                # FIX ME: cuando este acabada, poner csv u otros seps tb
                                ){
  valid_format="tsv" # FIX ME: si se ponen más -> valid_formats
  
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
  file_ext <- tolower(tools::file_ext(spectronaut_path))
  if (!file_ext %in% valid_format) {
    stop("The file extension (.", file_ext, ") is not supported. ",
         "Expected one of: .", paste(valid_format, collapse = ", ."), call. = FALSE)
  }
  
  if (is.null(file_format)) {
    # No format declared - use the one detected from the file extension
    file_format <- file_ext
  } else {
    # Format declared - must be a single valid value
    if (length(file_format) != 1) {
      stop("`file_format` must be a single value: 'tsv'.", call. = FALSE)
    }
    file_format <- match.arg(file_format, choices = valid_format)
    
    # Also must match the real extension of the file
    if (file_ext != file_format) {
      stop("The file extension (.", file_ext, ") does not match file_format = '",
           file_format, "'. Expected a .", file_format, " file.", call. = FALSE)
    }
  }
  
  # Reading data
  spectronaut_raw <- read.delim(spectronaut_path)
  
  # Obtaining Gene Names
  
  ids <- unique(unlist(strsplit(spectronaut_raw$Protein.Groups, ";")))
  map <- mapUniProt(from = "UniProtKB_AC-ID", to = "Gene_Name", query = ids)
  
  gene_names = #LLAMADA A PAQUETE QUE DEVUELVA GENE NAMES A PARTIR DE PROTIEN GROUPS
    
  # P-value adjustment for homogeneous column names and data treatment  
  warning("P value is being adjusted")
  spectronaut_raw$pValAdj <- p.adjust(spectronaut_raw$Pvalue, method = "BH")  
  
  # Creating the output dataframe  
  spectronaut_output <- data.frame(
    Protein.IDs = spectronaut_raw$ProteinGroups,
    Comparison = spectronaut_raw$Comparison.group1.group2,
    Gene.Names = gene_names,
    logFC = spectronaut_raw$AVG.Log2.Ratio,
    P.Value = spectronaut_raw$Pvalue,
    adj.P.Val = spectronaut_raw$Qvalue,
    Change = NULL
  )
  spectronaut_output$Change <- get_change(spectronaut_output, logFC, adj.Pvalue)
  
  return(spectronaut_output)
}
