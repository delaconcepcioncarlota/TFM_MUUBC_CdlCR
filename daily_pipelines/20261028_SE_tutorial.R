#' Learning how Summarized Expriment package works
#' 
#' First of all, the libary should be loaded
library(SummarizedExperiment)
#' Then, a simulated data matrix will be created
#' The seed is established in order to obtain reproducible data
set.seed(1)
mat <- matrix(rlnorm(24, meanlog = 15, sdlog = 1), nrow = 6,
              dimnames = list(paste0("P", 1:6), paste0("S", 1:4)))
#' Now, a summarized experiment object will be created for this matrix

se0 <- SummarizedExperiment(
  assays   = list(Spectronaut = mat),
  colData  = DataFrame(Condition = c("A","A","B","B"), row.names = colnames(mat)),
  rowData  = DataFrame(Protein.IDs = rownames(mat), row.names = rownames(mat)),
  metadata = list(data_type = "proteomics")     # Data type
)

#' In order to manipulate the se object, to add new metadata info, 
#' the steps are the following
se1 <- se0
se1_metadata <- metadata(se1)

#' New entries for the list metadata are added and, inside them, empty lists
se1_metadata$steps <- list()
se1_metadata$results <- list()

se1_metadata$steps[["loaded"]] <- list (
    order = length(se1_metadata$steps)+1L,
    assays = assayNames(se1),
    params=list(),
    time = Sys.time()
)
#' The new metadata replace the old one maintaining the previous info
metadata(se1) <- se1_metadata
metadata(se1)

#' In order to add a new Assay, the first step is copy the last SE object
se2 <- se1

#' Then, a new matrix can be saved with new assay name directly just aplying the  
#' function to the previous assay
assay(se2,"DEPs") <- procesing_DEPs(assay(se1, "Spectronaut"), assayNames(se2)[1])

#' Now, new step should be added, for example, processing

se2_metadata <- metadata(se2)                                 
se2_metadata$steps[["processing"]] <- list(
  order  = length(se2_metadata$steps) + 1L,     # Step : 2                     
  assays = assayNames(se2),                     # "Spectronaut" "DEPs"
  params = list(obtaining = "DEPs"),
  time   = Sys.time()
)
metadata(se2) <- se2_metadata  

#' Now, I have the object with two matrices, one of the spectronaut data (should
#' be, but really is fake data) and th eother one with DEPs output (Gene.Name
#' and Change added)
#' 
#' > metadata(se2)$steps$loaded$assays
#' [1] "Spectronaut"
#' 
#' > metadata(se2)$steps$processing$assays
#' [1] "Spectronaut" "DEPs" 
#' 
#' 
#' In order to make a GSEA analysis, i can create another se object called se3
#' 
se3 <- se2                                      

se3_metadata <- metadata(se3)                                       
se3_metadata$steps[["GSEA"]] <- list(
  order  = length(se3_metadata$steps) + 1L,  # Step : 3
  assays = assayNames(se3), # No se han añadido assays, el analisis de GSEA va a results
  params = list(),
  time   = Sys.time()
)

#' Habría que mirar que objeto va aqui
se3_metadata$results[["GSEA"]] <- GSEA_analysis(assay(se2,"DEPs")) 
metadata(se3) <- se3_metadata    