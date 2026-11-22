# checking libraries

cran_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "knitr",
  "tibble"
)

for(pkg in cran_packages){
  if(!requireNamespace(pkg, quietly = TRUE)){
    install.packages(pkg)
  }
}

if(!requireNamespace("BiocManager", quietly = TRUE)){
  install.packages("BiocManager")
}

bioc_packages <- c(
  "AnnotationDbi",
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "org.Dr.eg.db",
  "org.At.tair.db",
  "org.Dm.eg.db",
  "org.Xl.eg.db",
  #"org.Oa.eg.db",
  "org.EcK12.eg.db"
)

for(pkg in bioc_packages){
  if(!requireNamespace(pkg, quietly = TRUE)){
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# Loading libraries

library(AnnotationDbi)

library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(org.Dr.eg.db)
library(org.At.tair.db)
library(org.Dm.eg.db)
library(org.Xl.eg.db)
#library(org.Oa.eg.db)
library(org.EcK12.eg.db)

library(dplyr)
library(tidyr)
library(purrr)
library(knitr)
library(tibble)

# Generating data base

species_db <- list(
  Hs = org.Hs.eg.db,
  Mm = org.Mm.eg.db,
  Dr = org.Dr.eg.db,
  #Ec = org.EcK12.eg.db,
  #At = org.At.tair.db,
  Dm = org.Dm.eg.db,
  Xl = org.Xl.eg.db#,
  #Oa = org.Oa.eg.db
)

# Generating table

xref_tables <- list()

for(sp in names(species_db)) {
  
  db <- species_db[[sp]]
  
  xref <- AnnotationDbi::select(
    db,
    keys = AnnotationDbi::keys(
      db,
      keytype = "ENTREZID"
    ),
    keytype = "ENTREZID",
    columns = c(
      "SYMBOL",
      "UNIPROT"
    )
  )
  
  xref <- xref |>
    distinct()
  
  xref_tables[[sp]] <- xref
}

# Downloading identifications
for(sp in names(xref_tables)) {
  
  xref <- xref_tables[[sp]]
  
  assign(
    paste0("symbol_",sp),
    unique(na.omit(xref$SYMBOL)),
    envir = .GlobalEnv
  )
  
  assign(
    paste0("uniprot_",sp),
    unique(na.omit(xref$UNIPROT)),
    envir = .GlobalEnv
  )
  
  assign(
    paste0("entrez_",sp),
    unique(na.omit(xref$ENTREZID)),
    envir = .GlobalEnv
  )
}

# Conversion function
convert_ids <- function(
    ids,
    xref,
    from,
    to
){
  
  xref |>
    filter(
      .data[[from]] %in% ids
    ) |>
    select(
      all_of(from),
      all_of(to)
    ) |>
    distinct()
}

# Calculating recovery
calc_recovery <- function(
    original_ids,
    result,
    output_col
){
  
  recovered <- unique(
    na.omit(
      result[[output_col]]
    )
  )
  
  tibble(
    n_input = length(unique(original_ids)),
    n_output = length(recovered),
    pct_recovered =
      round(
        100 *
          length(recovered) /
          length(unique(original_ids)),
        2
      )
  )
}

# Direct conversion 

run_direct <- function(
    ids,
    xref,
    source,
    target
){
  
  convert_ids(
    ids = ids,
    xref = xref,
    from = source,
    to = target
  )
}

# Inverse convertion
run_indirect <- function(
    ids,
    xref,
    source,
    middle,
    target
){
  
  step1 <- convert_ids(
    ids,
    xref,
    source,
    middle
  )
  
  middle_ids <- unique(
    na.omit(
      step1[[middle]]
    )
  )
  
  step2 <- convert_ids(
    middle_ids,
    xref,
    middle,
    target
  )
  
  list(
    step1 = step1,
    step2 = step2
  )
}

# Benchmarking

id_types <- c(
  "SYMBOL",
  "UNIPROT",
  "ENTREZID"
)

results <- list()
summary_list <- list()
validation_list <- list()

# Filling the table

for(sp in names(xref_tables)) {
  
  message("Running: ", sp)
  
  xref <- xref_tables[[sp]]
  
  source_ids <- list(
    
    SYMBOL =
      get(
        paste0("symbol_",sp)
      ),
    
    UNIPROT =
      get(
        paste0("uniprot_",sp)
      ),
    
    ENTREZID =
      get(
        paste0("entrez_",sp)
      )
  )
  
  for(source in id_types) {
    
    others <- setdiff(
      id_types,
      source
    )
    
    ###################################################
    # DIRECTAS
    ###################################################
    
    for(target in others) {
      
      conv <- run_direct(
        source_ids[[source]],
        xref,
        source,
        target
      )
      
      summary_list[[length(summary_list)+1]] <- calc_recovery(
        source_ids[[source]],
        conv,
        target
      ) |>
        
        mutate(
          species = sp,
          original = source,
          path = "direct",
          output = target
        )
    }
    
    ###################################################
    # INDIRECTA 1
    ###################################################
    
    middle <- others[1]
    target <- others[2]
    
    indirect <- run_indirect(
      source_ids[[source]],
      xref,
      source,
      middle,
      target
    )
    
    summary_list[[length(summary_list)+1]] <- calc_recovery(
      source_ids[[source]],
      indirect$step2,
      target
    ) |>
      
      mutate(
        species = sp,
        original = source,
        path = paste0(
          "via_",
          middle
        ),
        output = target
      )
    
    ###################################################
    # INDIRECTA 2
    ###################################################
    
    indirect <- run_indirect(
      source_ids[[source]],
      xref,
      source,
      target,
      middle
    )
    
    summary_list[[length(summary_list)+1]] <- calc_recovery(
      source_ids[[source]],
      indirect$step2,
      middle
    ) |>
      
      mutate(
        species = sp,
        original = source,
        path = paste0(
          "via_",
          target
        ),
        output = middle
      )
  }
}

# Table
summary_table <- bind_rows(
  summary_list
) |>
  
  select(
    species,
    original,
    path,
    output,
    pct_recovered
  ) |>
  
  arrange(
    species,
    original,
    path,
    output
  )

knitr::kable(
  summary_table,
  format = "markdown",
  col.names = c(
    "Species",
    "Original",
    "Path",
    "Output",
    "% recovered"
  )
)

# Final validation to UniProt

validate_roundtrip <- function(
    original_uniprot,
    final_ids,
    final_type,
    xref
){
  
  back <- convert_ids(
    final_ids,
    xref,
    final_type,
    "UNIPROT"
  )
  
  recovered <- unique(
    na.omit(
      back$UNIPROT
    )
  )
  
  overlap <- intersect(
    original_uniprot,
    recovered
  )
  
  tibble(
    original =
      length(
        unique(original_uniprot)
      ),
    
    recovered =
      length(recovered),
    
    overlap =
      length(overlap),
    
    pct_overlap =
      round(
        100 *
          length(overlap) /
          length(
            unique(original_uniprot)
          ),
        2
      ),
    
    lost =
      length(
        unique(original_uniprot)
      ) -
      length(overlap)
  )
}

xref_complete <- xref |>
  filter(
    !is.na(SYMBOL),
    !is.na(UNIPROT),
    !is.na(ENTREZID)
  )
