## GeneNamesRescued.R
## Compare two ways of recovering gene symbols for the proteins of human DEPs
## that have an empty Gene.Names, using their Protein.IDs (UniProt accessions):
##   A. org.Hs.eg.db  (local Bioconductor annotation, human only, offline)
##   B. UniProt.ws    (queries the UniProt web service, needs internet)

## ---- 0. Proteins without gene name ------------------------------------------
empty   <- is.na(nadia_DEPs$Gene.Names) | nadia_DEPs$Gene.Names == ""
ids_raw <- unique(nadia_DEPs$Protein.IDs[empty])
cat("Unique Protein.IDs entries without gene name:", length(ids_raw), "\n")
cat("  of which with several accessions (';'):", sum(grepl(";", ids_raw)), "\n")
head(ids_raw, 10)

# One accession per entry: the first one, isoform suffix removed (P12345-2 -> P12345)
acc <- sub("-\\d+$", "", sub(";.*", "", ids_raw))
acc <- unique(acc[!is.na(acc) & nzchar(acc)])
cat("Accessions to look up:", length(acc), "\n")

## ---- 1. Option A: org.Hs.eg.db (human only) ---------------------------------
library(org.Hs.eg.db)
packageVersion("org.Hs.eg.db")

in_db <- acc %in% keys(org.Hs.eg.db, keytype = "UNIPROT")
cat("Accessions present in org.Hs.eg.db:", sum(in_db), "of", length(acc), "\n")
    
map_org <- setNames(rep(NA_character_, length(acc)), acc)
map_org[acc[in_db]] <- AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = acc[in_db], keytype = "UNIPROT",
  column = "SYMBOL", multiVals = "first"
)
cat("Symbols recovered with org.Hs.eg.db:", sum(!is.na(map_org)), "\n")

## ---- 2. Option B: UniProt.ws (internet) -------------------------------------
library(UniProt.ws)
packageVersion("UniProt.ws")

rf <- returnFields()
rf[grep("gene", rf$name, ignore.case = TRUE), ]   # Fields that contain gene names
gene_field <- "gene_primary"      # Must be a value of the 'name' column printed above

batches <- split(acc, ceiling(seq_along(acc) / 500))
res_list <- lapply(batches, function(b) {
  mapUniProt(from = "UniProtKB_AC-ID", to = "UniProtKB",
             columns = c("accession", gene_field), query = b)
})
res_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, res_list)
res_up   <- do.call(rbind, res_list)
str(res_up)                       # Check the real column names

acc_col  <- if ("From" %in% names(res_up)) "From" else
  grep("accession|entry", names(res_up), ignore.case = TRUE, value = TRUE)[1]
gene_col <- grep("gene", names(res_up), ignore.case = TRUE, value = TRUE)[1]
cat("Using columns:", acc_col, "and", gene_col, "\n")

hit    <- match(acc, res_up[[acc_col]])
sym_up <- as.character(res_up[[gene_col]][hit])
sym_up[!is.na(sym_up) & !nzchar(sym_up)] <- NA
map_up <- setNames(sym_up, acc)
cat("Accessions returned by UniProt:", sum(!is.na(hit)), "of", length(acc), "\n")
cat("Symbols recovered with UniProt.ws:", sum(!is.na(map_up)), "\n")

## ---- 3. Compare -------------------------------------------------------------
cmp <- data.frame(acc = acc, org = unname(map_org[acc]), up = unname(map_up[acc]),
                  stringsAsFactors = FALSE)

# Rows: recovered by org.Hs.eg.db? / Columns: recovered by UniProt.ws?
table(org.Hs.eg.db = !is.na(cmp$org), UniProt.ws = !is.na(cmp$up))

both <- !is.na(cmp$org) & !is.na(cmp$up)
cat("Recovered by both:", sum(both), "| symbols that agree:",
    round(100 * mean(cmp$org[both] == cmp$up[both]), 1), "%\n")
head(cmp[both & cmp$org != cmp$up, ], 15)          # Disagreements, to inspect

cat("Not recovered by either:", sum(is.na(cmp$org) & is.na(cmp$up)), "\n")
head(cmp[is.na(cmp$org) & is.na(cmp$up), "acc"], 20)  # Look some up on uniprot.org

# Would the recovered symbols be useful?
best <- ifelse(!is.na(cmp$org), cmp$org, cmp$up)
best <- best[!is.na(best)]
cat("Recovered symbols already present in nadia_DEPs (would create duplicates):",
    sum(best %in% nadia_DEPs$Gene.Names[!empty]), "\n")
if (exists("TERM2GENE")) {
  cat("Recovered symbols present in your gene sets (TERM2GENE):",
      sum(best %in% TERM2GENE$gene_symbol), "of", length(best), "\n")
}