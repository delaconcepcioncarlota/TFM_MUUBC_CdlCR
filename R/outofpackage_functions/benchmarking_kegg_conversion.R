## comparar_conversion_kegg.R
## Question: are the gene IDs of the KEGG link file really NCBI/Entrez numbers?
## Test: convert the same KEGG genes to gene names in two independent ways and
## count how many results overlap.
##
##   Route A: treat the number as an Entrez GeneID  -> UniProt.ws (from = "GeneID")
##   Route B: use KEGG's own conversion to UniProt  -> bitr_kegg(), or a KEGG
##            conversion file saved from the browser (conv_file) -> then
##            accession -> gene name with UniProt.ws
##
## If KEGG IDs are Entrez IDs, A and B should agree for almost every gene.
## If A recovers few genes or disagrees with B, the numbers are NOT Entrez IDs
## for this organism and route B (conv_method = "bitr_kegg") is the safe one.
##
## NOT TESTED against the real services. Block 3 (the comparison) was tested
## with stand-in data. Run it block by block.

## ---- 0. Settings ------------------------------------------------------------
link_file <- "KEGGs_totry/mmu_link.txt"   # <- put here the path of YOUR link file (gene <tab> path)
org_code  <- "mmu"
conv_file <- "KEGGs_totry/mmu_conv_uniprot.txt"             # optional: KEGG gene->UniProt conversion saved from the browser
# (I believe https://rest.kegg.jp/conv/uniprot/mmu, not verified)
batch_size <- 500

## ---- 1. KEGG genes from the link file ---------------------------------------
link    <- read.table(link_file, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
ids_raw <- unique(as.character(link[[1]]))
ids     <- unique(sub("^[A-Za-z0-9]+:", "", ids_raw))     # "mmu:103988" -> "103988"
head(ids_raw)
cat("KEGG genes in the link file:", length(ids), "\n")
cat("IDs that are purely numeric:", round(100 * mean(grepl("^[0-9]+$", ids)), 1), "%\n")

library(UniProt.ws)
to_df <- function(res, key_col) {
  gene_col <- grep("gene", names(res), ignore.case = TRUE, value = TRUE)[1]
  acc_col  <- if ("Entry" %in% names(res)) "Entry" else
    grep("accession|entry", names(res), ignore.case = TRUE, value = TRUE)[1]
  data.frame(id = as.character(res[[key_col]]), acc = as.character(res[[acc_col]]),
             sym = { s <- as.character(res[[gene_col]]); s[!is.na(s) & !nzchar(s)] <- NA; s },
             stringsAsFactors = FALSE)
}
run_map <- function(keys, from) {
  batches <- split(keys, ceiling(seq_along(keys) / batch_size))
  out <- lapply(batches, function(b) tryCatch(
    mapUniProt(from = from, to = "UniProtKB", columns = c("accession", "gene_primary"), query = b),
    error = function(e) { cat("UniProt.ws batch failed:", conditionMessage(e), "\n"); NULL }))
  out <- Filter(function(x) !is.null(x) && nrow(x) > 0, out)
  if (!length(out)) return(NULL)
  res <- do.call(rbind, out)
  to_df(res, if ("From" %in% names(res)) "From" else names(res)[1])
}

## ---- 2. The two routes ------------------------------------------------------
# Route A: number treated as Entrez GeneID
A <- run_map(ids, "GeneID")
str(A)
cat("Route A: genes with an accession:", length(unique(A$id)),
    "| with a symbol:", length(unique(A$id[!is.na(A$sym)])), "\n")

# Route B: KEGG's own conversion to UniProt, then accession -> symbol
if (!is.null(conv_file)) {
  cv   <- read.table(conv_file, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
  conv <- data.frame(id  = sub("^[A-Za-z0-9]+:", "", as.character(cv[[1]])),
                     acc = sub("^[A-Za-z0-9]+:", "", as.character(cv[[2]])), stringsAsFactors = FALSE)
} else {
  cr <- tryCatch(clusterProfiler::bitr_kegg(ids, fromType = "kegg", toType = "uniprot", organism = org_code),
                 error = function(e) { cat("bitr_kegg failed:", conditionMessage(e), "\n"); NULL })
  conv <- if (is.null(cr)) NULL else
    data.frame(id  = sub("^[A-Za-z0-9]+:", "", as.character(cr[[1]])),
               acc = sub("^[A-Za-z0-9]+:", "", as.character(cr[[2]])), stringsAsFactors = FALSE)
}
if (is.null(conv)) stop("Route B is not available: KEGG could not be reached. ",
                        "Save the KEGG conversion file from the browser and set `conv_file`.")
conv <- unique(conv[!is.na(conv$acc) & nzchar(conv$acc), ])
str(conv)
sym_acc <- run_map(unique(conv$acc), "UniProtKB_AC-ID")
sym_acc <- sym_acc[!duplicated(sym_acc$id), ]                       # one symbol per accession
B <- data.frame(id = conv$id, acc = conv$acc,
                sym = sym_acc$sym[match(conv$acc, sym_acc$id)], stringsAsFactors = FALSE)
cat("Route B: genes with an accession:", length(unique(B$id)),
    "| with a symbol:", length(unique(B$id[!is.na(B$sym)])), "\n")

## -----2.2 Extracting just KEGG IDs-----

A <- A[A$id %in% ids, ]
B <- B[B$id %in% ids, ]

## ---- 3. Compare -------------------------------------------------------------
# one symbol per KEGG gene (first one found)
first_sym <- function(D) {
  D <- D[!is.na(D$sym), c("id", "sym")]
  D[!duplicated(D$id), ]
}
sA <- first_sym(A); sB <- first_sym(B)
n_all <- length(ids)
both  <- intersect(sA$id, sB$id)
pct   <- function(n, d = n_all) round(100 * n / d, 1)

summary_tab <- data.frame(
  metric = c("KEGG genes", "with symbol, route A", "with symbol, route B",
             "with symbol in both", "with symbol in at least one",
             "only route A", "only route B", "no symbol in either"),
  n = c(n_all, nrow(sA), nrow(sB), length(both), length(union(sA$id, sB$id)),
        length(setdiff(sA$id, sB$id)), length(setdiff(sB$id, sA$id)),
        n_all - length(union(sA$id, sB$id))),
  stringsAsFactors = FALSE)
summary_tab$pct_of_KEGG_genes <- pct(summary_tab$n)
print(summary_tab, row.names = FALSE)

# do both routes give the same symbol?
m <- merge(sA, sB, by = "id", suffixes = c(".A", ".B"))
same <- m$sym.A == m$sym.B
cat("\nGenes with a symbol in both routes:", nrow(m), "\n")
cat("  same symbol:", sum(same), "(", pct(sum(same), nrow(m)), "% of those )\n")
cat("  different symbol:", sum(!same), "(", pct(sum(!same), nrow(m)), "% of those )\n")
if (any(!same)) print(head(m[!same, ], 15), row.names = FALSE)

# do both routes give at least one common UniProt accession for the same gene?
accA <- split(A$acc, A$id); accB <- split(B$acc, B$id)
common_ids <- intersect(names(accA), names(accB))
share <- vapply(common_ids, function(i) length(intersect(accA[[i]], accB[[i]])) > 0, logical(1))
cat("\nGenes with accessions in both routes:", length(common_ids), "\n")
cat("  sharing at least one accession:", sum(share), "(", pct(sum(share), length(common_ids)), "% )\n")