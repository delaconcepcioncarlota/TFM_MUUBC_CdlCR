# make_ranking.R
# Build the ranked gene vector for one comparison of NADIA's DEPs_results,
# handling rows with several gene names (e.g. "GENE1;GENE2") in a way the user
# chooses.
#
# Typical use (decide once, before looping over comparisons):
#   mg    <- resolve_multi_gene(nadia_DEPs$Gene.Names, multi_gene = "ask")
#   ranks <- lapply(split(nadia_DEPs, nadia_DEPs$Comparison),
#                   make_ranking, multi_gene = mg)

#' Decide how to handle rows with several gene names
#'
#' @param gene_names Character vector (all Gene.Names of the table).
#' @param multi_gene "ask" (default), "first" or "split".
#'   "ask" opens a menu in an interactive session if there are multi-gene rows.
#'   In a non-interactive session it warns and falls back to "first".
#' @param sep Separator between gene names inside one row.
#' @return "first" or "split".
#' @export
resolve_multi_gene <- function(gene_names, multi_gene = c("ask", "first", "split"), sep = ";") {
  multi_gene <- match.arg(multi_gene)
  if (multi_gene != "ask") return(multi_gene)
  
  multi <- !is.na(gene_names) & grepl(sep, gene_names, fixed = TRUE)
  if (!any(multi)) return("first")   # nothing to decide
  
  n_genes <- lengths(strsplit(gene_names[multi], sep, fixed = TRUE))
  msg <- sprintf(
    "%d row(s) (%.2f%% of the table) have several gene names (up to %d genes per row), e.g.: %s",
    sum(multi), 100 * mean(multi), max(n_genes),
    paste(utils::head(unique(gene_names[multi]), 3), collapse = " | ")
  )
  
  if (!interactive()) {
    warning(msg, ". Non-interactive session: keeping only the first gene name. ",
            "Set `multi_gene` to \"first\" or \"split\" to choose explicitly.", call. = FALSE)
    return("first")
  }
  
  message(msg)
  choice <- utils::menu(
    c("Keep only the first gene name of each row",
      "Split into one row per gene (same score for each gene)"),
    title = "How should rows with several gene names be handled?"
  )
  if (choice == 0) stop("No option selected.", call. = FALSE)
  c("first", "split")[choice]
}

#' Ranked vector for one comparison
#'
#' @param df Rows of one comparison (needs Gene.Names, logFC, P.Value).
#' @param ranking_method "logFC" or "signed_pvalue" (sign(logFC) * -log10(P.Value)).
#' @param multi_gene "first" (keep the first gene name of each row) or "split"
#'   (one entry per gene, all with the row's score). Use resolve_multi_gene()
#'   to let the user choose.
#' @param sep Separator between gene names inside one row.
#' @return Named numeric vector sorted in decreasing order, with a
#'   "ranking_info" attribute (counts of excluded / collapsed entries).
#' @export
make_ranking <- function(df,
                         ranking_method = c("logFC", "signed_pvalue"),
                         multi_gene = c("first", "split"),
                         sep = ";") {
  ranking_method <- match.arg(ranking_method)
  multi_gene     <- match.arg(multi_gene)
  
  score <- switch(
    ranking_method,
    logFC         = df$logFC,
    signed_pvalue = sign(df$logFC) * -log10(pmax(df$P.Value, .Machine$double.xmin))
  )
  genes <- as.character(df$Gene.Names)
  
  # 1. drop rows without score or gene name
  ok <- !is.na(score) & !is.na(genes) & nzchar(trimws(genes))
  n_input <- length(score)
  score   <- score[ok]
  genes   <- genes[ok]
  
  # 2. several gene names per row
  parts <- strsplit(genes, sep, fixed = TRUE)
  parts <- lapply(parts, function(p) { p <- trimws(p); p[nzchar(p)] })
  n_multi <- sum(lengths(parts) > 1)
  if (multi_gene == "first") {
    parts <- lapply(parts, function(p) p[seq_len(min(1L, length(p)))])
  }
  score <- rep(score, times = lengths(parts))
  names(score) <- unlist(parts, use.names = FALSE)
  
  # 3. duplicated genes: keep the entry with the largest absolute score
  score  <- score[order(abs(score), decreasing = TRUE)]
  n_dup  <- sum(duplicated(names(score)))
  score  <- score[!duplicated(names(score))]
  score  <- sort(score, decreasing = TRUE)
  
  attr(score, "ranking_info") <- list(
    n_rows_input       = n_input,
    n_rows_no_name     = sum(!ok),res <- clusterProfiler::GSEA(
  geneList, TERM2GENE = TERM2GENE,
  pvalueCutoff = 1, reportNA = TRUE,   # conservar todos los conjuntos probados
  seed = TRUE, verbose = FALSE
)
tab <- as.data.frame(res)
names(tab)                             # confirma el nombre de la columna del p-valor
sum(is.na(tab$pvalue))   
    n_rows_multi_gene  = n_multi,
    multi_gene         = multi_gene,
    n_duplicates_dropped = n_dup,
    n_genes_ranked     = length(score),
    ranking_method     = ranking_method
  )
  score
}
