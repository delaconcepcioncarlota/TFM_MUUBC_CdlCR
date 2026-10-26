# get_gene_ranking.R
#' Ranked gene vector for one comparison
#'
#' Builds the named, sorted vector of genes that GSEA needs (`geneList`) from the
#' table of differential results of one comparison. The genes are ordered
#' **only by the values of the column given in `ranking_method`**, from the
#' highest to the lowest value (descending order).
#'
#' @details
#' The function works in four steps:
#' \enumerate{
#'   \item Rows without a gene name, or whose value in `ranking_method` is `NA`,
#'     `NaN` or infinite, are excluded.
#'   \item Rows with several gene names (separated by `sep`) are handled
#'     according to `multi_gene`: `"first"` keeps the first name of each row;
#'     `"split"` creates one entry per gene, all with the value of that row;
#'     `"ask"` asks the user (interactive sessions only; otherwise it warns and
#'     uses `"first"`).
#'   \item If a gene appears more than once, only the entry with the largest
#'     **absolute** value is kept.
#'   \item The genes are sorted in decreasing order of their value, as GSEA
#'     requires.
#' }
#' The values are used as they are: no transformation is applied. To rank by
#' another quantity, add it as a numeric column to `df` and give its name in
#' `ranking_method`.
#'
#' GSEA expects a statistic with direction (positive and negative values, such as
#' a log fold change). If every value of the column is zero or positive, a
#' warning is issued, because sorting such a column in decreasing order does not
#' separate up- and down-regulated genes.
#'
#' @param df Data frame with the rows of ONE comparison. It must contain the
#'   column named in `gene_col` and the column named in `ranking_method`.
#' @param ranking_method Name of the numeric column of `df` used to order the
#'   genes (`signed_logFC` computes the -log10(adj.P.Val)*logFC).
#' @param comparison Specific comparison. If nothing is indicated (NULL as default), 
#'    all comparisons will be ranked.
#' @param multi_gene How to handle rows with several gene names: `"ask"`
#'   (default), `"first"` or `"split"`. When calling the function repeatedly
#'   (for example, once per comparison) give `"first"` or `"split"` explicitly,
#'   so that the question is not repeated.
#' @param gene_col Name of the column of `df` with the gene names (default
#'   `"Gene.Names"`).
#' @param names_sep Separator between gene names inside one row (default `";"`).
#'
#' @return A list for each ranked comparison with gene names sorted in decreasing order of
#'   `ranking_method`. Every input data is returned ordered. Each list object, get a list with two objects. The ordered data and the attribute `"ranking_info"`, which s a list with the
#'   number of input rows, rows excluded, rows with several gene names, the
#'   `multi_gene` option used, duplicated genes dropped, genes in the ranking and
#'   the column used for ordering.
#'
#' @examples
#' df <- data.frame(
#'   Gene.Names = c("A", "B;C", "D", "", "A"),
#'   logFC      = c(1.2, -0.8, 0.3, 2.0, 0.5),
#'   P.Value    = c(0.01, 0.20, 0.50, 0.03, 0.30),
#'   stringsAsFactors = FALSE
#' )
#' # keep only the first gene of "B;C"
#' get_gene_ranking(df, ranking_method = "logFC", multi_gene = "first")
#' # one entry per gene: B and C both get -0.8
#' get_gene_ranking(df, ranking_method = "logFC", multi_gene = "split")
#'
#' @export
get_gene_ranking <- function(df,
                             ranking_method = c("logFC","P.Value","adj.P.Val","signed_logFC"),
                             comparison = NULL,
                             multi_gene = c("ask", "first", "split"),
                             gene_col = "Gene.Names",                             
                             names_sep = ";") {
  
  # Comprueba que `df` sea una tabla (data frame); si no, se detiene con un error
  if (!is.data.frame(df)) stop("`df` must be a data frame.", call. = FALSE)
  # Comprueba que `ranking_method` sea un único texto (el nombre de una columna)
  if (!is.character(ranking_method) || length(ranking_method) != 1) {
    # Si no lo es, se detiene explicando qué se esperaba
    stop("`ranking_method` must be the name of one column of `df`.", call. = FALSE)
  }
  # Busca qué columnas necesarias (la de valores y la de genes) no están en la tabla
  missing_cols <- setdiff(c(ranking_method, gene_col), names(df))
  # Si falta alguna, se detiene indicando cuáles
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in `df`: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  # Comprueba que la columna usada para ordenar contenga números
  if (!is.numeric(df[[ranking_method]])) {
    # Si no es numérica, se detiene con un error
    stop("Column `", ranking_method, "` must be numeric.", call. = FALSE)
  }

  # Decide (preguntando si hace falta) qué hacer con las filas con varios genes
  multi_gene <- .resolve_multi_gene(as.character(df[[gene_col]]), match.arg(multi_gene), sep)

  # Toma los valores de la columna indicada: serán los valores que ordenan el ranking
  score <- df[[ranking_method]]
  # Toma los nombres de gen como texto
  genes <- as.character(df[[gene_col]])

  # 1. Excluye filas sin valor utilizable o sin nombre de gen
  # Marca las filas válidas: valor finito (no NA, NaN ni infinito) y nombre no vacío
  ok <- is.finite(score) & !is.na(genes) & nzchar(trimws(genes))
  # Guarda cuántas filas había al empezar
  n_input <- length(score)
  # Se queda solo con los valores de las filas válidas
  score <- score[ok]
  # Se queda solo con los nombres de las filas válidas
  genes <- genes[ok]

  # 2. Filas con varios nombres de gen en la misma celda
  # Separa cada celda por el separador, obteniendo una lista con los nombres de cada fila
  parts <- strsplit(genes, sep, fixed = TRUE)
  # Quita espacios sobrantes de cada nombre y descarta los que queden vacíos
  parts <- lapply(parts, function(p) { p <- trimws(p); p[nzchar(p)] })
  # Cuenta cuántas filas tenían más de un gen
  n_multi <- sum(lengths(parts) > 1)
  # Si se eligió "first"...
  if (multi_gene == "first") {
    # ...conserva solo el primer nombre de cada fila
    parts <- lapply(parts, function(p) p[seq_len(min(1L, length(p)))])
  }
  # Repite el valor de cada fila tantas veces como genes tenga (1 si es "first")
  score <- rep(score, times = lengths(parts))
  # Pone como nombre de cada valor su gen correspondiente
  names(score) <- unlist(parts, use.names = FALSE)
  # Si tras la limpieza no queda ningún gen, se detiene con un error
  if (length(score) == 0) stop("No gene with a valid name and value was found.", call. = FALSE)

  # 3. Genes repetidos: se conserva la entrada con mayor valor absoluto
  # Ordena de mayor a menor valor absoluto, para que la primera aparición de cada gen sea la que se conserva
  score <- score[order(abs(score), decreasing = TRUE)]
  # Cuenta cuántas apariciones repetidas se van a descartar
  n_dup <- sum(duplicated(names(score)))
  # Elimina las apariciones repetidas, dejando una por gen
  score <- score[!duplicated(names(score))]

  # Avisa si todos los valores son cero o positivos: el ranking no tendría sentido (dirección)
  if (all(score >= 0)) {
    # Mensaje de aviso con el nombre de la columna usada
    warning("All values of `", ranking_method, "` are >= 0: the ranking has no direction ",
            "(up/down). Check that this column is the one you want to rank by.", call. = FALSE)
  }

  # 4. Ordena los genes de mayor a menor valor de la columna indicada (orden que exige GSEA)
  score <- sort(score, decreasing = TRUE)

  # Guarda un resumen del proceso como atributo del vector
  attr(score, "ranking_info") <- list(
    n_rows_input         = n_input,          # filas de entrada
    n_rows_excluded      = sum(!ok),         # filas excluidas (sin valor o sin nombre de gen)
    n_rows_multi_gene    = n_multi,          # filas que traían varios genes
    multi_gene           = multi_gene,       # opción usada para esas filas
    n_duplicates_dropped = n_dup,            # entradas repetidas descartadas
    n_genes_ranked       = length(score),    # genes finales en el ranking
    ranking_method       = ranking_method    # columna usada para ordenar
  )
  # Devuelve el vector ordenado y con nombres: es el `geneList` para GSEA
  score
}


# ------------------------------------------------------------------------------
# Función interna
# ------------------------------------------------------------------------------

#' Decide how to handle rows with several gene names (internal)
#'
#' Internal helper of [get_gene_ranking()]. If `multi_gene` is `"ask"` and the
#' table has rows with several gene names, it asks the user in an interactive
#' session; in a non-interactive session it warns and keeps the first name.
#'
#' @param gene_names Character vector with the gene names of the table.
#' @param multi_gene `"ask"`, `"first"` or `"split"`.
#' @param sep Separator between gene names inside one row.
#' @return `"first"` or `"split"`.
#' @keywords internal
#' @noRd
.resolve_multi_gene <- function(gene_names,
                                multi_gene = c("ask", "first", "split"),
                                sep = ";") {
  # Comprueba que `multi_gene` sea uno de los tres valores permitidos
  multi_gene <- match.arg(multi_gene)
  # Si el usuario ya eligió "first" o "split", se devuelve tal cual y no se pregunta nada
  if (multi_gene != "ask") return(multi_gene)
  
  # Marca (TRUE/FALSE) las filas cuyo nombre contiene el separador, es decir, varios genes
  multi <- !is.na(gene_names) & grepl(sep, gene_names, fixed = TRUE)
  # Si ninguna fila tiene varios genes, no hay nada que decidir: se devuelve "first"
  if (!any(multi)) return("first")
  
  # Cuenta cuántos genes tiene cada fila afectada (separando por el separador)
  n_genes <- lengths(strsplit(gene_names[multi], sep, fixed = TRUE))
  # Construye un mensaje con el número de filas afectadas, el máximo de genes por fila y 3 ejemplos
  msg <- sprintf(
    "%d row(s) (%.2f%% of the table) have several gene names (up to %d genes per row), e.g.: %s",
    sum(multi), 100 * mean(multi), max(n_genes),
    paste(utils::head(unique(gene_names[multi]), 3), collapse = " | ")
  )
  
  # Si la sesión no es interactiva (script, informe), no se puede abrir un menú
  if (!interactive()) {
    # Avisa de que se usará el primer gen y de cómo elegir explícitamente
    warning(msg, ". Non-interactive session: keeping only the first gene name. ",
            "Set `multi_gene` to \"first\" or \"split\" to choose explicitly.", call. = FALSE)
    # Devuelve "first" como opción por defecto
    return("first")
  }
  
  # En sesión interactiva, muestra primero el resumen de las filas afectadas
  message(msg)
  # Abre un menú numerado para que el usuario elija una de las dos opciones
  choice <- utils::menu(
    c("Keep only the first gene name of each row",
      "Split into one row per gene (same value for each gene)"),
    title = "How should rows with several gene names be handled?"
  )
  # Si el usuario cancela el menú (opción 0), se detiene con un error
  if (choice == 0) stop("No option selected.", call. = FALSE)
  # Convierte el número elegido (1 o 2) en "first" o "split" y lo devuelve
  c("first", "split")[choice]
}

