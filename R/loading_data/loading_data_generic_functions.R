#######################
#GETTING CHANGE COLUMN
#######################
get_change <- function(data, logFC, adj.Pvalue){
  
  ###########################
  # CHECKING INPUT
  ###########################
  
  # Check that data is a data.frame
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  
  # Check that data has at least one row
  if (nrow(data) == 0) {
    stop("`data` contains no rows.", call. = FALSE)
  }
  
  # Check that the compulsory columns are present
  required_cols <- c("logFC", "adj.P.Val")
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing compulsory column(s) in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  
  # Check that the compulsory columns are numeric
  not_numeric <- required_cols[!vapply(data[required_cols], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    stop("Column(s) not numeric in `data`: ",
         paste(not_numeric, collapse = ", "), call. = FALSE)
  }
  
  # Check that logFC is a single, non-missing number
  if (!is.numeric(logFC) || length(logFC) != 1 || is.na(logFC)) {
    stop("`logFC` must be a single number.", call. = FALSE)
  }
  
  # If logFC is negative, its absolute value is used for both Up and Down
  if (logFC < 0) {
    warning("`logFC` is negative (", logFC, "). Its absolute value (", abs(logFC),
            ") will be used as threshold: proteins with logFC >= ", abs(logFC),
            " are Up and proteins with logFC <= -", abs(logFC), " are Down.",
            call. = FALSE)
    logFC <- abs(logFC)
  }
  
  # Check that adj.Pvalue is a single number between 0 and 1
  if (!is.numeric(adj.Pvalue) || length(adj.Pvalue) != 1 || is.na(adj.Pvalue) ||
      adj.Pvalue < 0 || adj.Pvalue > 1) {
    stop("`adj.Pvalue` must be a single number between 0 and 1.", call. = FALSE)
  }
  
  ###########################
  # ASSIGNING CHANGE
  ###########################
  
  # Row-wise conditions
  is_sig  <- !is.na(data$adj.P.Val) & data$adj.P.Val <= adj.Pvalue
  is_up   <- !is.na(data$logFC) & data$logFC >=  logFC
  is_down <- !is.na(data$logFC) & data$logFC <= -logFC
  
  data$Change <- "No change"
  data$Change[is_sig & is_up]   <- "Up"
  data$Change[is_sig & is_down] <- "Down"
  
  return(data)
}

#######################
# SHOWING IDs
#######################

show_ids <- function(x, n = 20, sep = ", ") {
  if (length(x) > n) {
    paste0(paste(x[seq_len(n)], collapse = sep), sep, "... (+", length(x) - n, " more)")
  } else {
    paste(x, collapse = sep)
  }
}