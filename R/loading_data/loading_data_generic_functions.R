get_change <- function(data, logFC, adj.Pvalue){
  
  # Row-wise conditions (vectorized); NA values are treated as not significant
  is_sig  <- !is.na(data$adj.P.Val) & data$adj.P.Val <= adj.Pvalue
  is_up   <- !is.na(data$logFC) & data$logFC >=  logFC
  is_down <- !is.na(data$logFC) & data$logFC <= -logFC
  
  data$Change <- "No change"
  data$Change[is_sig & is_up]   <- "Up"
  data$Change[is_sig & is_down] <- "Down"
  
  return(data)
}