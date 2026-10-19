##########################

#Functional analysis GSEA


## Must be loaded all proteins indentified, not just the differentials

## Value to rank (logFC * -log_10(p-val))

##########################

# GSEA_analysis <- clusterProfiler::GSEA()

GSEA_analysis <- function (DEPs_results,
                           ranking_method = "logFC",
                           GSON = DEPs_result)

