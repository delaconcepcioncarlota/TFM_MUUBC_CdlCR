# Script to check Gene IDtype of KEGG annotations for a common organism (hsa - Homo sapiens)

# 1. Download every ENTREZ ID for Homo sapiens

ENTREZ_IDs <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENTREZID")
u_ENTREZ_IDs <- unique(ENTREZ_IDs)
l_entrez <- length(u_ENTREZ_IDs)

# 2. Get TERM2GENE df

T2N <- read.delim("./KEGGs_totry/hsa_link.txt", header = FALSE)
names(T2N) <- c("GENE", "NAME")

# Removing hsa and path 

T2N$GENE <- gsub("^hsa:", "", T2N$GENE)
T2N$NAME <- gsub("^path:", "", T2N$NAME)

u_GENE_NAMES <- unique(T2N$GENE)
l_T2G <- length(u_GENE_NAMES)

# 3. Search coincidences between lists

coincidences <- intersect(u_ENTREZ_IDs, u_GENE_NAMES)
coincidences <- unique(coincidences)
l_coincidences <- length(coincidences)

# 5. Table of overlap percentage between lists
ENTREZ_perc <- l_coincidences / l_T2G
#ENTREZ_perc <- round(ENTREZ_perc, digits = 2)
ENTREZ_perc

# The result is 1 so, the KEGG GENES are ENTREZ IDs