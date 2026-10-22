get_kegg_geneset <- function(organismo){
  org_data <- search_kegg_organism(organismo, by="scientific_name")
  org_code <- org_data$kegg_code
  #Obtaining paths
  KEGG_paths <- download_KEGG(org_code)
  
  #Changing columns
  
  tmp_term2gene <- data.frame( term = sub("^path:", "", link$V2), 
                               gene = sub("^[A-Za-z0-9]+:", "", link$V1), stringsAsFactors = FALSE)
  
  # Transforming KEGG terms to gene names
  conv <- bitr_kegg(unique(tmp_term2gene$gene), fromType = "kegg", toType = "uniprot", organism = "mmu")
  
  función para pasar los UniProt terms a GeneName que me coincidan con mis datos
  
  gene.names <- UniProt.ws(conv)
  
  TERM2GENE <- data.frame(TERM = tmp_term2gene$term,
                          GENE = gene.names )
  return(TERM2GENE)
}