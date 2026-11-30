---
title: "PROA decisions"
author: "Carlota de la Concepción Ruiz"
date: "2026-11-18"
output: html_document
---

# How to manage protein groups at loading step?

In order to not lost high amount of data, the number of protein groups identified in the whole universe was counted. Due to the data nature, there are not identifications with NA or empty cells. 

Due to the percentage of protein groups is lower than in this dataset (FIX ME, try more) we consider that set drop as default could be a good option

```{r}
> ids <- spectronaut_DEPs$data$Protein.IDs

> length(ids[is.na(ids) & !nzchar(trimws(ids))])
[1] 0

> length(ids)                             # filas totales
[1] 108910

> sum(grepl(";", ids, fixed = TRUE))      # filas con grupo de proteínas
[1] 795

> mean(grepl(";", ids, fixed = TRUE)) * 100           # % de filas que son grupos
[1] 0.7299605
```

## For each comparison

Due to the analysis are make it for each comparison, the protein group proportion analysis was carried out for each comparison and, as they have the same identifications (for each protein, there are data for every comparison).

Due to the statistical analysis, proteins without abundance were already removed. 

ASK: Identifications keept -> at least... per sample

Due to this, for each comparison, the proteins are the same ones. 

```{r}
> d <- spectronaut_DEPs$data
> round(tapply(grepl(";", d$Protein.IDs, fixed = TRUE), d$Comparison, mean) * 100, 1)
 C.24H.10MTA-24H.0MTA  C.24H.50MTA-24H.0MTA C.24H.50MTA-24H.10MTA   C.48H.0MTA-24H.0MTA  C.48H.0MTA-24H.10MTA 
                  0.7                   0.7                   0.7                   0.7                   0.7 
 C.48H.0MTA-24H.50MTA  C.48H.10MTA-24H.0MTA C.48H.10MTA-24H.10MTA C.48H.10MTA-24H.50MTA  C.48H.10MTA-48H.0MTA 
                  0.7                   0.7                   0.7                   0.7                   0.7 
 C.48H.50MTA-24H.0MTA C.48H.50MTA-24H.10MTA C.48H.50MTA-24H.50MTA  C.48H.50MTA-48H.0MTA C.48H.50MTA-48H.10MTA 
                  0.7                   0.7                   0.7                   0.7                   0.7 
```

Due to, the number of protein groups is as lower as we can see on these results, drop option will be the default one.

## Solution

In order to manage this, which could be caused for isoformes presence, if the proteins grouped are converted just to a one gen, the row is mantained.

```{r}
> grp <- d[grepl(";", d$Protein.IDs, fixed = TRUE), ]
> genes_per_group <- vapply(strsplit(as.character(grp$Gene.Names), ";", fixed = TRUE),
+                           function(x){ x <- trimws(x[!is.na(x)]); length(unique(x[nzchar(x)])) },
+                           numeric(1))

> table(genes_per_group)     # 0 = sin nombre de gen, 1 = un solo gen (isoformas), >1 = genes distintos
genes_per_group
  1   2   3   5   7   9  # Number of gene names in one row
 60 465 165  60  15  30  # Number of rows with the up feature
 
> head(grp[genes_per_group == 1, c("Protein.IDs", "Gene.Names")])
           Protein.IDs Gene.Names
327  A0A0B4J2D5;P0DPI2      GATD3
882      P63092;Q5JWF2       GNAS
991  A0A0B4J2D5;P0DPI2      GATD3
2061     P63092;Q5JWF2       GNAS
3098 A0A0B4J2D5;P0DPI2      GATD3
3907     P63092;Q5JWF2       GNAS

> unique(grp[genes_per_group == 1, c("Protein.IDs", "Gene.Names")]$Gene.Names)
[1] "GATD3" "GNAS"  "NACA"  "ERCC6"

> table(grp[genes_per_group == 1, c("Protein.IDs", "Gene.Names")]$Gene.Names)

ERCC6 GATD3  GNAS  NACA 
   15    15    15    15 

> length(unique(spectronaut_DEPs$data$Comparison))
[1] 15

```
In this case, four genes matched to two proteins (in one protein group). Is not a high amount of data but conserve them, should be considerer.

Each protein group, as was already indicated, appear one time per comparison.

Option: oneGene -> keeps 

## How much genes has each protein group and how much proteins return the same gene?

```{r}

d <- spectronaut_DEPs$data

> pg <- unique(d[, c("Protein.IDs", "Gene.Names")])
> pg <- pg[!is.na(pg$Protein.IDs) & nzchar(trimws(pg$Protein.IDs)), ]

> pieces <- function (x){
+     lapply(strsplit(as.character(x), ";", fixed = TRUE),
+            function (p){ p <- trimws(p[!is.na(p)]); unique(p[nzchar(p)]) })
+ }
> prot <- pieces(pg$Protein.IDs)
> gene <- pieces(pg$Gene.Names)

> pg$n_proteins  <- lengths(prot)
> pg$n_genes     <- lengths(gene)
# Accesiones con el mismo código base (P12345 y P12345-2 son isoformas de la misma proteína)
> pg$n_canonical <- lengths(lapply(prot, function (p) unique(sub("-[0-9]+$", "", p))))

# Tipo de relación entre proteínas y genes
> pg$type <- ifelse(pg$n_genes == 0, "no gene name",
+            ifelse(pg$n_proteins == 1 & pg$n_genes == 1, "1 protein - 1 gene",
+            ifelse(pg$n_proteins == 1 & pg$n_genes >  1, "1 protein - several genes",
+            ifelse(pg$n_proteins >  1 & pg$n_genes == 1, "several proteins - 1 gene",
+             "several proteins - several genes"))))

# ¿Los genes de la fila se parecen? (heurística)
> pg$similar_genes <- vapply(gene, function (g) length(g) > 1 && length(unique(substr(g, 1, 4))) == 1, logical(1))


> table(pg$type)

              1 protein - 1 gene        1 protein - several genes                     no gene name 
                            7192                               12                                4 
       several proteins - 1 gene several proteins - several genes 
                               4                               49 

> # Cruce de proteínas por genes (filas: nº de accesiones, columnas: nº de genes distintos)
> table(proteins = pg$n_proteins, genes = pg$n_genes)
        genes
proteins    0    1    2    3    4    5    7    9   10   14
      1     4 7192    7    2    1    0    0    0    1    1
      2     0    4   31    3    0    0    0    0    0    0
      3     0    0    0    8    0    0    1    0    0    0
      5     0    0    0    0    0    4    0    1    0    0
      10    0    0    0    0    0    0    0    1    0    0

```

There are several lots of unique proteins which matched with several genes. Also, a high amount of grotein groups (several proteins) matched to several genes, which is not weird

```{r}
> # Cuántas filas de spectronaut_DEPs$data afecta cada tipo
> key_d  <- paste(d$Protein.IDs, d$Gene.Names)
> key_pg <- paste(pg$Protein.IDs, pg$Gene.Names)
> table(pg$type[match(key_d, key_pg)])

              1 protein - 1 gene        1 protein - several genes                     no gene name 
                          107875                              180                               60 
       several proteins - 1 gene several proteins - several genes 
                              60                              735 
```

In geneal, is not high lost. Due to this, drop it is the default option. 

Some options as heuristic mixture for 1 protein - several genes will be availables. 

Then, I decide to give some options.

For multigene, if the name is as much similar as could consider it the same, the first one will be conserved. 

For multiprotein, if the genes recovered are the same, they are going to be mixed just in one and the analysis will continue

## Another option, consider the ProteinDescriptions

Protein descriptions contains one protein description for each protein identified, 
so, protein groups have as many descriptions as proteins in the protein group. 
I thought that other way to analyze the similarity between proteins in order to avoid 
data duplication separating the proteins in different ones is analyze the descriptions 
and try to keep the most informative description and protein

This decision could compromise the result due to the kept protein could not be 
annotated on any dataset.

For this reason, i also consider kept the protein which has more annotations on 
different annotation data sets although it has shorter protein description.

All of these cases, which are not expected to be a lot, will be saved on metadata 
(also in raw data) in the SE objects in order to be able to analyze the other 
proteins in any case. 

This could be tricky for low annotated organisms.

So, the steps could be, for protein groups with more than one gene:

1. Search the protein description for each protein of the protein group

2. Analyze the mutual information

3. If it is fairly high (i should analyze which threshold im going to establish
as default), analyze the most annotated

4. Keeps the most annotated protein and save the others on ProteinGroups_solve in 
metadata(data$se_track) in order to be able to analyze it if one of these proteins 
were become relevant.

In this way, we could kept more proteins without duplicating data.

```{r}
> ProteinGroups <- spectronaut_DEPs$data[grepl(";", spectronaut_DEPs$data$Protein.IDs, fixed = TRUE), ]
> PG <- ProteinGroups[,c("Protein.IDs", "ProteinDescriptions")]
> head (PG)
              Protein.IDs                                                                                                                                                             ProteinDescriptions
327     A0A0B4J2D5;P0DPI2 Putative glutamine amidotransferase-like class 1 domain-containing protein 3B, mitochondrial;Glutamine amidotransferase-like class 1 domain-containing protein 3, mitochondrial
642  P0DP23;P0DP24;P0DP25                                                                                                                                          Calmodulin-1;Calmodulin-2;Calmodulin-3
882         P63092;Q5JWF2                                        Guanine nucleotide-binding protein G(s) subunit alpha isoforms short;Guanine nucleotide-binding protein G(s) subunit alpha isoforms XLas
991     A0A0B4J2D5;P0DPI2 Putative glutamine amidotransferase-like class 1 domain-containing protein 3B, mitochondrial;Glutamine amidotransferase-like class 1 domain-containing protein 3, mitochondrial
1359        P12532;P17540                                                                                                     Creatine kinase U-type, mitochondrial;Creatine kinase S-type, mitochondrial
1487        P0C0S5;Q71UI9                                                                                                                                                     Histone H2A.Z;Histone H2A.V

```

For example, the lines 642 and 1487, have three calmodulines adn two histones 
respectively. Keep just one, of them could be the most conservative option, 
maintaining the presence of the calmoduline protein without duplicating the 
universe (every protein identification for each comparison used to make functional 
statistic).

If the ProteinDescription have not any coincidence, could be searched which 
proteins could be involved on the study (for cancer some cancer regulators, 
depending on the tissue or other type of situations which could be informative) 
comparing with studies already made.

## How they are being managed now?

| Situation of the row | Argument | Option | What happens |
|---|:---:|:---:|---|
| No gene name | any | any | Discarded |
| One accession and one gene | any | any | Kept |
| One accession and several genes | `multi_gene` | `"drop"` | Discarded |
| One accession and several genes | `multi_gene` | `"first"` | Kept with the first gene |
| One accession and several genes | `multi_gene` | `"split"` | Kept with all the genes |
| Protein group with one gene | `multi_protein` | `"oneGene"` | Kept (could be any isoform), unless one accession has no gene name |
| Protein group with one gene | `multi_protein` | `"drop"` | Discarded |
| Protein group with one gene | `multi_protein` | `"first"` | Kept with the first accession |
| Protein group with one gene | `multi_protein` | `"split"` | Kept with all the accessions |
| Protein group with several genes | `multi_protein` | `"drop"` and `"oneGene"` | Discarded |
| Protein group with several genes | `multi_protein` | `"first"` | Kept with the first accession; then `multi_gene` is applied to its genes |
| Protein group with several genes | `multi_protein` | `"split"` | Kept with all the accessions; then `multi_gene` is applied to its genes |
 
# Which kind of plots im going to made?

## clusterProfiler plots

| Function | ORA | GSEA | What it shows |
|---|---|---|---|
| `dotplot()` | ✓ | ✓ | Terms with GeneRatio/NES and significance (colour) and dot size |
| `manhattanplot()` | ✓ | ✓ | Terms grouped by ontology or group, with −log10(significance) on the y-axis |
| `cnetplot()` | ✓ | ✓ | Gene–term network. In GSEA it only draws the core enrichment genes |
| `emapplot()` | ✓ | ✓ | Enrichment map (terms sharing genes). Requires `pairwise_termsim()` |
| `treeplot()` | ✓ | ✓ | Hierarchical clustering of terms. Requires `pairwise_termsim()` |
| `upsetplot()` | ✓ | ✓ | In ORA, gene overlap between terms. In GSEA, fold change distribution per category |
| `barplot()` | ✓ | – (*) | Bars with Count/GeneRatio and colour by p.adjust |
| `heatplot()` | ✓ | – (*) | Gene × term heatmap |
| `ssplot()` | ✓ | – (*) | MDS projection of terms. Requires `pairwise_termsim()` |
| `goplot()` | ✓ (GO only) | – | GO induced graph built from `enrichGO` |
| `volplot()` | ✓ | – | log2(FoldEnrichment) vs −log10(p.adjust) |
| `ridgeplot()` | – | ✓ | Fold change distribution of the core enrichment genes |
| `gseaplot()` / `gseaplot2()` | – | ✓ | Running score and ranked list (`gseaplot2` supports several sets at once) |
| `gsearank()` | – | ✓ | Ranking of the genes in a specific set |
| `hplot()` | – | ✓ | One running score panel per gene set, horizontal layout |
| `pmcplot()` | independent | independent | Trend of the terms in PubMed Central, querying Europe PMC |

FIX ME: (*) The documentation I reviewed only demonstrates `barplot()`, `heatplot()` and `ssplot()` with ORA results. I have not verified whether they accept `gseaResult` in your enrichplot version, so test it before exposing them for GSEA in PROA.


# How manage parental annotations?

The following code check whether the annotations are spread and the gson is equivalent to the OrgDb. 

```{r}
> gson <- clusterProfiler::gson_GO(org.Hs.eg.db, keytype = "ENTREZID", ont = "BP")
'select()' returned 1:1 mapping between keys and columns
> g2g  <- unique(gson@gsid2gene)                       # columns: gsid, gene
> genes_of <- function(term) unique(g2g$gene[g2g$gsid == term])
> 
> # 1. The root term. If the annotations are spread upwards, it has almost all the genes; if not, it has none or very few
> length(genes_of("GO:0008150"))                       # biological_process: thousands of genes expected
[1] 18842
> 
> # 2. Pairs term-gene: the table of gson against the direct annotations only
> direct <- AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "ENTREZID"),
+                                 keytype = "ENTREZID", columns = c("GO", "ONTOLOGY"))
'select()' returned 1:many mapping between keys and columns
> direct <- unique(direct[!is.na(direct$GO) & direct$ONTOLOGY == "BP", c("GO", "ENTREZID")])
> c(direct = nrow(direct), gson = nrow(g2g))           # gson much larger = spread
 direct    gson 
 138588 1144836 
> 
> # 3. A term and its parents: every gene of the child has to be in the parent
> child   <- "GO:0006915"                              # apoptotic process
> parents <- AnnotationDbi::mget(child, GOBPPARENTS)[[child]]
> parents <- parents[names(parents) == "isa"]          # only the is_a parents
> sapply(parents, function(p) mean(genes_of(child) %in% genes_of(p)))   # 1 for each parent
isa 
  1 
> gene <- genes_of("GO:0006915")[1:200]                # a list with real signal
> 
> a <- clusterProfiler::enrichGO(gene, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
+                                pvalueCutoff = 1, qvalueCutoff = 1)
> b <- clusterProfiler::enricher(gene, gson = gson, pvalueCutoff = 1, qvalueCutoff = 1)
> 
> m <- merge(as.data.frame(a)[, c("ID", "Count", "pvalue")],
+            as.data.frame(b)[, c("ID", "Count", "pvalue")], by = "ID", suffixes = c(".enrichGO", ".gson"))
> c(enrichGO = nrow(as.data.frame(a)), gson = nrow(as.data.frame(b)), common = nrow(m))   # the three equal
enrichGO     gson   common 
    3885     3885     3885 
> all.equal(m$pvalue.enrichGO, m$pvalue.gson)          # TRUE, or very close
[1] TRUE
> # 4. GSEA checks
> set.seed(1)
> ranking <- sort(setNames(rnorm(length(unique(g2g$gene))), unique(g2g$gene)), decreasing = TRUE)
> 
> x <- clusterProfiler::gseGO(ranking, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
+                             pvalueCutoff = 1, eps = 0)
> y <- clusterProfiler::GSEA(ranking, gson = gson, pvalueCutoff = 1, eps = 0)
> 
> identical(sort(x@result$ID), sort(y@result$ID))                                  # TRUE: the same terms
[1] TRUE
> all(x@result$setSize[match(y@result$ID, x@result$ID)] == y@result$setSize)       # TRUE: the same sizes
[1] TRUE
```

clusterProfiler::gson_GO() spreads the annotations to the parental terms. The gson object is equivalent to the OrgDb annotation that enrichGO() and gseGO() use. It can therefore be used for GSEA with GO.

Limits of the check:

- It was done only for Homo sapiens and the BP subontology. MF and CC use the same code path (ont), but they were not run, and no other species was tested.
- For GSEA, only the terms and their sizes were compared. The NES and p-values come from random permutations, so they are not expected to be identical. The ranking was random (rnorm), not real data.
- The check was done with the installed versions of clusterProfiler and org.Hs.eg.db. Note them (for example packageVersion("clusterProfiler") and packageVersion("org.Hs.eg.db")) and repeat the check if they change.

# How manage UniProt-Symbol-Entrez identification convertion?

In order to decide which path is better to conver Uniprot identificators to symbols and entrezIDs, a benchmarking will be realized with the following species:

- *Homo sapiens*
- *Mus musculus*
- *Danio rerio*
- *E coli*
- *Arabidopsis thailiana*
- *Drosophila melanogaster*
- *Xenopus laevis*
- *Ovis aries*

First of all, there are not Bioconductor3.23 Ovis aries db available, so it will not be analyzed
Secondly, there are some species without UNIPROT accesion numbers on the db. these are Ec and At. Then, this are not going to be analyzed neither.

 Hs 
[1] "SYMBOL"   "ENTREZID" "UNIPROT" 

 Mm 
[1] "SYMBOL"   "ENTREZID" "UNIPROT" 

 Dr 
[1] "SYMBOL"   "ENTREZID" "UNIPROT" 

 Ec 
[1] "SYMBOL"   "ENTREZID"

 At 
[1] "SYMBOL"   "ENTREZID"

 Dm 
[1] "SYMBOL"   "ENTREZID" "UNIPROT" 

 Xl 
[1] "SYMBOL"   "ENTREZID" "UNIPROT" 


|Species |Original |Path         |Output   | % recovered|
|:-------|:--------|:------------|:--------|-----------:|
|Dm      |ENTREZID |direct       |SYMBOL   |      100.00|
|Dm      |ENTREZID |direct       |UNIPROT  |      151.41|
|Dm      |ENTREZID |via_SYMBOL   |UNIPROT  |      151.41|
|Dm      |ENTREZID |via_UNIPROT  |SYMBOL   |       55.71|
|Dm      |SYMBOL   |direct       |ENTREZID |      100.00|
|Dm      |SYMBOL   |direct       |UNIPROT  |      151.41|
|Dm      |SYMBOL   |via_ENTREZID |UNIPROT  |      151.41|
|Dm      |SYMBOL   |via_UNIPROT  |ENTREZID |       55.71|
|Dm      |UNIPROT  |direct       |ENTREZID |       36.80|
|Dm      |UNIPROT  |direct       |SYMBOL   |       36.80|
|Dm      |UNIPROT  |via_ENTREZID |SYMBOL   |       36.80|
|Dm      |UNIPROT  |via_SYMBOL   |ENTREZID |       36.80|
|Dr      |ENTREZID |direct       |SYMBOL   |       84.68|
|Dr      |ENTREZID |direct       |UNIPROT  |      112.70|
|Dr      |ENTREZID |via_SYMBOL   |UNIPROT  |      112.70|
|Dr      |ENTREZID |via_UNIPROT  |SYMBOL   |       45.66|
|Dr      |SYMBOL   |direct       |ENTREZID |      118.10|
|Dr      |SYMBOL   |direct       |UNIPROT  |      133.10|
|Dr      |SYMBOL   |via_ENTREZID |UNIPROT  |      133.10|
|Dr      |SYMBOL   |via_UNIPROT  |ENTREZID |       53.92|
|Dr      |UNIPROT  |direct       |ENTREZID |       40.51|
|Dr      |UNIPROT  |direct       |SYMBOL   |       40.51|
|Dr      |UNIPROT  |via_ENTREZID |SYMBOL   |       40.51|
|Dr      |UNIPROT  |via_SYMBOL   |ENTREZID |       40.52|
|Hs      |ENTREZID |direct       |SYMBOL   |       99.95|
|Hs      |ENTREZID |direct       |UNIPROT  |       60.35|
|Hs      |ENTREZID |via_SYMBOL   |UNIPROT  |       60.35|
|Hs      |ENTREZID |via_UNIPROT  |SYMBOL   |       10.24|
|Hs      |SYMBOL   |direct       |ENTREZID |      100.05|
|Hs      |SYMBOL   |direct       |UNIPROT  |       60.38|
|Hs      |SYMBOL   |via_ENTREZID |UNIPROT  |       60.38|
|Hs      |SYMBOL   |via_UNIPROT  |ENTREZID |       10.25|
|Hs      |UNIPROT  |direct       |ENTREZID |       16.97|
|Hs      |UNIPROT  |direct       |SYMBOL   |       16.97|
|Hs      |UNIPROT  |via_ENTREZID |SYMBOL   |       16.97|
|Hs      |UNIPROT  |via_SYMBOL   |ENTREZID |       16.97|
|Mm      |ENTREZID |direct       |SYMBOL   |       99.75|
|Mm      |ENTREZID |direct       |UNIPROT  |       66.12|
|Mm      |ENTREZID |via_SYMBOL   |UNIPROT  |       66.12|
|Mm      |ENTREZID |via_UNIPROT  |SYMBOL   |       19.29|
|Mm      |SYMBOL   |direct       |ENTREZID |      100.25|
|Mm      |SYMBOL   |direct       |UNIPROT  |       66.29|
|Mm      |SYMBOL   |via_ENTREZID |UNIPROT  |       66.29|
|Mm      |SYMBOL   |via_UNIPROT  |ENTREZID |       19.34|
|Mm      |UNIPROT  |direct       |ENTREZID |       29.17|
|Mm      |UNIPROT  |direct       |SYMBOL   |       29.17|
|Mm      |UNIPROT  |via_ENTREZID |SYMBOL   |       29.17|
|Mm      |UNIPROT  |via_SYMBOL   |ENTREZID |       29.17|
|Xl      |ENTREZID |direct       |SYMBOL   |       94.33|
|Xl      |ENTREZID |direct       |UNIPROT  |      203.41|
|Xl      |ENTREZID |via_SYMBOL   |UNIPROT  |      203.41|
|Xl      |ENTREZID |via_UNIPROT  |SYMBOL   |       76.68|
|Xl      |SYMBOL   |direct       |ENTREZID |      106.01|
|Xl      |SYMBOL   |direct       |UNIPROT  |      215.63|
|Xl      |SYMBOL   |via_ENTREZID |UNIPROT  |      215.63|
|Xl      |SYMBOL   |via_UNIPROT  |ENTREZID |       81.28|
|Xl      |UNIPROT  |direct       |ENTREZID |       37.70|
|Xl      |UNIPROT  |direct       |SYMBOL   |       37.70|
|Xl      |UNIPROT  |via_ENTREZID |SYMBOL   |       37.70|
|Xl      |UNIPROT  |via_SYMBOL   |ENTREZID |       37.70|


|Path         | Mean recovery (%)|    SD|
|:------------|-----------------:|-----:|
|direct       |             84.87| 51.34|
|via_ENTREZID |             78.80| 65.53|
|via_SYMBOL   |             75.52| 61.05|
|via_UNIPROT  |             42.81| 26.49|

|conversion         | mean_recovery| sd_recovery|
|:------------------|-------------:|-----------:|
|SYMBOL → UNIPROT   |        125.36|       60.73|
|ENTREZID → UNIPROT |        118.80|       56.67|
|SYMBOL → ENTREZID  |         74.49|       37.79|
|ENTREZID → SYMBOL  |         68.63|       34.08|
|UNIPROT → ENTREZID |         32.23|        8.97|
|UNIPROT → SYMBOL   |         32.23|        8.96|

|path         | mean_recovery| median_recovery| min_recovery| max_recovery|
|:------------|-------------:|---------------:|------------:|------------:|
|direct       |         84.87|           89.50|        16.97|       215.63|
|via_ENTREZID |         78.80|           50.44|        16.97|       215.63|
|via_SYMBOL   |         75.52|           50.44|        16.97|       203.41|
|via_UNIPROT  |         42.81|           49.79|        10.24|        81.28|

# Creating html report

## HTML text

The *upregulation* of genes such as *proteins of given pathway/GO term with logFC positive* suggests an enchanced *given pathway/GO term*.

The *downregulation* of genes such as *proteins of given pathway/GO term with logFC negative* suggests an enchanced *given pathway/GO term*.

Show the heatmap with nadia with these genes marked

## Analysis ideas

[What types of analysis can be done in IPA?](https://digitalinsights.qiagen.com/products-overview/discovery-insights-portfolio/analysis-and-visualization/qiagen-ipa/)