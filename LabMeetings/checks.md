
# Checking species_in_db() function works

In order to check that the developed function species_in_db works, the following code checks that the function returns the expected output for each annotation.

```{r}
> species_in_db("Homo sapiens", "GO")      # "org.Hs.eg.db"
[1] "org.Hs.eg.db"
> species_in_db("Homo sapiens", "KEGG")    # the table with hsa
  kegg_id kegg_code      species conventional_name
1  T01001       hsa Homo sapiens             human
> species_in_db("Homo sapiens", "WP")      # "Homo sapiens"
[1] "Homo sapiens"
> species_in_db("Homo sapiens", "PC")      # "Homo sapiens"
[1] "Homo sapiens"
> species_in_db("Ovis aries", "GO")        # NULL (go_species gives a warning)
NULL
Aviso:
In go_species(species) :
  If the species indicated has a strain, search the help to indicate it well.
```

The warning is modified now to indicate that the specie was not founded.

```{r}
> species_in_db("Ovis aries", "GO")        # NULL (go_species gives a warning)
NULL
Aviso:
In go_species(species) :
  The specie was not found. If the species indicated has a strain, search the help to indicate it well.
```

## Cheking that species shared between annotations and fixing different names for each ones

```r
#' Species shared by the annotations (for the sameSpecie option)
#'
#' Check 1: how many species of GO and WikiPathways are the same.
#' Check 2: if the species shared by GO and WP have annotation in KEGG (and how many KEGG organism codes each one has,
#'          because get_annotation() needs a unique one).
#'
#' LIBRARIES (the package is already loaded)
library(orthogene)
library(clusterProfiler)

#' INTERNAL FUNCTIONS OF THE PACKAGE (they are not exported)
pkg              <- "PROA"
.go_orgdb_table  <- utils::getFromNamespace(".go_orgdb_table", pkg)
.get_org_lists   <- utils::getFromNamespace(".get_org_lists", pkg)
.get_KEGG_species <- utils::getFromNamespace(".get_KEGG_species", pkg)

#################
# SPECIES BY NAME
#################

# The names are not written in the same way in each database (GO: "Canis familiaris", WP and KEGG: "Canis lupus familiaris"),
# so each one is also translated to its name in g:Profiler before comparing
to_gprofiler <- function(x){
  vapply(x, function (sp){
    res <- tryCatch(suppressMessages(orthogene::map_species(species = sp, method = "gprofiler", verbose = FALSE)),
                    error = function(e) NULL)
    if (is.null(res) || length(res) == 0 || is.na(res[[1]])) NA_character_ else as.character(unname(res))[1]
  }, character(1), USE.NAMES = FALSE)
}

# There are species that cant be resolved by map_species, they will be going to be added to synonyms manually. FIX ME never fixed. 
synonyms <- c("Canis familiaris" = "Canis lupus familiaris")

species_table <- function(x){
  x <- unique(x[!is.na(x)])
  used <- ifelse(x %in% names(synonyms), unname(synonyms[x]), x)
  data.frame(species = x, gprofiler = to_gprofiler(used), stringsAsFactors = FALSE)
}

GO <- species_table(.go_orgdb_table()$species)
WP <- species_table(clusterProfiler::get_wp_organisms())

# Name used to compare
# The one of g:Profiler and, if it is not known, the given one
GO$key <- tolower(ifelse(is.na(GO$gprofiler), GO$species, GO$gprofiler))
WP$key <- tolower(ifelse(is.na(WP$gprofiler), WP$species, WP$gprofiler))

##################################
# CHECK 1: GO AND WP SHARE SPECIES
##################################

shared    <- intersect(GO$key, WP$key)
only_GO   <- setdiff(GO$key, WP$key)
only_WP   <- setdiff(WP$key, GO$key)

cat("Species in GO:", length(unique(GO$key)), "| in WP:", length(unique(WP$key)), "\n")
cat("Shared:", length(shared), "(", round(100 * length(shared) / length(unique(WP$key)), 1), "% of WP,",
    round(100 * length(shared) / length(unique(GO$key)), 1), "% of GO )\n")
cat("Only in WP (not in GO):", paste(only_WP, collapse = ", "), "\n")
cat("Only in GO (not in WP):", paste(only_GO, collapse = ", "), "\n")

# Names that g:Profiler did not know are compared as they are written, so a synonym could be counted as different
cat("Not known by g:Profiler -> GO:", paste(GO$species[is.na(GO$gprofiler)], collapse = ", "),
    "| WP:", paste(WP$species[is.na(WP$gprofiler)], collapse = ", "), "\n")

######################################
# CHECK 2: THE SHARED ONES ARE IN KEGG
######################################

orgs_kegg <- .get_org_lists("https://rest.kegg.jp/list/genome")        # one call to KEGG
kegg      <- .get_KEGG_species(orgs_kegg, length(orgs_kegg))

# Binomial name (two first words), so strains of KEGG ("Escherichia coli K-12 MG1655") are found
binomial <- function(x) tolower(sub("^([^ ]+ +[^ ]+).*", "\\1", trimws(x)))
kegg$binomial <- binomial(kegg$species)

# First the complete name is looked for ("Canis lupus familiaris" -> cfa, not also "Canis lupus dingo" -> clud).
# Only if the complete name is not in KEGG, the binomial name is used (strains: "Escherichia coli K-12 MG1655")
kegg$full <- tolower(trimws(kegg$species))

kegg_check <- do.call(rbind, lapply(shared, function (sp){
  # The name of g:Profiler and the names given in GO and WP for that species
  names_sp <- unique(c(sp, tolower(GO$species[GO$key == sp]), tolower(WP$species[WP$key == sp])))
  hits     <- kegg[kegg$full %in% names_sp, ]
  how      <- "complete name"
  if (nrow(hits) == 0){
    hits <- kegg[kegg$binomial %in% binomial(names_sp), ]
    how  <- "binomial name"
  }
  data.frame(species = sp,
             n_kegg_codes = nrow(hits),
             kegg_codes   = paste(hits$kegg_code, collapse = ", "),
             found_with   = if (nrow(hits) > 0) how else NA_character_,
             stringsAsFactors = FALSE)
}))

kegg_check$in_KEGG <- kegg_check$n_kegg_codes > 0
kegg_check$unique_code <- kegg_check$n_kegg_codes == 1

print(kegg_check, row.names = FALSE)

cat("\nShared species:", nrow(kegg_check), "| in KEGG:", sum(kegg_check$in_KEGG),
    "| with a unique KEGG code:", sum(kegg_check$unique_code), "\n")
cat("Shared species NOT in KEGG:", paste(kegg_check$species[!kegg_check$in_KEGG], collapse = ", "), "\n")
cat("Shared species with several KEGG codes:", paste(kegg_check$species[kegg_check$n_kegg_codes > 1], collapse = ", "), "\n")

# Species available for all the annotations (GO, WP and KEGG)
available_all <- kegg_check$species[kegg_check$in_KEGG]
available_all # To see it 
```



## Checking that protein orthologs are useful

```r
mo_DEPs <- loading_generic_DEPs("./checking_data/mo_data.tsv",
                                annotation = "EntrezID",
                                logFC_th   = 0.25,
                                adj.Pvalue = 0.05) # To find some enriched term
ora_mo <- ORA_analysis(mo_DEPs, comparison = 'C.1.Guy11-0.Guy11', specie = "Magnaporthe oryzae", ontology = c("GO", "KEGG", "MKEGG", "WP", "PC"))
```

It fails in find Mahnaporthe because it is annotated as Pyricularia, then map_species of orthogene will be use

Saccharomyces cerevisiae
Saccharomyces cerevisiae

# Checking that the `proteingroup_manage.R` function works

The file `proteingroup_manage.R` has the rules that decide what to do with the protein groups and with the proteins that have
several genes. The function that applies them is `.manage_identification()`. It is called inside `processing_DEPs()`, so the
protein groups are removed when the data are processed, and not in the loading functions (they keep all the rows, also in
`raw_data`).

In order to check that the protein groups are managed as we decided, we run the following code.

## 1. Processing the data

`processing_DEPs()` loads the differentially expressed proteins and applies `.manage_identification()` with
`multi_gene = "drop"` (the default):

```r
> spectronaut_DEPs <- processing_DEPs(spect_raw, data_type="spectronaut")
Aviso:
1035 row(s) (0.95% of the rows) removed: no gene name (60), protein group (multi_protein = drop) (60), protein group with several genes (735), several genes (multi_gene = drop) (180). They are in metadata(se_track)$identification$discarded_groups 
```

## 2. What was removed

The report of the removal is saved in the metadata of the SE object, inside the attribute `se_track` of the table:

```r
> id <- S4Vectors::metadata(attr(spectronaut_DEPs, "se_track"))$identification
> 
> id$rows_by_reason                                                    # the four reasons and "kept"

                                kept                         no gene name protein group (multi_protein = drop)     protein group with several genes 
                              107875                                   60                                   60                                  735 
   several genes (multi_gene = drop) 
                                 180 
> c(removed = id$n_rows_discarded, total = id$n_rows)                  # 1035 of 108910
removed   total 
   1035  108910 
> length(unique(spectronaut_DEPs$Comparison))                          # number of comparisons (15?)
[1] 15
> nrow(spectronaut_DEPs) == nrow(attr(spectronaut_DEPs, "se_track"))   # TRUE: table and SE have the same rows
[1] TRUE
> head(id$discarded_groups)  
                            Protein.IDs                          Gene.Names                               reason
327                   A0A0B4J2D5;P0DPI2                               GATD3 protein group (multi_protein = drop)
642                P0DP23;P0DP24;P0DP25                   CALM1;CALM2;CALM3     protein group with several genes
882                       P63092;Q5JWF2                                GNAS protein group (multi_protein = drop)
1359                      P12532;P17540                 CKMT1A;CKMT1B;CKMT2     protein group with several genes
1487                      P0C0S5;Q71UI9                         H2AZ1;H2AZ2     protein group with several genes
1601 Q15776;Q4V348;Q5TYW1;Q6AZW8;Q8NB50 ZKSCAN8;ZNF658B;ZNF658;ZNF660;ZFP62     protein group with several genes
```

## 3. Applying the function again

If the function is applied to the data that have already been processed, nothing else should be removed, and the SE object
should have the same rows as the table:

```r
> spectronaut_clean <- .manage_identification(spectronaut_DEPs, multi_gene = "drop")
> 
> attr(spectronaut_clean, "se_track")                                   # the SE, without the removed rows
class: SummarizedExperiment 
dim: 107875 9 
metadata(7): data_type raw_data ... steps identification
assays(2): spectronaut DEPs
rownames(107875): 1 2 ... 108909 108910
rowData names(0):
colnames(9): Protein.IDs Comparison ... ProteinDescriptions Change
colData names(0):
> S4Vectors::metadata(attr(spectronaut_clean, "se_track"))$identification$rows_by_reason   # how many and why

  kept 
107875 
```

## 4. Analysis of the results

Analyzing the returns, we can say that:

1. **The function removes what we decided.** `processing_DEPs()` removed 1,035 of the 108,910 rows (0.95%). By reason:

| Reason | Rows | Different proteins or groups (rows / 15) |
|---|---|---|
| Protein group with several genes | 735 | 49 |
| Protein group with one gene (removed because `multi_protein = "drop"`) | 60 | 4 |
| Row without gene name | 60 | 4 |
| One protein with several genes (removed because `multi_gene = "drop"`) | 180 | 12 |
| **Total removed** | **1,035** | **69** |
| Kept | 107,875 | |
| **Total rows** | **108,910** | |

   The rows removed plus the rows kept add up to the total, so every row has one and only one reason.

2. **The numbers match what we counted before.** The two protein-group rows add up to 795 (735 + 60), the 0.73% of protein
   groups we had found in the data, with 60 groups with one gene and 735 with several. So **all** the protein groups were
   removed, as the rules say. The other 240 rows are the ones without gene name (60) and the single proteins with several
   genes (180).

3. **The table and the SE object stay in sync.** The SummarizedExperiment has 107,875 rows, which is 108,910 - 1,035, and
   `nrow(spectronaut_DEPs) == nrow(attr(spectronaut_DEPs, "se_track"))` is `TRUE`. Both assays (`spectronaut` and `DEPs`) have
   the same rows, and the original row names are kept (they end at 108,910), so the rows were subset and not renumbered. The
   function would have stopped if the table and the SE had a different number of rows. This also answers the pending doubt about
   subsetting the SE (`se_track[keep, ]`) when the assays are data.frames.

4. **The data have 15 comparisons, and every affected protein is in all of them.** The 735, 60, 60 and 180 rows divided by 15
   give 49, 4, 4 and 12, that is, 69 different proteins or groups removed (1,035 / 15). The table `discarded_groups` has exactly
   69 rows, with the same 4, 4, 49 and 12 by reason, so every protein or group that was removed appears in the 15 comparisons.

5. **The groups removed are the ambiguous ones.** These are the first six rows of `discarded_groups`:

| Protein.IDs | Gene.Names | Reason |
|---|---|---|
| A0A0B4J2D5;P0DPI2 | GATD3 | protein group (multi_protein = drop) |
| P0DP23;P0DP24;P0DP25 | CALM1;CALM2;CALM3 | protein group with several genes |
| P63092;Q5JWF2 | GNAS | protein group (multi_protein = drop) |
| P12532;P17540 | CKMT1A;CKMT1B;CKMT2 | protein group with several genes |
| P0C0S5;Q71UI9 | H2AZ1;H2AZ2 | protein group with several genes |
| Q15776;Q4V348;Q5TYW1;Q6AZW8;Q8NB50 | ZKSCAN8;ZNF658B;ZNF658;ZNF660;ZFP62 | protein group with several genes |

   All six are protein groups (several accessions separated by `;`). Four of them have several genes, and they are families of
   paralogs (calmodulins CALM1-3, creatine kinases CKMT1A, CKMT1B and CKMT2, histone variants H2AZ1 and H2AZ2, and zinc finger
   proteins), where the peptides cannot tell which gene was measured, so the identification is ambiguous. The other two (GATD3 and
   GNAS) have one gene for two accessions: they are removed too, because the rule is to remove **all** the protein groups
   (`multi_protein = "drop"`), and not only the ones with several genes.

6. **The four reasons, with two examples of each.** The first six rows only had two of the reasons. Taking the first two of each
   one (section 5), all four appear:

| Protein.IDs | Gene.Names | Reason |
|---|---|---|
| P00761 | NA | no gene name |
| O60361 | NA | no gene name |
| A0A0B4J2D5;P0DPI2 | GATD3 | protein group (multi_protein = drop) |
| P63092;Q5JWF2 | GNAS | protein group (multi_protein = drop) |
| P0DP23;P0DP24;P0DP25 | CALM1;CALM2;CALM3 | protein group with several genes |
| P12532;P17540 | CKMT1A;CKMT1B;CKMT2 | protein group with several genes |
| P62805 | H4C1;H4C11;H4C12;H4C13;H4C14;H4C15;H4C16;H4C2;H4C3;H4C4;H4C5;H4C6;H4C8;H4C9 | several genes (multi_gene = drop) |
| Q71DI3 | H3C13;H3C14;H3C15 | several genes (multi_gene = drop) |

   - **Without gene name.** The two examples have an accession and no gene name. `P00761` is, as far as I know, porcine
     trypsin, a usual contaminant of the digestion, which has no human gene. `O60361` has not been looked up.
   - **One protein with several genes.** Both are **one accession** (so they are not protein groups) with several genes, and both
     are histones: `P62805` is histone H4, with 14 genes (`H4C1` to `H4C9`), and `Q71DI3` is a histone H3, with 3 genes
     (`H3C13`, `H3C14` and `H3C15`). They are families of genes that code for the same histone protein, so the ambiguity is in
     the gene and not in the protein. With `multi_gene = "drop"` they are removed, and they are the cases where
     `multi_gene = "similar_name"` would give a different result (see point 9).

7. **The report is saved.** The metadata of the SE (seven elements) include `identification`, with the reason of each removed
   row (`rows_by_reason`) and the table of discarded groups (`discarded_groups`).

8. **Applying the function twice removes nothing.** The second call returns only `kept` (107,875 rows) and no warning, because
   `spectronaut_DEPs` had already been cleaned by `processing_DEPs()`. It is idempotent, so it does not need to be run again by
   hand after `processing_DEPs()`. To read the reasons of the real removal, use the object that `processing_DEPs()` returned
   (as in section 2), not the one of the second call, whose report only has `kept`.

9. **What this check does not show.** It only used `multi_gene = "drop"`. The options `"similar_name"`, `"first"` and `"split"`
   have not been run. For the two histone cases, the rule of `similar_name` (distance of at most 1 letter between every pair of
   names, and the same first 3 characters), applied with a copy of the rule outside R, gives: the 3 genes of `Q71DI3` are similar,
   so that row would be kept; the 14 names of `P62805` are not (the names `H4C2` and `H4C13` differ in 2 characters), unless
   the distance allowed is 2. This has to be confirmed with the real function (section 5).

## 5. Code to finish the check

```r
id <- S4Vectors::metadata(attr(spectronaut_DEPs, "se_track"))$identification

nrow(id$discarded_groups)                                       # 69 expected (1035 / 15)
table(id$discarded_groups$reason)                               # 4, 4, 49 and 12 expected

# Two examples of each reason (to look at the rows without gene name and the single proteins with several genes)
do.call(rbind, lapply(split(id$discarded_groups, id$discarded_groups$reason), head, 2))
```

Result (as it was obtained):

```r
> nrow(id$discarded_groups)                                       # 69 expected (1035 / 15)
[1] 69
> table(id$discarded_groups$reason)                               # 4, 4, 49 and 12 expected

                        no gene name protein group (multi_protein = drop)     protein group with several genes 
                                   4                                    4                                   49 
   several genes (multi_gene = drop) 
                                  12 
```

The 12 proteins with one accession and several genes are the ones that `multi_gene = "similar_name"` would decide on. To see
what the rule does with each one in the real function:

```r
> dg   <- id$discarded_groups[id$discarded_groups$reason == "several genes (multi_gene = drop)", ]
> sets <- strsplit(dg$Gene.Names, ";", fixed = TRUE)
> 
> data.frame(dg[, c("Protein.IDs", "Gene.Names")],
+            similar       = vapply(sets, .similar_names, logical(1)),
+            similar_dist2 = vapply(sets, .similar_names, logical(1), max_dist = 2),
+            row.names = NULL)
   Protein.IDs                                                                  Gene.Names similar similar_dist2
1       P62805 H4C1;H4C11;H4C12;H4C13;H4C14;H4C15;H4C16;H4C2;H4C3;H4C4;H4C5;H4C6;H4C8;H4C9   FALSE          TRUE
2       Q71DI3                                                           H3C13;H3C14;H3C15    TRUE          TRUE
3       Q16637                                                                   SMN1;SMN2    TRUE          TRUE
4       P68431                        H3C1;H3C10;H3C11;H3C12;H3C2;H3C3;H3C4;H3C6;H3C7;H3C8   FALSE          TRUE
5       P69905                                                                   HBA1;HBA2    TRUE          TRUE
6       Q9H3K6                                                                BOLA2;BOLA2B    TRUE          TRUE
7       P32969                                                   RPL9;RPL9P7;RPL9P8;RPL9P9   FALSE          TRUE
8       P84243                                                                 H3-3A;H3-3B    TRUE          TRUE
9       Q96JG8                                                              MAGED4;MAGED4B    TRUE          TRUE
10      Q99666                                                                 RGPD5;RGPD6    TRUE          TRUE
11      P47929                                                              LGALS7;LGALS7B    TRUE          TRUE
12      P23610                                                              F8A1;F8A2;F8A3    TRUE          TRUE
```

# Checking that analysis_common.R file functions works

```{r}

```

# Checking that .run_ora is useful and line-code save than enricher_** functions already developed


```r
comps <- unique(spectronaut_clean$Comparison)[1:3]
se    <- attr(spectronaut_clean, "se_track", exact = TRUE)
one   <- function(cc) spectronaut_clean[spectronaut_clean$Comparison == cc, ]   # la tabla de UNA comparación
cut   <- list(pvalueCutoff = 1, qvalueCutoff = 1)                               # así as.data.frame() da TODOS los términos

# A: tus enrichers
run_A <- function(onto){
  lapply(setNames(comps, comps), function(cc){
    d <- one(cc)
    switch(onto,
      KEGG = do.call(kegg_enricher, c(list(d, se, organism = "Homo sapiens", keyType = "uniprot", method = "KEGG"), cut)),
      WP   = do.call(wp_enricher,   c(list(d, se, organism = "Homo sapiens"), cut)),
      GO   = do.call(go_enricher,   c(list(d, se, organism = "Homo sapiens", keyType = "SYMBOL", ont = "BP"), cut)),
      PC   = do.call(pc_enricher,   c(list(d, se, keyType = "hgnc"), cut)))
  })
}

# B: get_annotation una vez + .run_ora por comparación
run_B <- function(onto){
  annot <- switch(onto,
    KEGG = get_annotation(spectronaut_clean, "Homo sapiens", "KEGG", keyType = "uniprot"),
    WP   = get_annotation(spectronaut_clean, "Homo sapiens", "WP"),
    GO   = get_annotation(spectronaut_clean, "Homo sapiens", "GO", "BP", "SYMBOL"),
    PC   = get_annotation(spectronaut_clean, "Homo sapiens", "PC"))
  lapply(setNames(comps, comps), function(cc) do.call(.run_ora, c(list(one(cc), se, annot), cut)))
}

# Comparación de los resultados (términos, conteos y p-valores)
compare_ora <- function(a, b){
  if (is.null(a) || is.null(b)) return(c(terms.A = NA, terms.B = NA, common = NA, same.Count = NA, max.diff.pvalue = NA))
  ta <- as.data.frame(a)[, c("ID", "Count", "pvalue")]
  tb <- as.data.frame(b)[, c("ID", "Count", "pvalue")]
  m  <- merge(ta, tb, by = "ID", suffixes = c(".A", ".B"))
  c(terms.A = nrow(ta), terms.B = nrow(tb), common = nrow(m),
    same.Count = sum(m$Count.A == m$Count.B), max.diff.pvalue = max(abs(m$pvalue.A - m$pvalue.B)))
}

for (onto in c("GO", "KEGG", "WP", "PC")){
  cat("\n=====", onto, "=====\n")
  t_A <- system.time(res_A <- run_A(onto))["elapsed"]
  t_B <- system.time(res_B <- run_B(onto))["elapsed"]
  print(sapply(comps, function(cc) compare_ora(res_A[[cc]], res_B[[cc]])))
  cat("time (s): A =", round(t_A, 1), "| B =", round(t_B, 1), "\n")
}
```

# Checking that relevance signigicant proteins function and protein interactors works well

```r
se <- attr(ora_all, "se_track")

# Ontologies must be among: MF, BP, CC, KEGG, MKEGG, WikiPathways, Pathway Commons
sapply(ora_all, function(x) x@ontology)

#Names of ora_all must match the names of results without the prefix ORA_ / GSEA_
ora_names <- names(ora_all)
results_names <- names(S4Vectors::metadata(se)$results)
all(ora_names %in% sub("^[^_]+_", "", results_names))

# The elements of results must be enrichResult objects, not data.frames
sapply(S4Vectors::metadata(se)$results, function(x) class(x)[1])
  
# Columns and separators of protein_annotations
pa <- as.data.frame(S4Vectors::metadata(se)$protein_annotations)
names(pa)
head(pa[, c("ProteinGroups", "Gene.Names", "EntrezID")], 5)

# add_steps() and packages
exists("add_steps")
sapply(c("httr", "jsonlite", "S4Vectors", "SummarizedExperiment"),
       requireNamespace, quietly = TRUE)

# Connection (UniProt and STRING)
get_taxa("Homo sapiens")      # should be 9606
search_PPI("Q9NUQ3", 9606)    # table of interactions
```

# To check that updated loading functions (2026/12/02) works well 

```r
# Columns that are not annotations (kept in both files)
stats_cols <- c("Comparison", "logFC", "P.Value", "adj.P.Val", "ProteinDescriptions", "UniquePeptides", "Change")

# Only Gene.Names as annotation
deps_genenames <- spectronaut_DEPs[, c("Gene.Names", stats_cols)]

# Only EntrezID as annotation
deps_entrez <- spectronaut_DEPs[, c("EntrezID", stats_cols)]

# The se_track attribute is not saved in a text file, only the table
write.table(deps_genenames, file = "spectronaut_DEPs_GeneNames.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(deps_entrez, file = "spectronaut_DEPs_EntrezID.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

```

## Differnt species

### E.coli
https://www.ebi.ac.uk/pride/archive/projects/PXD086419
### A.thailiana
https://www.ebi.ac.uk/pride/archive/projects/PXD058194 
### S.cerevisiae

### M.musculus

# Implement clusters -> Comparing multiple gene lists

NADIA already can generate clusters, enrichGO can be done to these clusters with 
```r
ck <- compareCluster(geneCluster = gcSample, fun = enrichGO, 
                    OrgDb = org.Hs.eg.db, ont="BP")
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(ck) 
```
this is the clusterProfiler example code, in our case, gcSample can be the NADIA output or the clusters generated by NADIA function
```r
pp <- pattern_profiler_analysis(
  se_proc          = res$se_proc,
  DEPs_results     = res$DEPs_results,
  assay_name       = "Impseqrob_min",
  filter_mode      = "any",
  alpha            = 0.05,
  condition_order  = c("A", "B", "D"),
  aggregate        = "median",
  c_range          = 2:5,
  auto_select_c    = TRUE,
  selection_method = "xb",
  min_membership   = 0.25,
  n_starts         = 3,
  verbose          = FALSE
)
```
se_proc structure should be analyze to give the same as pattern_profiler_analysis needs

# to plot with montserrat font 
```r
zip_file <- "C:/Users/Administrador/Desktop/Programas/Montserrat.zip"
dest     <- "C:/Users/Administrador/Desktop/Programas/Montserrat"

unzip(zip_file, exdir = dest)

# Comprobar que están los dos archivos estáticos (no los "VariableFont")
list.files(dest, pattern = "Montserrat-(Regular|Bold)\\.ttf$", recursive = TRUE)

# Decirle a las funciones dónde está
options(pathways_graphs.font_dir = dest)
```

# TO LOAD THE PACKAGE

```r
setwd("C:/Users/Administrador/Desktop/Master/UAM_MUBBC/CNB/Practicas/tfm_cdlcr/TFM_MUUBC_CdlCR")
# copia aquí el functional_analysis.R nuevo dentro de R/ (sustituye el anterior)

devtools::document()
devtools::install(upgrade = FALSE, dependencies = FALSE)
library(PROA)
res <- functional_analysis(ORA_results = ora_all, comparison = "ALL",
                           export_dir = getwd(), include_tracking = TRUE,
                           n_terms = 10, n_ppi_proteins = 5)
```

## To see vignettes

`r browseVignettes("yourpkg")`

## To create it

`r usethis::use_vignette("nombre")`:creates the folder, description fields and a backbone file 

No tienes que escribir el archivo a mano. ` r usethis::use_build_ignore("data-raw")` añade una línea anclada y con los caracteres escapados, y `r usethis::use_data_raw()` crea data-raw/ y lo ignora automáticamente.


MTA paper [data](https://repository.jpostdb.org/entry/JPST004847)


# Checking differences between NADIA and Spectronaut statistical analysis

if (!requireNamespace("plotly", quietly = TRUE)) {
  warning("Package 'plotly' is needed and it is not installed. Install it with: install.packages(\"plotly\")", call. = FALSE)
}

#########
# PARAMS
#########
# Pon el nombre exacto de la comparación en cada objeto, o NULL para usar todas las filas.
# Si el objeto solo tiene una comparación se usa esa aunque no la escribas.
comp_spectronaut <- "C.48H.50MTA-48H.0MTA"
comp_nadia       <- NULL
split_groups     <- FALSE                       # TRUE: separa los grupos "P1;P2" en UniProt individuales
labels           <- c("Spectronaut", "NADIA")
max_names        <- 25                          # nombres que se enseñan en el hover de cada región

# Comparaciones que hay en cada objeto (mira aquí cuál es el nombre de NADIA)
print(unique(spectronaut_DEPs$Comparison))
print(unique(nadia_DEPs$Comparison))

##########################
# PROTEIN NAMES OF EACH DEPs
##########################
get_names <- list()
for (obj in c("spectronaut", "nadia")) {
  d        <- as.data.frame(if (obj == "spectronaut") spectronaut_DEPs else nadia_DEPs)
  comp_obj <- if (obj == "spectronaut") comp_spectronaut else comp_nadia
  present  <- unique(as.character(d$Comparison))

  if (!is.null(comp_obj) && length(present) > 1L) {
    if (!any(present %in% comp_obj)) {
      stop("'", obj, "': la comparación '", paste(comp_obj, collapse = ", "), "' no existe. Las que hay son: ",
           paste(present, collapse = " | "), call. = FALSE)
    }
    d <- d[d$Comparison %in% comp_obj, , drop = FALSE]
  }

  ids_all  <- as.character(d$Protein.IDs)                                    # sin tener en cuenta Change
  ids_diff <- as.character(d$Protein.IDs[d$Change %in% c("Up", "Down")])     # solo Up o Down
  if (split_groups) {
    ids_all  <- unlist(strsplit(ids_all,  ";", fixed = TRUE))
    ids_diff <- unlist(strsplit(ids_diff, ";", fixed = TRUE))
  }
  clean <- function(x) { x <- trimws(x); unique(x[!is.na(x) & nzchar(x)]) }
  get_names[[obj]] <- list(all = clean(ids_all), diff = clean(ids_diff))
}
lengths(get_names$spectronaut); lengths(get_names$nadia)   # ninguno debe ser 0

#############################
# INTERACTIVE VENN (ALL / DIFF)
#############################
titles  <- c(all = "All proteins", diff = "Differential proteins (Up or Down)")
venns   <- list()
regions <- list()

for (k in c("all", "diff")) {
  a <- get_names$spectronaut[[k]]
  b <- get_names$nadia[[k]]

  regions[[k]] <- list(only_a = setdiff(a, b), both = intersect(a, b), only_b = setdiff(b, a))
  r <- regions[[k]]

  # texto del hover de cada región: recuento y nombres
  hov <- vapply(names(r), function(n) {
    v   <- r[[n]]
    nom <- c(only_a = paste("Only", labels[1]), both = "Both", only_b = paste("Only", labels[2]))[[n]]
    txt <- paste0("<b>", nom, "</b>: ", length(v), " proteins")
    if (length(v) > 0)         txt <- paste0(txt, "<br>", paste(head(sort(v), max_names), collapse = "<br>"))
    if (length(v) > max_names) txt <- paste0(txt, "<br>... and ", length(v) - max_names, " more")
    txt
  }, character(1))

  th <- seq(0, 2 * pi, length.out = 200)
  ca <- data.frame(x = -0.6 + cos(th), y = sin(th))
  cb <- data.frame(x =  0.6 + cos(th), y = sin(th))

  venns[[k]] <- plotly::plot_ly() |>
    plotly::add_trace(x = ca$x, y = ca$y, type = "scatter", mode = "lines", fill = "toself",
                      fillcolor = "rgba(33,102,172,0.35)", line = list(color = "#2166AC"),
                      hoverinfo = "skip", showlegend = FALSE) |>
    plotly::add_trace(x = cb$x, y = cb$y, type = "scatter", mode = "lines", fill = "toself",
                      fillcolor = "rgba(230,126,34,0.35)", line = list(color = "#E67E22"),
                      hoverinfo = "skip", showlegend = FALSE) |>
    # puntos invisibles sobre cada región: llevan el texto del hover
    plotly::add_trace(x = c(-1.15, 0, 1.15), y = c(0, 0, 0), type = "scatter", mode = "markers",
                      marker = list(size = 90, opacity = 0), text = unname(hov),
                      hoverinfo = "text", showlegend = FALSE) |>
    plotly::layout(
      title = list(text = titles[[k]]),
      xaxis = list(visible = FALSE, range = c(-2.2, 2.2)),
      yaxis = list(visible = FALSE, range = c(-1.5, 1.5), scaleanchor = "x"),
      annotations = list(
        list(x = -1.15, y = 0, text = length(r$only_a), showarrow = FALSE, font = list(size = 20)),
        list(x = 0,     y = 0, text = length(r$both),   showarrow = FALSE, font = list(size = 20)),
        list(x = 1.15,  y = 0, text = length(r$only_b), showarrow = FALSE, font = list(size = 20)),
        list(x = -0.6, y = 1.2, text = paste0("<b>", labels[1], "</b> (", length(a), ")"), showarrow = FALSE),
        list(x =  0.6, y = 1.2, text = paste0("<b>", labels[2], "</b> (", length(b), ")"), showarrow = FALSE)))
}

venns$all     # todas las proteínas, Spectronaut vs NADIA
venns$diff    # solo las diferenciales (Up o Down)

# Two comparisons for one functional analysis

```r
comparisons <- c("C.48H.50MTA-48H.0MTA", "C.24H.50MTA-24H.0MTA")
out_dir     <- "C:/Users/Administrador/Desktop/Master/UAM_MUBBC/CNB/Practicas/tfm_cdlcr/TFM_MUUBC_CdlCR/results"
options(pathways_graphs.font_dir = "C:/ruta/Montserrat")

ora_spectronaut_2comp <- ORA_analysis(data          = spectronaut_DEPs,
                                      comparison    = comparisons,
                                      ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                                      subontology   = c("BP", "MF", "CC"),       # used only for GO
                                      specie        = "Homo sapiens",
                                      PvalCutOff    = 0.05,
                                      adjPvalMethod = "BH",
                                      qvalCutOff    = 0.2)

gsea_spectronaut_2comp <- GSEA_analysis(data          = spectronaut_DEPs,
                                        comparison    = comparisons,
                                        ontology      = c("GO", "KEGG", "MKEGG", "WP", "PC"),
                                        subontology   = c("BP", "MF", "CC"),     # used only for GO
                                        specie        = "Homo sapiens",
                                        PvalCutOff    = 0.05,
                                        adjPvalMethod = "BH")

funct_ora_spectronaut_2comp <- functional_analysis(ORA_results = ora_spectronaut_2comp,
                                                   comparison  = comparisons,
                                                   export_dir  = out_dir,
                                                   file_name   = "res_ora_spectronaut_2comp")

funct_gsea_spectronaut_2comp <- functional_analysis(GSEA_results = gsea_spectronaut_2comp,
                                                    comparison   = comparisons,
                                                    export_dir   = out_dir,
                                                    file_name    = "res_gsea_spectronaut_2comp")
```