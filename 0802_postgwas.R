# This script is for Functional Annotation Analyses post ssGWAS. 
# This script is modified based on manual of Gallo.R:
# https://cran.r-project.org/web/packages/GALLO/vignettes/GALLO.html
# version 1, 01 august 2025
# Reference methods: Genome-wide association study and functional annotation 
# analyses for nitrogen efficiency index and its composition traits in dairy cattle, 2023

## Get the data from the ssGWAS_plot 0711_compilations

setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_2107_results")

# 1. Install and load package -----
#install.packages("GALLO")
library(GALLO)
packageVersion("GALLO")
library(dplyr)
library(tidyr)

# 3. Gene Annotation References ----------
#Import a gene annotation file
qtf.inp <- import_gff_gtf(db_file="raw/Bos_taurus.gtf",file_type="gtf")
head(qtf.inp)
str(qtf.inp)
head(qtf.inp)

# 4. Gene Annotation ---------------
# Build marker file from output of postGS --> windows variance
# convert windows variant information to csv
## 4.1 Load windows_variance file ----
winvarfile <- read.table("raw/windows_variance_0711", 
                                   header = FALSE, 
                                   fill = TRUE, 
                                   strip.white = TRUE)
head(winvarfile)

## 4.2 Transform windows variance files -------
winvarfile_edited <- winvarfile %>%
  rename(
    Trait = V1,
    Effect = V2,
    Start_SNP_Name = V3,
    End_SNP_Name = V4,
    Window_Size_or_Total_SNPs = V5,
    Start_Position = V6,
    End_Position = V7,
    Window_ID = V8,
    Variance_Explained = V9
  ) %>%
  separate(col = Start_Position, into = c("CHR", "BP1"), sep = "_", remove = TRUE) %>%
  separate(col = End_Position, into = c("CHR_END", "BP2"), sep = "_", remove = TRUE)

### view transformed file
head(winvarfile_edited)
class(winvarfile_edited$BP1)
class(winvarfile_edited$BP2)

winvarfile_edited <- winvarfile_edited %>%
  mutate(BP1 = as.numeric(BP1),
         BP2 = as.numeric(BP2))

### view transformed file
head(winvarfile_edited)
class(winvarfile_edited$BP1)
class(winvarfile_edited$BP2)

## 4.3 Filter into top 20,30, and 40 (Variance_Explained) ------
### find top 20
top_20_windows <- winvarfile_edited %>%
  arrange(desc(Variance_Explained)) %>%
  head(20)

### find top 30
top_30_windows <- winvarfile_edited %>%
  arrange(desc(Variance_Explained)) %>%
  head(30)

### find top 40
top_40_windows <- winvarfile_edited %>%
  arrange(desc(Variance_Explained)) %>%
  head(40)

### find top 10
top_10_windows <- winvarfile_edited %>%
  arrange(desc(Variance_Explained)) %>%
  head(10)

### find top 50
top_50_windows <- winvarfile_edited %>%
  arrange(desc(Variance_Explained)) %>%
  head(50)

### view top 20
head(top_20_windows)
head(top_30_windows)
head(top_40_windows)
head(top_10_windows)
head(top_50_windows)

### Write marker file (csv)
write.csv(top_20_windows, "outputs/output_august_2/top_20_windows.csv", row.names = FALSE)
write.csv(top_30_windows, "outputs/output_august_2/top_30_windows.csv", row.names = FALSE)
write.csv(top_40_windows, "outputs/output_august_2/top_40_windows.csv", row.names = FALSE)
write.csv(top_10_windows, "outputs/output_august_2/top_10_windows.csv", row.names = FALSE)
write.csv(top_50_windows, "outputs/output_august_2/top_50_windows.csv", row.names = FALSE)

## 4.4 Running Gene Annotation --------
# marker = haplotype because columns CHR, BP1, and BP2
### annotate
out_genes_20<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                          marker_file=top_20_windows, method = "gene",
                                          marker = "haplotype",
                                          interval = 500000,
                                          nThreads = 1)

out_genes_30<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                             marker_file=top_30_windows, method = "gene",
                                             marker = "haplotype",
                                             interval = 500000,
                                             nThreads = 1)

out_genes_40<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                             marker_file=top_40_windows, method = "gene",
                                             marker = "haplotype",
                                             interval = 500000,
                                             nThreads = 1)

out_genes_10<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                             marker_file=top_10_windows, method = "gene",
                                             marker = "haplotype",
                                             interval = 500000,
                                             nThreads = 1)

out_genes_50<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                             marker_file=top_50_windows, method = "gene",
                                             marker = "haplotype",
                                             interval = 500000,
                                             nThreads = 1)

#Checking the first rows from the output file
DT::datatable(out_genes_20, rownames = FALSE,
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

DT::datatable(out_genes_30, rownames = FALSE,
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

DT::datatable(out_genes_40, rownames = FALSE,
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

View(out_genes_20)
View(out_genes_30)
View(out_genes_40)
View(out_genes_10)
View(out_genes_50)

# Write results to .csv
write.csv(out_genes_20,
          file = "outputs/output_august_2/out_genes_20.csv",
          row.names = FALSE)
write.csv(out_genes_30,
          file = "outputs/output_august_2/out_genes_30.csv",
          row.names = FALSE)
write.csv(out_genes_40,
          file = "outputs/output_august_2/out_genes_40.csv",
          row.names = FALSE)
write.csv(out_genes_10,
          file = "outputs/output_august_2/out_genes_10.csv",
          row.names = FALSE)
write.csv(out_genes_50,
          file = "outputs/output_august_2/out_genes_50.csv",
          row.names = FALSE)



# #--------------------------------
# library(biomaRt)
# # List available BioMart marts (databases)
# #listMarts()
# # Connect to the Ensembl mart
# ensembl <- useMart("ensembl")
# # List available datasets (species) within the Ensembl mart
# listDatasets(ensembl)
# 
# # chose bos taurus dataset
# ensembl_dataset <- useDataset("btaurus_gene_ensembl", mart = ensembl)
# #-----------------------------------


# 5. GO and KEGG analyses----------
## 5.1 Install and load packages ------
#install.packages("BiocManager")
#BiocManager::install("clusterProfiler")

# Within clusterProfiler, download genome wide annotation database for cattle organism
# source: https://www.bioconductor.org/packages/release/BiocViews.html#___Bos_taurus
# https://bioconductor.org/packages/release/data/annotation/html/org.Bt.eg.db.html
#BiocManager::install("org.Bt.eg.db")

# load packages
library(clusterProfiler)
library(org.Bt.eg.db)

## 5.2 Convert ID -------
# convert ensembl Id (from gallo.R) of all candidate gene
## to Entrez ID (format that is recognized by the clusterprofiler)

# get the candidate gene from  section 4. gene annotation
## extratxt ensembl id store in gene id column
candidate_genes_10 <-unique(out_genes_10$gene_id)
candidate_genes_20 <-unique(out_genes_20$gene_id)
candidate_genes_30 <-unique(out_genes_30$gene_id)
candidate_genes_40 <-unique(out_genes_40$gene_id)
candidate_genes_50 <-unique(out_genes_50$gene_id)

candidate_genes_10
candidate_genes_20
candidate_genes_30
candidate_genes_40
candidate_genes_50


# running bitr function for top 20
bitr_mapping_20 <- bitr(
  geneID = candidate_genes_20,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list_20 <- pull(bitr_mapping_20, ENTREZID)

## results: 
# Warning message:
#   In bitr(geneID = candidate_genes_20, fromType = "ENSEMBL", toType = "ENTREZID",  :
#             39.11% of input gene IDs are fail to map...

summary(entrez_gene_list_20)
class(entrez_gene_list_20)
entrez_gene_list_20


# running bitr function for top 30
bitr_mapping_30 <- bitr(
  geneID = candidate_genes_30,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list_30 <- pull(bitr_mapping_30, ENTREZID)

## results: 
# Warning message:
#   In bitr(geneID = candidate_genes_30, fromType = "ENSEMBL", toType = "ENTREZID",  :
#             41.74% of input gene IDs are fail to map...
summary(entrez_gene_list_30)
class(entrez_gene_list_30)
entrez_gene_list_30


# running bitr function for top 40
bitr_mapping_40 <- bitr(
  geneID = candidate_genes_40,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list_40 <- pull(bitr_mapping_40, ENTREZID)

## results: 
# Warning message:
#   In bitr(geneID = candidate_genes_40, fromType = "ENSEMBL", toType = "ENTREZID",  :
#             44.61% of input gene IDs are fail to map...
summary(entrez_gene_list_40)
class(entrez_gene_list_40)
entrez_gene_list_40

# running bitr function for top 10
bitr_mapping_10 <- bitr(
  geneID = candidate_genes_10,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list_10 <- pull(bitr_mapping_10, ENTREZID)

## results: 
# Warning message:
#   In bitr(geneID = candidate_genes_10, fromType = "ENSEMBL", toType = "ENTREZID",  :
#             34.88% of input gene IDs are fail to map...
summary(entrez_gene_list_10)
class(entrez_gene_list_10)
entrez_gene_list_10

# running bitr function for top 50
bitr_mapping_50 <- bitr(
  geneID = candidate_genes_50,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list_50 <- pull(bitr_mapping_50, ENTREZID)

## results: 
# Warning message:
#   In bitr(geneID = candidate_genes_50, fromType = "ENSEMBL", toType = "ENTREZID",  :
#             45.17% of input gene IDs are fail to map...
summary(entrez_gene_list_50)
class(entrez_gene_list_50)
entrez_gene_list_50

# save as .txt
writeLines(entrez_gene_list_20, con = "outputs/output_august_2/entrez_gene_list_20.txt")
writeLines(entrez_gene_list_30, con = "outputs/output_august_2/entrez_gene_list_30.txt")
writeLines(entrez_gene_list_40, con = "outputs/output_august_2/entrez_gene_list_40.txt")
writeLines(entrez_gene_list_10, con = "outputs/output_august_2/entrez_gene_list_10.txt")
writeLines(entrez_gene_list_50, con = "outputs/output_august_2/entrez_gene_list_50.txt")

## 5.3 Top 20: GO Enrichment -----
### 5.3.1 Biological process-------
enrich_go_bp_20 <- enrichGO(
  gene = entrez_gene_list_20,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp_20

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:306] "613725" "508076" "617307" "511422" "617236" "617245" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


### 5.3.2 Cellular Component-------
enrich_go_cc_20 <- enrichGO(
  gene = entrez_gene_list_20,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc_20
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:306] "613725" "508076" "617307" "511422" "617236" "617245" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722  

### 5.3.3 Molecular Function -------
enrich_go_mf_20 <- enrichGO(
  gene = entrez_gene_list_20,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf_20
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:306] "613725" "508076" "617307" "511422" "617236" "617245" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...7 enriched terms found
# 'data.frame':	7 obs. of  12 variables:
#   $ ID            : chr  "GO:0016705" "GO:0005506" "GO:0019842" "GO:0005245" ...
# $ Description   : chr  "oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen" "iron ion binding" "vitamin binding" "voltage-gated calcium channel activity" ...
# $ GeneRatio     : chr  "10/210" "9/210" "7/210" "4/210" ...
# $ BgRatio       : chr  "172/15924" "146/15924" "88/15924" "29/15924" ...
# $ RichFactor    : num  0.0581 0.0616 0.0795 0.1379 0.2143 ...
# $ FoldEnrichment: num  4.41 4.67 6.03 10.46 16.25 ...
# $ zScore        : num  5.2 5.16 5.47 5.89 6.6 ...
# $ pvalue        : num  9.61e-05 1.38e-04 1.61e-04 5.39e-04 7.39e-04 ...
# $ p.adjust      : num  0.0167 0.0167 0.0167 0.0419 0.046 ...
# $ qvalue        : num  0.0153 0.0153 0.0153 0.0383 0.042 ...
# $ geneID        : chr  "FA2H/FADS6/JMJD6/OGFOD3/LOC507615/CYP4F47/LOC507016/LOC534967/CYP4F22/LOC100295883" "FA2H/CYGB/OGFOD3/LOC507615/CYP4F47/LOC507016/LOC534967/CYP4F22/LOC100295883" "SLC19A1/FTCD/GC/FASN/OGFOD3/LOC529488/ILVBL" "PKD2/CACNG1/CACNG5/CACNG4" ...
# $ Count         : int  10 9 7 4 3 7 6
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_mf_20 <- as.data.frame(enrich_go_mf_20)
df_go_mf_20
View(df_go_mf_20)

# save results
write.csv(df_go_mf_20, "outputs/output_august_2/df_go_mf_20.csv", row.names = FALSE)



## 5.4 Top 30: GO Enrichment -----
### 5.4.1 Biological process-------
enrich_go_bp_30 <- enrichGO(
  gene = entrez_gene_list_30,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp_30

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:378] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...1 enriched terms found
# 'data.frame':	1 obs. of  12 variables:
#   $ ID            : chr "GO:0006835"
# $ Description   : chr "dicarboxylic acid transport"
# $ GeneRatio     : chr "4/235"
# $ BgRatio       : chr "14/15476"
# $ RichFactor    : num 0.286
# $ FoldEnrichment: num 18.8
# $ zScore        : num 8.28
# $ pvalue        : num 4.6e-05
# $ p.adjust      : num 0.0479
# $ qvalue        : num 0.0467
# $ geneID        : chr "SLC19A1/SLC25A32/SLC25A10/SLC1A6"
# $ Count         : int 4
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_bp_30 <- as.data.frame(enrich_go_bp_30)
df_go_bp_30
View(df_go_bp_30)

# save results
write.csv(df_go_bp_30, "outputs/output_august_2/df_go_bp_30.csv", row.names = FALSE)


### 5.4.2 Cellular Component-------
enrich_go_cc_30 <- enrichGO(
  gene = entrez_gene_list_30,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc_30

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:378] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...3 enriched terms found
# 'data.frame':	3 obs. of  12 variables:
#   $ ID            : chr  "GO:0098802" "GO:0008305" "GO:0098636"
# $ Description   : chr  "plasma membrane signaling receptor complex" "integrin complex" "protein complex involved in cell adhesion"
# $ GeneRatio     : chr  "7/217" "4/217" "4/217"
# $ BgRatio       : chr  "86/14711" "27/14711" "28/14711"
# $ RichFactor    : num  0.0814 0.1481 0.1429
# $ FoldEnrichment: num  5.52 10.04 9.68
# $ zScore        : num  5.14 5.75 5.63
# $ pvalue        : num  0.000276 0.000619 0.000714
# $ p.adjust      : num  0.0497 0.0497 0.0497
# $ qvalue        : num  0.0451 0.0451 0.0451
# $ geneID        : chr  "ITGB2/ITGB5/CACNG5/CACNG4/ITGB4/GRIN2C/ITGAV" "ITGB2/ITGB5/ITGB4/ITGAV" "ITGB2/ITGB5/ITGB4/ITGAV"
# $ Count         : int  7 4 4
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_cc_30 <- as.data.frame(enrich_go_cc_30)
df_go_cc_30
View(df_go_cc_30)

# save results
write.csv(df_go_cc_30, "outputs/output_august_2/df_go_cc_30.csv", row.names = FALSE)



### 5.4.3 Molecular Function -------
enrich_go_mf_30 <- enrichGO(
  gene = entrez_gene_list_30,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf_30
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:378] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...10 enriched terms found
# 'data.frame':	10 obs. of  12 variables:
#   $ ID            : chr  "GO:0090482" "GO:0008514" "GO:0016705" "GO:0008528" ...
# $ Description   : chr  "vitamin transmembrane transporter activity" "organic anion transmembrane transporter activity" "oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen" "G protein-coupled peptide receptor activity" ...
# $ GeneRatio     : chr  "4/261" "10/261" "10/261" "7/261" ...
# $ BgRatio       : chr  "14/15924" "170/15924" "172/15924" "88/15924" ...
# $ RichFactor    : num  0.2857 0.0588 0.0581 0.0795 0.0795 ...
# $ FoldEnrichment: num  17.43 3.59 3.55 4.85 4.85 ...
# $ zScore        : num  7.94 4.38 4.34 4.68 4.68 ...
# $ pvalue        : num  0.000062 0.000503 0.000552 0.000601 0.000601 ...
# $ p.adjust      : num  0.0203 0.0372 0.0372 0.0372 0.0372 ...
# $ qvalue        : num  0.0181 0.0332 0.0332 0.0332 0.0332 ...
# $ geneID        : chr  "SLC19A1/SLC25A32/GC/SLC25A19" "SLC19A1/SLC25A32/SLC4A4/SLC16A3/SLC16A5/SLC25A10/GRIN2C/SLC25A31/SLC7A11/SLC1A6" "FA2H/FADS6/JMJD6/OGFOD3/LOC507615/CYP4F47/LOC507016/LOC534967/CYP4F22/LOC100295883" "NPFFR2/GALR2/GCGR/UTS2R/MC4R/CALCRL/CALCR" ...
# $ Count         : int  4 10 10 7 7 9 7 8 4 8
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

# view results
df_go_mf_30 <- as.data.frame(enrich_go_mf_30)
df_go_mf_30
View(df_go_mf_30)

# save results
write.csv(df_go_mf_30, "outputs/output_august_2/df_go_mf_30.csv", row.names = FALSE)

## 5.5 Top 40: GO Enrichment -----
### 5.5.1 Biological process-------
enrich_go_bp_40 <- enrichGO(
  gene = entrez_gene_list_40,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp_40
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:457] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...5 enriched terms found
# 'data.frame':	5 obs. of  12 variables:
#   $ ID            : chr  "GO:0030162" "GO:0006835" "GO:0010466" "GO:0052547" ...
# $ Description   : chr  "regulation of proteolysis" "dicarboxylic acid transport" "negative regulation of peptidase activity" "regulation of peptidase activity" ...
# $ GeneRatio     : chr  "12/295" "4/295" "8/295" "9/295" ...
# $ BgRatio       : chr  "162/15476" "14/15476" "78/15476" "103/15476" ...
# $ RichFactor    : num  0.0741 0.2857 0.1026 0.0874 0.0964
# $ FoldEnrichment: num  3.89 14.99 5.38 4.58 5.06
# $ zScore        : num  5.15 7.3 5.41 5.09 5.17
# $ pvalue        : num  0.000065 0.000111 0.000117 0.000154 0.000181
# $ p.adjust      : num  0.0433 0.0433 0.0433 0.0433 0.0433
# $ qvalue        : num  0.0418 0.0418 0.0418 0.0418 0.0418
# $ geneID        : chr  "RNF19A/CSNK1D/PMAIP1/TFPI/LOC617396/LOC404051/SERPINB9/SERPINB1/LOC617406/LOC132342099/SERPINB6/ANKIB1" "SLC19A1/SLC25A32/SLC25A10/SLC1A6" "TFPI/LOC617396/LOC404051/SERPINB9/SERPINB1/LOC617406/LOC132342099/SERPINB6" "PMAIP1/TFPI/LOC617396/LOC404051/SERPINB9/SERPINB1/LOC617406/LOC132342099/SERPINB6" ...
# $ Count         : int  12 4 8 9 8
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


# view results
df_go_bp_40 <- as.data.frame(enrich_go_bp_40)
df_go_bp_40
View(df_go_bp_40)

# save results
write.csv(df_go_bp_40, "outputs/output_august_2/df_go_bp_40.csv", row.names = FALSE)

### 5.5.2 Cellular Component-------
enrich_go_cc_40 <- enrichGO(
  gene = entrez_gene_list_40,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc_40
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:457] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

### 5.5.3 Molecular Function -------
enrich_go_mf_40 <- enrichGO(
  gene = entrez_gene_list_40,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf_40
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:457] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...9 enriched terms found
# 'data.frame':	9 obs. of  12 variables:
#   $ ID            : chr  "GO:0035091" "GO:0090482" "GO:0019842" "GO:0033218" ...
# $ Description   : chr  "phosphatidylinositol binding" "vitamin transmembrane transporter activity" "vitamin binding" "amide binding" ...
# $ GeneRatio     : chr  "11/322" "4/322" "8/322" "7/322" ...
# $ BgRatio       : chr  "141/15924" "14/15924" "88/15924" "72/15924" ...
# $ RichFactor    : num  0.078 0.2857 0.0909 0.0972 0.0851 ...
# $ FoldEnrichment: num  3.86 14.13 4.5 4.81 4.21 ...
# $ zScore        : num  4.9 7.06 4.72 4.65 4.48 ...
# $ pvalue        : num  0.000139 0.00014 0.000405 0.000619 0.000631 ...
# $ p.adjust      : num  0.0263 0.0263 0.039 0.039 0.039 ...
# $ qvalue        : num  0.024 0.024 0.0356 0.0356 0.0356 ...
# $ geneID        : chr  "SNX4/SNX16/EXOC7/GGA3/HGS/WDR45B/EEA1/PXDC1/SCIN/RPS6KC1/GOLPH3" "SLC19A1/SLC25A32/GC/SLC25A19" "SLC19A1/FTCD/GC/FASN/OGFOD3/LOC529488/SDS/ILVBL" "SLC19A1/FTCD/ITGB2/FASN/GCGR/ECI2/NPR3" ...
# $ Count         : int  11 4 8 7 8 11 8 9 9
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_mf_40 <- as.data.frame(enrich_go_mf_40)
df_go_mf_40
View(df_go_mf_40)

write.csv(df_go_mf_40, "outputs/output_august_2/df_go_mf_40.csv", row.names = FALSE)

## 5.6 Top 10: GO Enrichment -----
### 5.6.1 Biological process-------
enrich_go_bp_10 <- enrichGO(
  gene = entrez_gene_list_10,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp_10

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:197] "613725" "511422" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" "525716" "507839" "540328" "614166" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...1 enriched terms found
# 'data.frame':	1 obs. of  12 variables:
#   $ ID            : chr "GO:0019321"
# $ Description   : chr "pentose metabolic process"
# $ GeneRatio     : chr "3/120"
# $ BgRatio       : chr "11/15476"
# $ RichFactor    : num 0.273
# $ FoldEnrichment: num 35.2
# $ zScore        : num 10
# $ pvalue        : num 7.17e-05
# $ p.adjust      : num 0.0485
# $ qvalue        : num 0.0474
# $ geneID        : chr "LOC782391/DCXR/LOC112441469"
# $ Count         : int 3
# #...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

# view results
df_go_bp_10 <- as.data.frame(enrich_go_bp_10)
df_go_bp_10
View(df_go_bp_10)

# save results
write.csv(df_go_bp_10, "outputs/output_august_2/df_go_bp_10.csv", row.names = FALSE)

### 5.6.2 Cellular Component-------
enrich_go_cc_10 <- enrichGO(
  gene = entrez_gene_list_10,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc_10

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:197] "613725" "511422" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" "525716" "507839" "540328" "614166" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722


### 5.6.3 Molecular Function -------
enrich_go_mf_10 <- enrichGO(
  gene = entrez_gene_list_10,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf_10
> enrich_go_mf_10
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:197] "613725" "511422" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" "525716" "507839" "540328" "614166" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


## 5.7 Top 50: GO Enrichment -----
### 5.7.1 Biological process-------
enrich_go_bp_50 <- enrichGO(
  gene = entrez_gene_list_50,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp_50

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:573] "519014" "516526" "540466" "520166" "100140741" "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722   


### 5.7.2 Cellular Component-------
enrich_go_cc_50 <- enrichGO(
  gene = entrez_gene_list_50,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc_50

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:573] "519014" "516526" "540466" "520166" "100140741" "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 



### 5.7.3 Molecular Function -------
enrich_go_mf_50 <- enrichGO(
  gene = entrez_gene_list_50,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf_50
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:573] "519014" "516526" "540466" "520166" "100140741" "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722



## 5.8 KEGG Enrichment -----
#bonferroni
### 5.8.1 KEGG top 20 -----
kegg_results_20 <- enrichKEGG(
  gene = entrez_gene_list_20,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05)

#check result
kegg_results_20
#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:306] "613725" "508076" "617307" "511422" "617236" "617245" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
# G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


### 5.8.2 KEGG top 30 -----
kegg_results_30 <- enrichKEGG(
  gene = entrez_gene_list_30,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05)

#check result
kegg_results_30
#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:378] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 



### 5.8.3 KEGG top 40 -----
kegg_results_40 <- enrichKEGG(
  gene = entrez_gene_list_40,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05)

#check result
kegg_results_40
#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:457] "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" "613725" "508076" "617307" "511422" "617236" "617245" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722


### 5.8.4 KEGG top 10 -----
kegg_results_10 <- enrichKEGG(
  gene = entrez_gene_list_10,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05)

#check result
kegg_results_10

#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:197] "613725" "511422" "282194" "535816" "522100" "615906" "534293" "101904609" "510855" "518043" "525716" "507839" "540328" "614166" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722  

### 5.8.5 KEGG top 50 -----
kegg_results_50 <- enrichKEGG(
  gene = entrez_gene_list_50,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05)

#check result
kegg_results_50

#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:573] "519014" "516526" "540466" "520166" "100140741" "100125920" "531436" "101908484" "526674" "533187" "282661" "112448326" ...
#...pvalues adjusted by 'fdr' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


# 6. Summary ------
# number of annotated genes (Ensembl_ID)
nrow(out_genes_10)
nrow(out_genes_20)
nrow(out_genes_30)
nrow(out_genes_40)
nrow(out_genes_50)

# number of annotated genes (Entrez_ID)
length(candidate_genes_10)
length(candidate_genes_20)
length(candidate_genes_30)
length(candidate_genes_40)
length(candidate_genes_50)