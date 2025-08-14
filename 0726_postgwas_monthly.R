# This script is for Functional Annotation Analyses post ssGWAS. 
# This script is modified based on manual of Gallo.R:
# https://cran.r-project.org/web/packages/GALLO/vignettes/GALLO.html
# version 4, 31 July 2025
# Reference methods: Genome-wide association study and functional annotation 
# analyses for nitrogen efficiency index and its composition traits in dairy cattle, 2023

# this analyses use “chrsnp_pval” from monthly data NUE

setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_2107_results")

# 1. Install and load package -----
#install.packages("GALLO")
library(GALLO)
library(dplyr)
library(tidyr)

# # 2. Load example data sets ----
# #Importing QTL markers from example dataset
# data("QTLmarkers")
# DT::datatable(QTLmarkers, rownames = FALSE, extensions = 'FixedColumns',
#               options = list(scrollX = TRUE))
# dim(QTLmarkers)
# class(QTLmarkers)
# head(QTLmarkers)
# class(QTLmarkers$CHR)
# class(QTLmarkers$BP)
# 
# #Importing QTL windows from example dataset
# data("QTLwindows")
# DT::datatable(QTLwindows, rownames = FALSE, extensions = 'FixedColumns',
#               options = list(scrollX = TRUE))
# dim(QTLwindows)
# head(QTLwindows)
# 
# #Importing QTL annotation database
# data("gffQTLs")
# 
# #Printing the first 100 rows
# DT::datatable(gffQTLs[1:100,], rownames = FALSE, extensions = 'FixedColumns',
#               options = list(scrollX = TRUE))
# 
# dim(gffQTLs)
# #Importing gene annotation database
# data("gtfGenes")
# 
# #Printing the first 100 rows
# DT::datatable(gtfGenes[1:100,], rownames = FALSE, extensions = 'FixedColumns',
#               options = list(scrollX = TRUE))
# dim(gtfGenes)
# class(gtfGenes)
# head(gtfGenes)
# class(gtfGenes$start_pos)
# class(gtfGenes$end_pos)
# class(gtfGenes$chr)


# 3. Download References: Gene and QTL Annotation ----------
# #Import a QTL annotation file
# qtl.inp_1 <- import_gff_gtf(db_file="raw/Bos_taurus.gff",file_type="gff")
# head(qtl.inp_1)
# class(qtl.inp_1)
# str(qtl.inp_1)

#Import a QTL annotation file
qtl.inp_2 <- import_gff_gtf(db_file="raw/Bos_taurus_regulatory_features.gff3",file_type="gff")
head(qtl.inp_2)
class(qtl.inp_2)
str(qtl.inp_2)

#Import a gene annotation file
qtf.inp <- import_gff_gtf(db_file="raw/Bos_taurus.gtf",file_type="gtf")
head(qtf.inp)
str(qtf.inp)
head(qtf.inp)


# 4. Gene Annotation ---------------
# Build marker file from output of postGS --> windows variance
# convert windows variant information to csv
## 4.1 Load windows_variance file ----
chrsnp_pval_file <- read.table("raw/chrsnp_pval", 
                                   header = FALSE, 
                                   fill = TRUE, 
                                   strip.white = TRUE)
head(chrsnp_pval_file)

## 4.2 Transform windows variance files -------
chrsnp_pval_file <- chrsnp_pval_file %>%
  rename(
    Trait = V1,
    Effect = V2,
    pvalue_min_log = V3,
    SNP = V4,
    CHR = V5,
    BP = V6,
  ) %>%
  mutate(CHR = as.numeric(CHR),
         BP = as.numeric(BP))

### view transformed file
head(chrsnp_pval_file)
class(chrsnp_pval_file$CHR)
class(chrsnp_pval_file$BP)

## 4.3 Filter into top 20 (Variance_Explained) ------
top_20_chrsnp_pval <- chrsnp_pval_file %>%
  arrange(desc(chrsnp_pval_file)) %>%
  head(20)

### view top 20
head(top_20_chrsnp_pval)
class(top_20_chrsnp_pval$CHR)
class(top_20_chrsnp_pval$BP)

## 4.4 Write top 20 as marker file (csv) ---------
write.csv(top_20_chrsnp_pval, "outputs/top_20_chrsnp_pval.csv", row.names = FALSE)

## 4.5 Running Gene Annotation --------
# marker = snp because columns CHR and BP
out.genes_snp<-find_genes_qtls_around_markers(db_file=qtf.inp,
                                          marker_file=top_20_chrsnp_pval, method = "gene",
                                          marker = "snp",
                                          interval = 500000,
                                          nThreads = 1)

#Checking the first rows from the output file
DT::datatable(out.genes_snp, rownames = FALSE,
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

# change column trait value in out.genes from 1 to NUE
out.genes$Trait[out.genes_snp$Trait == 1] <- "NUE"
# out.genes <- out.genes %>%
#   mutate(Reference = "Current Study",
#          chr = as.numeric(chr))
  

#Checking the first rows from the output file (again)
DT::datatable(out.genes_snp, rownames = FALSE,
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

# Write results to .csv
View(out.genes_snp)
write.csv(out.genes_snp,
          file = "outputs/out.genes_snp.csv",
          row.names = FALSE)


# 5. QTL Annotation -------
##X5.1 Running QTL with reference qtl.inp_1 ------------
# out.qtls_1<-find_genes_qtls_around_markers(db_file=qtl.inp_1,
#                                          marker_file=top_20_windows, method = "qtl",
#                                          marker = "haplotype", 
#                                          interval = 500000, 
#                                          nThreads = 1)
# 
# #Checking the first rows from the output file
# DT::datatable(out.qtls_1, rownames = FALSE, 
#               extensions = 'FixedColumns',
#               options = list(scrollX = TRUE))

## 5.2 Running QTL with reference qtl.inp_2 ------------
out.qtls_2_snp<-find_genes_qtls_around_markers(db_file=qtl.inp_2,
                                           marker_file=top_20_chrsnp_pval, method = "qtl",
                                           marker = "snp", 
                                           interval = 500000, 
                                           nThreads = 1)

#Checking the first rows from the output file
DT::datatable(out.qtls_2_snp, rownames = FALSE, 
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

# change colum trait value in out.qtls_1 from 1 to NUE
out.qtls_2_snp$Trait[out.qtls_2_snp$Trait == 1] <- "NUE"
# out.qtls_2 <- out.qtls_2 %>%
#   mutate(Reference = "Current Study")


#Checking the first rows from the output file (again)
DT::datatable(out.qtls_2_snp, rownames = FALSE, 
              extensions = 'FixedColumns',
              options = list(scrollX = TRUE))

# Write results to .csv
View(out.qtls_2_snp)
write.csv(out.qtls_2_snp,
          file = "outputs/out.qtls_2_snp.csv",
          row.names = FALSE)

## we will use 5.2 results

# X6. Checking and plotting overlap gene among groups -------
## 6.1 collect other studies about NUE or related to NUE -----
previous_study_genes_df <- read.csv("raw/previous_study_gene.csv", header = TRUE)
head(previous_study_genes_df)
class(previous_study_genes_df)

## 6.2 using esembl find the gene id in previous study genes----
library(biomaRt)
# List available BioMart marts (databases)
#listMarts()
# Connect to the Ensembl mart
ensembl <- useMart("ensembl")
# List available datasets (species) within the Ensembl mart
listDatasets(ensembl)

# chose bos taurus dataset
ensembl_dataset <- useDataset("btaurus_gene_ensembl", mart = ensembl)

# Extract all gene_names from previous_study_genes_df to search in esembl
colnames(previous_study_genes_df)
gene_names_from_previous_study <- unique(previous_study_genes_df$gene_name)

# Define the attributes you want to retrieve
desired_attributes <- c(
  "ensembl_gene_id",     # The Ensembl Gene ID
  "external_gene_name",  # The gene symbol/name (useful for mapping back)
  "description"         # Gene description
)

# "chromosome_name",     # Chromosome
#"start_position",      # Start coordinate
#"end_position"         # End coordinate

# add input for mapping back to previous table
input_filter_type <- "external_gene_name"

# Run the query with filters ---
gene_annotations_from_biomart <- getBM(
  attributes = desired_attributes,
  filters = input_filter_type, # <-- INI TAMBAHAN PENTING!
  values = gene_names_from_previous_study,
  mart = ensembl_dataset
)
colnames(gene_annotations_from_biomart)
head(gene_annotations_from_biomart)

# # rename coloumn in gene_annotations_from_biomart before merge
# gene_annotations_from_biomart <- gene_annotations_from_biomart %>%
#   mutate(gene_name = external_gene_name)

colnames(gene_annotations_from_biomart)
head(gene_annotations_from_biomart)

# Merge the new Ensembl IDs and other info into previous_study_genes_df
final_previous_study_genes <- previous_study_genes_df %>%
  left_join(gene_annotations_from_biomart, by = "gene_name", relationship = "many-to-many") %>%
  select("Reference","Trait","Chr", "start_pos", 
         "end_pos","gene_name", "Additional.Notes", 
         "ensembl_gene_id.x", "external_gene_name.x",
         "description.x") %>%
  rename(chr = Chr,
         gene_id = ensembl_gene_id.x,
         description = description.x)

# preview results again
View(final_previous_study_genes)

# Write to csv
write.csv(final_previous_study_genes,
          file = "outputs/final_previous_study_genes.csv",
          row.names = FALSE)


## 6.3 overlapping gene current and previous study ----
colnames(out.genes)
head(out.genes)
class(out.genes$chr)
colnames(final_previous_study_genes)
head(final_previous_study_genes)

#combine gene annotation from current and previous
combined_gene_annotation <- bind_rows(
  out.genes,
  final_previous_study_genes
)

colnames(combined_gene_annotation)
head(combined_gene_annotation)
View(combined_gene_annotation)

# write combine gene annotations
write.csv(combined_gene_annotation, "outputs/combined_gene_annotation.csv", row.names = FALSE)


#Calculating the number of shared genes between different studies
overlap.genes<-overlapping_among_groups(file=combined_gene_annotation, x="Trait", y="gene_name")
View(overlap.genes)
str(overlap.genes)

## 6.4 plot overlapping gene current and previous study ----
#Creating grouping labels (names of the references)
group.labels<-unique(combined_gene_annotation$Trait)
#plotting the overlapping information
plot_overlapping(overlap.genes, nmatrix=2, ntext=2, group=group.labels, labelcex = 1)

# there is no overlapping between NUE and NEI (previous study), 
# there is small overlapping NUE and MTPN1
# i think this is because previous study only pick top 3 snp with high effect, 
# instead of 20 top snp like current study
# oke moving on

# # X7. Plot QTL annotations -------
# #plotting the percentage of each QTL class annoatted
# oldpar <- par(mar=c(1.5,15,1,1))
# plot_qtl_info(out.qtls_2, qtl_plot = "qtl_type", cex=1.5)
# par(oldpar)
# 
# #Setting margin parameter to better fit the axis labels
# QTL_classes<-unique(out.qtls_2$QTL_type)
# 
# for(c in QTL_classes){
#   tmp.file.name<-paste(c,".png",sep="")
#   png(tmp.file.name,w=1500,h=900)
#   plot_qtl_info(out.qtls_2, qtl_plot = "qtl_name", qtl_class=c, n=10)
#   dev.off()
# }
# #this section is not working

# X8. QTL enrichment analysis ------
# change format of qtl_db (input reference qtl)
colnames(qtl.inp_2)
colnames(qtl.inp_2)[colnames(qtl.inp_2) == "chr"] <- "CHR"
colnames(qtl.inp_2)[colnames(qtl.inp_2) == "start_pos"] <- "BP1"
colnames(qtl.inp_2)[colnames(qtl.inp_2) == "end_pos"] <- "BP2"
colnames(qtl.inp_2)
class(qtl.inp_2$CHR)
class(qtl.inp_2$BP1)
class(qtl.inp_2$BP2)

# change format of out qtl, so it can detect same coloumn in qtl
colnames(out.qtls_2)
class(out.qtls_2$CHR)
class(out.qtls_2$BP1)
class(out.qtls_2$BP2)
View(out.qtls_2)

out.qtls_2_cleaned <- out.qtls_2 %>%
  select("Trait", "Effect", "Window_Size","CHR",
         "BP1", "BP2", "Window_ID", "Variance_Explained", "QTL_type")

# out.qtls_2_cleaned <- out.qtls_2 %>%
#   select("Trait", "Effect", "Start_SNP_Number" ,
#          "End_SNP_Number","Window_Size","CHR",
#          "BP1", "BP2", "Window_ID", "Variance_Explained",  
#          "database", "ID", "QTL_type", 
#          "color","extended_start", "extended_end", 
#          "gene_id", "gene_biotype", "Reference")

# colnames(out.qtls_2_cleaned)
# 
# #QTL enrichment analysis 
# QTL_classes<-unique(out.qtls_2_cleaned$QTL_type)
# out.enrich<-qtl_enrich(qtl_db=qtl.inp_2,
#                        qtl_file=out.qtls_2_cleaned, 
#                        qtl_type = "QTL_type",
#                        enrich_type = "chromosome",
#                        chr.subset = NULL, 
#                        padj ="fdr")
# this isnt working

# 9. GO and KEGG analyses using clusterporfiler----------
## 9.1 Install and load packages ------
#install.packages("BiocManager")
#BiocManager::install("clusterProfiler")

# Within clusterProfiler, download genome wide annotation database for cattle organism
# source: https://www.bioconductor.org/packages/release/BiocViews.html#___Bos_taurus
# https://bioconductor.org/packages/release/data/annotation/html/org.Bt.eg.db.html
#BiocManager::install("org.Bt.eg.db")

# load packages
library(clusterProfiler)
library(org.Bt.eg.db)

## 9.2 Convert ID -------
# convert ensembl Id (from gallo.R) of all candidate gene
## to Entrez ID (format that is recognized by the clusterprofiler)

# get the candidate gene from  section 4. gene annotation
head(out.genes_snp)
candidate_genes_snp <- out.genes_snp$gene_id

# running bitr function
bitr_mapping <- bitr(
  geneID = candidate_genes_snp,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Bt.eg.db
)

entrez_gene_list <- pull(bitr_mapping, ENTREZID)

## results: 
#Warning message:
#  In bitr(geneID = candidate_genes_snp, fromType = "ENSEMBL", toType = "ENTREZID",  :
#            42.34% of input gene IDs are fail to map...

summary(entrez_gene_list)
class(entrez_gene_list)
entrez_gene_list

# save as .txt
writeLines(entrez_gene_list, con = "outputs/entrez_gene_list_snp.txt")

## 9.3 GO Enrichment -----
### 9.3.1 Biological process-------
enrich_go_bp <- enrichGO(
  gene = entrez_gene_list,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_bp

#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 BP 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:158] "539606" "515219" "505662" "510274" "280880" "510073" "523542" "510085" "616275" "537706" ...
#...pvalues adjusted by 'BH' with cutoff <0.05 
#...1 enriched terms found
# 'data.frame':	1 obs. of  12 variables:
#   $ ID            : chr "GO:0019321"
# $ Description   : chr "pentose metabolic process"
# $ GeneRatio     : chr "3/101"
# $ BgRatio       : chr "11/15476"
# $ RichFactor    : num 0.273
# $ FoldEnrichment: num 41.8
# $ zScore        : num 11
# $ pvalue        : num 4.29e-05
# $ p.adjust      : num 0.0297
# $ qvalue        : num 0.0294
# $ geneID        : chr "LOC782391/DCXR/LOC112441469"
# $ Count         : int 3
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_bp <- as.data.frame(enrich_go_bp)
df_go_bp
View(df_go_bp)

### 9.3.2 Cellular Component-------
enrich_go_cc <- enrichGO(
  gene = entrez_gene_list,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "CC",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_cc
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 CC 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:158] "539606" "515219" "505662" "510274" "280880" "510073" "523542" "510085" "616275" "537706" ...
#...pvalues adjusted by 'BH' with cutoff <0.05 
#...0 enriched terms found
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

### 9.3.3 Molecular Function -------
enrich_go_mf <- enrichGO(
  gene = entrez_gene_list,
  OrgDb = org.Bt.eg.db, 
  keyType = "ENTREZID",
  ont = "MF",           
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,    
  readable = TRUE)

# check results
enrich_go_mf
#
# over-representation test
#
#...@organism 	 Bos taurus 
#...@ontology 	 MF 
#...@keytype 	 ENTREZID 
#...@gene 	 chr [1:158] "539606" "515219" "505662" "510274" "280880" "510073" "523542" "510085" "616275" "537706" ...
#...pvalues adjusted by 'BH' with cutoff <0.05 
#...16 enriched terms found
# 'data.frame':	16 obs. of  12 variables:
#   $ ID            : chr  "GO:0008146" "GO:0016782" "GO:0048018" "GO:0030546" ...
# $ Description   : chr  "sulfotransferase activity" "transferase activity, transferring sulphur-containing groups" "receptor ligand activity" "signaling receptor activator activity" ...
# $ GeneRatio     : chr  "5/107" "5/107" "10/107" "10/107" ...
# $ BgRatio       : chr  "53/15924" "69/15924" "396/15924" "398/15924" ...
# $ RichFactor    : num  0.0943 0.0725 0.0253 0.0251 0.0355 ...
# $ FoldEnrichment: num  14.04 10.78 3.76 3.74 5.29 ...
# $ zScore        : num  7.82 6.7 4.57 4.55 4.98 ...
# $ pvalue        : num  2.77e-05 9.96e-05 3.32e-04 3.46e-04 3.66e-04 ...
# $ p.adjust      : num  0.00576 0.01036 0.01523 0.01523 0.01523 ...
# $ qvalue        : num  0.00527 0.00949 0.01395 0.01395 0.01395 ...
# $ geneID        : chr  "GAL3ST1/LOC101906447/SULT1B1/SULT1D1/SULT1E1" "GAL3ST1/LOC101906447/SULT1B1/SULT1D1/SULT1E1" "SECTM1/LOC781977/METRNL/SECTM1A/WNT3A/WNT9A/LIF/OSM/FGF6/FGF23" "SECTM1/LOC781977/METRNL/SECTM1A/WNT3A/WNT9A/LIF/OSM/FGF6/FGF23" ...
# $ Count         : int  5 5 10 10 7 10 3 3 3 3 ...
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 

df_go_mf <- as.data.frame(enrich_go_mf)
df_go_mf
View(df_go_mf)

# save
write.csv(df_go_mf, file = "outputs/df_go_mf_snp.csv", row.names = FALSE)


###X9.3.4 Enrich David -------
# # Install packages
# BiocManager::install("RDAVIDWebService")
#  
# # Load packages
# library(RDAVIDWebService)
# 
# # run annotation by david
# enrichDAVID(
#   entrez_gene_list,
#   idType = "ENTREZ_GENE_ID",
#   universe,
#   minGSSize = 10,
#   maxGSSize = 500,
#   annotation = "GOTERM_BP_FAT",
#   pvalueCutoff = 0.05,
#   pAdjustMethod = "BH",
#   qvalueCutoff = 0.2,
#   species = NA,
#   david.user
# )

## this isnt working (there is no RDAVIDWebService package 
## for current Bioconductor (the latest here is version '3.20 ),
## go manually using website david. 

## 9.4 KEGG Enrichment -----
#bonferroni
kegg_results <- enrichKEGG(
  gene = entrez_gene_list,
  organism = "bta", 
  pvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  pAdjustMethod = "bonferroni",
  qvalueCutoff = 0.05)

#check result
kegg_results
#
# over-representation test
#
#...@organism 	 bta 
#...@ontology 	 KEGG 
#...@keytype 	 kegg 
#...@gene 	 chr [1:158] "539606" "515219" "505662" "510274" "280880" "510073" "523542" "510085" "616275" "537706" ...
#...pvalues adjusted by 'bonferroni' with cutoff <0.05 
#...1 enriched terms found
# 'data.frame':	1 obs. of  14 variables:
#   $ category      : chr "Environmental Information Processing"
# $ subcategory   : chr "Signal transduction"
# $ ID            : chr "bta04390"
# $ Description   : chr "Hippo signaling pathway"
# $ GeneRatio     : chr "7/70"
# $ BgRatio       : chr "158/10540"
# $ RichFactor    : num 0.0443
# $ FoldEnrichment: num 6.67
# $ zScore        : num 5.87
# $ pvalue        : num 8.09e-05
# $ p.adjust      : num 0.0116
# $ qvalue        : num 0.0107
# $ geneID        : chr "523542/522467/511308/615414/526771/407128/445417"
# $ Count         : int 7
#...Citation
#G Yu. Thirteen years of clusterProfiler. The Innovation. 2024, 5(6):100722 


df_kegg <- as.data.frame(kegg_results)
View(df_kegg)

# save
write.csv(df_kegg, file = "outputs/df_kegg_snp.csv", row.names = FALSE)

# Barplot
barplot(kegg_results, showCategory = 1, title = "KEGG Pathway Enrichment")
# Dotplot
dotplot(kegg_results, showCategory = 1, title = "KEGG Pathway Enrichment")

## only Hippo signaling pathway

