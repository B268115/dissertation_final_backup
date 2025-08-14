# This R script is used to transform phenotype and pedigri format data
# 1. Import and crosscheck -----------------------------------------------------
## 1a libraries ----
library(tidyverse)
library(dplyr)
library(writexl)
library(ggplot2)
library(readxl)

setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_0707_runall")
# # 2. input file --------------
# data <- readLines("inputs/IDs_genotype.txt")
# data
# 
# # 3. transform
# df <- data.frame(A = data)
# 
# print(df)


# # 3. export -------------
# library(writexl)
# write_xlsx(df, "outputs/ids_snp_new.xlsx")

# # 4. transform ID pedigree and phenotype ----------
# phenotype <- read_csv("outputs/data_NUE.csv")
# pedigree <- read_csv("outputs/data_pedigree.csv")
# 
# head(phenotype)
# 
# # 5. ubah id mapping di genotype ------------
# 
# # baca file tab-delimited
# data <- read.table("outputs/id_mapping.txt", header=TRUE, sep="\t")
# 
# # tulis lagi pakai space separator
# write.table(data, file="outputs/id_mapping_space.txt", sep=" ", quote=FALSE, row.names=FALSE)
# data
# 


# 6 Rename ID in genotype.txt  ---------------------------
# read file mapping
map <- read_excel("inputs/Genotype_final_id_references.xlsx")
head(map)
colnames(map)

# read as text
geno_lines <- readLines("inputs/genotype.txt")
head(geno_lines)

# split  ID + SNP string
geno_split <- strsplit(geno_lines, " ")

# create new list
geno_new <- lapply(geno_split, function(x) {
  old_id <- x[[1]]
  snp <- x[[2]]
  
  # fine in new mapping
  new_id <- map$New_IDs[match(old_id, map$Old_IDs)]
  
  # else
  if (is.na(new_id)) new_id <- old_id
  
  paste(new_id, snp)
})

#extract
writeLines(unlist(geno_new), "outputs/genotype_renamed.txt")


geno_lines <- readLines("outputs/genotype_renamed.txt")

geno_fixed <- sapply(geno_lines, function(x) {
  parts <- strsplit(x, "\\s+")[[1]]
  id <- sprintf("%-20s", parts[1])   # fixed-width 20 char
  paste0(id, parts[2])
})

writeLines(geno_fixed, "outputs/genotype_fixed.txt")

head(geno_fixed)


# 7 map.txt file back rename SNP_ID ------------------
map_ori <- read_csv("inputs/80kmap_12022024.csv")
## 7a view ori ----
print(map_ori,n=5, width = Inf)

## 7b transform the map file ----
map_transformed <- map_ori[, c("SNPname", "Chromosome", "position","order")]
colnames(map_transformed) <- c("SNP_ID", "CHR", "POS","order") 

## 4c view transformed ----
print(map_transformed,n=5, width = Inf)

## 4d re order map
map_transformed <- map_transformed %>%
  select("SNP_ID", "CHR", "POS")

print(map_transformed,n=5, width = Inf)

## 4d export as .txt without header ----
write.table(map_transformed, "outputs/map_fixed.txt", 
            sep = " ", 
            row.names = FALSE, 
            col.names = TRUE, 
            quote = FALSE)
