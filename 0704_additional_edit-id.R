# This R script is used to transform phenotype and pedigri format data
# 1. Import and crosscheck -----------------------------------------------------
## 1a libraries ----
library(tidyverse)
library(dplyr)
library(writexl)
library(ggplot2)

# 2. input file --------------
data <- readLines("raw/ids.txt")
data

# 3. transform
df <- data.frame(A = data)

print(df)


# 3. export -------------
library(writexl)
write_xlsx(df, "outputs/ids_snp.xlsx")

# 4. transform ID pedigree and phenotype ----------
phenotype <- read_csv("outputs/data_NUE.csv")
pedigree <- read_csv("outputs/data_pedigree.csv")

head(phenotype)

# 5. ubah id mapping di genotype ------------

# baca file tab-delimited
data <- read.table("outputs/id_mapping.txt", header=TRUE, sep="\t")

# tulis lagi pakai space separator
write.table(data, file="outputs/id_mapping_space.txt", sep=" ", quote=FALSE, row.names=FALSE)
data



# 6 alright ---------------------------
# baca file mapping
map <- read.table("outputs/id_mapping_space.txt", header=TRUE)

# baca genotype file sebagai text
geno_lines <- readLines("outputs/genotype.txt")

# split tiap baris ke dalam ID + SNP string
geno_split <- strsplit(geno_lines, " ")

# bikin list baru dengan ID diganti
geno_new <- lapply(geno_split, function(x) {
  old_id <- x[[1]]
  snp <- x[[2]]
  
  # cari new_id di mapping
  new_id <- map$New_id[match(old_id, map$Old_id)]
  
  # kalau nggak ketemu, biarkan id aslinya
  if (is.na(new_id)) new_id <- old_id
  
  paste(new_id, snp)
})

# tulis ulang
writeLines(unlist(geno_new), "outputs/genotype_renamed.txt")


geno_lines <- readLines("outputs/genotype_renamed.txt")

geno_fixed <- sapply(geno_lines, function(x) {
  parts <- strsplit(x, "\\s+")[[1]]
  id <- sprintf("%-20s", parts[1])   # fixed-width 20 char
  paste0(id, parts[2])
})

writeLines(geno_fixed, "genotype_fixed.txt")

head(genotype)