# This R script is used to transform phenotype and pedigri format data
setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_0610_renum-preGS")
# 1. Import and crosscheck -----------------------------------------------------
## 1a libraries ----
library(tidyverse)
library(dplyr)
library(writexl)
library(ggplot2)

## 1b Input raw data ----
phenotype_ori <- read_csv("raw/phenotype_fin.csv")
pedigree_ori <- read_csv("raw/superPedigree_24102024.csv")
map_ori <- read_csv("raw/80kmap_12022024.csv")

# 2. Transform phenotype -------------------------------------------------------
## 2a view ori ----
print(phenotype_ori,n=5, width = Inf)
pedigree_ori

## 2b transform ----
phenotype_transformed <- phenotype_ori %>%
  filter(hukGP5 != "NA_in_superpedigree") %>%
  mutate(
    ID = hukGP5,
    parity = case_when(
      Lact_group == "lactation 1" ~ 1,
      Lact_group == "lactation 2" ~ 2,
      Lact_group == "lactation 3" ~ 3,
      Lact_group == "lactation 4+" ~ 4
      ),
    lact_week = DIM_WEEKS_CYCLE,
    parity_week = as.numeric(paste0(parity, lact_week)),
    year_month_record = as.numeric(format(RECORD_DATE, "%Y%m")),
    age = as.numeric(AGE),
    feed_group = as.numeric(FEED_GROUP),
    MILKED_DATE = dmy(sub(" .*", "", MILKED_DATE)),
    feed_group_new = as.numeric(case_when(
      
      MILKED_DATE < as.Date("2011-09-22") & FEED_GROUP == 1 ~  "11",
      MILKED_DATE >= as.Date("2016-11-27") & FEED_GROUP == 1 ~ "13",
      MILKED_DATE >= as.Date("2011-09-22") & MILKED_DATE < as.Date("2016-11-27") & FEED_GROUP == 1 ~ "12",
      
      MILKED_DATE < as.Date("2011-09-22") & FEED_GROUP == 2 ~ "21",
      MILKED_DATE >= as.Date("2016-11-27") & FEED_GROUP == 2 ~ "23",
      MILKED_DATE >= as.Date("2011-09-22") & MILKED_DATE < as.Date("2016-11-27") & FEED_GROUP == 2 ~ "22",
      
      FEED_GROUP == 3 ~  "3"
    )),
    NUE = NUE
  ) %>%
  select(ID, parity, lact_week, parity_week, year_month_record, age, feed_group, feed_group_new, NUE)  

## 2c preview ----
print(phenotype_transformed,n=5,width = Inf)

# ## 2d edit ID (remove F) -----
# phenotype_transformed <- phenotype_transformed %>%
#   mutate(ID = str_sub(ID, 1, -2))

print(phenotype_transformed,n=5,width = Inf)

## 2e export ----
### export as .csv for preview
write.csv(phenotype_transformed, "outputs/data_NUE.csv", 
          row.names = FALSE)
### export as .txt without header
write.table(phenotype_transformed, "outputs/data_NUE.txt", 
            sep = " ", 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

# 3. Transform pedigree --------------------------------------------------------
## 3a view ori ----
print(pedigree_ori,n=5, width = Inf)

## 3b transform ----
pedigree_transformed <- pedigree_ori %>%
  mutate(
    across(everything(), ~ifelse(. == "NULL", 0, .)),
    ID = localAnimalId,
    ID_Sire = localSireId,
    ID_Dam = localDamId
  ) %>%
  select(ID, ID_Sire, ID_Dam)

## 3c preview ----
print(pedigree_transformed,n=5,width = Inf)

# ## 3d transform id (remove the last digit) ------
# pedigree_transformed <- pedigree_transformed %>%
#   mutate(ID = str_sub(ID, 1, -2),
#          ID_Sire = str_sub(ID_Sire, 1, -2),
#          ID_Dam = str_sub(ID_Dam, 1, -2)
#          )
# print(pedigree_transformed,n=5,width = Inf)

## 3e export ----
### export as .csv for preview
write.csv(pedigree_transformed, "outputs/data_pedigree.csv", 
          row.names = FALSE)
### export as .txt without header
write.table(pedigree_transformed, "outputs/data_pedigree.txt", 
            sep = " ", 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

# 4. Transform map genotype ----------------------------------------------------
## 4a view ori ----
print(map_ori,n=5, width = Inf)

## 4b transform the map file ----
map_transformed <- map_ori[, c("SNPname", "Chromosome", "position","order")]
colnames(map_transformed) <- c("SNP_ID", "CHR", "POS","order") 

## 4c view transformed ----
print(map_transformed,n=5, width = Inf)

## 4d re order map
map_transformed <- map_transformed %>%
  select("order", "CHR", "POS")

print(map_transformed,n=5, width = Inf)

## 4d export as .txt without header ----
write.table(map_transformed, "outputs/map_transform.txt", 
            sep = " ", 
            row.names = FALSE, 
            col.names = TRUE, 
            quote = FALSE)
