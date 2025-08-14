# This R script is used to add recreate Long id to already merge phenotype data
# Crosscheck recreate long-ID with the Superpedigree
# created by: B268115 version 6, 14 june 2025
################################################################################
# START PHASE 1: import and crosscheck ----------------------------------------#
################################################################################
# 1. Input library
library(tidyverse)
library(dplyr)
library(writexl)

# 2. Input raw data and flag the NA
id_NUE_file <- read_csv("outputs/id_NUE_file_final_2.csv", 
                       na = c("", "NA", "N/A", "null","NULL", " "))
support_file <- read_csv("outputs/CreateLongId.csv", 
                         na = c("", "NA", "N/A", "null","NULL", " "))
colnames(id_NUE_file)
colnames(support_file)


################################################################################
# START PHASE 2: Merge long id by EAR TAG -------------------------------------#
################################################################################
id_NUE_file <- id_NUE_file %>%
  left_join(
    support_file %>% select(EAR_TAG, hukGP5_fin, interbul_id_fin),
    by = "EAR_TAG"
  ) %>%
  mutate(hukGP5 = if_else(is.na(hukGP5_fin.x), hukGP5_fin.y, hukGP5_fin.x)
         ) %>%
  mutate(interbul_id = if_else(is.na(interbul_id_fin.x), interbul_id_fin.y, interbul_id_fin.x)
         ) %>%
  select(-hukGP5_fin.x, -hukGP5_fin.y, -interbul_id_fin.x, -interbul_id_fin.y
         ) %>%
  select(EAR_TAG,FREEZE_BRAND,orderId,BOOK_NO,hukGP5,interbul_id,
         MILKED_DATE,INTAKE_DATE,RECORD_DATE,date_diff,BIRTH_DATE,record_year,birth_year,AGE,
         geneticLine,GENETIC_GROUP,FEED_GROUP,LACT_NO,DIM,NUE
         )

colnames(id_NUE_file)

## this section is comment out, move into phase 5. 
# ################################################################################
# # START PHASE 3: Add summary and write in xlx  --------------------------------#
# ################################################################################
# 
# 
# # 1. Check missing value
# missing_id <- id_NUE_file %>%
#   filter(is.na(hukGP5)) %>%
#   select(EAR_TAG) %>%
#   distinct()
# 
# print(missing_id)
# 
# 
# # 4. Add summary sheet (total of miising id)
# count_unique_ear_tag <- id_NUE_file %>%
#   distinct(EAR_TAG) %>%
#   nrow()
# 
# print(count_unique_ear_tag)
# 
# count_missing_long_id <- id_NUE_file %>%
#   filter(is.na(hukGP5)) %>%
#   select(EAR_TAG) %>%
#   distinct() %>%
#   nrow()
# 
# print(count_missing_long_id)
# 
# summary_table <- tibble(
#   Description = c("Total Unique EAR_TAG", "Missing Long Id"),
#   Count = c(count_unique_ear_tag, count_missing_long_id)
# )
# 
# 
# # Extract merge from 2 file
# 
# write_xlsx(
#   list(
#     "Updated_NUE_lact_bin" = id_NUE_file,
#     "missing_id" = missing_id,
#     "summary" = summary_table
#   ),
#   path = "outputs/phenotype.xlsx"
# )
# 
# ## Extract dataset into csv
# write.csv(id_NUE_file,"outputs/phenotype.csv", row.names = T)

################################################################################
# START PHASE 4: Crosscheck with Superpedigree.xlx-----------------------------#
################################################################################
# Crosscheck is done using manual approach (since only 13 EARTAG is unmacth)
# Below is revision of those 13 EAR TAG --> some of them is wrong 
# 4.1 Change the hukgp5 and recreate the interbul id

id_NUE_file <- id_NUE_file %>%
  mutate(
    hukGP5_fin = case_when(
      EAR_TAG == "403936" ~ "NA_in_superpedigree",
      EAR_TAG == "600418" ~ "NA_in_superpedigree",
      EAR_TAG == "720"    ~ "NA_in_superpedigree",
      EAR_TAG == "825" ~ "NA_in_superpedigree",
      EAR_TAG == "D93" ~ "200000000533773411F",
      EAR_TAG == "E155" ~ "200000000565826611F",
      EAR_TAG == "E158" ~ "150000000001972411F",
      EAR_TAG == "E35" ~ "01000000006999091BF",
      EAR_TAG == "F4" ~ "200000000573196811F",
      EAR_TAG == "H101" ~ "01000000009322891CF",
      EAR_TAG == "H146" ~ "NA_in_superpedigree",
      EAR_TAG == "T101" ~ "01000000013084601CF",
      EAR_TAG == "V214" ~ "NA_in_superpedigree",
      TRUE ~ hukGP5
    ),
    interbul_id_fin = case_when(
      EAR_TAG == "403936" ~ "NA_in_superpedigree",
      EAR_TAG == "600418" ~ "NA_in_superpedigree",
      EAR_TAG == "720"    ~ "NA_in_superpedigree",
      EAR_TAG == "825" ~ "NA_in_superpedigree",
      EAR_TAG == "D93" ~ "HOLGBRF000005337734",
      EAR_TAG == "E155" ~ "HOLGBRF000005658266",
      EAR_TAG == "E158" ~ "HOLGBRF000000019724",
      EAR_TAG == "E35" ~ "HOLGBRF000000699909",
      EAR_TAG == "F4" ~ "HOLGBRF000005731968",
      EAR_TAG == "H101" ~ "HOLGBRF000000932289",
      EAR_TAG == "H146" ~ "NA_in_superpedigree",
      EAR_TAG == "T101" ~ "HOLGBRF000001308460",
      EAR_TAG == "V214" ~ "NA_in_superpedigree",
      TRUE ~ interbul_id
    )
  ) %>%
  select(-hukGP5,-interbul_id
         ) %>%
  mutate(
    hukGP5 = hukGP5_fin,
    interbul_id = interbul_id_fin
  )


# 4.2 reorder the header
id_NUE_file <- id_NUE_file %>%
  select(EAR_TAG,FREEZE_BRAND,orderId,BOOK_NO,hukGP5,interbul_id,
         MILKED_DATE,INTAKE_DATE,RECORD_DATE,date_diff,BIRTH_DATE,record_year,birth_year,AGE,
         geneticLine,GENETIC_GROUP,FEED_GROUP,LACT_NO,DIM,NUE
  )

################################################################################
# START PHASE 5: Summary and export excel  ------------------------------------#
################################################################################


# 1. Check missing value
missing_id <- id_NUE_file %>%
  filter(hukGP5 == "NA_in_superpedigree") %>%
  select(EAR_TAG) %>%
  distinct()

print(missing_id)


# 4. Add summary sheet (total of miising id)
count_unique_ear_tag <- id_NUE_file %>%
  distinct(EAR_TAG) %>%
  nrow()

print(count_unique_ear_tag)

count_missing_long_id <- id_NUE_file %>%
  filter(hukGP5 == "NA_in_superpedigree") %>%
  select(EAR_TAG) %>%
  distinct() %>%
  nrow()

print(count_missing_long_id)

summary_table <- tibble(
  Description = c("Total Unique EAR_TAG", "Missing Long Id"),
  Count = c(count_unique_ear_tag, count_missing_long_id)
)


# Extract new phenotype datasets
write_xlsx(
  list(
    "Updated_NUE_lact_bin" = id_NUE_file,
    "missing_id" = missing_id,
    "summary" = summary_table
  ),
  path = "outputs/phenotype.xlsx"
)

## Extract dataset into csv
write.csv(id_NUE_file,"outputs/phenotype.csv", row.names = T)