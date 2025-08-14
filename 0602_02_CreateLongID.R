# This R script is used to create long id based on BOOK_NO column 
################################################################################
# START PHASE 1: import and crosscheck ----------------------------------------#
################################################################################
# 1. Input library
library(tidyverse)
library(dplyr)
library(writexl)
library(readxl)

# 2. Input raw data and flag the NA
## raw data is the csv format of dataset in final merging. 
dataset <- read.csv("outputs/id_NUE_file_final_2.csv",header = TRUE)

# 3. Check column name, structure data, and NA data
colnames(dataset)
str(dataset)
colSums(is.na(dataset))

################################################################################
# START PHASE 2: Filter and create long id-------------------------------------#
################################################################################
# 1. Select EAR_TAG and BOOK_NO informations for missing hukGP5_fin. 
# 2. Add new coloumn that check the length of character in each cell of BOOK_NO
## this is due to pattern. Long ID can only be recovered for BOOK_NO with 9 char.

missing_long_id <- dataset %>%
  filter(is.na(hukGP5_fin)) %>%
  select(EAR_TAG, BOOK_NO) %>%
  distinct() %>%
  mutate(
    len = nchar(BOOK_NO)
  )

print(missing_long_id)


# 3. Create long id for len == 9
missing_long_id <- missing_long_id %>%
  mutate(
    core = if_else(len == 9, str_sub(BOOK_NO, 2), NA),
    hukGP5_fin = if_else(len == 9, paste0("01000000",core,"11F"), NA),
    interbul_id_fin = if_else(len ==9, paste0("HOLGBRF0000",core), NA)
  )

print(missing_long_id)

################################################################################
# START PHASE 3: Extract new long id informations------------------------------#
################################################################################
# Extract long id information
write.csv(missing_long_id,"outputs/CreateLongId.csv", row.names = T)