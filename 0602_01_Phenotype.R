# This R script is used to add identification column to GWAS_NUE_lact_bin
################################################################################
# START PHASE 1: import and crosscheck ----------------------------------------#
################################################################################
# 1. Input library
library(tidyverse)
library(dplyr)
library(writexl)

# 2. Input raw data and flag the NA
id_NUE_file <- read_csv("raw/GWAS_NUE_perMilkRecord_sampleWindow_1(in).csv", 
                        na = c("", "NA", "N/A", "null","NULL", " "))

# 3. Check column name, structure data, and NA data
colnames(id_NUE_file)
str(id_NUE_file)
summary(id_NUE_file)
colSums(is.na(id_NUE_file))

## input supporting files and check column name
support_file_1 <- read_csv("raw/dobGeneticLineFeedGroup_24102024.csv", 
                           na = c("", "NA", "N/A", "null","NULL", " "))

colnames(support_file_1)
str(support_file_1)
summary(support_file_1)
colSums(is.na(support_file_1))


################################################################################
# START PHASE 2: matching -----------------------------------------------------#
################################################################################
# 1. matching EAR_TAG

id_NUE_file_final <- id_NUE_file %>%
  left_join(support_file_1, by = "EAR_TAG")

print(id_NUE_file_final, width = Inf)

################################################################################
# START PHASE 3: count how many missing value----------------------------------#
################################################################################

# select NA long id
missing_id <- id_NUE_file_final %>%
  filter(is.na(hukGP5)) %>%
  select(EAR_TAG) %>%
  distinct()

print(missing_id)

# Extract

write_xlsx(
  list(
    "Updated_NUE_lact_bin" = id_NUE_file_final,
    "missing_id" = missing_id
  ),
  path = "outputs/id_NUE_file_final.xlsx"
)

################################################################################
# START PHASE 4: matching to second file --------------------------------------#
################################################################################
# 1. Input supporting file 2 and flag the NA
support_file_2 <- read_csv("raw/production_24102024.csv", 
                           na = c("", "NA", "N/A", "null","NULL", " "))

## rename cheader column to final tabel
support_file_2 <- support_file_2 %>%
  rename('interbull id' = `interbull Id`)

colnames(support_file_2)
str(support_file_2)
summary(support_file_2)
colSums(is.na(support_file_2))

## Check the EAR TAG information from support_file_2 is distinct, 
## so, when performing the merging, it not dupplicate match and add new rows. 

support_file_2 %>%
  count(EAR_TAG) %>%
  filter(n > 1) %>%
  print(n = 5)   
## Yes, the EAR tag is duplicate; the hukGP5 and interbull id also duplicate

## Only merge with unique EAR tag info (the hukGP5 and interbull id is unique too)
support_file_2_unique <- support_file_2 %>%
  distinct(EAR_TAG, .keep_all = TRUE)  # keeps first occurrence of each EAR_TAG


# 2. matching with supporting file 2 and only keep hukGP5 and interbull id! 
## Match with unique supporting file_2
id_NUE_file_final_2 <- id_NUE_file_final %>%
  left_join(
    support_file_2_unique %>% select(EAR_TAG, hukGP5, 'interbull id'),
    by = "EAR_TAG"
  )

print(id_NUE_file_final_2, width = Inf)

# 3. Merge table: Convert multiple same coloumn into single column
id_NUE_file_final_2 <- id_NUE_file_final_2 %>%
  mutate(hukGP5_fin = if_else(is.na(hukGP5.x), hukGP5.y, hukGP5.x)) %>%
  mutate(interbul_id_fin = if_else(is.na(`interbull id.x`), `interbull id.y`, `interbull id.x`)) %>%
  mutate(genetic_group_fin = if_else(is.na(GENETIC_GROUP.x), GENETIC_GROUP.y, GENETIC_GROUP.x)) %>%
  select(-hukGP5.x, -hukGP5.y, -`interbull id.x`, -`interbull id.y`, -GENETIC_GROUP.x, -GENETIC_GROUP.y)

## add age
id_NUE_file_final_2 <- id_NUE_file_final_2 %>%
  mutate(
    DateofBirth = dmy_hm(DOB),
    birth_year = year(DateofBirth),  # extract year directly
    record_date = dmy_hm(INTAKE_DATE),
    record_year = year(record_date),
    age = as.integer(record_year) - birth_year
  )
print(id_NUE_file_final_2, width = Inf)


## Transform column name and remove certain columns
id_NUE_file_final_2 <- id_NUE_file_final_2 %>%
  rename(
    MILKED_DATE = SAMPLED_DATE,
    RECORD_DATE = record_date
    ) %>%
  select(-FAMILY_NO,-FAMILY_CODE,-DAM_CODE,-HOLSTEIN_PERC,-NAME,-SIRE_CODE)

print(id_NUE_file_final_2, width = Inf)

id_NUE_file_final_2 <- id_NUE_file_final_2 %>%
  select(-DOB)
print(id_NUE_file_final_2, width = Inf)

## re order header
id_NUE_file_final_2 <- id_NUE_file_final_2 %>%
  select(EAR_TAG,FREEZE_BRAND,orderId,BOOK_NO,hukGP5_fin,interbul_id_fin,
         MILKED_DATE,INTAKE_DATE,RECORD_DATE,date_diff,DateofBirth,record_year,birth_year,age,
         geneticLine,genetic_group_fin,FEED_GROUP,LACT_NO,DIM,NUE) %>%
  rename(BIRTH_DATE = DateofBirth,
         AGE = age,
         GENETIC_GROUP = genetic_group_fin)

# 3. Check missing value
missing_id_2 <- id_NUE_file_final_2 %>%
  filter(is.na(hukGP5_fin)) %>%
  select(EAR_TAG) %>%
  distinct()

print(missing_id_2)


# 4. Add summary sheet (total of miising id)
count_unique_ear_tag <- id_NUE_file_final_2 %>%
  distinct(EAR_TAG) %>%
  nrow()

print(count_unique_ear_tag)

count_missing_long_id <- id_NUE_file_final_2 %>%
  filter(is.na(hukGP5_fin)) %>%
  select(EAR_TAG) %>%
  distinct() %>%
  nrow()

print(count_missing_long_id)

summary_table <- tibble(
  Description = c("Total Unique EAR_TAG", "Missing Long Id"),
  Count = c(count_unique_ear_tag, count_missing_long_id)
)


# Extract merge from 2 file

write_xlsx(
  list(
    "Updated_NUE_lact_bin" = id_NUE_file_final_2,
    "missing_id" = missing_id_2,
    "summary" = summary_table
  ),
  path = "outputs/id_NUE_file_final_2.xlsx"
)


# Extract dataset final
write.csv(id_NUE_file_final_2,"outputs/id_NUE_file_final_2.csv", row.names = T)


###