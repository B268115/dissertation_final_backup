# This R script is used to assess descriptive statistic for NUE records

# set working directory
setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_0602_Phenotype")
# PHASE 1: import and crosscheck -------------------------
## 1. Input library ------------
library(tidyverse)
library(dplyr)
library(writexl)
library(ggplot2)

## 2. Input raw data and flag the NA -----------------
## this is the updated data_NUE from 0610
phenotype <- read_csv("raw/data_NUE.csv", 
                        na = c("", "NA", "N/A", "null","NULL", " "))

## 3. Standard summary -------------
summary(phenotype)
head(phenotype)
nrow(phenotype)


# PHASE 2: Overview of the associated variables-----------

## 1. Number of cattle based on Lactation Group -------------

### 1a) Calculate number of records and individual in each lactation Group ----
lactation <-  phenotype %>%
  group_by(parity) %>%
  summarise(
    number_records = n(),
    number_animals = n_distinct(ID)
  )

print(lactation)

### 1b) create graph frequency by lact group ------------
plot_freq_records <- ggplot(lactation, aes(x = parity, y = number_records)) +
  geom_col(fill = "darkgreen") +
  geom_text(aes(label = number_records), vjust = -0.5) +
  labs(
    title = "Total Records per Lactation Group",
    x = "Lactation Group",
    y = "Number of Records",
    subtitle = "Total num records = 177.753"
  ) +
  theme_minimal()

#### view graph
plot_freq_records

### animals
plot_freq_animal <- ggplot(lactation, aes(x = parity, y = number_animals)) +
  geom_col(fill = "darkgreen") +
  geom_text(aes(label = number_animals), vjust = -0.5) +
  labs(
    title = "Total Animals per Lactation Group",
    x = "Lactation Group",
    y = "Number of Animals",
    subtitle = "Total num records = 177.753"
  ) +
  theme_minimal()

#### view graph
plot_freq_animal

### 1c) Save graph -------------
ggsave("outputs/records_per_lactation.png", plot = plot_freq_records, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/animal_per_lactation.png", plot = plot_freq_animal, 
       width = 8, height = 6, dpi = 300)

## 2. Records per year month ------------------

### 2a) create summary table -------------
record_year_month <- phenotype %>%
  mutate(
    year_month = ymd(paste0(year_month_record, "01"))
    ) %>% # add 01 for easier plot
  group_by(year_month) %>%
  summarise(number_records = n())

print(record_year_month)

### 2b) create graph -----------------
plot_freq_year <- ggplot(record_year_month, aes(x =year_month, y = number_records)) +
  geom_line() +
  geom_point() + 
  scale_x_date(date_labels = "%b %Y", date_breaks = "12 month") +
  labs(
    title = "Total Records per year",
    x = "Record Year",
    y = "Number of Records",
    subtitle = "Total num records = 177.753"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#### view graph
plot_freq_year

### 2c) export --------------
ggsave("outputs/records_per_year.png", plot = plot_freq_year, 
       width = 8, height = 6, dpi = 300)


## 3. Age distributions ---------------
### 3a) create summary table for records each ID -----------
age_distributions <- phenotype %>%
  group_by(age) %>%
  summarise(
    number_records = n(),
    number_animals = n_distinct(ID)
  )

print(age_distributions)
#sum(age_distributions$number_animals)
#[1] 5209
# sum(age_distributions$number_records)
#[1] 177082


### 3b) graph records for age distributions ---------------
plot_age_distributions_1 <- ggplot(age_distributions, aes(x = age , y = number_records)) +
  geom_col(fill = "darkgreen") +
  labs(
    title = "Frequency distribution of records per animal",
    x = "Records per animal",
    y = "Frequency",
    subtitle = "Total num records = 177082"
  ) +
  theme_minimal()
  
## view graph
plot_age_distributions_1

## Save graph
ggsave("outputs/plot_age_distributions_1.png", plot = plot_age_distributions_1, 
       width = 8, height = 6, dpi = 300)

### 3c) graph animals for age distributions ---------------
plot_age_distributions_2 <- ggplot(age_distributions, aes(x = age , y = number_animals)) +
  geom_col(fill = "darkgreen") +
  labs(
    title = "Frequency distribution of records per animal",
    x = "Age",
    y = "Frequency",
    subtitle = "Total num animal = 5209"
  ) +
  theme_minimal()

## view graph
plot_age_distributions_2

## Save graph
ggsave("outputs/plot_age_distributions21.png", plot = plot_age_distributions_2, 
       width = 8, height = 6, dpi = 300)


## 4. Calculate NUE distributions by Lactation Group----------------

### 4a) Summary NUE -----------
summary(phenotype$NUE)
global_mean <- mean(phenotype$NUE, na.rm = TRUE)
global_median <- median(phenotype$NUE, na.rm = TRUE)

phenotype <- phenotype %>%
  mutate(parity_group = case_when(
    parity == 1 ~ "lactation 1",
    parity == 2 ~ "lactation 2",
    parity == 3 ~ "lactation 3",
    parity >= 4 ~ "lactation 4+"
  ))

### 4b) Plot the NUE score distribution by lactation Group ------------
# 4b.1 graph NUE by lactation group (stack)
plot_NUE_1 <- ggplot(phenotype, aes(x = NUE, fill = parity_group)) +
  geom_histogram(
    binwidth = 1, 
    position = "stack", 
    color = "black") +  # Stacked histogram
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Lactation Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "lactation 1" = "blue",
    "lactation 2" = "deepskyblue", 
    "lactation 3" = "skyblue", 
    "lactation 4+" = "lightblue"))

plot_NUE_1
ggsave("outputs/plot_NUE_1.png", plot = plot_NUE_1, 
       width = 8, height = 6, dpi = 300)

# 4b.2 graph NUE by lactation group (percentage)
plot_NUE_percentage <- ggplot(phenotype, aes(x = NUE, fill = parity_group)) +
  geom_histogram(
    binwidth = 1, 
    position = "fill", 
    color = "black") +  # Stacked histogram
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Lactation Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "lactation 1" = "blue",
    "lactation 2" = "deepskyblue", 
    "lactation 3" = "skyblue", 
    "lactation 4+" = "lightblue"))

plot_NUE_percentage
ggsave("outputs/plot_NUE_perc.png", plot = plot_NUE_percentage, 
       width = 8, height = 6, dpi = 300)

# 4b.3 graph NUE by lactation group (split 4)
plot_NUE_2 <- ggplot(phenotype, aes(x = NUE, fill = parity_group)) +
  geom_histogram(
    binwidth = 1, 
    position = "stack", 
    color = "black") +  # Stacked histogram
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  facet_wrap(~ parity_group, ncol = 2) + 
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Lactation Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "lactation 1" = "blue",
    "lactation 2" = "deepskyblue", 
    "lactation 3" = "skyblue", 
    "lactation 4+" = "lightblue"))

plot_NUE_2
ggsave("outputs/plot_NUE_2.png", plot = plot_NUE_2, 
       width = 8, height = 6, dpi = 300)

#### 4b.4 graph NUE by lactation group (split 4, density) --------
plot_NUE_3 <- ggplot(phenotype, aes(x = NUE, fill = parity_group)) +
  geom_density(alpha = 0.3, size = 1, color = NA) +  # Transparency to show overlap
  facet_wrap(~ parity_group, ncol = 2) +
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  labs(x = "NUE", y = "Density", title = "Density Plot of NUE by Lactation Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  theme_minimal() +
  theme(legend.position = "top") +
  scale_fill_manual(values = c(
    "lactation 1" = "blue",
    "lactation 2" = "deepskyblue", 
    "lactation 3" = "skyblue", 
    "lactation 4+" = "lightblue"))

plot_NUE_3
ggsave("outputs/plot_NUE_3.png", plot = plot_NUE_3, 
       width = 8, height = 6, dpi = 300)


#### 4b.5 graph NUE by lactation group (split, density, 2 group) --------
phenotype <- phenotype %>%
  mutate(group2 = case_when(
    parity_group == "lactation 1" ~ "lactation 1",
    TRUE ~ "lactation 2 - 4+"  
  ))

plot_NUE_4 <- ggplot(phenotype, aes(x = NUE, fill = group2)) +
  geom_density(alpha = 0.3, size = 1, color = NA) +  # Transparency to show overlap
  facet_wrap(~ group2, ncol = 2) +
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  labs(x = "NUE", y = "Density", title = "Density Plot of NUE by Lactation Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  theme_minimal() +
  theme(legend.position = "top") +
  scale_fill_manual(values = c(
    "lactation 1" = "blue",
    "lactation 2 - 4+" = "deepskyblue"))

plot_NUE_4
ggsave("outputs/plot_NUE_4.png", plot = plot_NUE_4, 
       width = 8, height = 6, dpi = 300)

## summary
summary_stats <- phenotype %>%
  group_by(group2) %>%
  summarise(
    mean_NUE = mean(NUE, na.rm = TRUE),
    sd_NUE = sd(NUE, na.rm = TRUE)
  )

summary_stats
################################################################################
# START PHASE 3: Distributed of NUE value based on week and lactation----------#
################################################################################
################################################################################
# 1) Calculate NUE distributions by Feed Group

## 1a) cross check NA value in feed Group
feed_freq <- phenotype %>%
  group_by(FEED_GROUP) %>%
  summarise(
    frequency = n()
  )

print(feed_freq)

## since there are lot of NA group, assign as feed group number 3 == unknown
## 1b) update the phenotype dataset
phenotype <- phenotype %>%
  mutate(
    feed_group_fin = ifelse(!is.na(FEED_GROUP) & FEED_GROUP != "",
                                 FEED_GROUP, "3")
  ) %>%
  select(-FEED_GROUP,EAR_TAG,FREEZE_BRAND,orderId,BOOK_NO,hukGP5,interbul_id,
         MILKED_DATE,INTAKE_DATE,RECORD_DATE,date_diff,BIRTH_DATE,record_year,birth_year,AGE,
         geneticLine,GENETIC_GROUP,feed_group_fin,LACT_NO,Lact_group,DIM,NUE
  ) %>%
  rename(FEED_GROUP = feed_group_fin)

print(phenotype, width = Inf, n = 5)

## reorder column
phenotype <- phenotype %>%
  select(EAR_TAG,FREEZE_BRAND,orderId,BOOK_NO,hukGP5,interbul_id,
         MILKED_DATE,INTAKE_DATE,RECORD_DATE,date_diff,BIRTH_DATE,record_year,birth_year,AGE,
         geneticLine,GENETIC_GROUP,FEED_GROUP,LACT_NO,Lact_group,DIM,NUE
  )
print(phenotype, width = Inf, n = 5)

## visualize graph feed frequency
feed_freq$FEED_GROUP <- as.factor(feed_freq$FEED_GROUP)
plot_feed_freq <- ggplot(feed_freq, aes(x = FEED_GROUP, y = frequency, fill = FEED_GROUP)) +
  geom_col(width = 0.6) +
  labs(title = "Distribution of Feed Groups",
       x = "Feed Group",
       y = "Frequency") +
  theme_minimal() +
  scale_fill_manual(values = c("1" = "brown",
                               "2" = "lightblue",
                               "3" = "lightgreen"))


## 1c) Plot the NUE score distribution by feed group (stack)
plot_NUE_feed <- ggplot(phenotype, aes(x = NUE, fill = FEED_GROUP)) +
  geom_histogram(
    binwidth = 1, 
    position = "stack", 
    color = "black") +  # Stacked histogram
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Feed Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "1" = "brown",
    "2" = "lightblue",
    "3" = "lightgreen"
  ))

## 1d) Plot the NUE score distribution by genetic group (overlap)
plot_NUE_feed_dodge <- ggplot(phenotype, aes(x = NUE, fill = FEED_GROUP)) +
  geom_histogram(
    binwidth = 1, 
    position = "dodge", 
    color = "black") +  
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Feed Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "1" = "brown",
    "2" = "lightblue",
    "3" = "lightgreen"
  ))

## 1e) Plot the NUE score distribution by genetic Group in percentage
plot_NUE_feed_percentage <- ggplot(phenotype, aes(x = NUE, fill = FEED_GROUP)) +
  geom_histogram(
    binwidth = 1, 
    position = "fill", 
    color = "black") + 
  geom_vline(xintercept = global_mean, color = "darkred", linetype = "dashed", size = 0.5) +  # Mean line
  geom_vline(xintercept = global_median, color = "red", linetype = "dashed", size = 0.5) +  # Median line
  theme_minimal() +
  theme(legend.position = "top") +
  labs(x = "NUE", y = "Frequency", 
       title = "Distribution of NUE value acrross Feed Group",
       caption = "Red dash: Mean overal, light red: Median'") +
  scale_fill_manual(values = c(
    "1" = "brown",
    "2" = "lightblue",
    "3" = "lightgreen"
  ))

## 1f) view graph
plot_feed_freq
plot_NUE_feed
plot_NUE_feed_dodge
plot_NUE_feed_percentage

## 1g) Save graph
ggsave("outputs/plot_freq_feed.png", plot = plot_feed_freq, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_NUE_feed.png", plot = plot_NUE_feed, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_NUE_feed_dodge.png", plot = plot_NUE_feed_dodge, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_NUE_feed_perc.png", plot = plot_NUE_feed_percentage, 
       width = 8, height = 6, dpi = 300)

# ################################################################################
# # 2) Calculate NUE distributions by Age Group
# 
# ## 2a) Cek distributed data
# summary(phenotype$AGE)
# 
# ## 2b) Age distribution by individual


################################################################################
# 3) Distribution of NUE value by Weeks 

## 3a) check distribution of DIM
summary(phenotype$DIM)

## 3b) check distribution of records by DIM
DIM_freq <- phenotype %>%
  group_by(DIM) %>%
  summarise(
    frequency = n()
  )

print(DIM_freq)


## 3c) Converts DIM data into Weeks
## update whole set of data

phenotype <- phenotype %>%
  mutate(
    DIM_WEEKS= ceiling(DIM/7),
    DIM_WEEKS_CYCLE = (((DIM_WEEKS - 1) %% 52) + 1),  ## Normalize weeks (1-52)
    Lact_group_calc = ceiling(DIM_WEEKS/52)      ## for crosscheck: calculate group lac, assumption 1 lactation = 52 weeks
  )

print(phenotype,width = Inf, n= 10)

## Extract dataset into csv
write.csv(phenotype,"outputs/phenotype.csv", row.names = T)

## 3d) Distribution of NUE in 1-52 weeks regardless lactations
aggregate_phenotype <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  group_by(DIM_WEEKS_CYCLE) %>%
  summarise(
    NUE_mean = mean(NUE),
    NUE_sd = sd(NUE),
    NUE_cv = (NUE_sd / NUE_mean) *100
  )

print(aggregate_phenotype)
print(phenotype)

### plot aggregate_phenotype and aggregate_phenotype_cv

plot_aggregate_phenotype <- ggplot(
  aggregate_phenotype,
  aes(x = DIM_WEEKS_CYCLE, y = NUE_mean)) +
  geom_line(color = "black") +
  geom_point() +
  labs(x = "Lactation Week (1–52)", y = "Average Daily NUE")

plot_aggregate_phenotype_cv <- ggplot(
  aggregate_phenotype,
  aes(x = DIM_WEEKS_CYCLE, y = NUE_cv)) +
  geom_line(color = "black") +
  geom_point() +
  labs(x = "Lactation Week (1–52)", y = "Cofficient of Variations(%)")

## boxplot doesnt need summarise step, they need raw data to show max, min, quartile data
## if we use aggregate data, whiskar plot only show mean
# # Crosscheck sum ideal NA
# plot_aggregate_phenotype_boxplot <- phenotype %>%
#   filter(!is.na(hukGP5)) %>%
#   distinct() %>%
#   nrow()

## in ggplot part: after filtering dont specify again the dataset, it will cancel out the filter
# plot_aggregate_phenotype_boxplot <- phenotype %>%
#   filter(!is.na(hukGP5)) %>%
#   ggplot(aes(x = factor(DIM_WEEKS_CYCLE), y = NUE)) +
#   geom_boxplot(fill = "skyblue", outlier.shape = 21, outlier.size = 1.5) +
#   labs(
#     x = "Lactation Week (1–52)",
#     y = "Average Daily NUE",
#     title = "Distribution of Daily NUE per Week (Boxplot)") +
#   theme_minimal()

plot_aggregate_phenotype_boxplot <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_WEEKS_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  labs(
    x = "Lactation Week (1–52)",
    y = "Average Daily NUE",
    title = "Distribution of Daily NUE per Week (Boxplot)") +
  theme_minimal()


### view plot
plot_aggregate_phenotype
plot_aggregate_phenotype_cv
plot_aggregate_phenotype_boxplot

### Save graph
ggsave("outputs/plot_weekly_NUE_line.png", plot = plot_aggregate_phenotype, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_cv_line.png", plot = plot_aggregate_phenotype_cv, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_boxplot.png", plot = plot_aggregate_phenotype_boxplot, 
       width = 8, height = 6, dpi = 300)


################################################################################
# 4) Distribution of NUE value by Weeks and lactations

## 4a) Plot NUE by weeks and lactation groups (1-9)
plot_NUE_week_and_lactation_boxplot_1 <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_WEEKS_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  facet_wrap(~ LACT_NO, ncol = 2) +  # spli the lactation group
  labs(
    x = "Lactation Week (1–52)",
    y = "Average Daily NUE",
    title = "Distribution of NUE per Week by Lactation Group"
  ) +
  theme_minimal()

plot_NUE_week_and_lactation_boxplot_1


## replicate but 1,2,3,4+
plot_NUE_week_and_lactation_boxplot_2 <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_WEEKS_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  facet_wrap(~ Lact_group, ncol = 2) +  # spli the lactation group
  labs(
    x = "Lactation Week (1–52)",
    y = "Average Daily NUE",
    title = "Distribution of NUE per Week by Lactation Group"
  ) +
  theme_minimal()

plot_NUE_week_and_lactation_boxplot_2


### Save graph
ggsave("outputs/plot_weekly_NUE_split_boxplot_1.png", plot = plot_NUE_week_and_lactation_boxplot_1, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_split_boxplot_2.png", plot = plot_NUE_week_and_lactation_boxplot_2, 
       width = 8, height = 6, dpi = 300)


# 4b) CROSSCHECK: Distribution of NUE value by DIM #############################
## Update Whole set of data
phenotype <- phenotype %>%
  mutate(
    DIM_CYCLE = (((DIM - 1) %% 365) + 1),  ## Normalize into 1-365
  )

print(phenotype,width = Inf, n= 10)

## Extract dataset into csv
write.csv(phenotype,"outputs/phenotype.csv", row.names = T)


## REPEAT PLOT #################################################################
## 4b1) Distribution of NUE in 1-365 regardless lactations
aggregate_phenotype_365 <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  group_by(DIM_CYCLE) %>%
  summarise(
    NUE_mean = mean(NUE),
    NUE_sd = sd(NUE),
    NUE_cv = (NUE_sd / NUE_mean) *100
  )

print(aggregate_phenotype_365)
print(phenotype)

### plot aggregate_phenotype and aggregate_phenotype_cv

plot_aggregate_phenotype_365 <- ggplot(
  aggregate_phenotype_365,
  aes(x = DIM_CYCLE, y = NUE_mean)) +
  geom_line(color = "black") +
  geom_point() +
  labs(x = "Lactation Days (1-365)", y = "Average Daily NUE")

plot_aggregate_phenotype_365_cv <- ggplot(
  aggregate_phenotype_365,
  aes(x = DIM_CYCLE, y = NUE_cv)) +
  geom_line(color = "black") +
  geom_point() +
  labs(x = "Lactation Days (1-365)", y = "Cofficient of Variations(%)")


plot_aggregate_phenotype_365_boxplot <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  labs(
    x = "Lactation Days (1–365)",
    y = "Average Daily NUE",
    title = "Distribution of Daily NUE (Boxplot)") +
  theme_minimal()


### view plot
plot_aggregate_phenotype_365
plot_aggregate_phenotype_365_cv
plot_aggregate_phenotype_365_boxplot

### Save graph
ggsave("outputs/plot_weekly_NUE_line_365.png", plot = plot_aggregate_phenotype_365, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_cv_line_365.png", plot = plot_aggregate_phenotype_365_cv, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_boxplot_365.png", plot = plot_aggregate_phenotype_365_boxplot, 
       width = 8, height = 6, dpi = 300)


################################################################################
# 4) Distribution of NUE value by Weeks and lactations

## 4a) Plot NUE by weeks and lactation groups (1-9)
plot_NUE_week_and_lactation_boxplot_1_365 <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  facet_wrap(~ LACT_NO, ncol = 2) +  # spli the lactation group
  labs(
    x = "Lactation Days (1–365)",
    y = "Average Daily NUE",
    title = "Distribution of NUE by Lactation Group"
  ) +
  theme_minimal()

plot_NUE_week_and_lactation_boxplot_1_365


## replicate but 1,2,3,4+
plot_NUE_week_and_lactation_boxplot_2_365 <- phenotype %>%
  filter(!is.na(hukGP5)) %>%
  ggplot(aes(x = factor(DIM_CYCLE), y = NUE)) +
  geom_boxplot(fill = "skyblue", outlier.shape = NA) +
  facet_wrap(~ Lact_group, ncol = 2) +  # split the lactation group
  labs(
    x = "Lactation Days (1–365)",
    y = "Average Daily NUE",
    title = "Distribution of NUE by Lactation Group"
  ) +
  theme_minimal()

plot_NUE_week_and_lactation_boxplot_2_365


### Save graph
ggsave("outputs/plot_weekly_NUE_split_boxplot_1_365.png", plot = plot_NUE_week_and_lactation_boxplot_1_365, 
       width = 8, height = 6, dpi = 300)
ggsave("outputs/plot_weekly_NUE_split_boxplot_2_365.png", plot = plot_NUE_week_and_lactation_boxplot_2_365, 
       width = 8, height = 6, dpi = 300)

