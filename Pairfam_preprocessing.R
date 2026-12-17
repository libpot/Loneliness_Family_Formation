##################################################
#### Pairfam (FReDA) Family-Demographic Panel ####
##################################################
############# DATA PRE-PROCESSING ################
##################################################

library(data.table)
library(haven) 
library(tidyverse)
library(mice)


# data loading
freda_biochild_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/biochild.sav")
freda_biopart_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/biopart.sav")
freda_bioparent_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/bioparent.sav")
freda_parent_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/parent2.sav")
freda_w1_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor1.sav")
freda_w2_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor2.sav")
freda_w3_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor3.sav")
freda_w4_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor4.sav")
freda_w5_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor5.sav", col_select = c("id", "wave"))
freda_w6_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor6.sav")
freda_w7_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor7.sav", col_select = c("id", "wave"))
freda_w8_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor8.sav", col_select = c("id", "wave"))
freda_w9_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor9.sav", col_select = c("id", "wave"))
freda_w10_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor10.sav", col_select = c("id", "wave"))
freda_w11_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor11.sav", col_select = c("id", "wave"))
freda_w12capi_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor12_CAPI.sav", col_select = c("id", "wave"))
freda_w12cati_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor12_CATI.sav", col_select = c("id", "wave"))
freda_w13capi_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor13_CAPI.sav", col_select = c("id", "wave"))
freda_w13cati_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor13_CATI.sav", col_select = c("id", "wave"))
freda_w14cawi_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor14_CAWI.sav", col_select = c("id", "wave"))
freda_w14capi_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor14_CAPI.sav", col_select = c("id", "wave"))
freda_w14papi_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/anchor14_PAPI.sav", col_select = c("id", "wave"))
freda_longi_partici <- bind_rows(freda_w1_raw[,c("id", "wave")], freda_w2_raw[,c("id", "wave")], freda_w3_raw[,c("id", "wave")], freda_w4_raw[,c("id", "wave")], 
                                  freda_w5_raw, freda_w6_raw[,c("id", "wave")],freda_w7_raw,freda_w8_raw,freda_w9_raw,freda_w10_raw,freda_w11_raw,
                                  freda_w12capi_raw,freda_w12cati_raw,freda_w13capi_raw,freda_w13cati_raw,freda_w14cawi_raw,freda_w14capi_raw,freda_w14papi_raw) %>% 
  arrange(id) %>% 
  group_by(id) %>%
  summarise(partici_w4 = as.numeric(any(ifelse(wave == 4, 1, 0), na.rm = T)),
            last_wave = max(wave, na.rm = TRUE))

# Fertility History
freda_biochild_mezzo <- freda_biochild_raw %>% # wave 14 not included!
  select(id, intdat, wave, index, dobk, statusk) %>% 
  mutate(child = ifelse(statusk %in% c(1,2), 1, 0)) %>%  # biological (1) or adopted (2) children
  filter(child == 1, index %in% c(1, NA)) %>% # first children
  group_by(id) %>% 
  mutate(intdat_w4 = ifelse(any(wave == 4), intdat[wave == 4], 1344)) %>%  # if did not participate in w4, assign 1344 as w4 interview date (typical/mean date)
  ungroup() %>% 
  mutate(dobk = (dobk - intdat_w4)/12) %>% 
  select(id, intdat_w4, child, dobk) %>% 
  distinct(id, .keep_all = TRUE)

freda_biochild <- left_join(freda_longi_partici, freda_biochild_mezzo, by = "id") %>% 
  mutate(child = ifelse(is.na(child), 0, child),
         firstchild_dat = ifelse(is.na(intdat_w4) & is.na(dobk), (last_wave-4), dobk),
         firstchild_dat = ifelse(firstchild_dat == 10, 9, firstchild_dat)) %>% # wave 14 not included, max = 9, not 10y
  select(id, child, firstchild_dat)

# Partnership History
freda_biopart <- freda_biopart_raw %>% 
  select(id, partindex, relbeg, cohbeg, marbeg, intdatw1:intdatw13) %>% 
  group_by(id) %>% 
  mutate(firstcoh_dat = min(cohbeg, na.rm = T),
         firstmar_dat = min(marbeg, na.rm = T)) %>% 
  ungroup() %>% 
  select(id, firstcoh_dat, firstmar_dat, intdatw1:intdatw13) %>% 
  distinct(id, .keep_all = TRUE) %>% 
  left_join(freda_longi_partici, ., by = "id") %>%
  mutate(no_relhist = ifelse(if_all(intdatw1:intdatw13, is.na), 1, 0)) %>% 
  pivot_longer(names_to = "wave",
               values_to = "intdat",
               cols = intdatw1:intdatw13) %>% 
  mutate(wave = gsub("\\D", "", wave)) %>% 
  group_by(id) %>% 
  mutate(last_intdat = max(intdat, na.rm = T),
         intdat_w4 = ifelse(partici_w4 == 1, intdat[wave == 4], 1344),
         firstcoh_dat = (firstcoh_dat - intdat_w4)/12,
         firstmar_dat = (firstmar_dat - intdat_w4)/12,
         last_intdat = ifelse(is.na(intdat_w4)|no_relhist ==1, (last_wave-4), last_intdat),
         coh = ifelse(all(is.infinite(firstcoh_dat))|no_relhist ==1, 0, 1),
         mar = ifelse(all(is.infinite(firstmar_dat))|no_relhist ==1, 0, 1),
         across(c(firstcoh_dat, firstmar_dat), ~ ifelse((is.infinite(.x)|is.na(.x)), (last_intdat - intdat_w4)/12, .x))) %>% 
  ungroup() %>% 
  select(id, partici_w4, intdat_w4, last_wave, last_intdat, coh, mar, firstcoh_dat, firstmar_dat) %>% 
  distinct(id, .keep_all = TRUE)
  


freda_w1 <- freda_w1_raw %>% 
  select(id, sample, wave, cohort, inty, 
         doby_gen, age, sex_gen, 
         ncoh, nmar, nkidsbio, nkids, # number of kids, cohabitations and marriages
         age, homosex, migstatus, gkpol, # demographics
         hlt1, hlt5, # health
         fschool, mschool, mvocat, fvocat, fmrd, mmrd, # family/parental factors
         relstat, sd3,  # romantic relationships
         sat1i3, # friendships 
         igr11, igr11, igr17i3, igr17i4, igr18i3, igr18i4, # parent-child bond (closeness/intimacy)
         igr17i1, igr17i2, igr18i1, igr18i2, # parent-child conflicts
         per1i2, per1i7, per1i13, # selfesteem
         per1i4, per1i9, per1i12, #low shyness/extraversion
         hlt2, # depressive (melancholy)
         sat6, # life satisfaction
         per1i6) %>% # loneliness
  mutate(per1i6 = (per1i6 - 1)/(5 - 1) * 100,
         gender = case_when(sex_gen == 1 ~ "male", sex_gen == 2 ~ "female"),
         relationship_1 = case_when(sd3 == 1 ~ 1, sd3 == 2 ~ 0),
         migrant_backgr = case_when(migstatus == 1 ~ 0, migstatus %in% c(2,3) ~ 1),
         urbanity = case_when(gkpol %in% c(1,2,3) ~ "rural", gkpol %in% c(4,5,6,7) ~ "urban"),
         living_situation_1 = case_when(fmrd == 1 & mmrd == 1  ~ "with both parents", 
                                      fmrd == 0 | mmrd == 0 ~ "other"),
         phys_health_1 = case_when(hlt1 %in% c(1,2) ~ "poor",
                                 hlt1 %in% c(3:5) ~ "satisfactory-very good"),
         disability_1 = case_when(hlt5 == 1 ~ 1, hlt5 == 2 ~ 0),
         sexual_orient_1 = homosex,
         parent_education = case_when((fschool %in% c(1:5)|fvocat %in% c(1:5)) & (mschool %in% c(1:5)|mvocat %in% c(1:5)) ~ "lower",
                                      (fschool %in% c(6,7)|fvocat %in% c(6,7,8)) | (mschool %in% c(6,7)|mvocat %in% c(6,7,8)) ~ "at least one higher"),
         across(c(starts_with(c("igr1", "per1i")), per1i6), ~ ifelse(.x %in% c(-5,-4,-3,-2,-1), NA, .x)),
         parent_bond = rowMeans(select(., c(igr11,igr11,igr17i3,igr17i4,igr18i3,igr18i4)), na.rm = T),
         parent_conflict = rowMeans(select(., c(igr17i1, igr17i2, igr18i1, igr18i2)), na.rm = T),
         parent_conflict = ifelse(parent_conflict > 4, 4.25, parent_conflict),
         across(c(per1i2,per1i4,per1i9), ~ 6 - .x)) %>% 
  mutate(selfesteem_1 = rowMeans(select(., c(per1i2,per1i7,per1i13)), na.rm = T),
         depressive_1 = hlt2,
         friend_satisf_1 = sat1i3,
         life_satisf_1 = sat6,
         extraversion_1 = rowMeans(select(., c(per1i4,per1i9,per1i12)), na.rm = T)) %>% 
  select(id, gender, relationship_1, friend_satisf_1, migrant_backgr, urbanity, phys_health_1, disability_1, sexual_orient_1, parent_education, living_situation_1, parent_bond, parent_conflict, selfesteem_1, depressive_1, life_satisf_1)

freda_parent <- freda_parent_raw %>% 
  select(id, parid, parlfs, parinc23) %>% 
  group_by(id) %>% 
  mutate(parent_income = parinc23,
         parent_n = seq_along(1:length(id))) %>% 
  filter(parent_n != 3) %>% 
  ungroup() %>% 
  select(id, parlfs, parent_income, parent_n) %>% 
  pivot_wider(names_from = "parent_n",
              values_from = "parlfs") %>% 
  mutate(parent_employment = case_when(`1` == 4 | `2` == 4 ~ "unemployed",
                                       `1` %in% c(6,9,10,11,12,13) | `2` %in% c(6,9,10,11,12,13) ~ "employed")) %>% 
  select(id, parent_income, parent_employment)


freda_w2 <- freda_w2_raw %>% 
  select(id, sample, wave, cohort, inty, 
         doby_gen, age, sex_gen, relstat, nkidsbio,
         per2i1, per2i2, per2i3, per2i4, per2i5, per2i6, per2i7, per2i8, per2i9, per2i10, # depressivity
         per3i1, per3i6, per3i11, per3i16, # extraversion
         per3i2, per3i7, per3i12, per3i17, # agreeableness
         per3i4, per3i9, per3i14, per3i19, # neuroticism
         per1i2, per1i7, per1i13) %>% # selfesteem
  mutate(across(starts_with(c("per")), ~ ifelse(.x %in% c(-5,-4,-3,-2,-1), NA, .x)),
         relstat2 = relstat,
         nkidsbio2 = nkidsbio,
         across(c(per1i2, per3i1, per3i11, per3i2, per3i12, per3i17, per3i9), ~ 6 - .x),
         across(c(per2i2,per2i7,per2i8,per2i9,per2i10), ~ 5 - .x)) %>% 
  mutate(selfesteem_2 = rowMeans(select(., c(per1i2,per1i7,per1i13)), na.rm = T), # use this to replace NAs in selfesteem_1
         depressive_2 = rowMeans(select(., c(per2i1:per2i10)), na.rm = T),
         extraversion_2 = rowMeans(select(., c(per3i1,per3i6,per3i11,per3i16)), na.rm = T),
         agreeableness_2 = rowMeans(select(., c(per3i2, per3i7, per3i12, per3i17)), na.rm = T),
         neuroticism_2 = rowMeans(select(., c(per3i4, per3i9, per3i14, per3i19)), na.rm = T)) %>% 
  select(id, extraversion_2, agreeableness_2, neuroticism_2)
         

# IDs of married/cohabitating people with children
w1_excl_id <- filter(freda_w1_raw, relstat %in% c(3:11) | ncoh == 1 | nkidsbio > 0)$id   
w2_excl_id <- filter(freda_w2_raw, relstat %in% c(3:11) | ncoh == 1 | nkidsbio > 0)$id  
w3_excl_id <- filter(freda_w3_raw, relstat %in% c(3:11) | ncoh == 1 | nkidsbio > 0)$id  


freda_w4 <- freda_w4_raw %>%
  #left_join(freda_w1[,"id"], ., by = "id") %>%  # this includes participants who dropped out between w1 and w4 and for who we thus don't have basic info (age at w4, etc.)
  filter(age %in% c(17, 18,19,20, 21,27,28,29,30,31,38,39,40),
         #!(id %in% c(w1_excl_id,w2_excl_id,w3_excl_id)),
         relstat %in% c(1,2, NA), ncoh %in% c(0, NA), nkidsbio %in% c(0, NA)) %>%  # unmarried, non-cohabitating and childless individuals
  mutate(loneliness_4 = (per1i6 - 1)/(5 - 1) * 100,
         sex = case_when(sex_gen == 1 ~ "male",
                         sex_gen == 2 ~ "female")) %>% 
  select(id, inty, age, sex, loneliness_4) 


freda_w6 <- freda_w6_raw %>% 
  select(id, sample, wave, cohort, inty,
         per2i1, per2i2, per2i3, per2i4, per2i5, per2i6, per2i7, per2i8, per2i9, per2i10, # depressivity
         per4i1, per4i4, per4i5, per4i6, per4i7, per4i10, # psychological distress/strain
         lfs, ehc19i21, inc10i7, inc10i9, inc2, # employment, social welfare, disability, and income
         sat6, # life satisfaction
         relstat, # romantic relationships
         sat1i3, net18, # friendships (satisfaction and number)
         per1i2, per1i7, per1i13) %>% # selfesteem
  mutate(across(starts_with(c("per")), ~ ifelse(.x %in% c(-5,-4,-3,-2,-1), NA, .x)),
         net18 = (net18-1)*2.5,
         labor_market_excl_6 = case_when(lfs %in% c(1:3, 5:13) & inc10i7 %in% c(0,7) & inc10i9 %in% c(0,7) ~ 0,
                                            lfs == 4 | ehc19i21 == 1| inc10i7 == 1| inc10i9 == 1 ~ 1),
         income_6 = inc2,
         across(c(per2i2,per2i7,per2i8,per2i9,per2i10), ~ 5 - .x),
         across(c(per1i2,per4i1,per4i4,per4i10), ~ 6 - .x)) %>% 
  mutate(selfesteem_6 = rowMeans(select(., c(per1i2,per1i7,sat1i3)), na.rm = T),
         friend_satisf_6 = sat1i3,
         friend_number_6 = net18,
         psych_distress_6 = rowMeans(select(., c(per4i1:per4i10)), na.rm = T),
         life_satisf_6 = sat6,
         relationship_6 = case_when(relstat %in% c(2,3,4,5) ~ 1, relstat %in% c(1,6:11) ~ 0),
         depressive_6 = rowMeans(select(., c(per2i1:per2i10)), na.rm = T)) %>% 
  select(id, labor_market_excl_6, income_6, selfesteem_6, life_satisf_6, friend_number_6, friend_satisf_6, psych_distress_6, depressive_6, relationship_6)
  



# CREATING ANALYTICAL DATASET

freda_dataset <- Reduce(function(x, y) merge(x, y, by = "id", all = TRUE),
                       list(freda_biochild, freda_biopart, freda_parent, freda_w1, freda_w2, freda_w6)) %>% 
  right_join(., freda_w4, by = "id") %>%  
  distinct(id, .keep_all = TRUE) %>% 
  mutate(across(c(parent_income, 
                  parent_bond, parent_conflict,
                  friend_satisf_1, friend_satisf_6, friend_number_6,
                  extraversion_2, agreeableness_2, neuroticism_2,
                  selfesteem_1, depressive_1, life_satisf_1, 
                  selfesteem_6, life_satisf_6, psych_distress_6, depressive_6), 
                ~ (.x - min(.x, na.rm = T))/(max(.x, na.rm = T) - min(.x, na.rm = T)) * 100),
         across(c(id, child, coh, mar,
                  sex, migrant_backgr, sexual_orient_1, urbanity, 
                  parent_education, parent_employment, living_situation_1,
                  phys_health_1, disability_1,
                  relationship_1, relationship_6, labor_market_excl_6),
                ~ as.factor(.x)),
         across(c(loneliness_4, age, 
                  firstchild_dat, firstcoh_dat, firstmar_dat,
                  parent_bond, parent_conflict, parent_income,
                  friend_satisf_1, friend_satisf_6, friend_number_6,
                  extraversion_2, agreeableness_2, neuroticism_2, 
                  selfesteem_1, depressive_1, life_satisf_1, selfesteem_6, life_satisf_6, psych_distress_6, depressive_6,
                  income_6),
                ~ as.numeric(.x))) %>% 
  select(id, 
         loneliness_4,
         child, coh, mar, firstchild_dat, firstcoh_dat, firstmar_dat,
         # CONFOUNDERS:
         age, sex, migrant_backgr, sexual_orient_1, urbanity,
         parent_education, parent_income, parent_employment, living_situation_1,
         phys_health_1, disability_1,
         parent_bond, parent_conflict, 
         relationship_1, friend_satisf_1,
         extraversion_2, agreeableness_2, neuroticism_2,
         selfesteem_1, depressive_1, life_satisf_1,
         # MEDIATORS:
         friend_number_6, friend_satisf_6, relationship_6,
         selfesteem_6, life_satisf_6, psych_distress_6, depressive_6,
         labor_market_excl_6, income_6) %>% 
  filter(!if_any(c(firstchild_dat, firstcoh_dat, firstmar_dat), ~ !is.na(.) & . < 0)) # keep only observations who experiences event after baseline (incident cases)
write.csv(freda_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/Pairfam/freda_dataset")



### SAMPLE CHARACTERISTICS ###

sample_charact_cat <- freda_dataset %>% 
  select(sex, migrant_backgr, sexual_orient_1, urbanity,
         parent_education, parent_employment, living_situation_1,
         phys_health_1, disability_1,
         relationship_1) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  select(name, value, stat) %>% 
  filter(value != 0)

sample_charact_conti <- freda_dataset %>% 
  select(age, parent_income,
         parent_bond, parent_conflict, 
         friend_satisf_1,
         extraversion_2, agreeableness_2, neuroticism_2,
         selfesteem_1, depressive_1, life_satisf_1) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"),
            min_max = paste0(formatC(round(min(value, na.rm = TRUE), 0), format = "f", digits = 0), " to ", 
                             formatC(round(max(value, na.rm = TRUE), 0), format = "f", digits = 0)))

sample_charact <- rbind(sample_charact_cat, sample_charact_conti) %>% 
  mutate(name = factor(name, levels = c("age", "sex", "migrant_backgr", "sexual_orient_1", "urbanity",
                                        "parent_education", "parent_income", "parent_employment", "living_situation_1",
                                        "phys_health_1", "disability_1",
                                        "parent_bond", "parent_conflict", 
                                        "relationship_1", "friend_satisf_1",
                                        "extraversion_2", "agreeableness_2", "neuroticism_2",
                                        "selfesteem_1", "depressive_1", "life_satisf_1"), 
                       ordered = TRUE)) %>% 
  arrange(name)
write.csv(sample_charact, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/freda_sample_charact")

# FAMILY OUTCOMES
family_event <- freda_dataset %>% 
  select(mar, coh, child) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  filter(value != 0) %>% 
  select(name, stat)

family_time <- freda_dataset %>% 
  select(firstmar_dat, firstcoh_dat, firstchild_dat) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"))

family_outcome_stats <- rbind(family_event, family_time) 
write.csv(family_outcome_stats, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/family_outcome_stats")






### MULTIPLE IMPUTATION ###

# missing data exploration
missing_props <- freda_dataset %>% 
  select(-id) %>% 
  summarise(across(everything(), ~ round(mean(is.na(.))*100))) %>% 
  pivot_longer(cols = everything(),
               names_to = "variable",
               values_to = "value") %>% 
  arrange(desc(value))
write.csv(missing_props, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/missing_props")


# dry run for specifying predictors and imputation methods
init_imp <- mice(freda_dataset, maxit = 0)

# predictor matrix
predictor_matrix <- init_imp$predictorMatrix
predictor_matrix[,"id"] <- 0
predictor_matrix["id",] <- 0
# we are including all variables in imputation models

# imputation methods
imp_method <- init_imp$method
# predictive mean matching (pmm) for continuous data,
# logistic regression (logreg) for binary, and
# polytomous regression (polyreg) for un-ordered categorical, 

# MULTIPLE IMPUTATION
set.seed(12345)
Imp1 <- mice(freda_dataset, 
             m = 20, # number of imputed datasets
             maxit = 5, # number of iterations
             method = imp_method, 
             predictorMatrix = predictor_matrix)

imp_freda_dataset <-  complete(Imp1, "long") 
write.csv(imp_freda_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_freda_dataset")
