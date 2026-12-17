############################################################
### SOCIOECONOMIC PANEL (SOEP - GERMAN HOUSEHOLD PANEL) ###
###########################################################
################# DATA PRE-PROCESSING #####################
##########################################################

library(data.table)
library(haven) 
library(tidyverse)
library(mice)

# data loading
pl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/pl.csv") # raw long-format main dataset 
youthl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/youthl.csv") 
jugendl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/jugendl.csv") 
biobirth_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/biobirth.csv") 
biocouply_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/biocouply.csv") 
biomarsy_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/biomarsy.csv")
pequiv_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/pequiv.csv")
ppathl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/ppathl.csv")
regionl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/regionl.csv")
bioparen_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/bioparen.csv")
pgen_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/pgen.csv") # raw long-format data (short)
ppathl_raw <- fread("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/SOEP/ppathl.csv") # individual tracking file

soep_raw <- slice_sample(pl_raw, n = 10000) # subsample to make it less computationally intensive in the initial phase


# YOUTH DATA
jugendl_2010 <- filter(jugendl_raw, syear == 2010) %>% 
  select(pid, syear, jl0233, 
         jl1380) %>%  # self-esteem
  mutate(across(c(syear, jl0233, jl1380), ~ ifelse(.x %in% -9:-1, NA, .x))) %>% 
  mutate(age = syear - jl0233,
         selfesteem_2010 = jl1380) %>% 
  select(pid, selfesteem_2010)

parenting <- select(jugendl_raw, pid, syear, 	
                          jl0040:jl0057) %>% # supportive parenting (separately, mother and father)
  mutate(across(starts_with("jl"), ~ ifelse(.x %in% -9:-1, NA, .x))) %>% 
  mutate(support_parenting = 6 - rowMeans(select(., jl0040:jl0057), na.rm = T)) %>% 
  filter(!is.na(support_parenting),
         syear %in% 2001:2011) %>% 
  distinct(pid, .keep_all = T) %>% 
  select(pid, support_parenting) 

        
# CONFOUNDERS
soep_2009 <- filter(pl_raw, syear == 2009) %>% 
  select(pid, 
         plh0214, plh0217, plh0224, # agreeableness
         plh0216, plh0221, plh0226, # neuroticism
         plh0213, plh0219, plh0223) %>% # extraversion 
  mutate(across(starts_with("plh"), ~ ifelse(.x %in% -9:-1, NA, .x)),
         across(c(plh0214, plh0226, plh0223), ~ 8 - .x)) %>% 
  mutate(agreeableness = rowMeans(select(., plh0214, plh0217, plh0224), na.rm = T),
         neuroticism = rowMeans(select(., plh0216, plh0221, plh0226), na.rm = T),
         extraversion = rowMeans(select(., plh0213, plh0219, plh0223), na.rm = T)) %>% 
  select(pid, agreeableness, neuroticism, extraversion)

soep_2010 <- filter(pl_raw, syear == 2010) %>% 
  select(pid, 
         plh0182, # life satisfaction
         ple0036, # chronic health condition
         plh0184, plh0185, plh0187, # affective well-being
         plh0206i11) %>% # self-esteem
  mutate(across(c(plh0206i11, plh0182, plh0184:plh0187), ~ ifelse(.x %in% -9:-1, NA, .x))) %>% 
  mutate(selfesteem_2010 = plh0206i11,
         affect_wellbeing_2010 = rowMeans(select(., plh0184, plh0185, plh0187), na.rm = T),
         chronic_cond_2010 = case_when(ple0036 == 1 ~ 1,
                                         ple0036 == 2 ~ 0),
         life_satisf_2010 = plh0182) %>% 
  select(pid, selfesteem_2010, life_satisf_2010, affect_wellbeing_2010, chronic_cond_2010)


regionl <- select(regionl_raw, cid, syear, regtyp)

soep_2011 <- filter(pl_raw, syear == 2011) %>% 
  left_join(., regionl, by = c("cid", "syear")) %>% 
  group_by(pid) %>% slice(1) %>% ungroup() %>%  # keep just one household information per ID
  select(pid, 
         regtyp, # urbanity
         ple0040, # disability, 
         ple0013_v1, ple0012_v1, ple0017_v1, ple0018_v1, ple0021_v1, ple0022_v1, # asthma, diabetes, migraine, high blood pressure, joint disorder, chronic back pain
         pld0047, plh0181, # number of close friendships, friendship satisfaction  
         plf0049_h, plf0050_h, pld0074, pld0062_v1, pld0063_v1, pld0064_v1, # support (from partner = 1) when in need of care, this person is confidant
         plh0182) %>% # life satisfaction
  mutate(across(starts_with(c("pld", "plh", "plf")), ~ ifelse(.x %in% -9:-1, NA, .x)),
         urbanity = case_when(regtyp == 1 ~ "urban",
                              regtyp == 2 ~ "rural"),
         disability_2011 = case_when(ple0040 == 1 ~ 1,
                                     ple0040 == 2 ~ 0),
         chronic_cond_2011 = case_when(rowSums(across(c(ple0013_v1, ple0012_v1, ple0017_v1, ple0018_v1, ple0021_v1, ple0022_v1)) == 1, na.rm = TRUE) > 0 ~ 1,
                                       rowSums(across(c(ple0013_v1, ple0012_v1, ple0017_v1, ple0018_v1, ple0021_v1, ple0022_v1)) == -2, na.rm = TRUE) == 6 ~ 0),
         friend_satisf_2011 = plh0181,
         close_friends_2011 = ifelse(pld0047 > 21, 21, pld0047)) %>% # trimming extreme values
  mutate(life_satisf_2011 = plh0182,
         relationship_2011 = case_when(plf0049_h==1|plf0050_h==1|pld0074==1|pld0062_v1==1|pld0063_v1==1|pld0064_v1==1 ~ 1,
                                  is.na(plf0049_h)&is.na(plf0050_h)&is.na(pld0074)&is.na(pld0062_v1)&is.na(pld0063_v1)&is.na(pld0064_v1) ~ NA,
                                  TRUE ~ 0)) %>% 
  select(pid, urbanity, disability_2011, life_satisf_2011, relationship_2011, close_friends_2011, friend_satisf_2011)


bioparen <- bioparen_raw %>% 
  select(pid, 
         ffight, mfight, # conflict with parents
         fprofedu, mprofedu, # parental education
         fprofstat, mprofstat, # employment status
         fisei88, misei88, # parental occupation
         living1) %>% # years living with biological parents
  mutate(across(c(ffight, mfight), ~ ifelse(.x %in% c(-9:-1,6), NA, .x)),
         across(c(fprofedu, mprofedu, mprofstat, fprofstat, fisei88, misei88), ~ ifelse(.x %in% c(-9:-1), NA, .x))) %>% 
  mutate(living_bio_parent = case_when(living1 == 15 ~ 1,
                                       living1 %in% c(0:14) ~ 0),
         parental_higher_education = case_when(fprofedu %in% c(5,6,11) | mprofedu %in% c(5,6,11) ~ 1, 
                                               is.na(fprofedu) | is.na(mprofedu) ~ NA, 
                                               TRUE ~ 0),
         parental_unemployment = case_when(fprofstat == 12 & mprofstat == 12 ~ 1, 
                                               is.na(fprofstat) | is.na(mprofstat) ~ NA, 
                                               TRUE ~ 0),
         parental_occupation = case_when(fisei88 > misei88 | is.na(misei88) ~ fisei88,
                                         misei88 > fisei88 | is.na(fisei88) ~ misei88,
                                         is.na(misei88) & is.na(fisei88) ~ NA),
         parental_occupation = 10 * (parental_occupation - 16) / (90 - 16),
         conflict_parent = 6 - rowMeans(select(., ffight, mfight), na.rm = T)) %>% 
  select(pid, living_bio_parent, conflict_parent, parental_higher_education, parental_unemployment, parental_occupation)


# MEDIATORS
soep_2015 <- filter(pl_raw, syear == 2015) %>% 
  select(pid,  
         plh0182, # life satisfaction
         pld0047,  # number of close friendships
         plh0184, plh0185, plh0187, # affective wellbeing
         plc0014_v2, plc0013_v2,  # income
         plc0138_v1, plc0130_v1, plc0232_v1, ple0040, # social/unemployment benefits, (disability) pension
         plh0206i11) %>% # self-esteem
  mutate(across(c(plc0014_v2, plc0013_v2, starts_with(c("plh", "pld"))), ~ ifelse(.x %in% -9:-1, NA, .x)),
         across(c(plc0138_v1, plc0130_v1, plc0232_v1, ple0040), ~ case_when(.x %in% c(-8,-5,-3,-1) ~ NA,
                                                          .x == 1 ~ 1,
                                                          .x %in% c(-2,2) ~ 0)),
         close_friends_2015 = ifelse(pld0047 > 21, 21, pld0047)) %>% 
  mutate(selfesteem_2015 = plh0206i11,
         gross_monthly_income_2015 = plc0013_v2,
         net_monthly_income_2015 = plc0014_v2,
         labor_market_excl_2015 = case_when(plc0138_v1==1 | plc0130_v1==1|(plc0232_v1==1 & ple0040 ==1) ~ 1,
                                            plc0138_v1==0 & plc0130_v1==0 & (plc0232_v1==0 & ple0040==0) ~ 0),
         affect_wellbeing_2015 = rowMeans(select(., c(plh0184, plh0185, plh0187)), na.rm = T),
         life_satisf_2015 = plh0182) %>% 
  select(pid, selfesteem_2015, life_satisf_2015, net_monthly_income_2015, labor_market_excl_2015, close_friends_2015, affect_wellbeing_2015)


soep_2016 <- filter(pl_raw, syear == 2016) %>% 
  select(pid, 
         plh0181, # friendship satisfaction
         plf0049_h, plf0050_h, pld0074, pld0062_v1, pld0063_v1, pld0064_v1, # support (from partner = 1) when in need of care, this person is confidant
         plh0339, plh0340, # PHQ-2 (depressive)
         plh0341, plh0342) %>% # DAG-2 (anxiety) 
  mutate(across(starts_with("pl"), ~ ifelse(.x %in% -9:-1, NA, .x))) %>% 
  mutate(PHQ2_2016 = rowMeans(select(., c(plh0339, plh0340)), na.rm = T),
         GAD2_2016 = rowMeans(select(., c(plh0341, plh0342)), na.rm = T),
         friend_satisf_2016 = plh0181,
         relationship_2016 = case_when(plf0049_h==1|plf0050_h==1|pld0074==1|pld0062_v1==1|pld0063_v1==1|pld0064_v1==1 ~ 1,
                                       is.na(plf0049_h)&is.na(plf0050_h)&is.na(pld0074)&is.na(pld0062_v1)&is.na(pld0063_v1)&is.na(pld0064_v1) ~ NA,
                                       TRUE ~ 0)) %>% 
  select(pid, PHQ2_2016, GAD2_2016, relationship_2016, friend_satisf_2016)


# BASELINE WAVE: LONELINESS MEASUREMENT
pequiv <- select(pequiv_raw, pid, syear, d11101)
ppathl <- select(ppathl_raw, pid, syear, sex, migback, sexor)

soep_2013 <- filter(pl_raw, syear == 2013) %>% 
  left_join(., pequiv, by = c("pid", "syear")) %>% 
  left_join(., ppathl, by = c("pid", "syear")) %>% 
  select(pid, 
         syear, ple0010_h, d11101, # age
         pla0009_h, sex, # sex
         pld0132_v1, # relationship status
         pld0131_h,  pld0133, # marital (family) status, cohabitation
         migback, # migration background
         sexor, # sexual orientation
         plh0182, # life satisfaction
         plh0185, plh0187, # affective well-being
         plj0587, plj0588, plj0589, plh0189) %>%  # loneliness 
  filter((!(pld0131_h %in% c(1,2,4,5))), # never married
         pld0133 != 1, # not cohabitating  ADD CHILDREEEEN
         d11101 > 17,  d11101 < 40) %>% # 18-39 years old
mutate(across(starts_with(c("pl", "sex", "d11101", "sexor")), ~ ifelse(.x %in% -9:-1, NA, .x)),
       across(c(plj0587,plj0588,plj0589), ~ 6 - .x)) %>%  
  mutate(age = d11101,
         sex = case_when(sex == 1 ~ "male", sex == 2 ~ "female"),
         migrant_back = case_when(migback %in% c(2,3) ~ 1,
                                  migback == 1 ~ 0),
         sexual_min = case_when(sexor == 0 ~ 0,
                                sexor == 1 ~ 1,
                                sexor == 2 ~ NA),
         affect_wellbeing_2013 = rowMeans(select(., plh0185, plh0187), na.rm = T),
         life_satisf_2013 = plh0182,
         loneliness = rowMeans(select(., plj0587,plj0588,plj0589), na.rm = T),
         lonely_dir = 5 - plh0189) %>% 
  mutate(loneliness_2013 = (loneliness - 1)/(5 - 1) * 100,
         lonely_dir_2013 = (lonely_dir - 1)/(4 - 1) * 100) %>% 
  select(pid, loneliness_2013, lonely_dir_2013, affect_wellbeing_2013, life_satisf_2013, age, sex, migrant_back, sexual_min)

participant_ID <- soep_2013$pid
#filter(pl_raw, pid %in% participant_ID) %>% select(pid, syear, plh0182) # checking the linkage across waves

biomarsy <- biomarsy_raw %>%
  #print(n = 100) %>% 
  select(pid, spellnr, spelltyp, beginy, endy, censor) %>% 
  mutate(across(c(spelltyp, beginy, endy), ~ ifelse(.x %in% c(98, 99, -9:-1), NA, .x))) %>% 
  group_by(pid) %>% 
  mutate(marriage = case_when(any(spelltyp %in% c(2,7), na.rm = T) ~ 1, # marriage/registered union
                              TRUE ~ 0),
           first_marriage_year = ifelse(marriage == 1, min(beginy[spelltyp %in% c(2,7)], na.rm = T), max(endy, na.rm = T)),
           time_to_first_marriage = first_marriage_year - 2013) %>% 
  ungroup() %>% 
  select(pid, marriage, time_to_first_marriage)

biocouply <- biocouply_raw %>% 
  mutate(across(c(spelltyp, beginy, endy), ~ ifelse(.x %in% c(98, 99, -9:-1), NA, .x))) %>% 
  group_by(pid) %>%
summarise(cohabitation = case_when(any(spelltyp %in% c(3,7), na.rm = T) ~ 1, # cohabitation (heterosexual/same-sex)
                                  TRUE ~ 0),
         first_cohab_year = ifelse(cohabitation == 1, min(beginy[spelltyp %in% c(3,7)], na.rm = T), max(endy, na.rm = T)),
         first_cohab_year = ifelse(is.infinite(first_cohab_year), NA, first_cohab_year),
         time_to_first_cohab = first_cohab_year - 2013) %>% 
  ungroup() %>% 
  select(pid, cohabitation, time_to_first_cohab)

pgen <- select(pgen_raw, pid, syear) %>% 
  group_by(pid) %>% 
  summarise(last_wave = max(syear, na.rm = T))

last_interview <- select(ppathl_raw, pid, letztbef, austritt) %>% 
  mutate(letztbef = ifelse(letztbef == -2, austritt, letztbef)) %>% 
  select(pid, letztbef) %>% 
  distinct()

interview_date_2013 <- filter(pgen_raw, syear == 2013)  %>% 
  select(pid, imonth) %>% 
  mutate(imonth = ifelse(imonth %in% c(-1,-2), NA, imonth)) %>% 
  mutate(imonth = imonth/12+2013)

biobirth <- select(biobirth_raw, pid, kidgeb01, kidmon01, biokids, sumkids) %>% 
  group_by(pid) %>% 
  mutate(any_child = ifelse(kidgeb01 %in% c(1900:2024), 1, 0)) %>% 
  full_join(., interview_date_2013, by = "pid") %>% 
  left_join(., last_interview, by = "pid") %>% 
  mutate(across(c(kidgeb01, kidmon01, biokids, sumkids), ~ ifelse(.x %in% c(-5,-2,-1), NA, .x)),
         imonth = ifelse(is.na(imonth), 2013.5, imonth),
         kidgeb01 = ifelse(is.na(kidmon01), kidgeb01 + 0.5, kidgeb01+(kidmon01/12)),
         biokids = ifelse(is.na(biokids), sumkids, biokids),
         childbirth = case_when(any_child == 1 | biokids > 0 ~ 1,
                                any_child == 0 & biokids == 0 ~ 0)) %>% 
  mutate(time_to_birth = case_when(childbirth == 1 ~ kidgeb01 - imonth,
                                   childbirth == 0 ~ letztbef - imonth)) %>% 
  select(pid, childbirth, time_to_birth)
  

# CREATING ANALYTICAL DATASET

soep_dataset <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                       list(parenting, soep_2009, soep_2010, soep_2011, soep_2015, soep_2016, bioparen, biomarsy, biocouply, biobirth)) %>% 
  right_join(., soep_2013, by = "pid") %>%  
  distinct(pid, .keep_all = TRUE) %>% 
  mutate(across(c(parental_occupation,
                  support_parenting, conflict_parent, 
                  friend_satisf_2011,
                  agreeableness, extraversion, neuroticism, 
                  affect_wellbeing_2013, life_satisf_2013,
                  PHQ2_2016, GAD2_2016, selfesteem_2015, life_satisf_2015,
                  selfesteem_2010, life_satisf_2010, affect_wellbeing_2010), 
                ~ (.x - min(.x, na.rm = T))/(max(.x, na.rm = T) - min(.x, na.rm = T)) * 100),
         across(c(marriage, cohabitation, childbirth,
                  sex, migrant_back, sexual_min, urbanity,
                  parental_higher_education, parental_unemployment, living_bio_parent,
                  disability_2011, chronic_cond_2010,
                  relationship_2011, relationship_2016, labor_market_excl_2015),
                ~ as.factor(.x)),
         across(c(loneliness_2013, lonely_dir_2013,
                  time_to_first_marriage, time_to_first_cohab, time_to_birth,
                  parental_occupation, support_parenting, conflict_parent, 
                  close_friends_2011, friend_satisf_2011, friend_satisf_2016, close_friends_2015,
                  agreeableness, extraversion, neuroticism, 
                  affect_wellbeing_2013, life_satisf_2013,
                  selfesteem_2010, life_satisf_2010, affect_wellbeing_2010, PHQ2_2016, GAD2_2016, selfesteem_2015, life_satisf_2015,
                  net_monthly_income_2015),
                ~ as.numeric(.x))) %>% 
  select(pid, 
         loneliness_2013, lonely_dir_2013,
         affect_wellbeing_2013, life_satisf_2013,
         marriage, cohabitation, childbirth, 
         time_to_first_marriage, time_to_first_cohab, time_to_birth,
         # CONFOUNDERS:
         age, sex, migrant_back, sexual_min, urbanity,
         parental_higher_education, parental_unemployment, parental_occupation, living_bio_parent,
         disability_2011, chronic_cond_2010,
         support_parenting, conflict_parent, 
         relationship_2011, close_friends_2011, friend_satisf_2011,
         agreeableness, extraversion, neuroticism, 
         selfesteem_2010, life_satisf_2010, affect_wellbeing_2010,
         # MEDIATORS:
         relationship_2016, friend_satisf_2016, close_friends_2015,
         PHQ2_2016, GAD2_2016, selfesteem_2015, life_satisf_2015,
         labor_market_excl_2015, net_monthly_income_2015) %>% 
  filter(!if_any(c(time_to_first_marriage, time_to_first_cohab, time_to_birth), ~ !is.na(.) & . < 0)) # keep only observations who experiences event after baseline (incident cases)
write.csv(soep_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/soep_dataset")



### SAMPLE CHARACTERISTICS ###

sample_charact_cat <- soep_dataset %>% 
  select(sex, migrant_back, sexual_min, urbanity,
         parental_higher_education, parental_unemployment, living_bio_parent,
         disability_2011, chronic_cond_2010,
         relationship_2011) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  select(name, value, stat) %>% 
  filter(value != 0)

sample_charact_conti <- soep_dataset %>% 
  select(loneliness_2013,
         age, parental_occupation,
         support_parenting, conflict_parent, 
         close_friends_2011, friend_satisf_2011,
         agreeableness, extraversion, neuroticism, 
         selfesteem_2010, life_satisf_2010, affect_wellbeing_2010) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"),
            min_max = paste0(formatC(round(min(value, na.rm = TRUE), 0), format = "f", digits = 0), " to ", 
                             formatC(round(max(value, na.rm = TRUE), 0), format = "f", digits = 0)))

sample_charact <- rbind(sample_charact_cat, sample_charact_conti) %>% 
  mutate(name = factor(name, levels = c("loneliness_2013", 
                                        "age", "sex", "migrant_back", "sexual_min", "urbanity",
                                        "parental_higher_education", "parental_unemployment", "parental_occupation", "living_bio_parent",
                                        "disability_2011", "chronic_cond_2010",
                                        "support_parenting", "conflict_parent",
                                        "relationship_2011", "close_friends_2011", "friend_satisf_2011",
                                        "agreeableness", "extraversion", "neuroticism",
                                        "selfesteem_2010", "life_satisf_2010", "affect_wellbeing_2010"), 
                       ordered = TRUE)) %>% 
  arrange(name)
write.csv(sample_charact, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/soep_sample_charact")

# FAMILY OUTCOMES
family_event <- soep_dataset %>% 
 select(marriage, cohabitation, childbirth) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  filter(value != 0) %>% 
  select(name, stat)

family_time <- soep_dataset %>% 
  select(time_to_first_marriage, time_to_first_cohab, time_to_birth) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"))

family_outcome_stats <- rbind(family_event, family_time) 
write.csv(family_outcome_stats, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/family_outcome_stats")






### MULTIPLE IMPUTATION ###

# missing data exploration
missing_props <- soep_dataset %>% 
  select(-pid) %>% 
  summarise(across(everything(), ~ round(mean(is.na(.))*100))) %>% 
  pivot_longer(cols = everything(),
               names_to = "variable",
               values_to = "value") %>% 
  arrange(desc(value))
write.csv(missing_props, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/missing_props")


# dry run for specifying predictors and imputation methods
init_imp <- mice(soep_dataset, maxit = 0)

# predictor matrix
predictor_matrix <- init_imp$predictorMatrix
predictor_matrix[,"pid"] <- 0
predictor_matrix["pid",] <- 0
# we are including all variables in imputation models

# imputation methods
imp_method <- init_imp$method
# predictive mean matching (pmm) for continuous data,
# logistic regression (logreg) for binary, and
# polytomous regression (polyreg) for un-ordered categorical, 

# MULTIPLE IMPUTATION
set.seed(12345)
Imp1 <- mice(soep_dataset, 
             m = 20, # number of imputed datasets
             maxit = 5, # number of iterations
             method = imp_method, 
             predictorMatrix = predictor_matrix)

plot(Imp1) 

imp_soep_dataset <-  complete(Imp1, "long") 
write.csv(imp_soep_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_soep_dataset")


