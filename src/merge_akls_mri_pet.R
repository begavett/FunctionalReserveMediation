require(tidyverse)
require(readr)
require(janitor)
source("~/Dropbox/Research/Code/recode.R")

akls <- readRDS("~/OneDrive - UC Davis Health/Research/Data/Merged ADC KHANDLE LA90 STAR Data/adc_khan_la90_star_if_l2_la90_alg_dx_deidentified.rds")

# int_us <- 2.094664
# fsch_us <- 0.2422837

mri <- readRDS("~/OneDrive - UC Davis Health/Research/Data/Merged ADC KHANDLE LA90 STAR Data/mri_dx_cs_all_cohorts_combat.rds") %>% # read_csv("~/Dropbox/Research/Data/Merged ADC KHANDLE LA90 STAR Data/mri_linked_deidentified.csv") %>% 
  clean_names() %>% 
  rename(first_mri = first_senas_scan)

pet <- readRDS("~/OneDrive - UC Davis Health/Research/Data/Merged ADC KHANDLE LA90 STAR Data/amyloid_linked.rds")

# select and process mri variables - example code, modify as needed

mribl <- mri %>% filter(first_mri == 1)

fit_hip <- lm(hippo ~ icv,data = mribl)
# summary(fit_hip)
fit_tgr <- lm(totgr ~ icv,data = mribl)
# summary(fit_tgr)

mri <- mri %>% mutate(
  hip_adj = hippo - (coef(fit_hip)[1] + coef(fit_hip)[2]*icv),
  tgr_adj = totgr - (coef(fit_tgr)[1] + coef(fit_tgr)[2]*icv)
)

# summary(lm(hip_adj ~ hippo, data = mri))
# summary(lm(tgr_adj ~ totgr, data = mri))

rm(fit_hip,fit_tgr,mribl)

mril <- mri %>% dplyr::select(id,time,time_sc_sen,datediff,first_mri,
                              unionsignature, us_adj_fs, fw_cingulum_hippocampus,icv,totgr,
                              hippo,tgr_adj,hip_adj) %>% 
  rename(time_mri_sen = time_sc_sen, datediff_mri = datediff)

# hist(mril$unionsignature)
# hist(mril$fw_cingulum_hippocampus)
# hist(mril$tgr_adj)
# hist(mril$hip_adj)

varlist_orig <- c("unionsignature", "us_adj_fs", "fw_cingulum_hippocampus","tgr_adj","hip_adj")
varlist_tr <- c("unsig_st", "adjunsig_st", "fw_cinhip_st","tot_gr_st","hip_st")

mril <- recodeBlom(df = mril,varlist_orig = varlist_orig, varlist_tr = varlist_tr)

# create time from 1st mri scan (time_mri)
# mri1 <- mril %>% filter(first_senas_mri == 1) %>%
#     dplyr::select(id,time_mri_sen) %>% rename(time_mri_sen_1 = time_mri_sen)
# mril <- mril %>% left_join(mri1, by = "id") %>% mutate(
#         time_mri = time_mri_sen - time_mri_sen_1
#     )
# rm(mri1)

mril <- mril %>% 
  group_by(id) %>% 
  mutate(min_time_mri_sen = ifelse(all(is.na(time_mri_sen)), NA_real_, min(time_mri_sen, na.rm = TRUE))) %>% 
  ungroup() %>%  
  mutate(time_mri = time_mri_sen - min_time_mri_sen)


# hist(mril$unsig_st)
# hist(mril$fw_cinhip_st)
# hist(mril$tot_gr_st)
# hist(mril$hip_st)
# summary(lm('fw_cinhip_st ~ unsig_st', data = mril))

# end mri

# select and process amyploi pet variables - example code, modify as needed

# select desired variables from akls - modify as needed

petl <- pet %>% filter(av45 == "X") %>% 
  dplyr::select(id,time:datediff,landau_all_fsr:lateraltemporal_fsr) %>% 
  rename(time_pet_sen = time_sc_sen, datediff_pet = datediff) %>% group_by(id) %>% 
  mutate(
    min_time_pet_sen = ifelse(all(is.na(time_pet_sen)), NA_real_, min(time_pet_sen, na.rm = TRUE)),
    first_pet = case_when(
      time_pet_sen == min_time_pet_sen ~ 1,
      TRUE ~ 0
    )
  ) %>% ungroup() %>%  mutate(
    time_pet = time_pet_sen - min_time_pet_sen
  )


# # create time from 1st pet scan (time_pet)
# pet1 <- petl %>% filter(first_senas_pet == 1) %>%
#     dplyr::select(id,time_pet_sen) %>% rename(time_pet_sen_1 = time_pet_sen)
# petl <- petl %>% left_join(pet1, by = "id") %>% mutate(
#     time_pet = time - time_pet_sen_1
# )
# rm(pet1)

# end amyloid pet

# merge akls & mri
dat_merge <- akls %>% 
  left_join(mril, by = c("id","time"))

# merge akls & pet
dat_merge <- dat_merge %>% 
  left_join(petl, by = c("id","time")) %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(
    # count cumulative number of *non-missing* scores before current row
    n_prev_senas = lag(cumsum(!is.na(vrmem)), default = 0),
    pr_eval1 = as.integer(n_prev_senas >= 1),
    pr_eval2 = as.integer(n_prev_senas >= 2)) %>%
  ungroup()

rm(mri,mril,pet,petl)

# select all records with associated mri
# datdiff_mri = time (years) between and linked senas assessment
# time_sc_sen_mri = time (years) from 1st senas assessment to mri scan
dat_mri_all <- dat_merge %>% 
  filter(!is.na(datediff_mri))
# rm(dat_mri_all)


# select first records with associated mri
dat_mri_1st <- dat_merge %>% filter(first_mri == 1)
# rm(dat_mri_1st)

# rm(dat_merge)

# selection for pet is same as for mri
