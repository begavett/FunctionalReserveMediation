pacman::p_load(brms, performance, tidyr, dplyr, ggplot2, posterior, hablar, 
               readr, sjlabelled, lme4, psych, brms, lavaan, janitor, data.table,
               WeightIt, CMAverse)
source('/Users/brandon/Dropbox/Projects/APPROX-CR Kaiser/src/merge_akls_mri_pet.R')
source("~/Dropbox/Research/Code/box_dir.R")
source("~/Dropbox/Research/Code/blom_transform.R")
SPPB <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/SPPB.csv")
LEAF <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/LEAF.csv")

n_draws <- 10 # how many times to randomly sample from the posterior distributions

options(max.print = 10000)

dat_merge

dat_adrc <- dat_merge %>%
  filter(study == "ADC") %>%
  mutate(id = parse_number(id)) %>%
  left_join(SPPB %>% 
              select(id = SubjectStudyID, wave = ClinAssessN, SCRTOT) %>%
              set_na(SCRTOT, na = c(-9, -7, -6)), by = c("id", "wave")) %>%
  left_join(LEAF %>%
              select(id = SubjectStudyID, wave = ClinAssessN, AG60RAREAD:AG60PAEXHV) %>%
              set_na(AG60RAREAD:AG60PAEXHV, na = c(-88, -9, -6)) %>%
              mutate(PA60 = AG60PAWKLT + AG60PAWKHV + AG60PAHSLT + AG60PAHSHV + AG60PAEXLT + AG60PAEXHV), by = c("id", "wave")) %>%
  mutate(female = case_when(gender == 2 ~ 1,
                            gender == 1 ~ 0,
                            TRUE ~ NA),
         age_70 = aget89_bl - 70,
         edu_12 = education - 12,
         ecog = (ecogmem + ecoglangsem + ecogvssp + ecogplan + ecogorg + ecogdivatt)/6,
         ecog01 = (ecog - 1)/3,
         ecog01 = case_when(ecog01 == 0 ~ .0001,
                            ecog01 == 1 ~ .9999,
                            TRUE ~ ecog01),
         ecog01r = 1 - ecog01,
         cdr01 = cdrsum/18,
         cdr01 = case_when(cdr01 == 0 ~ .0001,
                           cdr01 == 1 ~ .9999,
                           TRUE ~ cdr01),
         sppb01 = SCRTOT/16,
         sppb01 = case_when(sppb01 == 0 ~ .0001,
                            sppb01 == 1 ~ .9999,
                            TRUE ~ cdr01)) %>%
  select(id, time, aget89_bl, age_70, education, edu_12, female, cdrsum, cdr01, cdrglob, dxbl, study, wave, race, 
         unionsignature, vrmem, sem, exec, ecog, ecog01, ecog01r, sppb = SCRTOT, sppb01, AG60RAREAD:AG60PAEXHV, PA60) %>%
  arrange(id, time) %>%
  group_by(id) %>%
  fill(c(AG60RAREAD:AG60PAEXHV, PA60), .direction = "updown") %>%
  mutate(hasUS = case_when(any(!is.na(unionsignature)) ~ TRUE,
                           TRUE ~ FALSE),
         hasVRMEM = case_when(any(!is.na(vrmem)) ~ TRUE,
                              TRUE ~ FALSE),
         hasECOG = case_when(any(!is.na(ecog)) ~ TRUE,
                             TRUE ~ FALSE),
         hasSPPB = case_when(any(!is.na(sppb)) ~ TRUE,
                             TRUE ~ FALSE),
         over60 = case_when(aget89_bl > 60 ~ TRUE,
                            aget89_bl <= 60 ~ FALSE),
         firstSPPB = cumsum(!is.na(sppb)) == 1 & !is.na(sppb),
         firstECOG = cumsum(!is.na(ecog)) == 1 & !is.na(ecog),
         firstVRMEM = cumsum(!is.na(vrmem)) == 1 & !is.na(vrmem),
         firstUS = cumsum(!is.na(unionsignature)) == 1 & !is.na(unionsignature)) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(firstSPPBtime = if(firstSPPB) time else NA,
         firstECOGtime = if(firstECOG) time else NA,
         firstVRMEMtime = if(firstVRMEM) time else NA,
         firstUStime = if(firstUS) time else NA,
         firstSPPBwave = if(firstSPPB) wave else NA,
         firstECOGwave = if(firstECOG) wave else NA,
         firstVRMEMwave = if(firstVRMEM) wave else NA,
         firstUSwave = if(firstUS) wave else NA) %>%
  ungroup() %>%
  group_by(id) %>%
  fill(c(firstSPPBtime:firstUStime, firstSPPBwave:firstUSwave), .direction = "downup") %>%
  mutate(time_c_SPPB1 = time - firstSPPBtime,
         time_c_ECOG1 = time - firstECOGtime,
         time_c_VRMEM1 = time - firstVRMEMtime,
         time_c_US1 = time - firstUStime,
         wave_c_SPPB1 = wave - firstSPPBwave,
         wave_c_ECOG1 = wave - firstECOGwave,
         wave_c_VRMEM1 = wave - firstVRMEMwave,
         wave_c_US1 = wave - firstUSwave,
         wave_c_US_Tneg1 = lead(wave_c_US1),
         wave_c_US_Tpos1 = lag(wave_c_US1, 1),
         wave_c_US_Tpos2 = lag(wave_c_US1, 2),
         T0 = lead(time_c_US1),
         T1 = time_c_US1,
         T2 = lag(time_c_US1, 1)) %>%
  ungroup()

describe(dat_adrc)

bl_senas <- dat_adrc %>%
  filter(time_c_VRMEM1 == 0) %>%
  summarise(across(c(vrmem, sem, exec), mean_, .names = "{col}_m"),
            across(c(vrmem, sem, exec), sd_, .names = "{col}_sd"))

dat_adrc$vrmem_st <- (dat_adrc$vrmem - bl_senas$vrmem_m) / bl_senas$vrmem_sd
dat_adrc$exec_st <- (dat_adrc$exec - bl_senas$exec_m) / bl_senas$exec_sd
dat_adrc$sem_st <- (dat_adrc$sem - bl_senas$sem_m) / bl_senas$sem_sd

bl_us <- dat_adrc %>%
  filter(time_c_US1 == 0) %>%
  summarise(across(c(unionsignature), mean_, .names = "{col}_m"),
            across(c(unionsignature), sd_, .names = "{col}_sd"))

dat_adrc$unionsignature_st <- (dat_adrc$unionsignature - bl_us$unionsignature_m) / bl_us$unionsignature_sd


dat_adrc <- dat_adrc %>%
  group_by(id) %>%
  mutate(vrmem_st_bl = vrmem_st[which(!is.na(vrmem_st))[1]],
         exec_st_bl = exec_st[which(!is.na(exec_st))[1]],
         sem_st_bl = sem_st[which(!is.na(sem_st))[1]],
         unionsignature_st_bl = unionsignature_st[which(!is.na(unionsignature_st))[1]]) %>%
  ungroup() %>%
  mutate(vrmem_st_chg = vrmem_st - vrmem_st_bl,
         exec_st_chg = exec_st - exec_st_bl,
         sem_st_chg = sem_st - sem_st_bl,
         unionsignature_st_chg = unionsignature_st - unionsignature_st_bl) %>%
  filter(!race == "Native American")

data.frame(dat_adrc)

describe(dat_adrc)


# SPPB Intercept ----------------------------------------------------------
## Time = T0 

ggplot(dat_adrc, aes(x = T0, y = sppb01, group = id)) +
  geom_smooth(method = "lm", se = FALSE)

sppb_mod <- brm(sppb01 ~ T0 + (1 + T0 | id),
                data = dat_adrc,
                family = Beta(),
                init = 0,
                chains = 4,
                cores = 4,
                iter = 8000,
                backend = "cmdstanr",
                file = "Analysis/sppb_mod",
                file_refit = "on_change")

sppb_mod
pp_check(sppb_mod, ndraws = 200)
#conditional_effects(sppb_mod)


# Extract random intercepts
post_SPPB <- as_draws_df(sppb_mod) %>% 
  select(starts_with("r_id["))
SPPB_intercepts <- post_SPPB[, grepl("r_id\\[.*Intercept\\]", colnames(post_SPPB))]
colnames(SPPB_intercepts) <- paste0("id", parse_number(colnames(SPPB_intercepts)))

# Functional Reserve  ----------------------------------------------------------
## Time = T1

ecog_mod <- brm(ecog01r ~ T1 + (1 + T1 | id), # reversed scale so higher ecog scores are better
                data = dat_adrc,
                family = Beta(),
                init = 0,
                chains = 4,
                cores = 4,
                iter = 8000,
                backend = "cmdstanr",
                file = "Analysis/ecog_mod",
                file_refit = "on_change")

ecog_mod
pp_check(ecog_mod)
#conditional_effects(ecog_mod)

# Extract random intercepts
post_ECOG <- as_draws_df(ecog_mod) %>% 
  select(starts_with("r_id["))
ECOG_intercepts <- post_ECOG[, grepl("r_id\\[.*Intercept\\]", colnames(post_ECOG))]
colnames(ECOG_intercepts) <- paste0("id", parse_number(colnames(ECOG_intercepts)))



vrmem_T1_int_mod <- brm(vrmem_st ~ T1 + (1 + T1 | id),
                        data = dat_adrc,
                        init = 0,
                        chains = 4,
                        cores = 4,
                        iter = 8000,
                        backend = "cmdstanr",
                        file = "Analysis/vrmem_T1_int_mod",
                        file_refit = "on_change")

vrmem_T1_int_mod
pp_check(vrmem_T1_int_mod, ndraws = 200)
#conditional_effects(vrmem_T1_int_mod)

# Extract random intercepts
post_VRMEM <- as_draws_df(vrmem_T1_int_mod) %>% 
  select(starts_with("r_id["))
VRMEM_intercepts <- post_VRMEM[, grepl("r_id\\[.*Intercept\\]", colnames(post_VRMEM))]
colnames(VRMEM_intercepts) <- paste0("id", parse_number(colnames(VRMEM_intercepts)))


exec_T1_int_mod <- brm(exec_st ~ T1 + (1 + T1 | id),
                       data = dat_adrc,
                       init = 0,
                       chains = 4,
                       cores = 4,
                       iter = 8000,
                       backend = "cmdstanr",
                       file = "Analysis/exec_T1_int_mod",
                       file_refit = "on_change")

exec_T1_int_mod
pp_check(exec_T1_int_mod, ndraws = 200)
#conditional_effects(exec_T1_int_mod)

# Extract random intercepts
post_EXEC <- as_draws_df(exec_T1_int_mod) %>% 
  select(starts_with("r_id["))
EXEC_intercepts <- post_EXEC[, grepl("r_id\\[.*Intercept\\]", colnames(post_EXEC))]
colnames(EXEC_intercepts) <- paste0("id", parse_number(colnames(EXEC_intercepts)))


sem_T1_int_mod <- brm(sem_st ~ T1 + (1 + T1 | id),
                      data = dat_adrc,
                      init = 0,
                      chains = 4,
                      cores = 4,
                      iter = 8000,
                      backend = "cmdstanr",
                      file = "Analysis/sem_T1_int_mod",
                      file_refit = "on_change")

sem_T1_int_mod
pp_check(sem_T1_int_mod, ndraws = 200)
#conditional_effects(sem_T1_int_mod)

# Extract random intercepts
post_SEM <- as_draws_df(sem_T1_int_mod) %>% 
  select(starts_with("r_id["))
SEM_intercepts <- post_SEM[, grepl("r_id\\[.*Intercept\\]", colnames(post_SEM))]
colnames(SEM_intercepts) <- paste0("id", parse_number(colnames(SEM_intercepts)))




us_T0_int_mod <- brm(unionsignature_st ~ T0 + (1 + T0 | id),
                     data = dat_adrc,
                     init = 0,
                     chains = 4,
                     cores = 4,
                     iter = 8000,
                     backend = "cmdstanr",
                     file = "Analysis/us_T0_int_mod",
                     file_refit = "on_change")

us_T0_int_mod
pp_check(us_T0_int_mod, ndraws = 200)
#conditional_effects(us_T0_int_mod)


# Extract random intercepts
post_US0 <- as_draws_df(us_T0_int_mod) %>% 
  select(starts_with("r_id["))
US0_intercepts <- post_US0[, grepl("r_id\\[.*Intercept\\]", colnames(post_US0))]
colnames(US0_intercepts) <- paste0("id", parse_number(colnames(US0_intercepts)))




us_T1_int_mod <- brm(unionsignature_st ~ T1 + (1 + T1 | id),
                     data = dat_adrc,
                     init = 0,
                     chains = 4,
                     cores = 4,
                     iter = 8000,
                     backend = "cmdstanr",
                     file = "Analysis/us_T1_int_mod",
                     file_refit = "on_change")

us_T1_int_mod
pp_check(us_T1_int_mod, ndraws = 200)
#conditional_effects(us_T1_int_mod)

# Extract random intercepts
post_US <- as_draws_df(us_T1_int_mod) %>% 
  select(starts_with("r_id["))
US_intercepts <- post_US[, grepl("r_id\\[.*Intercept\\]", colnames(post_US))]
colnames(US_intercepts) <- paste0("id", parse_number(colnames(US_intercepts)))


dat_adrc_1_bl <- dat_adrc %>%
  filter(T1 == 0)

dat_adrc_1_bl %>%
  get_dupes(id)



df_list <- vector("list", n_draws)

ids <- unique(dat_adrc_1_bl$id)

set.seed(90210)
for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- ECOG_intercepts[sample(1:nrow(ECOG_intercepts), 1), ] %>%
    t() %>%
    data.frame() %>%
    rename(ECog_Int_T1 = .data$.) %>%
    mutate(id = rownames(.)) %>%
    left_join(VRMEM_intercepts[sample(1:nrow(VRMEM_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("VRMEM_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(EXEC_intercepts[sample(1:nrow(EXEC_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("EXEC_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(SEM_intercepts[sample(1:nrow(SEM_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("SEM_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US_intercepts[sample(1:nrow(US_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("US_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US0_intercepts[sample(1:nrow(US0_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("US_Int_T0") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id),
           across(c(ECog_Int_T1, VRMEM_Int_T1, EXEC_Int_T1, SEM_Int_T1, US_Int_T1, US_Int_T0), blom_transform, .names = "{.col}_blom"))
  
  # Merge with original dataset
  df_list[[i]] <- dat_adrc_1_bl %>% left_join(draw_df, by = "id")
}



fr_mod <- brm_multiple(ECog_Int_T1_blom ~ age_70 + edu_12 + female + race + VRMEM_Int_T1_blom + EXEC_Int_T1_blom + SEM_Int_T1_blom + US_Int_T1_blom,
              data = df_list,
              chains = 4,
              cores = 4,
              iter = 8000,
              file = "Analysis/fr_mod",
              file_refit = "always")

fr_mod
pp_check(fr_mod, ndraws = 200)

FR_draws <- sapply(df_list, \(x) residuals(fr_mod, newdata = x, type = "ordinary", summary = FALSE) %>%
  data.frame() %>%
    magrittr::set_names(paste0("id", dat_adrc_1_bl$id)),
  simplify = FALSE) %>%
  rbindlist()


# Cognitive Reserve  ----------------------------------------------------------
## Time = T1

cr_mod <- brm_multiple(VRMEM_Int_T1_blom ~ age_70 + edu_12 + female + race + US_Int_T1_blom,
              data = df_list,
              chains = 4,
              cores = 4,
              file = "Analysis/cr_mod",
              file_refit = "always")

cr_mod
pp_check(cr_mod, ndraws = 200)

CR_draws <- sapply(df_list, \(x) residuals(cr_mod, newdata = x, type = "ordinary", summary = FALSE) %>%
                     data.frame() %>%
                     magrittr::set_names(paste0("id", dat_adrc_1_bl$id)),
                   simplify = FALSE) %>%
  rbindlist()

# Mediation Analysis ------------------------------------------------------

## Functional Reserve ------------------------------------------------------


dat_adrc_use <- dat_adrc %>%
  select(id, age_70, edu_12, female, race, cdr01, T2, PA60)


df_list <- vector("list", n_draws)

ids <- unique(dat_adrc_use$id)


colnames(SPPB_intercepts)
colnames(FR_draws)
colnames(CR_draws)

set.seed(90210)
for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- SPPB_intercepts[sample(1:nrow(SPPB_intercepts), 1), ] %>%
    t() %>%
    data.frame() %>%
    rename(SPPBInt = .data$.) %>%
    mutate(id = rownames(.)) %>%
    left_join(FR_draws[sample(1:nrow(FR_draws), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("FR") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(CR_draws[sample(1:nrow(CR_draws), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("CR") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(VRMEM_intercepts[sample(1:nrow(VRMEM_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("VRMEM_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(EXEC_intercepts[sample(1:nrow(EXEC_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("EXEC_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(SEM_intercepts[sample(1:nrow(SEM_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("SEM_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(ECOG_intercepts[sample(1:nrow(ECOG_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("ECog_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US_intercepts[sample(1:nrow(US_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("US_Int_T1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id),
           across(c(ECog_Int_T1, VRMEM_Int_T1, EXEC_Int_T1, SEM_Int_T1, US_Int_T1), blom_transform, .names = "{.col}_blom"))
  
  # Merge with original dataset
  df_list[[i]] <- dat_adrc_use %>% left_join(draw_df, by = "id")
}




med_mod_par1 <- bf(FR ~ SPPBInt) + 
  bf(CR ~ SPPBInt) +
  bf(cdr01 ~ T2*(SPPBInt + SPPBInt * FR + SPPBInt * CR + age_70 + edu_12 + female + race) + (1 + T2 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals









med_mod_fr1 <- bf(SPPBInt ~ PA60 + age_70 + edu_12 + female + race) + 
  bf(FR ~ SPPBInt + PA60) +
  bf(cdr01 ~ T2*(PA60 * SPPBInt + SPPBInt * FR + age_70 + edu_12 + female + race) + (1 + T2 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals



test_med_fr <- brm(med_mod_fr1,
                   data = df_list[[1]],
                   backend = "cmdstanr",
                   chains = 4,
                   cores = 4,
                   init = 0,
                   file = "Analysis/test_med_fr",
                   file_refit = "on_change")

summarize_mediation(test_med_fr)

used_data_fr <- test_med_fr$data %>%
  select(-SPPBInt, -FR)

df_list <- sapply(df_list, \(x) x %>%
                    mutate(included = case_when(id %in% unique(test_med_fr$data$id) ~ 1,
                                                TRUE ~ 0)),
                  simplify = FALSE)

ppt_xmc <- df_list[[1]] |>
  distinct(id, age_70, edu_12, female, race, PA60, SPPBInt, FR, CR, included)

get_dupes(ppt_xmc, id)

fr_selection_wts <- weightit(included ~ age_70 + edu_12 + female + race, 
                             data = ppt_xmc, stabilize = TRUE, missing = "saem")

ppt_xmc$fr_s_wt <- fr_selection_wts$weights

ppt_xmc <- ppt_xmc %>% 
  filter(included == 1)

fr_x_wts <- weightit(PA60 ~ age_70 + edu_12 + female + race, 
                     data = ppt_xmc, stabilize = TRUE, missing = "saem")

ppt_xmc$fr_x_wt <- fr_x_wts$weights

fr_m1_wts <- weightit(SPPBInt ~ PA60 + age_70 + edu_12 + female + race, 
                      data = ppt_xmc, stabilize = TRUE, missing = "saem")

ppt_xmc$fr_m1_wt <- fr_m1_wts$weights

fr_m2_wts <- weightit(FR ~ PA60 + SPPBInt + age_70 + edu_12 + female + race, 
                      data = ppt_xmc, stabilize = TRUE, missing = "saem")

ppt_xmc$fr_m2_wt <- fr_m2_wts$weights

ppt_xmc$wt <- ppt_xmc$fr_s_wt * ppt_xmc$fr_x_wt * ppt_xmc$fr_m1_wt * ppt_xmc$fr_m2_wt

used_data_fr <- used_data_fr %>%
  left_join(ppt_xmc %>% select(id, wt), by = "id")



df_list <- vector("list", n_draws)

ids <- unique(ppt_xmc$id)

set.seed(90210)
for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- SPPB_intercepts[sample(1:nrow(SPPB_intercepts), 1), ] %>%
    t() %>%
    data.frame() %>%
    rename(SPPBInt = .data$.) %>%
    mutate(id = rownames(.)) %>%
    left_join(FR_draws[sample(1:nrow(FR_draws), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("FR") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(CR_draws[sample(1:nrow(CR_draws), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("CR") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id))
  
  # Merge with original dataset
  df_list[[i]] <- used_data_fr %>% left_join(draw_df, by = "id")
}

df_list[[1]] 

describe(df_list[[1]] )

med_mod_fr2 <- bf(SPPBInt | resp_weights(wt) ~ PA60 + age_70 + edu_12 + female + race) + 
  bf(FR | resp_weights(wt) ~ SPPBInt + PA60) +
  bf(cdr01 | resp_weights(wt) ~ T2*(PA60 * SPPBInt + SPPBInt * FR + age_70 + edu_12 + female + race) + (1 + T2 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals

test_med_fr2 <- brm(med_mod_fr1,
                    data = df_list[[1]],
                    backend = "cmdstanr",
                    chains = 4,
                    cores = 4,
                    init = 0,
                    file = "Analysis/test_med_fr2",
                    file_refit = "on_change")
test_med_fr2
pp_check(test_med_fr2, resp = "cdr01", ndraws = 200)
#conditional_effects(test_med_fr2, resp = "cdr01")

summarize_mediation(test_med_fr2)


med_model_fr <- brm_multiple(med_mod_fr1,
                             data = df_list,
                             chains = 4,
                             cores = 4,
                             iter = 4000,
                             init = 0,
                             file = "Analysis/med_model_fr",
                             file_refit = "always")

med_model_fr

summarize_mediation(med_model_fr)


## Cognitive Reserve ------------------------------------------------------



med_mod_cr2 <- bf(SPPBInt | resp_weights(wt) ~ PA60 + age_70 + edu_12 + female + race) + 
  bf(CR | resp_weights(wt) ~ SPPBInt + PA60) +
  bf(cdr01 | resp_weights(wt) ~ T2*(PA60 * SPPBInt + SPPBInt * CR + age_70 + edu_12 + female + race) + (1 + T2 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals


med_model_cr <- brm_multiple(med_mod_cr2,
                             data = df_list,
                             chains = 4,
                             cores = 4,
                             iter = 4000,
                             init = 0,
                             file = "Analysis/med_model_cr")

med_model_cr
post_cr <- as_draws_df(med_model_cr)
summarize_mediation(med_model_cr, M2 = "CR")

a1_cr <- post_cr$b_SPPBInt_PA60 # X -> M1
a2_cr  <- post_cr$b_CR_PA60        # X -> M2
d12_cr <- post_cr$b_CR_SPPBInt       # M1 -> M2

b1_cr  <- post_cr$b_cdr01_SPPBInt        # M1 -> Y
b2_cr  <- post_cr$b_cdr01_CR        # M2 -> Y

cprime_cr <- post_cr$b_cdr01_PA60     # direct X -> Y

ind_X_M1_Y_cr <- a1_cr * b1_cr
ind_X_M2_Y_cr <- a2_cr * b2_cr
ind_X_M1_M2_cr <- a1_cr * d12_cr
ind_X_M1_M2_Y_cr <- a1_cr * d12_cr * b2_cr

total_indirect_cr <-
  ind_X_M1_Y_cr +
  ind_X_M2_Y_cr +
  ind_X_M1_M2_Y_cr

direct_cr <- cprime_cr
total_cr  <- direct_cr + total_indirect_cr

bind_rows(
  ind_X_M1_Y     = summarize_med(ind_X_M1_Y_cr),
  ind_X_M2_Y     = summarize_med(ind_X_M2_Y_cr),
  ind_X_M1_M2     = summarize_med(ind_X_M1_M2_cr),
  ind_X_M1_M2_Y  = summarize_med(ind_X_M1_M2_Y_cr),
  total_indirect = summarize_med(total_indirect_cr),
  direct         = summarize_med(direct_cr),
  total          = summarize_med(total_cr),
  .id = "effect"
)

