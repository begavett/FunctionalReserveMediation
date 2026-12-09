pacman::p_load(brms, performance, tidyr, dplyr, ggplot2, posterior, hablar, 
               readr, sjlabelled, lme4, psych, brms, lavaan, janitor, data.table,
               WeightIt, posterior, broom.mixed, officer, readxl)
source('/Users/brandon/Dropbox/Projects/APPROX-CR Kaiser/src/merge_akls_mri_pet.R')
source("~/Dropbox/Research/Code/box_dir.R")
source("~/Dropbox/Research/Code/blom_transform.R")
source("src/summarize_mediation.R")
source("src/helper.R")
SPPB <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/SPPB.csv")
LEAF <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/LEAF.csv")
APOE <- read_csv("~/Dropbox/Projects/charlie-amyloid-hippo/ADRC BWH MRI Syn SENAS 092424.csv")
ncrad <- read_excel("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/NCRAD_ADC_APOE.xlsx") %>%
  mutate(e4 = case_when(apoe %in% c(2, 4, 5) ~ 1,
                        apoe %in% c(1, 3, 6) ~ 0))
# ncrad %>% filter(adcid %in% missing_apoe)
# APOE %>% filter(`ADC_ID of ADRC BWH APOE MRI 072923` %in% missing_apoe)

n_draws <- 100 # how many times to randomly sample from the posterior distributions of US, SENAS, and ECog intercepts
# this establishes the number of "imputed" data sets run in the full analytic model, which are then pooled by brms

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
         age70 = aget89_bl - 70,
         edu12 = education - 12,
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
  select(id, time, aget89_bl, age70, education, edu12, female, cdrsum, cdr01, cdrglob, dxbl, dx, study, wave, race, 
         unionsignature, us_adj_fs, vrmem, sem, exec, ecog, ecog01, ecog01r, sppb = SCRTOT, sppb01, AG60RAREAD:AG60PAEXHV, PA60) %>%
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
         T0 = time_c_US1, # Union Signature intercept
         T1 = lag(time_c_US1, 1), # SENAS intercepts
         T2 = lag(time_c_US1, 2), # ECog intercept
         T3 = lag(time_c_US1, 3)) %>% # CDR intercept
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
  summarise(across(c(us_adj_fs), mean_, .names = "{col}_m"),
            across(c(us_adj_fs), sd_, .names = "{col}_sd"))

dat_adrc$unionsignature_st <- (dat_adrc$us_adj_fs - bl_us$us_adj_fs_m) / bl_us$us_adj_fs_sd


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

saveRDS(dat_adrc, "Data/dat_adrc.Rds")

# Random Intercepts for Union Signature @T0, SENAS @T1, and ECog @T2  ------------------------------------------------------------------


allint_int_mod <- brm(bf(mvbind(vrmem_st, exec_st, sem_st) ~ T1 + (1 + T1 | p | id)) +
                        bf(unionsignature_st ~ T0 + (1 + T0 | p | id)) +
                        bf(ecog01r ~ T2 + (1 + T2 | p | id), family = Beta()) + 
                        bf(cdr01 ~ T3 + (1 + T3 | p | id), family = Beta()) + 
                        set_rescor(rescor = FALSE),
                      data = dat_adrc,
                      init = 0,
                      chains = 4,
                      cores = 4,
                      iter = 8000,
                      backend = "cmdstanr",
                      file = "Analysis/allint_int_mod4",
                      file_refit = "on_change")

allint_int_mod$data %>% 
  select(id, T0, T1, T2, T3, vrmem_st, exec_st, sem_st, unionsignature_st, ecog01r, cdr01)

dat_adrc %>% 
  select(id, time, T0, T1, T2, T3, vrmem_st, exec_st, sem_st, unionsignature_st, ecog01r, cdr01)

allint_int_mod2 <- brm(bf(mvbind(vrmem_st, exec_st, sem_st) ~ T1 + (1 + T1 | p | id)) +
                        bf(unionsignature_st ~ T0 + (1 + T0 | p | id)) +
                        bf(ecog01r ~ T2 + (1 + T2 | p | id), family = Beta()) + 
                        bf(cdr01 ~ T3 + (1 + T3 | p | id), family = Beta()) + 
                        set_rescor(rescor = FALSE),
                      data = dat_adrc,
                      init = 0,
                      chains = 4,
                      cores = 4,
                      iter = 8000,
                      backend = "cmdstanr",
                      file = "Analysis/allint_int_mod4",
                      file_refit = "on_change")

allint_int_mod <- add_criterion(allint_int_mod, "loo")

allint_int_mod
pp_check(allint_int_mod, ndraws = 200, resp = "vrmemst")
pp_check(allint_int_mod, ndraws = 200, resp = "execst")
pp_check(allint_int_mod, ndraws = 200, resp = "semst")
pp_check(allint_int_mod, ndraws = 200, resp = "unionsignaturest")
pp_check(allint_int_mod, ndraws = 200, resp = "ecog01r")
pp_check(allint_int_mod, ndraws = 200, resp = "cdr01")

# Extract random intercepts
post_US0 <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__unionsignaturest["))
US0_intercepts <- post_US0[, grepl("r_id__unionsignaturest\\[.*Intercept\\]", colnames(post_US0))]
colnames(US0_intercepts) <- paste0("id", parse_number(colnames(US0_intercepts)))

US0_slopes <- post_US0[, grepl("r_id__unionsignaturest\\[.*T0\\]", colnames(post_US0))]
colnames(US0_slopes) <- paste0("id", parse_number(colnames(US0_slopes)))

# Extract random intercepts
post_VRMEM <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__vrmemst["))
VRMEM_intercepts <- post_VRMEM[, grepl("r_id__vrmemst\\[.*Intercept\\]", colnames(post_VRMEM))]
colnames(VRMEM_intercepts) <- paste0("id", parse_number(colnames(VRMEM_intercepts)))

# Extract random intercepts
post_EXEC <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__execst["))
EXEC_intercepts <- post_EXEC[, grepl("r_id__execst\\[.*Intercept\\]", colnames(post_EXEC))]
colnames(EXEC_intercepts) <- paste0("id", parse_number(colnames(EXEC_intercepts)))

# Extract random intercepts
post_SEM <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__semst["))
SEM_intercepts <- post_SEM[, grepl("r_id__semst\\[.*Intercept\\]", colnames(post_SEM))]
colnames(SEM_intercepts) <- paste0("id", parse_number(colnames(SEM_intercepts)))


# Extract random intercepts
post_ECOG <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__ecog01r["))
ECOG_intercepts <- post_ECOG[, grepl("r_id__ecog01r\\[.*Intercept\\]", colnames(post_ECOG))]
colnames(ECOG_intercepts) <- paste0("id", parse_number(colnames(ECOG_intercepts) %>% gsub("ecog01r", "ecog", .)))


# Extract random intercepts
post_CDR <- as_draws_df(allint_int_mod) %>% 
  select(starts_with("r_id__cdr01["))
CDR_intercepts <- post_CDR[, grepl("r_id__cdr01\\[.*Intercept\\]", colnames(post_CDR))]
colnames(CDR_intercepts) <- paste0("id", parse_number(colnames(CDR_intercepts) %>% gsub("cdr01", "cdr", .)))

CDR_intercepts[1,] %>% t() %>% .[,1] %>% hist()

# Mediation Analysis ------------------------------------------------------

senas_t0 <- dat_adrc %>%
  filter(T0 == 0) %>%
  select(id, vrmem, exec) %>%
  mutate(VMEFT0 = rowMeans(across(c(vrmem, exec)), na.rm = FALSE),
         across(VMEFT0, blom_transform, .names = "{.col}blom")) %>%
  select(id, VMEFT0blom)

ecog_t0 <- dat_adrc %>%
  filter(T0 == 0) %>%
  select(id, ecog01r) %>%
  mutate(ECogT0blom = blom_transform(ecog01r)) %>%
  select(id, ECogT0blom)

cdr_t0 <- dat_adrc %>%
  filter(T0 == 0) %>%
  select(id, cdrT0 = cdr01) %>%
  mutate(CDRT0blom = blom_transform(cdrT0)) %>%
  select(id, cdrT0, CDRT0blom)

dat_adrc_use <- dat_adrc %>%
  mutate(cdrsum36 = cdrsum*2) %>%
  select(id, age70, edu12, female, race, cdr01, cdrsum36, time, T0, T1, T2, T3) %>%
  left_join(ncrad %>%
              select(id = adcid, e4) %>%
              distinct(), by = "id") %>%
  left_join(senas_t0, by = "id") %>%
  left_join(ecog_t0, by = "id") %>%
  left_join(cdr_t0, by = "id") %>%
  group_by(id) %>%
  mutate(T1int = T1[T0 == 0],
         T2int = T2[T0 == 0])


df_list <- vector("list", n_draws)

ids <- unique(dat_adrc_use$id)



set.seed(90210)
ran_draws <- sample(1:nrow(ECOG_intercepts), n_draws)

for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- VRMEM_intercepts[ran_draws[i], ] %>%
    data.frame() %>%
    t() %>%
    data.frame() %>%
    magrittr::set_names("VRMEMIntT1") %>%
    mutate(id = rownames(.)) %>%
    left_join(EXEC_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("EXECIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(SEM_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("SEMIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(ECOG_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("ECogIntT2") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(CDR_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("CDRIntT3") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US0_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("USIntT0") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US0_slopes[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("USSlope") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id),
           CogIntT1 = rowMeans(across(c(VRMEMIntT1, EXECIntT1, SEMIntT1)), na.rm = FALSE),
           VMEFIntT1 = rowMeans(across(c(VRMEMIntT1, EXECIntT1)), na.rm = FALSE),
           across(c(ECogIntT2, VRMEMIntT1, EXECIntT1, SEMIntT1, CogIntT1, VMEFIntT1, USIntT0, USSlope, CDRIntT3), blom_transform, .names = "{.col}blom"))
  
  # Merge with original dataset
  df_list[[i]] <- dat_adrc_use %>% left_join(draw_df, by = "id") # %>%
    # filter(T3 == 0)
}

df_list[[1]] %>% psych::describe()

rbindlist(df_list, idcol = "draw") %>%
  distinct(id, draw, .keep_all = TRUE) %>%
  select(ECogIntT2blom:USSlopeblom, CDRIntT3blom) %>%
  cor(use = "pairwise")

med_mod <- bf(VMEFIntT1blom | mi() ~ mi(USIntT0blom)*(mi(ECogT0blom) +  mi(VMEFT0blom)) +
                age70 + edu12 + female + race + e4) + 
  
  bf(ECogIntT2blom | mi() ~ mi(USIntT0blom)*(mi(ECogT0blom) +  mi(VMEFT0blom)) + 
       mi(VMEFIntT1blom) +
       age70 + edu12 + female + race + e4) +
  
  bf(cdr01 | mi() ~ mi(CDRT0blom) + 
       
       mi(USIntT0blom)*(mi(ECogT0blom) +  mi(VMEFT0blom)) +
       
       mi(VMEFIntT1blom) + mi(ECogIntT2blom) +

          T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id), family = Beta()) +
  
  bf(VMEFT0blom | mi() ~ age70 + edu12 + female + race + e4) +
  bf(ECogT0blom | mi() ~ age70 + edu12 + female + race + e4) +
  bf(CDRT0blom | mi() ~ age70 + edu12 + female + race + e4) +
  bf(USIntT0blom | mi() ~ age70 + edu12 + female + race + e4) +
  
  set_rescor(FALSE)

magick::image_read("Manuscript/Figures/Figure1.png")

# Test with one posterior draw -------------------------------------------------------

test_med <- brm(med_mod,
                data = df_list[[1]],
                backend = "cmdstanr",
                chains = 4,
                cores = 4,
                init = 0,
                iter = 4000,
                thin = 10,
                file = "Analysis/test_med",
                file_refit = "on_change")

brms_med_fit <- test_med
brms_med_fit


ddf <- as_draws_df(brms_med_fit)


pp_check(brms_med_fit, ndraws = 200, resp = "cdr01")
pp_check(brms_med_fit, ndraws = 200, resp = "VMEFIntT1blom")
pp_check(brms_med_fit, ndraws = 200, resp = "ECogIntT2blom")

# Cognitive reserve effects on CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "USIntT0blom:VMEFIntT1blom", 
                    conditions = data.frame(ECogIntT2blom = 0,
                                            e4 = 0,
                                            female = 0,
                                            edu12 = 0,
                                            age70 = 0),
                    resp = "cdr01",
                    int_conditions = list(
                      VMEFIntT1blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = effect2__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = effect2__), linewidth = 1.5) +
  theme_bw() +
  xlab("Union Signature Intercept @ T0") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "SENAS Intercept @ T1", palette = "Dark2") +
  scale_fill_brewer(name = "SENAS Intercept @ T1", palette = "Set2") +
  #ylim(0, 1) +
  theme(legend.position = "bottom")

# Functional reserve moderation of VRMEM on CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "VMEFIntT1blom:ECogIntT2blom", 
                    resp = "cdr01",
                    int_conditions = list(
                      ECogIntT2blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = VMEFIntT1blom, y = estimate__, fill = factor(ECogIntT2blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(ECogIntT2blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("SENAS Intercept @ T1") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "ECog Intercept @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "ECog Intercept @ T2", palette = "Set2") +
  # ylim(0, 1) +
  theme(legend.position = "bottom")


# Functional reserve moderation of US CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "USIntT0blom:ECogIntT2blom", 
                    resp = "cdr01",
                    int_conditions = list(
                      ECogIntT2blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = factor(ECogIntT2blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(ECogIntT2blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("Union Signature Intercept @ T0") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "ECog Intercept @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "ECog Intercept @ T2", palette = "Set2") +
  # ylim(0, 1) +
  theme(legend.position = "bottom")



conditional_effects(brms_med_fit, effect = "USIntT0blom", resp = "cdr01", 
                    conditions = data.frame(age70 = 0,
                                            edu12 = 0,
                                            female = 0,
                                            race = "Asian",
                                            e4 = 0),
                    int_conditions = list(USIntT0blom = 1))[[1]]

brms_med_fit$data %>%
  filter(T3 == 0) %>%
  left_join(dat_adrc %>%
              filter(T3 == 0) %>%
              select(id, dxbl),
            by = "id") %>%
  describeBy(group = .$dxbl)

brms_med_fit$data %>%
  filter(T3 == 0) %>%
  left_join(dat_adrc %>%
              filter(T3 == 0) %>%
              select(id, dxbl),
            by = "id") %>%
  group_by(dxbl) %>%
  count(race)

# Choose a reference covariate profile (or average over observed W later)
cn_ref <- data.frame(
  age70  = 3.54,
  edu12  = 1.82,
  female = 1,
  race   = "White",
  e4     = 0,
  VMEFT0blom_nat = 0.52,
  ECogT0blom_nat = 0.38,
  CDRT0blom = -0.45,
  #USSlopeblom = 0,
  id     = NA   # exclude REs
)

mci_ref <- data.frame(
  age70  = 5.69,
  edu12  = 2.53,
  female = 1,
  race   = "White",
  e4     = 1,
  VMEFT0blom_nat = -0.45,
  ECogT0blom_nat = -0.31,
  CDRT0blom = 0.37,
  #USSlopeblom = 0,
  id     = NA   # exclude REs
)


dem_ref <- data.frame(
  age70  = 9.31,
  edu12  = 0.31,
  female = 0,
  race   = "White",
  e4     = 0,
  VMEFT0blom_nat = -0.78,
  ECogT0blom_nat = -1.03,
  CDRT0blom = 1.32,
  #USSlopeblom = 0,
  id     = NA   # exclude REs
)

test_summary_cn_nat <- causal_mediation_summary(brms_model = brms_med_fit, # fitted brms model
                                         W_ref = cn_ref, # reference covariate data frame
                                         a0 = 0.37, # value of A (union signature)
                                         a1 = -0.63, # counterfactual value of A (union signature)
                                         CRFR = expand.grid(CR = c(-1, 0, 1), FR = c(-1, 0, 1)), # manipulate cognitive and functional reserve at baseline by adding 1 to natural VMEFT0blom_nat and/or ECOGT0blom_nat in W
                                         draw_n = 100, # how many draws from the model posterior? (slow)
                                         scaling_fct = 18 # rescale Y? (can be used to put 0-1 values on 0-18 scale)
)
saveRDS(test_summary_cn_nat, "Analysis/test_summary_cn_nat.Rds")
test_summary_cn_nat$med_results %>%
  filter(CR == 0, FR == 0)
test_summary_cn_nat$med_results %>%
  mutate(Effect = fct_inorder(Effect)) %>%
  ggplot(aes(x = CR, y = Median, colour = factor(FR))) +
  geom_point() +
  geom_line() +
  facet_wrap(~Effect)
test_summary_cn_nat$effect_draws$CR0_FR0$TE

test_summary_mci_nat <- causal_mediation_summary(brms_model = brms_med_fit, # fitted brms model
                                            W_ref = mci_ref, # reference covariate data frame
                                            a0 = -0.63, # value of A (union signature)
                                            a1 = -1.63, # counterfactual value of A (union signature)
                                            CRFR = expand.grid(CR = c(-1, 0, 1), FR = c(-1, 0, 1)), # manipulate cognitive and functional reserve at baseline by adding 1 to natural VMEFT0blom_nat and/or ECOGT0blom_nat in W
                                            draw_n = 100, # how many draws from the model posterior? (slow)
                                            scaling_fct = 18 # rescale Y? (can be used to put 0-1 values on 0-18 scale)
)
saveRDS(test_summary_mci_nat, "Analysis/test_summary_mci_nat.Rds")
test_summary_mci_nat$med_results %>%
  filter(CR == 0, FR == 1)

test_summary_dem_nat <- causal_mediation_summary(brms_model = brms_med_fit, # fitted brms model
                                            W_ref = dem_ref, # reference covariate data frame
                                            a0 = -1.50, # value of A (union signature)
                                            a1 = -2.50, # counterfactual value of A (union signature)
                                            CRFR = expand.grid(CR = c(-1, 0, 1), FR = c(-1, 0, 1)), # manipulate cognitive and functional reserve at baseline by adding 1 to natural VMEFT0blom_nat and/or ECOGT0blom_nat in W
                                            draw_n = 100, # how many draws from the model posterior? (slow)
                                            scaling_fct = 18 # rescale Y? (can be used to put 0-1 values on 0-18 scale)
)
saveRDS(test_summary_dem_nat, "Analysis/test_summary_dem_nat.Rds")
test_summary_dem_nat$med_results %>%
  filter(CR == 0, FR == 0)

(test_summary_mci_nat$effect_draws$CR1_FR0$TE - test_summary_cn_nat$effect_draws$CR1_FR0$TE) %>%
  quantile(c(.025, .5, .975))

(test_summary_dem_nat$effect_draws$CR1_FR0$TE - test_summary_mci_nat$effect_draws$CR1_FR0$TE) %>%
  quantile(c(.025, .5, .975))

(test_summary_mci_nat$effect_draws$CR1_FR1$TE - test_summary_cn_nat$effect_draws$CR1_FR1$TE) %>%
  quantile(c(.025, .5, .975))

(test_summary_dem_nat$effect_draws$CR1_FR1$TE - test_summary_mci_nat$effect_draws$CR1_FR1$TE) %>%
  quantile(c(.025, .5, .975))



# Summarize
test_summary_cn_nat$med_results %>%
  select(Effect:Hi95, -Time) %>%
  set_names(c("Effect", "CN_Mdn", "CN_Low95", "CN_Hi95")) %>%
  bind_cols(test_summary_mci_nat$med_results %>%
              select(Median:Hi95) %>%
              set_names(c("MCI_Mdn", "MCI_Low95", "MCI_Hi95"))) %>%
  bind_cols(test_summary_dem_nat$med_results %>%
              select(Median:Hi95) %>%
              set_names(c("DEM_Mdn", "DEM_Low95", "DEM_Hi95")))


# Natural
test_summary_cn_nat$med_results %>%
  select(Effect:Hi95, -Time) %>%
  mutate(Ref = "CN",
         CR = 0,
         FR = 0) %>%
  bind_rows(test_summary_mci_nat$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "MCI",
                     CR = 0,
                     FR = 0)) %>%
  bind_rows(test_summary_dem_nat$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "Dementia",
                     CR = 0,
                     FR = 0)) %>%
  # CR = 1, FR = 0
  bind_rows(test_summary_cn_cr1$med_results %>%
              select(Effect:Hi95, -Time) %>%
              mutate(Ref = "CN",
                     CR = 1,
                     FR = 0)) %>%
  bind_rows(test_summary_mci_cr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "MCI",
                     CR = 1,
                     FR = 0)) %>%
  bind_rows(test_summary_dem_cr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "Dementia",
                     CR = 1,
                     FR = 0)) %>%
  # CR = 0, FR = 1
  bind_rows(test_summary_cn_fr1$med_results %>%
              select(Effect:Hi95, -Time) %>%
              mutate(Ref = "CN",
                     CR = 0,
                     FR = 1)) %>%
  bind_rows(test_summary_mci_fr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "MCI",
                     CR = 0,
                     FR = 1)) %>%
  bind_rows(test_summary_dem_fr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "Dementia",
                     CR = 0,
                     FR = 1)) %>%
  # CR = 1, FR = 1
  bind_rows(test_summary_cn_cr1fr1$med_results %>%
              select(Effect:Hi95, -Time) %>%
              mutate(Ref = "CN",
                     CR = 1,
                     FR = 1)) %>%
  bind_rows(test_summary_mci_cr1fr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "MCI",
                     CR = 1,
                     FR = 1)) %>%
  bind_rows(test_summary_dem_cr1fr1$med_results %>%
              select(Effect, Median:Hi95) %>%
              mutate(Ref = "Dementia",
                     CR = 1,
                     FR = 1)) %>%
  mutate(Ref = fct_inorder(Ref),
         Effect = fct_inorder(Effect),
         FR = factor(FR, levels = 0:1)) %>%
  filter(!Effect %in% c("YxM1", "YxM2", "M1xM2", "CDE0", "CDE1", "NIE")) %>%
  ggplot(aes(x = CR, y = Median, colour = FR, fill = FR)) +
  geom_point() +
  geom_line() +
  #geom_errorbar(aes(ymin = Low95, ymax = Hi95), position = position_dodge(width = 1)) +
  facet_grid(Ref~Effect)


# 


# Full run with all posterior draws -------------------------------------------------------

alldraws_med3 <- brm_multiple(med_mod,
                             data = df_list,
                             chains = 4,
                             cores = 4,
                             init = 0,
                             iter = 4000,
                             thin = 10,
                             file = "Analysis/alldraws_med3",
                             file_refit = "always")

brms_med_fit <- alldraws_med3
brms_med_fit
rm(alldraws_med3)
gc()

pp_check(brms_med_fit, ndraws = 200, resp = "cdr01")
pp_check(brms_med_fit, ndraws = 200, resp = "VMEFIntT1blom")
pp_check(brms_med_fit, ndraws = 200, resp = "ECogIntT2blom")

hypothesis(brms_med_fit, 'VMEFIntT1blom_USIntT0blom = 0') # a path
hypothesis(brms_med_fit, 'cdr01_ECogIntT2blom = 0') # b path
hypothesis(brms_med_fit, 'ECogIntT2blom_VMEFIntT1blom = 0') #d12 path

hypothesis(brms_med_fit, 'VMEFIntT1blom_USIntT0blom*cdr01_VMEFIntT1blom = 0') # Indirect A -> M1 -> Y (ECog Independent Mediation)
hypothesis(brms_med_fit, 'ECogIntT2blom_USIntT0blom*cdr01_ECogIntT2blom = 0') # Indirect A -> M2 -> Y (SENAS Independent Mediation)
hypothesis(brms_med_fit, 'VMEFIntT1blom_USIntT0blom*ECogIntT2blom_VMEFIntT1blom*cdr01_ECogIntT2blom = 0') # Indirect A -> M1 -> M2 -> Y (Serial Mediation)

# Cognitive reserve effects on CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "USIntT0blom:VMEFIntT1blom", 
                    resp = "cdr01",
                    int_conditions = list(
                      VMEFIntT1blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = factor(VMEFIntT1blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(VMEFIntT1blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("Union Signature Intercept @ T0") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "SENAS Intercept @ T1", palette = "Dark2") +
  scale_fill_brewer(name = "SENAS Intercept @ T1", palette = "Set2") +
  ylim(0, 18) +
  theme(legend.position = "bottom")

# Functional reserve moderation of VRMEM on CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "VMEFIntT1blom:ECogIntT2blom", 
                    resp = "cdr01",
                    int_conditions = list(
                      ECogIntT2blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = VMEFIntT1blom, y = estimate__, fill = factor(ECogIntT2blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(ECogIntT2blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("SENAS Intercept @ T1") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "ECog Intercept @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "ECog Intercept @ T2", palette = "Set2") +
  ylim(0, 18) +
  theme(legend.position = "bottom")


# Functional reserve moderation of US CDR intercept
conditional_effects(brms_med_fit, 
                    effects = "USIntT0blom:ECogIntT2blom", 
                    resp = "cdr01",
                    int_conditions = list(
                      ECogIntT2blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = factor(ECogIntT2blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(ECogIntT2blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("Union Signature Intercept @ T0") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "ECog Intercept @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "ECog Intercept @ T2", palette = "Set2") +
  ylim(0, 18) +
  theme(legend.position = "bottom")


# Cognitive reserve effects on CDR slope
conditional_effects(brms_med_fit, 
                    effects = "T3:VMEFIntT1blom", 
                    conditions = data.frame(USIntT0blom = c(-1, 0, 1)), 
                    resp = "cdr01",
                    int_conditions = list(
                      VMEFIntT1blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2),
         USfactor = factor(USIntT0blom, levels = c(-1, 0, 1), labels = c("UnionSignature Intercept @ T0\n-1 SD", "UnionSignature Intercept @ T0\n0 SD", "UnionSignature Intercept @ T0\n+1 SD"))) %>%
  ggplot(aes(x = T3, y = estimate__, fill = factor(VMEFIntT1blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(VMEFIntT1blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("Time (Centered at T3)") +
  scale_y_continuous(name = "CDR-SB Score", breaks = seq(0, 1, length.out = 7), labels = seq(0, 18, length.out = 7), limits = c(0, 1)) +
  scale_colour_brewer(name = "SENAS Intercept @ T1", palette = "Dark2") +
  scale_fill_brewer(name = "SENAS Intercept @ T1", palette = "Set2") +
  theme(legend.position = "bottom") +
  facet_wrap(~USfactor)

# Functional reserve effects on CDR slope
conditional_effects(brms_med_fit, 
                    effects = "T3:ECogIntT2blom", 
                    conditions = data.frame(USIntT0blom = c(-1, 0, 1)), 
                    resp = "cdr01",
                    int_conditions = list(
                      ECogIntT2blom = setNames(c(-1, 0, 1), c("-1 SD", "0 SD", "+1 SD"))
                    ))[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x/2),
         USfactor = factor(USIntT0blom, levels = c(-1, 0, 1), labels = c("UnionSignature Intercept @ T0\n-1 SD", "UnionSignature Intercept @ T0\n0 SD", "UnionSignature Intercept @ T0\n+1 SD"))) %>%
  ggplot(aes(x = T3, y = estimate__, fill = factor(ECogIntT2blom))) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = factor(ECogIntT2blom)), linewidth = 1.5) +
  theme_bw() +
  xlab("Time (Centered at T3)") +
  ylab("CDR-SB Intercept @ T3") +
  scale_colour_brewer(name = "ECog Intercept @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "ECog Intercept @ T2", palette = "Set2") +
  ylim(0, 18) +
  theme(legend.position = "bottom") +
  facet_wrap(~USfactor)


# Choose a reference covariate profile (or average over observed W later)
cov_ref <- data.frame(
  age70  = 0,
  edu12  = 0,
  female = 0,
  race   = "Asian",
  e4     = 0,
  id     = NA   # exclude REs
)

full_summary <- causal_mediation_summary(brms_model = brms_med_fit, # fitted brms model
                                         W_ref = cov_ref, # reference covariate data frame
                                         a0 = 0, # value of a (union signature)
                                         a1 = 1, # counterfactual value of a (union signature)
                                         timepoints = c(0, 10), # for estimating slopes
                                         draw_n = 100 # how many draws from the model posterior? (slow)
)
saveRDS(full_summary, "Analysis/full_summary.Rds")
full_summary$med_results
full_summary$modmed_plot_Int
full_summary$modmed_plot_Slp

full_summary$YxM1_plot_Int
full_summary$YxM1_plot_Slp

# Sensitivity analysis

post_draws <- as_draws_df(brms_med_fit)

a0 <- 0   # avg Union Signature 0 SD
a1 <-  1   # high Union Signature (+1 SD)
# M1 under A = a0
M1_a0 <- mean(new_M1(A = a0, W = cov_ref,
                     modelout = brms_med_fit, ndr = 2000))

M1_a1 <- mean(new_M1(A = a1, W = cov_ref,
                     modelout = brms_med_fit, ndr = 2000))


M2_a0 <- mean(new_M2(A = a0, M1_draws = new_M1(A = a0, W = cov_ref,
                                               modelout = brms_med_fit, ndr = 20),
                     W = cov_ref,
                     modelout = brms_med_fit)$M2)

M2_a1 <- mean(new_M2(A = a1, M1_draws = new_M1(A = a1, W = cov_ref,
                                               modelout = brms_med_fit, ndr = 20),
                     W = cov_ref, 
                     modelout = brms_med_fit)$M2)

M1_a0_ <- conditional_effects(brms_med_fit, effects = "USIntT0blom", conditions = data.frame(T3 = 0, age70 = 0, edu12 = 0, female = 0, race = "Asian", e4 = 0), int_conditions = list(USIntT0blom = 0), resp = "VMEFIntT1blom")[[1]]$estimate__
M2_a0_ <- conditional_effects(brms_med_fit, effects = "USIntT0blom:VMEFIntT1blom", conditions = data.frame(T3 = 0, age70 = 0, edu12 = 0, female = 0, race = "Asian", e4 = 0, VMEFIntT1blom = M1_a0_), int_conditions = list(USIntT0blom = 0), resp = "ECogIntT2blom")[[1]]$estimate__

M1_a1_ <- conditional_effects(brms_med_fit, effects = "USIntT0blom", conditions = data.frame(T3 = 0, age70 = 0, edu12 = 0, female = 0, race = "Asian", e4 = 0), int_conditions = list(USIntT0blom = 1), resp = "VMEFIntT1blom")[[1]]$estimate__
M2_a1_ <- conditional_effects(brms_med_fit, effects = "USIntT0blom", conditions = data.frame(T3 = 0, age70 = 0, edu12 = 0, female = 0, race = "Asian", e4 = 0, VMEFIntT1blom = M1_a1_), int_conditions = list(USIntT0blom = 1), resp = "ECogIntT2blom")[[1]]$estimate__


# Newdata at reference values (covariates W, mediators, etc.)
newdata <- data.frame(
  USIntT0blom = a0,        # example A
  VMEFIntT1blom = M1_a0_,
  ECogIntT2blom = M2_a0_,
  T3 = 0,
  age70 = 0,
  edu12 = 0,
  female = 0,
  race = "Asian",
  e4 = 0,
  id = NA
)

mu_cdr01 <- posterior_epred(brms_med_fit, newdata = newdata, resp = "cdr01", allow_new_levels = TRUE)  # matrix: draws × observations

# Residual SDs from posterior draws
# For Gaussian mediator and Beta outcome we can approximate sigma_Y as posterior SD of linear predictor
post_draws$sigma_M1 <- post_draws$sigma_VMEFIntT1blom
# phi draws
phi_cdr01 <- post_draws$phi_cdr01
# compute residual SD
sigma_Y <- sqrt(mu_cdr01 * (1 - mu_cdr01) / (1 + phi_cdr01))
sens_results <- sensitivity_NIE_PNAS(
  post_draws = post_draws,
  beta_cols = list(
    M1_Y  = "b_cdr01_VMEFIntT1blom",
    M2_Y  = "b_cdr01_ECogIntT2blom",
    M2_M1 = "b_ECogIntT2blom_VMEFIntT1blom"
  ),
  sigma_cols = list(
    M1 = "sigma_VMEFIntT1blom",
    M2 = "sigma_ECogIntT2blom",
    Y  = "phi_cdr01"
  ),
  M1_a1 = M1_a1,
  M1_a0 = M1_a0,
  M2_a1 = M2_a1,
  M2_a0 = M2_a0,
  rho_grid = seq(-.75, .75, .1),
  newdata_ref = newdata,
  nd = 200
)

sens_results
sens_results$tibble %>%
  data.frame()

# Mediation Analysis old------------------------------------------------------



dat_adrc_use <- dat_adrc %>%
  mutate(cdrsum36 = cdrsum*2) %>%
  select(id, age70, edu12, female, race, cdr01, cdrsum36, T3)


df_list <- vector("list", n_draws)

ids <- unique(dat_adrc_use$id)



set.seed(90210)
ran_draws <- sample(1:nrow(ECOG_intercepts), n_draws)

for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- VRMEM_intercepts[ran_draws[i], ] %>%
    data.frame() %>%
    t() %>%
    data.frame() %>%
    magrittr::set_names("VRMEMIntT1") %>%
    mutate(id = rownames(.)) %>%
    left_join(EXEC_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("EXECIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(SEM_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("SEMIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(ECOG_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("ECogIntT2") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US0_intercepts[ran_draws[i], ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("USIntT0") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id),
           CogIntT1 = rowMeans(across(c(VRMEMIntT1, EXECIntT1, SEMIntT1)), na.rm = TRUE),
           VMEFIntT1 = rowMeans(across(c(VRMEMIntT1, EXECIntT1)), na.rm = TRUE),
           across(c(ECogIntT2, VRMEMIntT1, EXECIntT1, SEMIntT1, CogIntT1, VMEFIntT1, USIntT0), blom_transform, .names = "{.col}blom"))
  
  # Merge with original dataset
  df_list[[i]] <- dat_adrc_use %>% left_join(draw_df, by = "id")
}

df_list[[1]] %>% psych::describe()

rbindlist(df_list, idcol = "draw") %>%
  distinct(id, draw, .keep_all = TRUE) %>%
  select(ECogIntT2blom:USIntT0blom, cdr01, cdrsum36) %>%
  cor(use = "pairwise")

med_mod1 <- bf(VMEFIntT1blom ~ USIntT0blom + age70 + edu12 + female + race) + 
  bf(ECogIntT2blom ~ VMEFIntT1blom + USIntT0blom + age70 + edu12 + female + race) +
  bf(cdrsum36 | trials(36) ~ T3*(USIntT0blom * VMEFIntT1blom + VMEFIntT1blom * ECogIntT2blom + USIntT0blom * ECogIntT2blom + age70 + edu12 + female + race) + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)  # separate residuals

med_mod2 <- bf(VRMEMIntT1blom ~ USIntT0blom + age70 + edu12 + female + race) + 
  bf(ECogIntT2blom ~ VRMEMIntT1blom + USIntT0blom + age70 + edu12 + female + race) +
  bf(cdr01 ~ T3*(USIntT0blom * VRMEMIntT1blom + VRMEMIntT1blom * ECogIntT2blom + USIntT0blom * ECogIntT2blom + age70 + edu12 + female + race) + (1 + T3 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals

df_list[[1]] %>%
  ggplot(aes(x = cdrsum36)) +
  geom_histogram()

med_mod3 <- bf(VRMEMIntT1blom ~ USIntT0blom + age70 + edu12 + female + race) + 
  bf(ECogIntT2blom ~ VRMEMIntT1blom + USIntT0blom + age70 + edu12 + female + race) +
  bf(cdrsum36 | trials(36) ~ T3*(USIntT0blom * VRMEMIntT1blom + VRMEMIntT1blom * ECogIntT2blom + USIntT0blom * ECogIntT2blom + age70 + edu12 + female + race) + (1 + T3 | id),
     family = beta_binomial(link = "logit")) +
  set_rescor(FALSE)  # separate residuals


test_med1 <- brm(med_mod1,
                 data = df_list[[1]],
                 backend = "cmdstanr",
                 chains = 4,
                 cores = 4,
                 init = 0,
                 file = "Analysis/test_med1",
                 file_refit = "on_change")

test_med1
pp_check(test_med1, ndraws = 200, resp = "cdrsum36")

mediation_serial_brms(test_med1,
                      treatment = "USIntT0blom",
                      mediator = c("VMEFIntT1blom", "ECogIntT2blom"),
                      outcome = "cdrsum36")

test_med2 <- brm(med_mod2,
                 data = df_list[[1]],
                 backend = "cmdstanr",
                 chains = 4,
                 cores = 4,
                 init = 0,
                 file = "Analysis/test_med2",
                 file_refit = "on_change")
test_med2

test_med3 <- brm(med_mod3,
                 data = df_list[[1]],
                 backend = "cmdstanr",
                 chains = 4,
                 cores = 4,
                 init = 0,
                 file = "Analysis/test_med3",
                 file_refit = "on_change")
test_med3

pp_check(test_med3, ndraws = 200, resp = "cdrsum36")

# using brms we can calculate the indirect effect as follows

hypothesis(test_med2, 'VRMEMIntT1blom_USIntT0blom = 0') # a path
hypothesis(test_med2, 'cdr01_ECogIntT2blom = 0') # b path
hypothesis(test_med2, 'ECogIntT2blom_VRMEMIntT1blom = 0') #d12 path

hypothesis(test_med1, 'VMEFIntT1blom_USIntT0blom*cdrsum36_VMEFIntT1blom = 0')
hypothesis(test_med1, 'ECogIntT2blom_USIntT0blom*cdrsum36_ECogIntT2blom = 0')
hypothesis(test_med1, 'VMEFIntT1blom_USIntT0blom*ECogIntT2blom_VMEFIntT1blom*cdrsum36_ECogIntT2blom = 0')
hypothesis(test_med1, 'VMEFIntT1blom_USIntT0blom*ECogIntT2blom_VMEFIntT1blom*cdrsum36_ECogIntT2blom = 0')$hypothesis$Estimate %>%
  plogis()

# Cognitive reserve effects on CDR slope
conditional_effects(test_med, effects = "T3:VRMEMIntT1blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), resp = "cdr01")

# Functional reserve effects on CDR slope
conditional_effects(test_med, effects = "T3:ECogIntT2blom", conditions = data.frame(VRMEMIntT1blom = c(-1, 0, 1)), resp = "cdr01")


# Cognitive reserve effects on CDR intercept
conditional_effects(test_med1, effects = "USIntT0blom:VMEFIntT1blom", resp = "cdrsum36")

# Functional reserve moderation of VRMEM on CDR intercept
conditional_effects(test_med2, effects = "VRMEMIntT1blom:ECogIntT2blom", resp = "cdr01")

# Functional reserve moderation of US CDR intercept
conditional_effects(test_med2, effects = "USIntT0blom:ECogIntT2blom", resp = "cdr01")



if(!file.exists("Analysis/multi_med.rds")) {
  multi_med <- brm_multiple(med_mod1,
                            data = df_list,
                            chains = 4,
                            cores = 4,
                            init = 0,
                            file = "Analysis/multi_med",
                            file_refit = "always")
} else {
  multi_med <- readRDS("Analysis/multi_med.rds")
}



if(!file.exists("Analysis/multi_med_mem.rds")) {
  multi_med_mem <- brm_multiple(med_mod2,
                                data = df_list,
                                chains = 4,
                                cores = 4,
                                init = 0,
                                file = "Analysis/multi_med_mem",
                                file_refit = "always")
} else {
  multi_med_mem <- readRDS("Analysis/multi_med_mem.rds")
}


multi_med_mem
pp_check(multi_med, ndraws = 200, resp = "cdr01")

hypothesis(multi_med_mem, 'VRMEMIntT1blom_USIntT0blom = 0') # a path
hypothesis(multi_med_mem, 'cdr01_ECogIntT2blom = 0') # b path
hypothesis(multi_med_mem, 'ECogIntT2blom_VRMEMIntT1blom = 0') #d12 path

hypothesis(multi_med_mem, 'VRMEMIntT1blom_USIntT0blom*cdr01_VRMEMIntT1blom = 0')
hypothesis(multi_med_mem, 'ECogIntT2blom_USIntT0blom*cdr01_ECogIntT2blom = 0')
hypothesis(multi_med_mem, 'VRMEMIntT1blom_USIntT0blom*ECogIntT2blom_VRMEMIntT1blom*cdr01_ECogIntT2blom = 0')
hypothesis(multi_med_mem, 'VRMEMIntT1blom_USIntT0blom*ECogIntT2blom_VRMEMIntT1blom*cdr01_ECogIntT2blom = 0')$hypothesis$Estimate %>%
  plogis()




read_docx() %>%  # a new, empty document
  body_add_table(data.frame(tidy(multi_med)) %>% mutate(across(estimate:conf.high, \(x) round(x, 3))), style = "table_template") %>% 
  print(target="Manuscript/Tables/Table2.docx")





# Cognitive reserve effects on CDR slope
conditional_effects(multi_med, effects = "T3:CogIntT1blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), resp = "cdr01")

# Functional reserve effects on CDR slope
conditional_effects(multi_med, effects = "T3:ECogIntT2blom", conditions = make_conditions(data.frame(CogIntT1blom = c(-1, 0, 1),
                                                                                                     USIntT0blom = c(-1, 0, 1)),
                                                                                          vars = c("CogIntT1blom", "USIntT0blom")), 
                    resp = "cdr01")


# Cognitive reserve effects on CDR intercept
conditional_effects(multi_med, effects = "USIntT0blom:CogIntT1blom", resp = "cdr01")

# Functional reserve effects on CDR intercept
conditional_effects(multi_med, effects = "CogIntT1blom:ECogIntT2blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), 
                    resp = "cdr01")


# Counterfactuals

draws <- as_draws_df(multi_med)


# Run mediation
results <- run_serial_mediation_scaled(
  draws = draws,
  ref = list(age70 = 15, edu12 = -4, female = 0, race = "White"),
  A = "USIntT0blom",
  M1 = "CogIntT1blom",
  M2 = "ECogIntT2blom",
  Y = "cdr01",
  time_var = "T3",
  T3_val = 0
)


data.frame(
  TE = quantile(results$TE, c(.025, .5, .975)),
  NDE = quantile(results$NDE, c(.025, .5, .975)),
  NIE = quantile(results$NIE_total, c(.025, .5, .975))) %>%
  t() %>%
  data.frame()

plot_mediation_colored(results)

results_mod <- compute_moderated_effects(
  draws = draws,
  Y  = "cdr01",
  X1 = "USIntT0blom",
  X2 = "CogIntT1blom",
  M1 = "CogIntT1blom",
  M2 = "ECogIntT2blom",
  M1_levels = c(-1, 0, 1),
  M2_levels = c(-1, 0, 1)
)

plot_moderated_effects(results_mod, scale = "response", rescale_by = 18)



