# ============================================================================
# src/sensitivity-imputed-ecog.R
#
# Sensitivity analysis: Model A with baseline ECog imputed (Model Ai).
#
# Sourced from functional-reserve-mediation.R at PART 14, after PART 10.
# Needs in memory: df_list, target (with scan_yr_c and impaired, from
#   src/selection-weights.R), build_priors, us_profiles, make_ref_us,
#   pred_pooled, out_of, us_paths, us_reserve, cached_run, CRFR_A, sum_A_us,
#   med_A, fit_A1
#
# Why: in Model A, cognition at T1 and CDR-SB at T3 are each adjusted for
# their own baseline value, so they represent change from the scan visit.
# ECog at T2 is not, because Model A has no baseline ECog (it is missing for
# about 40% of the sample). T2 ECog is therefore a LEVEL, and the
# thickness -> ECog path includes the association between thickness and
# everyday function that already existed at the scan.
#
# What this does:
#   1. Imputes baseline ECog for Model A participants missing it, ONE draw per
#      plausible-value dataset, so brm_multiple pools over the imputations as
#      it already pools over the plausible values.
#   2. Refits Model A with baseline ECog as a covariate (main effect, not a
#      moderator) in all three equations, as in Model B. In the ECog equation
#      it makes T2 ECog relative to baseline; in the cognition and CDR
#      equations it controls baseline function as a confounder of the
#      mediator -> outcome paths.
#   3. Reruns the counterfactuals at the brain-health profiles and compares
#      them with Model A.
#
# Imputation model (fitted separately in each dataset, observed cases only):
#   baseline ECog ~ thickness + baseline cognition + baseline CDR
#                   + cognition at T1 + ECog at T2 + CDR at T3
#                   + demographics + scan year + MCI/dementia at the scan
# Later measures are included on purpose: an imputation model should contain
# the analysis model's variables, outcome included, or the imputed values are
# biased toward no association. Draws are "proper": coefficients and residual
# SD are drawn from their approximate posterior before predicting, so
# imputation uncertainty is carried into the pooled results.
#
# The ECog has a ceiling, and the observed baseline values pile up at the top
# Blom value. Imputed values are clamped to the observed range, so no one is
# imputed above the ceiling.
#
# Delete before rerunning after any refit or data change:
#   Analysis/med_Ai.rds, Analysis/med_Ai_1.rds, Analysis/sum_Ai_us_*.Rds,
#   Analysis/med_summary_Ai_us_*.Rds, Analysis/ai_us_results.Rds
# (file_refit = "never", so stale fits would otherwise be loaded.)
# ============================================================================


# ---- 1. Impute baseline ECog ------------------------------------------------

imp_vars <- target %>%
  transmute(id, scan_yr_c, impaired = coalesce(impaired, 0))

imp_formula <- ECogT0blom ~ USIntT0blom + VMEFT0blom + CDRT0blom +
  VMEFIntT1blom + ECogIntT2blom + CDRIntT3blom +
  age70 + edu12 + female + race + e4 + scan_yr_c + impaired

impute_one <- function(d, k) {
  set.seed(20261209 + k)
  pers <- d %>% filter(is_prow_A) %>% left_join(imp_vars, by = "id")
  obs  <- pers %>% filter(!is.na(ECogT0blom))
  mis  <- pers %>% filter(is.na(ECogT0blom))
  f    <- lm(imp_formula, data = obs)
  
  # proper draw: sigma^2 from its scaled inverse chi-square, then coefficients
  s2 <- sum(resid(f)^2) / rchisq(1, df.residual(f))
  b  <- MASS::mvrnorm(1, coef(f), vcov(f) * s2 / sigma(f)^2)
  b[is.na(b)] <- 0                                   # aliased terms, if any
  
  tt <- delete.response(terms(f))
  Xm <- model.matrix(tt, model.frame(tt, mis, xlev = f$xlevels, na.action = na.pass))
  imp <- drop(Xm[, names(b), drop = FALSE] %*% b) + rnorm(nrow(mis), 0, sqrt(s2))
  stopifnot(!anyNA(imp))
  
  r   <- range(obs$ECogT0blom)
  imp <- pmin(pmax(imp, r[1]), r[2])
  
  filled <- bind_rows(obs %>% select(id, ECogT0blom),
                      tibble(id = mis$id, ECogT0blom = imp)) %>%
    rename(ECogT0blom_i = ECogT0blom)
  list(filled = filled, r2 = summary(f)$r.squared,
       n_obs = nrow(obs), n_imp = nrow(mis))
}

imps <- imap(df_list, \(d, k) impute_one(d, k))

# Checks: how many were imputed, how well baseline ECog is predicted, and
# whether imputed values look like observed ones
tibble(n_observed = imps[[1]]$n_obs, n_imputed = imps[[1]]$n_imp,
       r2_mean = mean(map_dbl(imps, "r2")),
       r2_range = paste(round(range(map_dbl(imps, "r2")), 3), collapse = " to "))

ids_missing <- df_list[[1]] %>% filter(is_prow_A, is.na(ECogT0blom)) %>% pull(id)
map_dfr(imps, \(x) x$filled %>%
          mutate(source = ifelse(id %in% ids_missing, "imputed", "observed"))) %>%
  group_by(source) %>%
  summarise(mean = mean(ECogT0blom_i), sd = sd(ECogT0blom_i),
            at_ceiling = mean(ECogT0blom_i >= max(ECogT0blom_i) - 1e-8))

# Datasets for Model Ai: baseline ECog complete for Model A, observed values
# untouched. ECogT0blom is overwritten in this copy only, so the formula and
# helper.R work unchanged; df_list itself is not modified.
df_list_i <- map2(df_list, imps, \(d, x) d %>%
                    select(-any_of("ECogT0blom_i")) %>%
                    left_join(x$filled, by = "id") %>%
                    mutate(ECogT0blom = ifelse(is_prow_A | id %in% x$filled$id,
                                               ECogT0blom_i, ECogT0blom)))

stopifnot(map_lgl(df_list_i, \(d) !anyNA(d$ECogT0blom[d$cdr_obs_A | d$is_prow_A])))


# ---- 2. Model Ai ------------------------------------------------------------
# Model A plus baseline ECog as a covariate in every equation. Cognitive
# reserve is still the only moderator.

med_mod_Ai <-
  bf(VMEFIntT1blom | subset(is_prow_A) + weights(wA) ~
       USIntT0blom * VMEFT0blom + ECogT0blom + age70 + edu12 + female + race + e4) +
  bf(ECogIntT2blom | subset(is_prow_A) + weights(wA) ~
       USIntT0blom * VMEFT0blom + ECogT0blom + VMEFIntT1blom +
       age70 + edu12 + female + race + e4) +
  bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs_A) + weights(wA) ~
       CDRT0blom + ECogT0blom + USIntT0blom * VMEFT0blom +
       VMEFIntT1blom + ECogIntT2blom +
       T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)

priors_Ai <- build_priors(med_mod_Ai, df_list_i[[1]])

fit_Ai1 <- brm(med_mod_Ai, data = df_list_i[[1]], prior = priors_Ai,
               chains = 4, cores = 4, iter = 4000, seed = 10101,
               control = list(adapt_delta = .95, max_treedepth = 12),
               backend = "cmdstanr",
               file = "Analysis/med_Ai_1", file_refit = "never")

med_Ai <- brm_multiple(med_mod_Ai, data = df_list_i, prior = priors_Ai,
                       chains = 4, cores = 4, iter = 4000, thin = 10,
                       seed = 10101, backend = "cmdstanr",
                       control = list(adapt_delta = .95, max_treedepth = 12),
                       file = "Analysis/med_Ai", file_refit = "never")

rh_Ai <- rhat_by_dataset(med_Ai)
max(rh_Ai, na.rm = TRUE); mean(rh_Ai > 1.01, na.rm = TRUE)
nuts_params(med_Ai) %>% filter(Parameter == "divergent__") %>%
  summarise(divergent = sum(Value))

# The paths this analysis is about, Model A versus Model Ai
key_i <- c("ECogIntT2blom_USIntT0blom", "ECogIntT2blom_ECogT0blom",
           "ECogIntT2blom_VMEFIntT1blom", "VMEFIntT1blom_USIntT0blom",
           "VMEFIntT1blom_ECogT0blom", "cdr36_USIntT0blom", "cdr36_ECogT0blom",
           "cdr36_VMEFIntT1blom", "cdr36_ECogIntT2blom",
           "VMEFIntT1blom_USIntT0blom:VMEFT0blom",
           "ECogIntT2blom_USIntT0blom:VMEFT0blom",
           "cdr36_USIntT0blom:VMEFT0blom")
coef_cmp <- function(fit, label) {
  fe <- fixef(fit)
  tibble(term = rownames(fe),
         !!label := sprintf("%.2f [%.2f, %.2f]", fe[, "Estimate"], fe[, "Q2.5"], fe[, "Q97.5"]))
}
coef_comparison_i <- full_join(coef_cmp(med_A, "Model A"), coef_cmp(med_Ai, "Model Ai"),
                               by = "term") %>%
  filter(term %in% key_i) %>%
  arrange(match(term, key_i))
print(coef_comparison_i, n = Inf)


# ---- 3. Reference profiles --------------------------------------------------
# Same brain-health levels, demographics, baseline cognition and baseline CDR
# as the main profiles. Baseline ECog at each level, and beta (its slope on
# baseline cognition), come from Model A's sample with imputed baseline ECog.
# Because baseline ECog is now in every equation, raising cognitive reserve
# must also raise the ECog that counts as average functional reserve, or the
# "high cognitive reserve" person would have below-average functional reserve
# (same logic as Model B).

fit_ecog_exp_i <- map(df_list_i, \(d) {
  dd <- d %>% filter(is_prow_A)
  lm(ECogT0blom ~ VMEFT0blom + USIntT0blom + age70 + edu12 + female + race + e4,
     data = dd, weights = wA)
})
beta_tbl_i <- tibble(beta = map_dbl(fit_ecog_exp_i, \(f) coef(f)[["VMEFT0blom"]]))
beta_Ai <- mean(beta_tbl_i$beta)
c(beta_B = beta_B, beta_Ai = beta_Ai)

us_profiles_i <- us_profiles %>%
  mutate(ECogT0blom = map_dbl(seq_len(n()), \(i) pred_pooled(fit_ecog_exp_i, us_profiles[i, ])))
us_profiles_i

us_refs_i <- map(set_names(us_profiles_i$Level), \(l) make_ref_us(l, profiles = us_profiles_i))

r_ecog_i <- range(df_list_i[[1]]$ECogT0blom[df_list_i[[1]]$is_prow_A])
us_profiles_i %>%
  transmute(Level, ECogT0blom,
            CR_ecog_out = out_of(ECogT0blom - beta_Ai, r_ecog_i) |
              out_of(ECogT0blom + beta_Ai, r_ecog_i))   # want FALSE


# ---- 4. Counterfactuals and comparison --------------------------------------

set.seed(2026)
draws_Ai <- sample(ndraws(med_Ai), 1000)

sum_Ai_us <- imap(us_refs_i, \(r, nm) cached_run(med_Ai, r, CRFR_A, paste0("Ai_us_", nm),
                                                 draws_Ai, fr_on_cr = beta_Ai))

# Pathways at average reserve
paths_comparison_i <- bind_rows(`Model A`  = us_paths(sum_A_us),
                                `Model Ai` = us_paths(sum_Ai_us), .id = "Model") %>%
  mutate(val = sprintf("%.2f [%.2f, %.2f]", Median, Low95, Hi95)) %>%
  select(Model, Level, Effect, val) %>%
  pivot_wider(names_from = Model, values_from = val)
print(paths_comparison_i, n = Inf)

# Cognitive reserve, high minus low
cr_comparison_i <- bind_rows(`Model A`  = us_reserve(sum_A_us,  "CR1_FR0", "CR-1_FR0"),
                             `Model Ai` = us_reserve(sum_Ai_us, "CR1_FR0", "CR-1_FR0"),
                             .id = "Model")
cr_comparison_i %>%
  mutate(val = sprintf("%.2f (%.1f%%)", Median, 100 * P_protect)) %>%
  select(Model, Level, Effect, val) %>%
  pivot_wider(names_from = Model, values_from = val) %>%
  print(n = Inf)

saveRDS(list(coefs = coef_comparison_i, paths = paths_comparison_i,
             cr = cr_comparison_i, profiles = us_profiles_i, beta = beta_tbl_i,
             imputation = tibble(n_imputed = imps[[1]]$n_imp,
                                 r2 = map_dbl(imps, "r2"))),
        "Analysis/ai_us_results.Rds")

# How to read it:
#   - ECogIntT2blom_USIntT0blom: how much of Model A's thickness -> ECog path
#     was the baseline association. A large drop means the everyday-function
#     path in Model A partly reflected where people started.
#   - paths_comparison_i: whether everyday function still carries the largest
#     share of the indirect effect once ECog at T2 is relative to baseline.
#   - cr_comparison_i: whether cognitive reserve's protection holds, and
#     whether it still runs mainly through the everyday-function path.
#   - Model Ai is the better-specified model if the imputation is credible
#     (check r2 and the observed-versus-imputed summary above). If its results
#     differ materially from Model A, it should probably become primary.