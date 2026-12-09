# ============================================================================
# src/selection-weights.R
#
# Sourced from functional-reserve-mediation.R at PART 4a. Computes selection
# weights and attaches them to df_list. Defines NO models -- those live in the
# main script.
#
# Requires in memory: dat_adrc, mri, persons, df_list
# Produces:           target, wts, and df_list with wA/wB and subset flags
#
# Section 4 modifies df_list in place, so re-running the df_list loop wipes the
# weights. Re-source this file after any rebuild.
# ============================================================================
#
# Target: a scan, three later visits, and anchor intervals within the limit
# (429 of 527 scanned, December 2026 data). The rest cannot have anchors, so
# no weight reaches them. This is a narrower target than "everyone with a
# scan" and narrower still than the full cohort; the full cohort is not a
# usable target because 1,039 of 1,566 have no scan, average 2.6 visits, and
# so could not support the design regardless.
#
#   Model A (cognitive reserve):  363 of 429 -- needs VMEFT0blom, CDRT0blom
#   Model B (functional reserve): 220 of 429 -- additionally ECogT0blom
#
# Weights are estimated ONCE from observed data and held fixed across the 100
# plausible-value datasets: they do not depend on the drawn intercepts, so
# re-estimating per dataset would add noise without adding information.
#
# Model B's weights are built in TWO STEPS (stage_in_B = TRUE):
#   wB = [1 / P(in A | target)] x [1 / P(in B | in A)]  =  1 / P(in B | target)
# Step 1 is Model A's weight. Step 2 is fitted among Model A's sample only,
# where diagnosis at the scan is observed for nearly everyone, so it can
# include stage (impaired = MCI or dementia) without the separation that
# missing diagnosis causes in the one-step model. Model B's sample is a subset
# of Model A's, so the product still targets the eligible cohort. Reason: Model
# B under-represents impaired participants beyond what scan year explains, and
# the A-formula-on-B-sample fit showed the cognition paths differ between the
# samples. Set stage_in_B = FALSE for the previous one-step weights.

stage_in_B <- TRUE

p_load(WeightIt, cobalt, dplyr, tibble, purrr)


# ---- 1. Enrollment era ---------------------------------------------------
# ECog entered the protocol partway through, so calendar year of the first scan
# is the mechanism behind Model B's selection. `time` is centred at each
# person's first visit, so first(time) is 0 for everyone and useless here.

era <- mri %>%
  mutate(id = parse_number(id)) %>%
  filter(first_mri == 1) %>%
  group_by(id) %>% slice_min(scan_dt, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(id, scan_yr = as.numeric(format(scan_dt, "%Y")))


# ---- 2. Target frame -----------------------------------------------------
# Only variables observed for everyone in the target. dxmri1 is deliberately
# EXCLUDED: it is diagnosis at the scan visit and CDRT0blom is CDR at the scan
# visit, so missing dxmri1 nearly determines in_A = FALSE. Including it
# predicts exclusion with a variable that encodes exclusion, which produced
# perfect separation and control weights over 1,000.

target <- dat_adrc %>%
  filter(eligible) %>%     # scan + 3 later visits + anchor spacing within limit
  group_by(id) %>%
  summarise(age70     = first(age70),
            edu12     = first(edu12),
            female    = first(female),
            race      = first(race),
            e4        = first(e4),
            n_visits  = n(),
            n_after   = first(n_after),
            follow_up = max(time) - min(time),
            .groups   = "drop") %>%
  left_join(era, by = "id") %>%
  # diagnosis at the scan: used ONLY in step 2 of Model B's weights, never in
  # the one-step models (see the note above on separation)
  left_join(dat_adrc %>% group_by(id) %>%
              summarise(dxmri1 = first(dxmri1), .groups = "drop"),
            by = "id") %>%
  mutate(impaired = case_when(dxmri1 %in% c("MCI", "Dementia") ~ 1,
                              dxmri1 == "Normal"               ~ 0,
                              TRUE                             ~ NA_real_))

ids_A <- persons %>% filter(!is.na(VMEFT0blom), !is.na(CDRT0blom)) %>% pull(id)
ids_B <- persons %>% filter(!is.na(VMEFT0blom), !is.na(CDRT0blom),
                            !is.na(ECogT0blom)) %>% pull(id)

target <- target %>%
  mutate(in_A = id %in% ids_A,
         in_B = id %in% ids_B,
         # explicit categories for the two covariates with missingness
         race_f = factor(case_when(is.na(race) ~ "White",   # n = 1
                                   TRUE        ~ as.character(race))),
         e4_f   = factor(case_when(e4 == 1 ~ "carrier",
                                   e4 == 0 ~ "noncarrier",
                                   TRUE    ~ "unknown")),
         # centred: ebal and some solvers overflow on values near 2010
         scan_yr_c = scan_yr - 2010)

nrow(target); target %>% count(in_A, in_B)
stopifnot(sum(is.na(target$scan_yr)) == 0)   # unmatched ids drop silently


# ---- 3. Selection weights ------------------------------------------------
# glm rather than ebal. ebal is infeasible here: ATE entropy balancing must
# match every category proportion in both groups, and race has cells with one
# or two people, which makes the optimisation degenerate (all-zero weights).

sel_rhs <- ~ age70 + edu12 + female + race_f + e4_f +
  n_visits + follow_up + scan_yr_c

w_A <- weightit(update(sel_rhs, in_A ~ .), data = target,
                method = "glm", estimand = "ATE")
w_B <- weightit(update(sel_rhs, in_B ~ .), data = target,
                method = "glm", estimand = "ATE")          # one-step, no stage

# Step 2 for Model B: among Model A's sample, who also has a baseline ECog?
stopifnot(all(target$in_B <= target$in_A))                 # B is a subset of A
tA <- target %>% filter(in_A)
tA %>% count(impaired)                                     # NA should be ~1 person
tA <- tA %>% mutate(impaired = coalesce(impaired, 0))      # treated as CN

w_BgA <- weightit(update(sel_rhs, in_B ~ . + impaired), data = tA,
                  method = "glm", estimand = "ATE")
summary(w_BgA)

# Full-length (target rows) weight vectors for Model B
wB_one <- w_B$weights
wB_two <- rep(NA_real_, nrow(target))
wB_two[target$in_A] <- w_A$weights[target$in_A] * w_BgA$weights
wB_use <- if (stage_in_B) wB_two else wB_one

stopifnot(all(is.finite(w_A$weights[target$in_A])),
          sum(w_A$weights[target$in_A]) > 0,
          all(is.finite(wB_use[target$in_B])),
          sum(wB_use[target$in_B]) > 0)

# Read the TREATED rows only. Control weights belong to people outside the
# analytic sample and are discarded, so their range and ESS are irrelevant --
# and so is bal.tab's Diff.Adj, which compares weighted treated against
# weighted control rather than against the target.
summary(w_A); summary(w_B)

# The balance that matters: does the weighted sample match the target?
check_bal <- function(w, flag) {
  v <- c("age70", "edu12", "female", "e4", "n_visits", "follow_up", "scan_yr",
         "impaired")
  tibble(var        = v,
         tgt        = map_dbl(v, ~ mean(target[[.x]], na.rm = TRUE)),
         sample_unw = map_dbl(v, ~ mean(target[[.x]][flag], na.rm = TRUE)),
         sample_wtd = map_dbl(v, ~ weighted.mean(target[[.x]][flag],
                                                 w[flag], na.rm = TRUE)))
}
check_bal(w_A$weights, target$in_A)
# Model B, both versions: the two-step weights should bring `impaired` close
# to the target without undoing the other variables
left_join(check_bal(wB_one, target$in_B) %>% rename(wtd_one_step = sample_wtd),
          check_bal(wB_two, target$in_B) %>% select(var, wtd_two_step = sample_wtd),
          by = "var")
# December 2026 data: A is near the target unweighted and the weights do
# little. For B, the weights move scan year 2012 -> 2010 and education
# 2.84 -> 2.29 against a target of 2.01 (residual gap ~0.06 SD; state it in
# the Methods). The two-step weights bring the impaired share from 0.23 to
# 0.28 (target 0.285); one-step reached 0.26. Effective n 188 versus 191.

trim_w <- function(w, q = 0.99) pmin(w, quantile(w, q, na.rm = TRUE))

wts <- target %>%
  transmute(id,
            wA = ifelse(in_A, trim_w(w_A$weights), NA_real_),
            wB = ifelse(in_B, trim_w(wB_use), NA_real_)) %>%
  mutate(across(c(wA, wB), ~ .x / mean(.x, na.rm = TRUE)))   # mean 1

ess <- function(w) { w <- w[!is.na(w)]; sum(w)^2 / sum(w^2) }
# n counts people in the TARGET: ids_A / ids_B also include people outside it
c(n_A = sum(target$in_A), ess_A = ess(wts$wA),
  n_B = sum(target$in_B), ess_B = ess(wts$wB),
  ess_B_one_step = ess(ifelse(target$in_B, trim_w(wB_one), NA)),
  ess_B_two_step = ess(ifelse(target$in_B, trim_w(wB_two), NA)))

# Saved for the balance figure in pathways-model-output.Rmd
saveRDS(list(target = target, wts = wts), "Analysis/selection_weights.Rds")


# ---- 4. Attach to the plausible-value datasets ---------------------------
# select(-any_of(...)) first: df_list may already carry these columns from an
# earlier run, and a second join would silently produce wA.x / wA.y.
#
# Subset flags must also exclude anyone with a missing weight, or the two
# models end up on different samples for reasons unrelated to ECog.

df_list <- map(df_list, ~ .x %>%
                 select(-any_of(c("wA", "wB", "is_prow_A", "is_prow_B",
                                  "cdr_obs_A", "cdr_obs_B"))) %>%
                 left_join(wts, by = "id") %>%
                 mutate(is_prow_A = is_prow & !is.na(wA),
                        is_prow_B = is_prow & !is.na(wB),
                        cdr_obs_A = cdr_obs & !is.na(wA),
                        cdr_obs_B = cdr_obs & !is.na(wB),
                        wA = coalesce(wA, 1),    # unused on excluded rows, but brms
                        wB = coalesce(wB, 1)))   # validates the column before subsetting

df_list[[1]] %>% summarise(A = sum(is_prow_A), B = sum(is_prow_B))


# ---- 5. Supplementary table: who is in the cohort at all -----------------
# Two layers of selection. The first cannot be weighted away and should be
# reported: the cohort is selected on longitudinal engagement.

sel_layer1 <- dat_adrc %>% group_by(id) %>%
  summarise(has_mri = !is.na(first(us_pos)), n_visits = n(),
            age70 = first(age70), edu12 = first(edu12),
            female = first(female), e4 = first(e4), .groups = "drop") %>%
  group_by(has_mri) %>%
  summarise(n = n(), across(c(age70, edu12, female, e4, n_visits),
                            \(x) mean(x, na.rm = TRUE)))

# Second layer: among the engaged, who got scanned. This isolates MRI
# selection from retention.
sel_layer2 <- dat_adrc %>% group_by(id) %>%
  summarise(has_mri = !is.na(first(us_pos)), n_visits = n(),
            age70 = first(age70), edu12 = first(edu12),
            female = first(female), e4 = first(e4), .groups = "drop") %>%
  filter(n_visits >= 4) %>%
  group_by(has_mri) %>%
  summarise(n = n(), across(c(age70, edu12, female, e4, n_visits),
                            \(x) mean(x, na.rm = TRUE)))

sel_layer1; sel_layer2
saveRDS(list(layer1 = sel_layer1, layer2 = sel_layer2),
        "Analysis/selection_tables.Rds")