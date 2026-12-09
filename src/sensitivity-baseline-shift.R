# ============================================================================
# src/sensitivity-baseline-shift.R
#
# Sensitivity analysis: reserve held fixed when the cortex is made thinner.
#
# Sourced from functional-reserve-mediation.R at PART 15, after PART 10.
# Needs in memory: fit_vmef_exp, fit_ecog_exp, fit_cdr_exp, beta_B,
#   us_refs, us_profiles, out_of, r_vmef, r_ecog, r_cdr (PART 9);
#   ids_A, ids_B, CRFR_A, CRFR_B, sum_A_us, sum_B_us, us_reserve (PART 10);
#   med_A, med_B; causal_mediation_summary_bl() (src/helper.R).
#
# Why: the primary counterfactual makes the cortex 1 SD thinner while holding
# baseline cognition, ECog and CDR at their reference values. Under the
# residual definition of reserve, that gives the thinner-cortex person higher
# reserve (same performance, worse brain). Its total effect is the effect of
# atrophy not yet expressed in current performance.
#
# Here baseline cognition, ECog and CDR move with the cortex, by the amount
# expected for a 1 SD thinner cortex with demographics and reserve unchanged.
# The total effect is then "the same person with a 1 SD thinner cortex", and
# it splits into the original effects plus one more path, NIE_BL: the part of
# the cost already visible at the scan and carried forward. See
# causal_mediation_summary_bl() in src/helper.R for the decomposition.
#
# Delete before rerunning after any refit or data change:
#   Analysis/sum_A_bl_us_*.Rds, Analysis/sum_B_bl_us_*.Rds,
#   Analysis/bl_us_results.Rds
# ============================================================================


# ---- 1. How much baseline status moves per 1 SD of cortex ------------------
# From the profile regressions in PART 9 (weighted, averaged over the
# plausible-value datasets), with demographics held fixed:
#   cognition:  d VMEF / d US = g
#   ECog:       d ECog / d US = h_US + h_VMEF * g    (h_VMEF = beta_B)
#   CDR:        d CDR  / d US = k_US + k_VMEF * g
# The ECog and CDR slopes include the part that runs through the expected
# change in cognition, so reserve (the residual) stays fixed for all three.

coef_mean <- function(fits, term) mean(map_dbl(fits, \(f) coef(f)[[term]]))

g  <- coef_mean(fit_vmef_exp, "USIntT0blom")
hU <- coef_mean(fit_ecog_exp, "USIntT0blom"); hC <- coef_mean(fit_ecog_exp, "VMEFT0blom")
kU <- coef_mean(fit_cdr_exp,  "USIntT0blom"); kC <- coef_mean(fit_cdr_exp,  "VMEFT0blom")

bl_slope <- c(VMEFT0blom = g,
              ECogT0blom = hU + hC * g,
              CDRT0blom  = kU + kC * g)
bl_slope   # per 1 SD THICKER; the contrast is 1 SD thinner, so values fall


# ---- 2. Are the shifted baselines inside the data? ---------------------------
# The thinner-cortex arm moves baseline values down (cognition, ECog) or up
# (CDR). Check the extreme reserve cells at each level.

us_profiles %>%
  transmute(Level,
            VMEF_out = out_of(VMEFT0blom - 1 - bl_slope[["VMEFT0blom"]], r_vmef),
            ECog_out = out_of(ECogT0blom - 1 - bl_slope[["ECogT0blom"]], r_ecog),
            CDR_out  = out_of(CDRT0blom - bl_slope[["CDRT0blom"]], r_cdr))   # want FALSE


# ---- 3. Counterfactuals ------------------------------------------------------

run_bl <- function(fit, ref, crfr, label, ids, fr_on_cr = 0) {
  f <- sprintf("Analysis/sum_%s.Rds", label)
  if (file.exists(f)) {
    out <- readRDS(f)
    if (isTRUE(all.equal(out$fr_on_cr, fr_on_cr)) &&
        isTRUE(all.equal(out$bl_slope, bl_slope))) return(out)
    message(label, ": saved summary used different settings; recomputing")
  }
  out <- causal_mediation_summary_bl(
    brms_model = fit, W_ref = ref$W, a0 = ref$a0, a1 = ref$a1,
    bl_slope = bl_slope, CRFR = crfr, draw_ids = ids, n_mc = 500,
    y = "cdr36", trials = 36, scaling_fct = 0.5,
    fr_on_cr = fr_on_cr, seed = 2026)
  saveRDS(out, f)
  out
}

sum_A_bl <- imap(us_refs, \(r, nm) run_bl(med_A, r, CRFR_A, paste0("A_bl_us_", nm), ids_A))
sum_B_bl <- imap(us_refs, \(r, nm) run_bl(med_B, r, CRFR_B, paste0("B_bl_us_", nm), ids_B,
                                          fr_on_cr = beta_B))

bl_effects <- c("TE", "TE_fixed", "NDE", "NIE", "NIE_BL", "NIE_M2", "NIE_M1", "NIE_M1M2")

# Pathways at average reserve. TE_fixed equals the primary analysis's total
# effect; TE adds NIE_BL.
bl_paths <- function(sl) {
  imap_dfr(sl, \(s, nm) s$med_results %>%
             filter(CR == 0, FR == 0, Effect %in% bl_effects) %>%
             mutate(Level = nm)) %>%
    mutate(val = sprintf("%.2f [%.2f, %.2f]", Median, Low95, Hi95)) %>%
    select(Level, Effect, val) %>%
    pivot_wider(names_from = Level, values_from = val) %>%
    arrange(match(Effect, bl_effects))
}
paths_bl <- list(A = bl_paths(sum_A_bl), B = bl_paths(sum_B_bl))
paths_bl

# Share of the total that is already visible at the scan
map_dfr(c(A = "A", B = "B"), \(m) {
  sl <- list(A = sum_A_bl, B = sum_B_bl)[[m]]
  imap_dfr(sl, \(s, nm) {
    d <- s$effect_draws[["CR0_FR0"]]
    tibble(Model = m, Level = nm,
           `TE (reserve fixed)` = median(d$TE),
           `TE (baseline fixed)` = median(d$TE_fixed),
           `Share via baseline` = median(d$NIE_BL / d$TE))
  })
})

# Reserve contrasts with reserve held fixed along the exposure: cognitive
# reserve from Model A, functional reserve from Model B
res_bl <- list(
  CR_A = us_reserve(sum_A_bl, "CR1_FR0", "CR-1_FR0", effects = bl_effects),
  FR_B = us_reserve(sum_B_bl, "CR0_FR1", "CR0_FR-1", effects = bl_effects))
map(res_bl, \(tb) tb %>%
      mutate(val = sprintf("%.2f (%.1f%%)", Median, 100 * P_protect)) %>%
      select(Effect, Level, val) %>%
      pivot_wider(names_from = Level, values_from = val) %>%
      arrange(match(Effect, bl_effects)))

saveRDS(list(bl_slope = bl_slope, paths = paths_bl, reserve = res_bl),
        "Analysis/bl_us_results.Rds")

# How to read it:
#   - TE_fixed matches the primary analysis (same draws, same noise); TE is
#     the "same person, thinner cortex" total. The gap is NIE_BL.
#   - A large NIE_BL means much of the clinical cost of a thinner cortex is
#     already present at the scan; the primary analysis isolates what is
#     added during follow-up.
#   - The reserve contrasts show whether cognitive and functional reserve
#     still change the effect when the thinner-cortex person is not given
#     extra reserve.