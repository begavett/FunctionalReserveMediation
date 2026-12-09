summarize_mediation <- function(brms_model, 
                                X = "PA60",
                                M1 = "SPPBInt",
                                M2 = "FR",
                                Y = "cdr01") {

post_fr <- as_draws_df(brms_model)

a1 <- post_fr %>% pull(all_of(paste0("b_", M1, "_", X))) # X -> M1
a2  <- post_fr %>% pull(all_of(paste0("b_", M2, "_", X))) # X -> M2
d12 <- post_fr %>% pull(all_of(paste0("b_", M2, "_", M1))) # M1 -> M2

b1  <- post_fr %>% pull(all_of(paste0("b_", Y, "_", M1))) # M1 -> Y
b2  <- post_fr %>% pull(all_of(paste0("b_", Y, "_", M2))) # M2 -> Y

cprime <- post_fr %>% pull(all_of(paste0("b_", Y, "_", X))) # direct X -> Y

ind_X_M1_Y <- a1 * b1
ind_X_M2_Y <- a2 * b2
ind_X_M1_M2 <- a1 * d12
ind_X_M1_M2_Y <- a1 * d12 * b2

total_indirect <-
  ind_X_M1_Y +
  ind_X_M2_Y +
  ind_X_M1_M2_Y

direct <- cprime
total  <- direct + total_indirect

summarize_med <- function(x) {
  tibble(
    mean = mean(x),
    lci = quantile(x, 0.025),
    uci = quantile(x, 0.975),
    p_lt_0 = mean(x > 0)
  )
}

bind_rows(
  ind_X_M1_Y     = summarize_med(ind_X_M1_Y),
  ind_X_M2_Y     = summarize_med(ind_X_M2_Y),
  ind_X_M1_M2     = summarize_med(ind_X_M1_M2),
  ind_X_M1_M2_Y  = summarize_med(ind_X_M1_M2_Y),
  total_indirect = summarize_med(total_indirect),
  direct         = summarize_med(direct),
  total          = summarize_med(total),
  .id = "effect"
)
}
