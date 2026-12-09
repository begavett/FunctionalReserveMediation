library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(glue)

moderated_mediation_summary <- function(
    fit,
    X,
    M1,
    M2,
    Y,
    time,
    data,
    M1_vals = c(-1, 0, 1),
    M2_vals = c(-1, 0, 1),
    ci = 0.95,
    grid_length = 100
) {
  
  alpha <- (1 - ci) / 2
  post <- as_draws_df(fit)
  
  # ---- Helper to summarize posterior vector ----
  summarize_draws <- function(x) {
    tibble(
      mean = mean(x),
      lci  = quantile(x, alpha),
      uci  = quantile(x, 1 - alpha),
      p_gt0 = mean(x > 0)
    )
  }
  
  # ---- Identify coefficient names ----
  brms_coef <- function(resp, terms) {
    stopifnot(length(terms) >= 1)
    paste0(
      "b_", resp, "_",
      terms[1],
      if (length(terms) > 1)
        paste0(":", paste(terms[-1], collapse = ":"))
      else ""
    )
  }
  
  # Y slope terms
  b_Y_M1_time   <- brms_coef(Y, c(time, M1))
  b_Y_M2_time   <- brms_coef(Y, c(time, M2))
  b_Y_X_time    <- brms_coef(Y, c(time, X))
  b_Y_M1M2_time <- brms_coef(Y, c(time, M1, M2))
  b_Y_XM1_time  <- brms_coef(Y, c(time, X, M1))
  
  # Mediator models
  b_X_M1  <- brms_coef(M1, c(X))
  b_M1_M2 <- brms_coef(M2, c(M1))
  
  
  assert_present <- function(post, coefs) {
    missing <- coefs[!coefs %in% names(post)]
    if (length(missing) > 0) {
      stop(
        "Missing coefficients:\n",
        paste(missing, collapse = "\n")
      )
    }
  }
  
  assert_present(
    post,
    c(
      b_X_M1,
      b_M1_M2,
      b_Y_M1_time,
      b_Y_M1M2_time,
      b_Y_M2_time
    )
  )
  
  # ---- Indirect paths ----
  
  indirect <- expand_grid(M1_val = M1_vals, M2_val = M2_vals) %>%
    mutate(
      ind_X_M1_Y = map2(M1_val, M2_val, \(m1, m2) {
        post[[b_X_M1]] *
          (post[[b_Y_M1_time]] +
             post[[b_Y_M1M2_time]] * m2)
      }),
      
      ind_M1_M2_Y = map(M2_val, \(m2) {
        post[[b_M1_M2]] *
          post[[b_Y_M2_time]]
      }),
      
      ind_X_M1_M2_Y = map2(M1_val, M2_val, \(m1, m2) {
        post[[b_X_M1]] *
          post[[b_M1_M2]] *
          post[[b_Y_M2_time]]
      })
    )
  
  
  # ---- Johnson–Neyman for M1 × M2 ----
  M2_grid <- seq(
    quantile(data[[M2]], 0.05, na.rm = TRUE),
    quantile(data[[M2]], 0.95, na.rm = TRUE),
    length.out = grid_length
  )
  
  jn_M1 <- map_dfr(M2_grid, function(m2) {
    eff <- post[[b_Y_M1_time]] +
      post[[b_Y_M1M2_time]] * m2
    tibble(
      M2 = m2,
      mean = mean(eff),
      lci = quantile(eff, alpha),
      uci = quantile(eff, 1 - alpha)
    )
  })
  
  jn_plot <- ggplot(jn_M1, aes(x = M2, y = mean)) +
    geom_ribbon(aes(ymin = lci, ymax = uci), alpha = 0.25) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(
      x = M2,
      y = glue("Effect of {M1} on change in {Y}"),
      title = "Johnson–Neyman Plot"
    ) +
    theme_minimal()
  
  # ---- Methods paragraph ----
  methods <- glue(
    "We estimated direct, indirect, and moderated mediation effects using a joint Bayesian model fit in brms.
     The outcome ({Y}) was modeled longitudinally, with change over time indexed by {time}.
     Mediation effects were defined on the slope of {Y} and computed using posterior draws as products of
     constituent paths. Moderation was evaluated via interaction terms, and conditional effects were examined
     using Johnson–Neyman regions derived from posterior credible intervals.
     All uncertainty was propagated through the posterior distribution."
  )
  
  list(
    indirect_table = indirect,
    jn_plot = jn_plot,
    jn_data = jn_M1,
    methods = methods
  )
}
