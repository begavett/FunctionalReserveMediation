#' Summarize posterior draws for indirect effects
#'
#' @description
#' Summarizes posterior draws for moderated mediation indirect effects,
#' returning credible intervals, posterior probabilities, and
#' qualitative region classifications recommended in the literature.
#'
#' @param indirect_table Tibble with moderator columns and list-columns
#'   of posterior draws.
#' @param paths Character vector of indirect effect columns.
#' @param moderators Character vector of moderator columns.
#' @param ci Credible interval width (default = 0.95).
#' @param direction Direction for posterior probability ("gt0" or "lt0").
#' @param rope Optional numeric vector of length 2 defining a ROPE.
#'
#' @return Tidy tibble with posterior summaries and qualitative labels.
#' @export
summarize_indirect_draws <- function(post_df, paths, moderators, ci = 0.95,
                                     direction = c("gt0","lt0"), rope = NULL) {
  direction <- match.arg(direction)
  alpha <- (1 - ci)/2
  
  # Create grid of all moderator combinations
  mod_grid <- expand.grid(moderators, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  
  # Loop over all moderator combinations
  results <- do.call(rbind, lapply(seq_len(nrow(mod_grid)), function(i) {
    row <- mod_grid[i, , drop = FALSE]
    
    do.call(rbind, lapply(names(paths), function(path_name) {
      draws_vec <- paths[[path_name]](post_df, row)
      tibble(
        path = path_name,
        mean = mean(draws_vec),
        lci  = quantile(draws_vec, alpha),
        uci  = quantile(draws_vec, 1 - alpha),
        p_dir = if(direction=="gt0") mean(draws_vec > 0) else mean(draws_vec < 0),
        draws = list(draws_vec)
      ) %>% bind_cols(row)
    }))
  }))
  
  # Add qualitative labels
  results <- results %>%
    mutate(
      direction_class = case_when(
        lci > 0 ~ "positive",
        uci < 0 ~ "negative",
        TRUE    ~ "inconclusive"
      ),
      support_strength = case_when(
        p_dir >= 0.95 ~ "strong",
        p_dir >= 0.8  ~ "moderate",
        TRUE          ~ "weak"
      ),
      p_rope = if(is.null(rope)) NA_real_ else map_dbl(draws, \(x) mean(x > rope[1] & x < rope[2]))
    )
  
  results
}

# ---------------------------
# 2. Example: define paths
# ---------------------------
# Each path is a function(post_df, moderators_row) returning numeric vector of draws
# Example for X -> M1 -> M2 -> Y model
# Replace "b_M1", "b_M2", "b_X", "b_XY", "b_M1:M2" with your actual brms posterior column names
paths <- list(
  ind_M1_M2_Y = function(post_df, mods) {
    b_M1_cond <- post_df$b_M1 + post_df$`b_M1:M2` * mods$M2_val
    b_M1_cond * post_df$b_M2
  },
  
  ind_X_M1_M2_Y = function(post_df, mods) {
    b_X_M1 <- post_df$b_X
    b_M1_cond <- post_df$b_M1 + post_df$`b_M1:M2` * mods$M2_val
    b_X_M1 * b_M1_cond * post_df$b_M2
  },
  
  ind_X_Y = function(post_df, mods) {
    post_df$b_XY
  }
)

# ---------------------------
# 3. Moderator grid
# ---------------------------
moderators <- list(
  M1_val = seq(-2, 2, length.out = 5),
  M2_val = seq(-2, 2, length.out = 5)
)

# ---------------------------
# 4. Extract posterior draws from brms
# ---------------------------
# post_df <- as_draws_df(joint_model)  # your brms joint model
# For demonstration, simulate numeric columns
# post_df <- data.frame(b_X = rnorm(4000), b_M1 = rnorm(4000),
#                       b_M2 = rnorm(4000), `b_M1:M2` = rnorm(4000),
#                       b_XY = rnorm(4000))

# ---------------------------
# 5. Compute conditional indirect effects
# ---------------------------
# summary_tbl <- compute_conditional_indirects(post_df, paths, moderators, ci = 0.95,
#                                              direction = "gt0", rope = c(-0.001, 0.001))

# ---------------------------
# 6. Plotting function
# ---------------------------
plot_conditional_indirects <- function(summary_tbl, x_var, facet_by = "path", rope = NULL){
  stopifnot(x_var %in% names(summary_tbl))
  
  plot_data <- summary_tbl %>% mutate(sig_region = direction_class)
  
  p <- ggplot(plot_data, aes(x = .data[[x_var]], y = mean)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = lci, ymax = uci, fill = sig_region), alpha = 0.25) +
    geom_line(size = 1) +
    scale_fill_manual(values = c(positive="#2c7fb8", negative="#d95f0e", inconclusive="grey70")) +
    labs(x = x_var, y = "Conditional Indirect Effect") +
    theme_minimal(base_size = 13)
  
  if(!is.null(facet_by) & facet_by %in% names(summary_tbl)){
    p <- p + facet_wrap(stats::as.formula(paste("~", facet_by)))
  }
  
  if(!is.null(rope)){
    p <- p + annotate("rect", xmin=-Inf, xmax=Inf, ymin=rope[1], ymax=rope[2],
                      alpha=0.15, fill="grey40")
  }
  
  p
}

