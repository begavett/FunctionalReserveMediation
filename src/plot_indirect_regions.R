#' Plot regions of indirect effects (Bayesian Johnson–Neyman style)
#'
#' @description
#' Creates uncertainty-first plots for moderated indirect effects,
#' highlighting regions where the credible interval excludes zero.
#'
#' @param summary_tbl Output from summarize_indirect_draws()
#' @param moderator Name of the moderator to place on the x-axis
#' @param facet_by Optional variable to facet by (default = "path")
#' @param rope Optional numeric vector of length 2 defining a ROPE
#' @param ci_label Label for the credible interval (default "95% CI")
#'
#' @return A ggplot object
#' @export
plot_indirect_regions <- function(
    summary_tbl,
    x_var,
    facet_by = "path",
    rope = NULL
) {
  
  stopifnot(x_var %in% names(summary_tbl))
  
  plot_data <- summary_tbl %>%
    mutate(sig_region = direction_class)
  
  p <- ggplot(plot_data, aes(x = .data[[x_var]], y = mean)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = lci, ymax = uci, fill = sig_region), alpha = 0.25) +
    geom_line(size = 1) +
    scale_fill_manual(
      values = c(positive="#2c7fb8", negative="#d95f0e", inconclusive="grey70"),
      name="Region"
    ) +
    labs(x = x_var, y = "Conditional Indirect Effect") +
    theme_minimal(base_size = 13)
  
  if(!is.null(facet_by) & facet_by %in% names(summary_tbl)){
    p <- p + facet_wrap(stats::as.formula(paste("~", facet_by)))
  }
  
  if(!is.null(rope)){
    p <- p + annotate("rect", xmin=-Inf, xmax=Inf, ymin=rope[1], ymax=rope[2], alpha=0.15, fill="grey40")
  }
  
  p
}
