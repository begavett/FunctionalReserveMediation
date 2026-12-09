library(brms)
library(dplyr)
library(purrr)
library(tidyr)

summarize_counterfactual <- function(
    brms_fit,
    data,
    x_var = "PA60",
    mediators = c("SPPBInt", "FR"),
    y_var = "cdr01",
    time_var = "Time",
    time_points = c(0, 1),       # 0=intercept, 1=slope
    moderator = NULL,
    mediator_grid = NULL
) {
  
  # 1️⃣ Default mediator grid if none provided
  if(is.null(mediator_grid)) {
    mediator_grid <- list()
    for(m in mediators) {
      mean_val <- mean(data[[m]], na.rm = TRUE)
      sd_val <- sd(data[[m]], na.rm = TRUE)
      mediator_grid[[m]] <- c(mean_val - sd_val, mean_val, mean_val + sd_val)
    }
  }
  
  # 2️⃣ Determine moderator levels
  mod_levels <- if(!is.null(moderator)) unique(data[[moderator]]) else NA
  
  results <- list()
  
  # 3️⃣ Loop over moderator levels
  for(mod_val in mod_levels) {
    data_group <- if(!is.null(moderator)) data[data[[moderator]] == mod_val, , drop = FALSE] else data
    mod_val_chr <- if(!is.null(moderator)) as.character(mod_val) else "All"
    
    # 4️⃣ Loop over mediator grid combinations
    grid_combinations <- expand.grid(mediator_grid)
    
    for(grid_idx in 1:nrow(grid_combinations)) {
      mediator_values <- grid_combinations[grid_idx, , drop = FALSE]
      
      # 5️⃣ Loop over time points
      for(t in time_points) {
        # Prepare newdata for the 3 counterfactual scenarios
        data_X0 <- data_group
        data_X1 <- data_group
        data_X1_M0 <- data_group
        
        # Set X and Time
        data_X0[[x_var]] <- 0
        data_X1[[x_var]] <- 1
        data_X1_M0[[x_var]] <- 1
        data_X0[[time_var]] <- t
        data_X1[[time_var]] <- t
        data_X1_M0[[time_var]] <- t
        
        # Set mediators to the grid values
        for(m in mediators) {
          data_X0[[m]] <- mediator_values[[m]]
          data_X1[[m]] <- mediator_values[[m]]
          data_X1_M0[[m]] <- mediator_values[[m]]
        }
        
        # 6️⃣ Predict posterior draws for Y
        Y_X0 <- posterior_linpred(brms_fit, newdata = data_X0, re_formula = NULL, resp = y_var)
        Y_X1 <- posterior_linpred(brms_fit, newdata = data_X1, re_formula = NULL, resp = y_var)
        Y_X1_M0 <- posterior_linpred(brms_fit, newdata = data_X1_M0, re_formula = NULL, resp = y_var)
        
        # 7️⃣ Compute counterfactual effects
        NDE_draws <- Y_X1_M0 - Y_X0
        NIE_draws <- Y_X1 - Y_X1_M0
        Total_draws <- Y_X1 - Y_X0
        
        # 8️⃣ Helper function to summarize posterior draws
        summarize_draws <- function(draws_matrix, label, path_desc) {
          tibble(
            Subgroup = mod_val_chr,
            GridID = grid_idx,
            Time = t,
            EffectType = label,
            mean = mean(draws_matrix),
            ci_low = quantile(draws_matrix, 0.025),
            ci_high = quantile(draws_matrix, 0.975),
            Path = path_desc,
            !!mediators[1] := mediator_values[[mediators[1]]],
            !!mediators[2] := mediator_values[[mediators[2]]]
          )
        }
        
        # 9️⃣ Natural-language path descriptions
        path_direct <- paste(x_var, "→", y_var)
        path_indirect <- paste(x_var, paste(mediators, collapse = " → "), "→", y_var)
        path_total <- paste(x_var, "(Total) →", y_var)
        
        summary_NDE <- summarize_draws(NDE_draws, "NDE", path_direct)
        summary_NIE <- summarize_draws(NIE_draws, "NIE", path_indirect)
        summary_Total <- summarize_draws(Total_draws, "Total", path_total)
        
        results[[paste0(mod_val_chr, "_", grid_idx, "_t", t)]] <- bind_rows(summary_NDE, summary_NIE, summary_Total)
      } # time loop
    } # grid loop
  } # moderator loop
  
  tidy_table <- bind_rows(results)
  return(tidy_table)
}



library(ggplot2)
library(dplyr)

plot_serial_moderated_mediation_forest <- function(
    med_table,
    mediators = c("SPPBInt", "FR"),
    moderator = NULL,
    time_var = "Time"
) {
  
  # 1️⃣ Create columns for plotting
  med_table <- med_table %>%
    mutate(
      EffectType = factor(EffectType, levels = c("NDE", "NIE", "Total")),
      TimeLabel = ifelse(.data[[time_var]] == 0, "Intercept", paste0("Slope t=", .data[[time_var]])),
      MediatorCombo = paste0(
        mediators[1], "=", .data[[mediators[1]]], ", ",
        mediators[2], "=", .data[[mediators[2]]])
    )
  
  # 2️⃣ Decide facetting based on moderator
  if(!is.null(moderator)) {
    p <- ggplot(med_table, aes(x = mean, y = MediatorCombo, color = EffectType, shape = EffectType)) +
      geom_point(position = position_dodge(width = 0.6), size = 3) +
      geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.2, position = position_dodge(width = 0.6)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      facet_grid(rows = vars(TimeLabel), cols = vars(.data[[moderator]]), scales = "free_y") +
      labs(
        x = "Estimated Effect (posterior mean)",
        y = "Mediator Grid Combination",
        color = "Effect Type",
        shape = "Effect Type",
        title = "Forest Plot of NDE, NIE, and Total Effects",
        subtitle = "Faceted by moderator level and intercept/slope"
      ) +
      theme_minimal(base_size = 14) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
  } else {
    p <- ggplot(med_table, aes(x = mean, y = MediatorCombo, color = EffectType, shape = EffectType)) +
      geom_point(position = position_dodge(width = 0.6), size = 3) +
      geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.2, position = position_dodge(width = 0.6)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      facet_wrap(~TimeLabel, scales = "free_y") +
      labs(
        x = "Estimated Effect (posterior mean)",
        y = "Mediator Grid Combination",
        color = "Effect Type",
        shape = "Effect Type",
        title = "Forest Plot of NDE, NIE, and Total Effects",
        subtitle = "Faceted by intercept/slope"
      ) +
      theme_minimal(base_size = 14) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
  }
  
  return(p)
}