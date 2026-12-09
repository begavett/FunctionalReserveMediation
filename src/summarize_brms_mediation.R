library(brms)
library(dplyr)
library(stringr)
library(purrr)

summarize_brms_mediation <- function(brms_fit) {
  
  # 1️⃣ Extract posterior draws
  post <- as_draws_df(brms_fit)
  
  # Keep only numeric columns
  post <- post %>% select(where(is.numeric))
  
  # Keep only population-level fixed effects (exclude random effects)
  post <- post %>% select(starts_with("b_"))
  
  # 2️⃣ Identify all coefficient names
  all_effects <- colnames(post)
  
  # Separate main effects and interactions
  main_effects <- all_effects[!str_detect(all_effects, ":")]
  interactions <- all_effects[str_detect(all_effects, ":")]
  
  # 3️⃣ Parse main effects: b_<outcome>_<predictor>
  effect_list <- map(main_effects, function(bname) {
    parts <- str_split(bname, "_")[[1]]
    if(length(parts) < 3) return(NULL)
    list(
      coef_name = bname,
      outcome = parts[2],
      predictor = paste(parts[3:length(parts)], collapse = "_")
    )
  }) %>% compact()
  
  # 4️⃣ Detect serial mediation paths (predictor is also an outcome)
  indirect_effects <- list()
  outcomes <- map_chr(effect_list, "outcome")
  
  for(eff in effect_list) {
    pred <- eff$predictor
    out  <- eff$outcome
    
    if(pred %in% outcomes) {
      # Find the coefficient where predictor is outcome
      coef1 <- effect_list[[which(outcomes == pred)[1]]]$coef_name
      coef2 <- eff$coef_name
      
      indirect_effects[[paste0(pred, "_to_", out)]] <- list(
        posterior = as.numeric(post[[coef1]]) * as.numeric(post[[coef2]]),
        description = paste0(pred, " has an indirect effect on ", out, " via ", pred)
      )
    }
  }
  
  # 5️⃣ Direct effects (not in serial mediation)
  direct_effects <- map(effect_list, function(eff) {
    key <- paste0(eff$predictor, "_to_", eff$outcome)
    if(key %in% names(indirect_effects)) return(NULL)
    list(
      posterior = as.numeric(post[[eff$coef_name]]),
      description = paste0(eff$predictor, " has a direct effect on ", eff$outcome)
    )
  }) %>% compact()
  
  # 6️⃣ Moderated effects (interaction terms)
  moderated_effects <- map(interactions, function(int_name) {
    desc <- str_remove(int_name, "^b_")
    desc <- str_replace_all(desc, "_", " ")
    list(
      posterior = as.numeric(post[[int_name]]),
      description = paste0("Moderated effect of ", desc)
    )
  })
  
  # 7️⃣ Combine all effects
  all_effects_list <- c(indirect_effects, direct_effects, moderated_effects)
  
  # 8️⃣ Summarize in plain language (numeric-safe)
  plain_text <- map(all_effects_list, function(eff) {
    posterior_vec <- as.numeric(eff$posterior)
    
    # Compute mean and 95% credible interval
    mean_val <- mean(posterior_vec)
    ci_low   <- quantile(posterior_vec, 0.025)
    ci_high  <- quantile(posterior_vec, 0.975)
    
    paste0(
      eff$description, ": mean = ", round(mean_val, 3),
      ", 95% CI [", round(ci_low, 3), ", ", round(ci_high, 3), "]"
    )
  })
  
  return(plain_text)
}
