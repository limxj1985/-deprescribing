###### GLMM ANALYSIS - RECOVERY & ROBUST POOLING #####
library(glmmTMB)
library(mice)
library(broom.mixed)
library(writexl)
library(tidyverse)

# 1. DEFINE FORMULAS ------------------------------------------------------
# SYNCED: Using the _z names we create in the function below
basic_formula <- total_med ~ Int_cont + Index1 + (1 | study_site )
full_formula  <- total_med ~ Int_cont * Index1 + age_z + gender1 + ethnicity + comorb_z + (1 | study_site )

# 2. IMPROVED MODEL FITTING FUNCTION --------------------------------------

fit_glmmTMB_imputation <- function(completed_datasets, formula, model_name) {
  fits <- list()
  
  for (i in 1:length(completed_datasets)) {
    cat("Fitting", model_name, "- imputation", i, "of", length(completed_datasets), "\n")
    
    data_curr <- completed_datasets[[i]]
    
    # SAFETY CHECK & SCALING
    if(!"age" %in% colnames(data_curr) && "age1" %in% colnames(data_curr)) data_curr$age <- data_curr$age1
    if(!"comorb" %in% colnames(data_curr) && "total_commorbids" %in% colnames(data_curr)) data_curr$comorb <- data_curr$total_commorbids
    
    # Create the Z-scaled variables used in the formulas
    data_curr$age_z <- as.numeric(scale(data_curr$age))
    data_curr$comorb_z <- as.numeric(scale(data_curr$comorb))
    
    fits[[i]] <- tryCatch({
      # Primary Strategy
      model <- glmmTMB(
        formula = formula,
        data = data_curr,
        family = nbinom1, 
        control = glmmTMBControl(optimizer = nlminb)
      )
      
      # Check convergence
      if (model$fit$convergence != 0) {
        # Fallback Strategy
        model <- glmmTMB(
          formula = formula,
          data = data_curr,
          family = nbinom1,
          control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS"))
        )
      }
      model
    }, error = function(e) {
      cat("  ⚠️ Imputation", i, "failed fitting.\n")
      return(NULL)
    })
  }
  
  # Filter only converged models
  successful_fits <- fits[!sapply(fits, is.null)]
  final_fits <- successful_fits[sapply(successful_fits, function(m) m$fit$convergence == 0)]
  
  if (length(final_fits) > 0) {
    # as.mira is what pool() expects
    mids_object <- as.mira(final_fits)
    cat("✓", model_name, ":", length(final_fits), "successful imputations.\n")
    return(mids_object)
  } else {
    return(NULL)
  }
}

# 3. EXTRACTION FUNCTIONS --------------------------------------------------

extract_fixed_effects_irr <- function(mira_obj) {
  if (is.null(mira_obj)) return(data.frame(Error = "No converged models"))
  
  pooled <- pool(mira_obj)
  summary(pooled, conf.int = TRUE) %>%
    mutate(
      IRR = round(exp(estimate), 3),
      CI_Low = round(exp(`2.5 %`), 3),
      CI_High = round(exp(`97.5 %`), 3),
      P = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(Predictor = term, IRR, CI_Low, CI_High, P)
}

library(performance)

extract_random_effects_summary <- function(mira_obj) {
  if (is.null(mira_obj)) return(data.frame(Error = "No converged models"))
  
  icc_list <- lapply(mira_obj$analyses, function(model) {
    # This automatically handles the Negative Binomial distribution math
    icc_val <- performance::icc(model)$ICC_adjusted
    
    vc <- VarCorr(model)
    site_var <- as.numeric(vc$cond[[1]][1,1])
    
    data.frame(ICC = icc_val, Variance = site_var)
  })
  
  bind_rows(icc_list) %>%
    summarise(
      Effect = "Study Site (Random Effect)",
      Mean_ICC = round(mean(ICC), 4),
      Mean_Variance = round(mean(Variance), 4),
      N_Converged = n()
    )
}

# 4. EXECUTION ------------------------------------------------------------

cat("=== STARTING STABILIZED ANALYSIS ===\n")
completed_datasets <- complete(imp_result, "all")

# Run Fitting
res_basic <- fit_glmmTMB_imputation(completed_datasets, basic_formula, "Basic")
res_full  <- fit_glmmTMB_imputation(completed_datasets, full_formula, "Full")

# Pool & Export
output_list <- list()

if(!is.null(res_basic)) {
  output_list$Basic_Fixed <- extract_fixed_effects_irr(res_basic)
  output_list$Basic_Random <- extract_random_effects_summary(res_basic)
}

if(!is.null(res_full)) {
  output_list$Full_Fixed <- extract_fixed_effects_irr(res_full)
  output_list$Full_Random <- extract_random_effects_summary(res_full)
}

if(length(output_list) > 0) {
  write_xlsx(output_list, "GLMM_Final_Results.xlsx")
  cat("\n✅ SUCCESS: Results saved to 'GLMM_Final_Results.xlsx'\n")
} else {
  cat("\n❌ FAILURE: No models converged.\n")
}