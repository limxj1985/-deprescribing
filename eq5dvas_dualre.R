library(glmmTMB)
library(mice)
library(writexl)
library(tidyverse)
library(broom.mixed)
library(performance) # Required for ICC

# =========================================================================
# 1. DATA PREPARATION (Provider Perspective Focus)
# =========================================================================

cat("\n--- Step 1: Transforming Imputed Datasets ---\n")

processed_list <- lapply(as.list(completed_datasets), function(df) {
  df %>% mutate(
    # Reverse EQ-5D VAS (Higher = Worse)
    EQ5D_VAS_reversed = 100 - eq5dvas,
    
    # Scale for Beta (0, 1) to avoid exact 0s and 1s
    EQ5D_VAS_scaled = (EQ5D_VAS_reversed + 0.5) / 101,
    
    # Standardize Confounders (Age & CCI)
    age_z = as.numeric(scale(age1)),
    comorb_z = as.numeric(scale(total_commorbids))
  )
})

# =========================================================================
# 2. POOLED MODEL FITTING (DUAL RANDOM EFFECTS)
# =========================================================================

fit_pooled_beta <- function(data_list, formula, label) {
  cat("Fitting", label, "across all imputations...\n")
  
  fits <- lapply(1:length(data_list), function(i) {
    tryCatch({
      glmmTMB(
        formula = formula, 
        data = data_list[[i]], 
        family = beta_family(),
        control = glmmTMBControl(
          optimizer = nlminb,
          optCtrl   = list(iter.max = 2000, eval.max = 2000)
        )
      )
    }, error = function(e) return(NULL))
  })
  
  # Filter only converged models
  valid_fits <- fits[!sapply(fits, is.null)]
  valid_fits <- valid_fits[sapply(valid_fits, function(m) !is.null(m$fit$convergence) && m$fit$convergence == 0)]
  
  if(length(valid_fits) > 0) return(as.mira(valid_fits)) else return(NULL)
}

# Formulas updated with Dual Random Effects: Hospital Site + Patient ID
f_basic <- EQ5D_VAS_scaled ~ Int_cont * Index1 + (1 | study_site) + (1 | subject_study_id)
f_full  <- EQ5D_VAS_scaled ~ Int_cont * Index1 + age_z + gender1 + ethnicity + comorb_z + (1 | study_site) + (1 | subject_study_id)

mids_basic <- fit_pooled_beta(processed_list, f_basic, "Basic Model (Dual-RE)")
mids_full  <- fit_pooled_beta(processed_list, f_full, "Full Model (Dual-RE)")

# =========================================================================
# 3. POOLED RESULT EXTRACTION (DUAL RE SUPPORT)
# =========================================================================

extract_pooled_results <- function(mira_obj, model_name) {
  if (is.null(mira_obj)) return(NULL)
  
  # 1. Pool Fixed Effects (Rubin's Rules)
  pooled_fixed <- pool(mira_obj)
  fixed_summary <- summary(pooled_fixed, conf.int = TRUE)
  
  ci_low_col  <- names(fixed_summary)[grep("2\\.5", names(fixed_summary))]
  ci_high_col <- names(fixed_summary)[grep("97\\.5", names(fixed_summary))]
  
  fixed_df <- fixed_summary %>%
    mutate(
      OR = round(exp(estimate), 3),
      CI_95 = paste0("(", round(exp(.data[[ci_low_col]]), 3), " - ", round(exp(.data[[ci_high_col]]), 3), ")"),
      P_Value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    dplyr::select(Variable = term, Estimate = estimate, OR, CI_95, P_Value)
  
  # 2. Fit Stats, Dual Variances & ICC (Nakagawa Approach)
  fit_metrics <- lapply(mira_obj$analyses, function(m) {
    vc <- VarCorr(m)$cond
    
    site_var <- if ("study_site" %in% names(vc)) {
      as.numeric(attr(vc$study_site, "stddev")^2)
    } else { NA_real_ }
    
    patient_var <- if ("subject_study_id" %in% names(vc)) {
      as.numeric(attr(vc$subject_study_id, "stddev")^2)
    } else { NA_real_ }
    
    icc_val <- tryCatch(as.numeric(performance::icc(m)$ICC_adjusted), error = function(e) NA_real_)
    
    data.frame(
      AIC         = AIC(m), 
      BIC         = BIC(m), 
      LogLik      = as.numeric(logLik(m)),
      Site_Var    = site_var,
      Patient_Var = patient_var,
      ICC         = icc_val
    )
  }) %>% 
    bind_rows() %>% 
    summarise(across(everything(), ~ round(mean(.x, na.rm = TRUE), 4)))
  
  return(list(name = model_name, fixed = fixed_df, fit = fit_metrics))
}

# =========================================================================
# 4. EXECUTION & EXCEL EXPORT
# =========================================================================

res_basic <- extract_pooled_results(mids_basic, "Basic Dual-RE")
res_full  <- extract_pooled_results(mids_full, "Full Dual-RE")

output_sheets <- list()
if(!is.null(res_basic)) {
  output_sheets$Basic_Fixed <- res_basic$fixed
}
if(!is.null(res_full)) {
  output_sheets$Full_Fixed <- res_full$fixed
}

# Model Comparison for Threshold Analysis justification
if(!is.null(res_basic) || !is.null(res_full)) {
  output_sheets$Model_Comparison <- bind_rows(
    if(!is.null(res_basic)) mutate(res_basic$fit, Model = "Basic Dual-RE") else NULL,
    if(!is.null(res_full))  mutate(res_full$fit, Model = "Full Dual-RE") else NULL
  )
}

write_xlsx(output_sheets, "Pooled_EQ5D_Beta_DualRE_Results.xlsx")
cat("\n✅ SUCCESS: Dual random-effects results saved for ICER Denominator calculation.\n")