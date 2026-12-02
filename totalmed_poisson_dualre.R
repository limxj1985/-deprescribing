###### GLMM POISSON ANALYSIS - DUAL RANDOM EFFECTS (SITE & PATIENT) #####
library(glmmTMB)
library(mice)
library(broom.mixed)
library(writexl)
library(tidyverse)
library(performance) # Required for ICC and Overdispersion checks

# 1. DEFINE FORMULAS WITH DUAL RANDOM EFFECTS -----------------------------
# Hospital site (cluster) + Patient ID (repeated measures)
basic_formula <- total_med ~ Int_cont + Index1 + (1 | study_site) + (1 | subject_study_id)
full_formula  <- total_med ~ Int_cont * Index1 + age_z + gender1 + ethnicity + comorb_z + 
  (1 | study_site) + (1 | subject_study_id)


# 2. MODEL FITTING FUNCTION (POISSON DUAL RE) -----------------------------

fit_glmmTMB_poisson_dual <- function(completed_datasets, formula, model_name) {
  fits <- list()
  
  for (i in 1:length(completed_datasets)) {
    cat("Fitting Poisson Dual-RE", model_name, "- imputation", i, "of", length(completed_datasets), "\n")
    
    data_curr <- completed_datasets[[i]]
    
    # Safety check & scaling
    if(!"age" %in% colnames(data_curr) && "age1" %in% colnames(data_curr)) data_curr$age <- data_curr$age1
    if(!"comorb" %in% colnames(data_curr) && "total_commorbids" %in% colnames(data_curr)) data_curr$comorb <- data_curr$total_commorbids
    
    data_curr$age_z    <- as.numeric(scale(data_curr$age))
    data_curr$comorb_z <- as.numeric(scale(data_curr$comorb))
    
    fits[[i]] <- tryCatch({
      glmmTMB(
        formula = formula,
        data    = data_curr,
        family  = poisson(link = "log"),
        control = glmmTMBControl(
          optimizer = nlminb,
          optCtrl   = list(iter.max = 2000, eval.max = 2000)
        )
      )
    }, error = function(e) {
      cat("   ⚠️ Imputation", i, "failed fitting:", e$message, "\n")
      return(NULL)
    })
  }
  
  # Filter only converged models
  successful_fits <- fits[!vapply(fits, is.null, logical(1))]
  final_fits <- successful_fits[vapply(successful_fits, function(m) !is.null(m$fit$convergence) && m$fit$convergence == 0, logical(1))]
  
  if (length(final_fits) > 0) {
    mids_object <- as.mira(final_fits)
    cat("✓", model_name, "(Poisson Dual-RE):", length(final_fits), "successful imputations.\n")
    return(mids_object)
  } else {
    cat("❌ All imputations failed for", model_name, "\n")
    return(NULL)
  }
}


# 3. EXTRACTION FUNCTIONS (DUAL RANDOM EFFECTS & DIAGNOSTICS) --------------

extract_fixed_effects_irr <- function(mira_obj) {
  if (is.null(mira_obj)) return(data.frame(Error = "No converged models"))
  
  pooled <- pool(mira_obj)
  sum_df <- summary(pooled, conf.int = TRUE)
  
  ci_low_col  <- names(sum_df)[grep("2\\.5", names(sum_df))]
  ci_high_col <- names(sum_df)[grep("97\\.5", names(sum_df))]
  
  sum_df %>%
    mutate(
      Metric  = ifelse(grepl(":", term), "Ratio of IRRs (Interaction)", "IRR"),
      IRR     = round(exp(estimate), 3),
      CI_Low  = round(exp(.data[[ci_low_col]]), 3),
      CI_High = round(exp(.data[[ci_high_col]]), 3),
      P       = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    dplyr::select(Predictor = term, Metric, IRR, CI_Low, CI_High, P)
}

extract_random_effects_summary <- function(mira_obj) {
  if (is.null(mira_obj)) return(data.frame(Error = "No converged models"))
  
  re_list <- lapply(mira_obj$analyses, function(model) {
    icc_val <- tryCatch(as.numeric(performance::icc(model)$ICC_adjusted), error = function(e) NA_real_)
    
    # Safely parse variance components for both random effects
    vc <- VarCorr(model)$cond
    
    site_var <- if ("study_site" %in% names(vc)) {
      as.numeric(attr(vc$study_site, "stddev")^2)
    } else { NA_real_ }
    
    patient_var <- if ("subject_study_id" %in% names(vc)) {
      as.numeric(attr(vc$subject_study_id, "stddev")^2)
    } else { NA_real_ }
    
    # Check for overdispersion
    disp_check <- tryCatch(performance::check_overdispersion(model)$p_value, error = function(e) NA_real_)
    
    data.frame(
      ICC              = icc_val, 
      Site_Variance    = site_var, 
      Patient_Variance = patient_var,
      Overdispersion_P = disp_check
    )
  })
  
  bind_rows(re_list) %>%
    summarise(
      Mean_ICC              = round(mean(ICC, na.rm = TRUE), 4),
      Mean_Site_Variance    = round(mean(Site_Variance, na.rm = TRUE), 4),
      Mean_Patient_Variance = round(mean(Patient_Variance, na.rm = TRUE), 4),
      Overdispersion_P_Avg  = round(mean(Overdispersion_P, na.rm = TRUE), 4),
      N_Converged           = n()
    )
}


# 4. EXECUTION & EXPORT ---------------------------------------------------

cat("=== STARTING POISSON DUAL RANDOM EFFECTS ANALYSIS ===\n")
completed_datasets <- complete(imp_result, "all")

# Run Fitting
res_basic <- fit_glmmTMB_poisson_dual(completed_datasets, basic_formula, "Basic Dual-RE")
res_full  <- fit_glmmTMB_poisson_dual(completed_datasets, full_formula, "Full Dual-RE")

# Pool & Export
output_list <- list()

if(!is.null(res_basic)) {
  output_list$Basic_Fixed  <- extract_fixed_effects_irr(res_basic)
  output_list$Basic_Random <- extract_random_effects_summary(res_basic)
}

if(!is.null(res_full)) {
  output_list$Full_Fixed  <- extract_fixed_effects_irr(res_full)
  output_list$Full_Random <- extract_random_effects_summary(res_full)
}

if(length(output_list) > 0) {
  write_xlsx(output_list, "GLMM_Poisson_DualRE_Results.xlsx")
  cat("\n✅ SUCCESS: Poisson Dual-RE GLMM results saved to 'GLMM_Poisson_DualRE_Results.xlsx'\n")
} else {
  cat("\n❌ FAILURE: No models converged.\n")
}