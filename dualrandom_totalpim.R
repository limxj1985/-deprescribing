###### GLMM ANALYSIS - DUAL RANDOM EFFECTS (SITE & PATIENT) #####
library(glmmTMB)
library(mice)
library(broom.mixed)
library(writexl)
library(tidyverse)
library(performance)

# 1. DEFINE MODELS WITH DUAL RANDOM EFFECTS -------------------------------
# Hospital site (cluster) + Patient ID (repeated measures)
basic_formula <- total_pim ~ Int_cont * Index1 + (1 | study_site) + (1 | subject_study_id)
full_formula  <- total_pim ~ Int_cont * Index1 + age + gender1 + ethnicity + comorb + 
  (1 | study_site) + (1 | subject_study_id)


# 2. ROBUST MODEL FITTING FUNCTION ----------------------------------------

fit_glmmTMB_imputation <- function(completed_datasets, formula, model_name) {
  fits <- list()
  for (i in 1:length(completed_datasets)) {
    cat("Fitting", model_name, "- imputation", i, "of", length(completed_datasets), "\n")
    
    data_curr <- completed_datasets[[i]]
    
    # Scale continuous predictors while keeping original column names
    if ("age1" %in% colnames(data_curr)) data_curr$age <- as.numeric(scale(data_curr$age1))
    if ("total_commorbids" %in% colnames(data_curr)) data_curr$comorb <- as.numeric(scale(data_curr$total_commorbids))
    
    fits[[i]] <- tryCatch({
      # nbinom2 provides superior numerical stability for dual random effects
      model <- glmmTMB(
        formula = formula,
        data    = data_curr,
        family  = nbinom2,
        control = glmmTMBControl(
          optimizer = nlminb,
          optCtrl   = list(iter.max = 2000, eval.max = 2000)
        )
      )
      
      # BFGS Fallback if primary optimizer fails to converge
      if (!is.null(model$fit$convergence) && model$fit$convergence != 0) {
        cat("   -> Switching to BFGS optimizer...\n")
        model <- glmmTMB(
          formula = formula,
          data    = data_curr,
          family  = nbinom2,
          control = glmmTMBControl(
            optimizer = optim, 
            optArgs   = list(method = "BFGS"),
            optCtrl   = list(maxit = 2000)
          )
        )
      }
      
      if (!is.null(model$fit$convergence) && model$fit$convergence == 0) {
        model
      } else {
        NULL
      }
    }, error = function(e) {
      cat("   ⚠️ Failed for imputation", i, ":", e$message, "\n")
      return(NULL)
    })
  }
  
  # Filter only successful/converged fits using atomic logical vector
  successful_fits <- fits[!vapply(fits, is.null, logical(1))]
  
  if (length(successful_fits) > 0) {
    mids_object <- as.mira(successful_fits)
    cat("✓", model_name, "successfully fitted", length(successful_fits), "imputations\n")
    return(mids_object)
  } else {
    stop(paste("❌ All imputations failed for", model_name))
  }
}


# 3. EXTRACTION FUNCTIONS (DUAL VARIANCE & FIT METRICS) -------------------

extract_model_metrics <- function(model) {
  # Performance package handles complex distribution math automatically
  icc_stats <- tryCatch(performance::icc(model), error = function(e) NULL)
  r2_stats  <- tryCatch(performance::r2(model), error = function(e) NULL)
  
  icc_val        <- if (!is.null(icc_stats)) as.numeric(icc_stats$ICC_adjusted) else NA_real_
  r2_marginal    <- if (!is.null(r2_stats)) as.numeric(r2_stats$R2_marginal) else NA_real_
  r2_conditional <- if (!is.null(r2_stats)) as.numeric(r2_stats$R2_conditional) else NA_real_
  
  # Safely extract variance components for both random effects
  vc <- VarCorr(model)$cond
  site_variance    <- ifelse("study_site" %in% names(vc), as.numeric(attr(vc$study_site, "stddev")^2), NA_real_)
  patient_variance <- ifelse("subject_study_id" %in% names(vc), as.numeric(attr(vc$subject_study_id, "stddev")^2), NA_real_)
  
  return(data.frame(
    AIC              = AIC(model),
    BIC              = BIC(model),
    LogLik           = as.numeric(logLik(model)),
    Site_Variance    = site_variance,
    Patient_Variance = patient_variance,
    ICC              = icc_val,
    Marginal_R2      = r2_marginal,
    Conditional_R2   = r2_conditional,
    N_Sites          = ifelse("study_site" %in% names(vc), nrow(ranef(model)$cond$study_site), NA_integer_),
    N_Patients       = ifelse("subject_study_id" %in% names(vc), nrow(ranef(model)$cond$subject_study_id), NA_integer_)
  ))
}


# 4. COMPREHENSIVE RESULTS WRAPPER ----------------------------------------

extract_comprehensive_results <- function(mids_object, model_name) {
  # 1. Pool Fixed Effects
  pooled <- pool(mids_object)
  sum_df <- summary(pooled, conf.int = TRUE)
  
  ci_low_col  <- names(sum_df)[grep("2\\.5", names(sum_df))]
  ci_high_col <- names(sum_df)[grep("97\\.5", names(sum_df))]
  
  fixed_summary <- sum_df %>%
    mutate(
      Metric  = ifelse(grepl(":", term), "Ratio of IRRs (Interaction)", "IRR"),
      IRR     = round(exp(estimate), 3),
      CI_Low  = round(exp(.data[[ci_low_col]]), 3),
      CI_High = round(exp(.data[[ci_high_col]]), 3),
      P_Value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    dplyr::select(Predictor = term, Metric, IRR, CI_Low, CI_High, P_Value)
  
  # 2. Average Fit Statistics Across Imputations
  fit_list <- lapply(mids_object$analyses, extract_model_metrics)
  avg_fit  <- bind_rows(fit_list) %>% 
    summarise(across(everything(), \(x) round(mean(x, na.rm = TRUE), 4)))
  
  return(list(
    fixed = fixed_summary,
    fit   = avg_fit
  ))
}


# 5. EXECUTION & EXPORT ---------------------------------------------------

cat("=== STARTING DUAL RANDOM-EFFECTS ANALYSIS ===\n")
completed_datasets <- complete(imp_result, "all")

# Fit Models
res_basic_mids <- fit_glmmTMB_imputation(completed_datasets, basic_formula, "Basic Dual-RE")
res_full_mids  <- fit_glmmTMB_imputation(completed_datasets, full_formula, "Full Dual-RE")

# Extract Results
basic_out <- extract_comprehensive_results(res_basic_mids, "Basic Model")
full_out  <- extract_comprehensive_results(res_full_mids, "Full Model")

# Compile Excel Workbook
excel_list <- list(
  "Model_Fit_Comparison" = rbind(
    mutate(basic_out$fit, Model = "Basic Dual-RE"),
    mutate(full_out$fit, Model = "Full Dual-RE")
  ),
  "Basic_Fixed_Effects"  = basic_out$fixed,
  "Full_Fixed_Effects"   = full_out$fixed
)

write_xlsx(excel_list, "GLMM_DualRE_Comprehensive_Results.xlsx")
cat("\n✅ SUCCESS: Results saved to 'GLMM_DualRE_Comprehensive_Results.xlsx'\n")