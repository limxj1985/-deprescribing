###### GLMM ANALYSIS - WITH COMPLETE FIT STATISTICS #####
library(glmmTMB)
library(mice)
library(broom.mixed)
library(writexl)
library(tidyverse)

# 1. DEFINE MODELS --------------------------------------------------------
# Using scaled variables (age and comorb) defined inside the fitting function
basic_formula <- total_pim ~ Int_cont * Index1 + (1 | study_site)
full_formula  <- total_pim ~ Int_cont * Index1 + age + gender1 + ethnicity + comorb + (1 | study_site)

# 2. ROBUST MODEL FITTING FUNCTION ----------------------------------------
fit_glmmTMB_imputation <- function(completed_datasets, formula, model_name) {
  fits <- list()
  for (i in 1:length(completed_datasets)) {
    cat("Fitting", model_name, "- imputation", i, "of", length(completed_datasets), "\n")
    
    data_curr <- completed_datasets[[i]]
    # Scaling here keeps the original column names 'age' and 'comorb' for the formula
    data_curr$age <- as.numeric(scale(data_curr$age1))
    data_curr$comorb <- as.numeric(scale(data_curr$total_commorbids))
    
    fits[[i]] <- tryCatch({
      glmmTMB(
        formula = formula,
        data = data_curr,
        family = nbinom1,
        control = glmmTMBControl(optimizer = nlminb)
      )
    }, error = function(e) {
      cat("  ⚠️ Failed for imputation", i, ":", e$message, "\n")
      return(NULL)
    })
  }
  
  # Filter only successful/converged fits
  successful_fits <- fits[!sapply(fits, is.null)]
  
  # Ensure indices are handled as a vector to avoid 'invalid subscript type list'
  valid_idx <- unlist(lapply(successful_fits, function(m) m$fit$convergence == 0))
  final_fits <- successful_fits[valid_idx]
  
  if (length(final_fits) > 0) {
    mids_object <- as.mira(final_fits)
    cat("✓", model_name, "successfully fitted", length(final_fits), "imputations\n")
    return(mids_object)
  } else {
    stop(paste("❌ All imputations failed for", model_name))
  }
}

# 3. UPDATED EXTRACTION FUNCTIONS (INCLUDING R2 & FIT STATS) --------------

extract_model_metrics <- function(model) {
  # 1. Use the performance package for robust ICC and R2
  # This handles the complex nbinom1 variance math automatically
  icc_stats <- performance::icc(model)
  r2_stats  <- performance::r2(model)
  
  # 2. Extract specific values
  icc_val        <- icc_stats$ICC_adjusted
  r2_marginal    <- r2_stats$R2_marginal
  r2_conditional <- r2_stats$R2_conditional
  
  # 3. Standard Fit Metrics
  vc <- VarCorr(model)
  re_name <- names(vc$cond)[1]
  site_variance <- as.numeric(vc$cond[[re_name]][1,1])
  
  return(data.frame(
    AIC = AIC(model),
    BIC = BIC(model),
    LogLik = as.numeric(logLik(model)),
    Site_Variance = site_variance,
    ICC = icc_val,
    Marginal_R2 = r2_marginal,
    Conditional_R2 = r2_conditional,
    N_Groups = nrow(ranef(model)$cond[[re_name]])
  ))
}

# 4. COMPREHENSIVE RESULTS WRAPPER ----------------------------------------

extract_comprehensive_results <- function(mids_object, model_name) {
  # 1. Pool Fixed Effects
  pooled <- pool(mids_object)
  fixed_summary <- summary(pooled, conf.int = TRUE) %>%
    mutate(
      IRR = round(exp(estimate), 3),
      CI_Low = round(exp(`2.5 %`), 3),
      CI_High = round(exp(`97.5 %`), 3),
      P_Value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(Predictor = term, IRR, CI_Low, CI_High, P_Value)
  
  # 2. Average Fit Statistics
  fit_list <- lapply(mids_object$analyses, extract_model_metrics)
  avg_fit <- bind_rows(fit_list) %>% 
    summarise(across(everything(), \(x) round(mean(x, na.rm = TRUE), 4)))
  
  # 3. Random Coefficients
  rand_coefs <- extract_random_coefficients(mids_object)
  
  return(list(
    fixed = fixed_summary,
    random = rand_coefs,
    fit = avg_fit
  ))
}

# 5. EXECUTION & EXPORT ---------------------------------------------------

cat("=== STARTING ANALYSIS ===\n")
completed_datasets <- complete(imp_result, "all")

# Fit
res_basic_mids <- fit_glmmTMB_imputation(completed_datasets, basic_formula, "Basic")
res_full_mids  <- fit_glmmTMB_imputation(completed_datasets, full_formula, "Full")

# Extract
basic_out <- extract_comprehensive_results(res_basic_mids, "Basic Model")
full_out  <- extract_comprehensive_results(res_full_mids, "Full Model")

# Compile Excel
excel_list <- list(
  "Model_Comparison" = rbind(
    mutate(basic_out$fit, Model = "Basic"),
    mutate(full_out$fit, Model = "Full")
  ),
  "Basic_Fixed_Effects" = basic_out$fixed,
  "Full_Fixed_Effects"  = full_out$fixed,
  "Basic_Site_Effects"  = basic_out$random,
  "Full_Site_Effects"   = full_out$random
)

write_xlsx(excel_list, "GLMM_Comprehensive_Results.xlsx")
cat("\n✅ SUCCESS: Results saved to 'GLMM_Cotal_pimResults.xlsx'\n")