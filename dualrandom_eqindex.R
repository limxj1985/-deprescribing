# 1. DATA PREPARATION: Transforming the Imputed Datasets
# =========================================================================
library(glmmTMB)
library(mice)
library(writexl)
library(tidyverse)
library(performance)

imputed_list <- complete(imp_result, "all")
constant <- 0.001

all_data_combined <- complete(imp_result, "long")
min_util <- min(all_data_combined$EQ_index, na.rm = TRUE)
max_util <- max(all_data_combined$EQ_index, na.rm = TRUE)
range_length <- max_util - min_util
denominator <- range_length + (2 * constant)

processed_list <- lapply(imputed_list, function(df) {
  df %>%
    mutate(
      EQ_index_reversed = max_util - EQ_index,
      EQ_index_scaled_beta = (EQ_index_reversed + constant) / denominator,
      # STANDARDIZE NAMES AND SCALING
      age_z = as.numeric(scale(age1)),
      comorb_z = as.numeric(scale(total_commorbids))
    )
})


# 2. MODEL FITTING (DUAL RANDOM EFFECTS)
# =========================================================================
# Formula includes Hospital site (cluster) + Patient ID (repeated measures)
basic_formula <- EQ_index_scaled_beta ~ Int_cont * Index1 + (1 | study_site) + (1 | subject_study_id)

full_formula  <- EQ_index_scaled_beta ~ Int_cont * Index1 + 
  age_z + gender1 + ethnicity + comorb_z + (1 | study_site) + (1 | subject_study_id)

fit_beta_model <- function(data_list, formula, label) {
  fits <- list()
  for (i in 1:length(data_list)) {
    cat("Fitting", label, "- Imputation", i, "\n")
    fits[[i]] <- tryCatch({
      glmmTMB(
        formula = formula, 
        data    = data_list[[i]], 
        family  = beta_family(),
        control = glmmTMBControl(
          optimizer = nlminb,
          optCtrl   = list(iter.max = 2000, eval.max = 2000)
        )
      )
    }, error = function(e) {
      cat("   ⚠️ Error in imputation", i, ":", e$message, "\n")
      return(NULL)
    })
  }
  
  # Filter only converged models
  successful_fits <- fits[!vapply(fits, is.null, logical(1))]
  if(length(successful_fits) == 0) return(NULL)
  
  valid_indices <- unlist(lapply(successful_fits, function(m) !is.null(m$fit$convergence) && m$fit$convergence == 0))
  final_fits <- successful_fits[valid_indices]
  
  if(length(final_fits) > 0) return(as.mira(final_fits)) else return(NULL)
}

mids_basic <- fit_beta_model(processed_list, basic_formula, "Basic Beta Dual-RE")
mids_full  <- fit_beta_model(processed_list, full_formula, "Full Beta Dual-RE")


# 3. RESULT EXTRACTION (DUAL RE SUPPORT)
# =========================================================================
extract_beta_results <- function(mids_obj) {
  if (is.null(mids_obj)) return(NULL)
  
  if (!requireNamespace("performance", quietly = TRUE)) {
    stop("Package 'performance' is required. Please install it.")
  }
  
  # 1. Pool Fixed Effects
  pooled_fixed  <- pool(mids_obj)
  summary_fixed <- summary(pooled_fixed, conf.int = TRUE)
  
  ci_low_col  <- names(summary_fixed)[grep("2\\.5", names(summary_fixed))]
  ci_high_col <- names(summary_fixed)[grep("97\\.5", names(summary_fixed))]
  
  fixed_df <- summary_fixed %>%
    mutate(
      OR      = round(exp(estimate), 3),
      CI_95   = paste0("(", round(exp(.data[[ci_low_col]]), 3), " - ", round(exp(.data[[ci_high_col]]), 3), ")"),
      P_Value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    dplyr::select(Variable = term, Estimate = estimate, OR, CI_95, P_Value)
  
  # 2. Fit Statistics
  fit_stats <- lapply(mids_obj$analyses, function(m) {
    data.frame(AIC = AIC(m), BIC = BIC(m), LogLik = as.numeric(logLik(m)))
  }) %>% 
    bind_rows() %>% 
    summarise(across(everything(), function(x) mean(x, na.rm = TRUE)))
  
  # 3. Dual Random Effects & ICC
  rand_stats <- lapply(mids_obj$analyses, function(m) {
    # Nakagawa's Adjusted ICC for Beta distribution
    icc_val <- tryCatch(as.numeric(performance::icc(m)$ICC_adjusted), error = function(e) NA_real_)
    
    # Safely extract variance components for both random effects
    vc <- VarCorr(m)$cond
    
    site_var <- if ("study_site" %in% names(vc)) {
      as.numeric(attr(vc$study_site, "stddev")^2)
    } else { NA_real_ }
    
    patient_var <- if ("subject_study_id" %in% names(vc)) {
      as.numeric(attr(vc$subject_study_id, "stddev")^2)
    } else { NA_real_ }
    
    data.frame(
      ICC              = icc_val,
      Site_Variance    = site_var, 
      Site_SD          = sqrt(site_var),
      Patient_Variance = patient_var,
      Patient_SD       = sqrt(patient_var)
    )
  }) %>% 
    bind_rows() %>% 
    summarise(across(everything(), function(x) round(mean(x, na.rm = TRUE), 4)))
  
  return(list(fixed = fixed_df, fit = fit_stats, random = rand_stats))
}


# 4. EXECUTION AND SAVE
# =========================================================================
results_basic <- extract_beta_results(mids_basic)
results_full  <- extract_beta_results(mids_full)

excel_sheets <- list()
comparison_list <- list()

if (!is.null(results_basic)) {
  excel_sheets[["Basic_Fixed"]] <- results_basic$fixed
  comparison_list[[1]] <- data.frame(Model = "Basic Dual-RE", results_basic$fit, results_basic$random)
}

if (!is.null(results_full)) {
  excel_sheets[["Full_Fixed"]] <- results_full$fixed
  comparison_list[[2]] <- data.frame(Model = "Full Dual-RE", results_full$fit, results_full$random)
}

model_comparison <- bind_rows(comparison_list)
if (nrow(model_comparison) > 0) excel_sheets[["Model_Comparison"]] <- model_comparison

if (length(excel_sheets) > 0) {
  write_xlsx(excel_sheets, "GLMM_EQ_Beta_DualRE_Results.xlsx")
  cat("\n✅ SUCCESS: Dual random-effects Beta regression results saved to 'GLMM_EQ_Beta_DualRE_Results.xlsx'.\n")
} else {
  cat("\n❌ ERROR: No models converged.\n")
}