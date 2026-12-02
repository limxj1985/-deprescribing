###### GLMM ANALYSIS - DUAL RANDOM EFFECTS FOR READMISSIONS #####
library(glmmTMB)
library(mice)
library(broom.mixed)
library(writexl)
library(tidyverse)
library(optimx)

# 1. DEFINE FORMULAS WITH DUAL RANDOM EFFECTS -----------------------------
# Outcome: num_readmit | Random Effects: Hospital Site + Patient ID
basic_formula <- num_readmit ~ Int_cont * Index1 + (1 | study_site_recode) + (1 | subject_study_id)
full_formula  <- num_readmit ~ Int_cont * Index1 + age1 + gender1 + 
  ethnicity + total_commorbids + (1 | study_site_recode) + (1 | subject_study_id)


# 2. IMPROVED MODEL FITTING WITH DUAL RE & CONVERGENCE HANDLING -----------

fit_glmmTMB_imputation <- function(completed_datasets, formula, model_name) {
  fits <- list()
  convergence_issues <- list()
  
  for (i in 1:length(completed_datasets)) {
    cat("Fitting", model_name, "- imputation", i, "of", length(completed_datasets), "\n")
    
    current_df <- completed_datasets[[i]]
    
    fits[[i]] <- tryCatch({
      model <- NULL
      
      # Strategy 1: Default nlminb optimizer with increased iterations
      model <- tryCatch({
        glmmTMB(
          formula = formula,
          data    = current_df,
          family  = nbinom2,
          control = glmmTMBControl(
            optimizer = nlminb,
            optCtrl   = list(iter.max = 2000, eval.max = 2000)
          )
        )
      }, error = function(e) NULL)
      
      # Strategy 2: BFGS optimizer fallback
      if (is.null(model) || (!is.null(model$fit$convergence) && model$fit$convergence != 0)) {
        model <- tryCatch({
          glmmTMB(
            formula = formula,
            data    = current_df,
            family  = nbinom2,
            control = glmmTMBControl(
              optimizer = optim,
              optArgs   = list(method = "BFGS"),
              profile   = TRUE
            )
          )
        }, error = function(e) NULL)
      }
      
      # Check convergence and positive-definite Hessian
      if (!is.null(model)) {
        if (!is.null(model$fit$convergence) && model$fit$convergence != 0) {
          convergence_issues[[i]] <<- paste("Imputation", i, "convergence issue")
        }
        if (!is.null(model$sdr) && !model$sdr$pdHess) {
          convergence_issues[[i]] <<- paste("Imputation", i, "non-positive-definite Hessian")
        }
      }
      
      model
      
    }, error = function(e) {
      cat("   ⚠️ Failed for imputation", i, ":", e$message, "\n")
      return(NULL)
    })
  }
  
  successful_fits <- fits[!vapply(fits, is.null, logical(1))]
  
  if (length(successful_fits) > 0) {
    mids_object <- as.mira(successful_fits)
    success_rate <- round(length(successful_fits) / length(completed_datasets) * 100, 1)
    
    cat("✓", model_name, ":", length(successful_fits), "/", length(completed_datasets), 
        "imputations successful (", success_rate, "%)\n")
    
    if (length(convergence_issues) > 0) {
      cat("⚠️ Convergence issues in", length(convergence_issues), "imputations\n")
    }
    
    return(list(mids = mids_object, convergence_issues = convergence_issues))
  } else {
    stop(paste("❌ All imputations failed for", model_name))
  }
}


# 3. ROBUST RANDOM EFFECTS EXTRACTION (DUAL RE SUPPORT) --------------------

extract_random_effects_summary <- function(mids_object) {
  variance_list <- lapply(mids_object$mids$analyses, function(model) {
    tryCatch({
      if (!is.null(model$fit$convergence) && model$fit$convergence != 0) {
        return(data.frame(Site_Variance = NA, Patient_Variance = NA, Converged = FALSE))
      }
      
      vc <- VarCorr(model)$cond
      
      site_var <- if ("study_site_recode" %in% names(vc)) {
        as.numeric(attr(vc$study_site_recode, "stddev")^2)
      } else { NA_real_ }
      
      patient_var <- if ("subject_study_id" %in% names(vc)) {
        as.numeric(attr(vc$subject_study_id, "stddev")^2)
      } else { NA_real_ }
      
      data.frame(
        Site_Variance    = site_var,
        Site_SD          = sqrt(site_var),
        Patient_Variance = patient_var,
        Patient_SD       = sqrt(patient_var),
        Converged        = TRUE
      )
    }, error = function(e) {
      return(data.frame(Site_Variance = NA, Patient_Variance = NA, Converged = FALSE))
    })
  })
  
  valid_variance <- variance_list[vapply(variance_list, function(x) x$Converged, logical(1))]
  
  if (length(valid_variance) == 0) {
    return(data.frame(
      Effect = "Dual Random Effects", Site_Variance = NA, Patient_Variance = NA, N_Converged = 0
    ))
  }
  
  data.frame(
    Effect                 = "Study Site + Patient ID (Dual RE)",
    Mean_Site_Variance     = round(mean(vapply(valid_variance, function(x) x$Site_Variance, numeric(1)), na.rm = TRUE), 4),
    Mean_Site_SD           = round(mean(vapply(valid_variance, function(x) x$Site_SD, numeric(1)), na.rm = TRUE), 4),
    Mean_Patient_Variance  = round(mean(vapply(valid_variance, function(x) x$Patient_Variance, numeric(1)), na.rm = TRUE), 4),
    Mean_Patient_SD        = round(mean(vapply(valid_variance, function(x) x$Patient_SD, numeric(1)), na.rm = TRUE), 4),
    N_Converged            = length(valid_variance)
  )
}


# 4. IMPROVED FIXED EFFECTS EXTRACTION ------------------------------------

extract_fixed_effects_irr <- function(mids_object) {
  tryCatch({
    converged_models <- vapply(mids_object$mids$analyses, function(model) {
      !is.null(model$fit$convergence) && model$fit$convergence == 0
    }, logical(1))
    
    if (sum(converged_models) == 0) {
      cat("⚠️ No converged models for fixed effects extraction\n")
      return(NULL)
    }
    
    converged_mids <- as.mira(mids_object$mids$analyses[converged_models])
    pooled <- pool(converged_mids)
    sum_df <- summary(pooled, conf.int = TRUE)
    
    ci_low_col  <- names(sum_df)[grep("2\\.5", names(sum_df))]
    ci_high_col <- names(sum_df)[grep("97\\.5", names(sum_df))]
    
    sum_df %>%
      mutate(
        IRR          = round(exp(estimate), 3),
        Coefficient  = round(estimate, 3),
        Std_Error    = round(std.error, 3),
        CI_95_Low    = round(exp(.data[[ci_low_col]]), 3),
        CI_95_High   = round(exp(.data[[ci_high_col]]), 3),
        P_Value      = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
        Significance = case_when(
          p.value < 0.001 ~ "***",
          p.value < 0.01  ~ "**",
          p.value < 0.05  ~ "*",
          TRUE            ~ ""
        )
      ) %>%
      dplyr::select(
        Predictor = term, Coefficient, IRR, Std_Error, CI_95_Low, CI_95_High, P_Value, Significance
      )
  }, error = function(e) {
    cat("Error extracting fixed effects:", e$message, "\n")
    return(NULL)
  })
}


# 5. EXTRACT MODEL FIT STATISTICS (DUAL VARIANCE PARSING) ------------------

extract_model_fit_stats <- function(mids_object, model_name) {
  fit_list <- lapply(mids_object$mids$analyses, function(model) {
    tryCatch({
      if (!is.null(model$fit$convergence) && model$fit$convergence != 0) return(NULL)
      
      vc <- VarCorr(model)$cond
      
      site_variance <- if ("study_site_recode" %in% names(vc)) {
        as.numeric(attr(vc$study_site_recode, "stddev")^2)
      } else { NA_real_ }
      
      patient_variance <- if ("subject_study_id" %in% names(vc)) {
        as.numeric(attr(vc$subject_study_id, "stddev")^2)
      } else { NA_real_ }
      
      dispersion <- sigma(model)^2
      
      data.frame(
        Model            = model_name,
        AIC              = AIC(model),
        BIC              = BIC(model),
        LogLik           = as.numeric(logLik(model)),
        Site_Variance    = site_variance,
        Patient_Variance = patient_variance,
        Dispersion       = dispersion,
        N_Sites          = ifelse("study_site_recode" %in% names(vc), nrow(ranef(model)$cond$study_site_recode), NA_integer_),
        N_Patients       = ifelse("subject_study_id" %in% names(vc), nrow(ranef(model)$cond$subject_study_id), NA_integer_),
        Converged        = TRUE
      )
    }, error = function(e) return(NULL))
  })
  
  fit_list <- fit_list[!vapply(fit_list, is.null, logical(1))]
  if (length(fit_list) == 0) return(NULL)
  
  data.frame(
    Model            = model_name,
    N_Imputations    = length(mids_object$mids$analyses),
    N_Converged      = length(fit_list),
    AIC              = round(mean(vapply(fit_list, function(x) x$AIC, numeric(1))), 1),
    BIC              = round(mean(vapply(fit_list, function(x) x$BIC, numeric(1))), 1),
    LogLik           = round(mean(vapply(fit_list, function(x) x$LogLik, numeric(1))), 1),
    Site_Variance    = round(mean(vapply(fit_list, function(x) x$Site_Variance, numeric(1)), na.rm = TRUE), 4),
    Patient_Variance = round(mean(vapply(fit_list, function(x) x$Patient_Variance, numeric(1)), na.rm = TRUE), 4),
    Dispersion       = round(mean(vapply(fit_list, function(x) x$Dispersion, numeric(1)), na.rm = TRUE), 4),
    N_Sites          = round(mean(vapply(fit_list, function(x) x$N_Sites, numeric(1)), na.rm = TRUE)),
    N_Patients       = round(mean(vapply(fit_list, function(x) x$N_Patients, numeric(1)), na.rm = TRUE))
  )
}


# 6. MODEL COMPARISON WRAPPER ---------------------------------------------

create_model_comparison <- function(results_list) {
  fit_stats_list <- list()
  
  for (model_name in names(results_list)) {
    if (!is.null(results_list[[model_name]]$fit_statistics)) {
      fit_stats_list[[model_name]] <- results_list[[model_name]]$fit_statistics
    }
  }
  
  if (length(fit_stats_list) == 0) return(NULL)
  
  comparison_df <- do.call(rbind, fit_stats_list)
  
  comparison_df %>%
    mutate(
      Delta_AIC  = AIC - min(AIC),
      Delta_BIC  = BIC - min(BIC),
      AIC_Weight = exp(-0.5 * Delta_AIC) / sum(exp(-0.5 * Delta_AIC)),
      BIC_Weight = exp(-0.5 * Delta_BIC) / sum(exp(-0.5 * Delta_BIC)),
      AIC_Rank   = rank(AIC),
      BIC_Rank   = rank(BIC)
    ) %>%
    dplyr::select(
      Model, N_Imputations, N_Converged,
      AIC, Delta_AIC, AIC_Weight, AIC_Rank,
      BIC, Delta_BIC, BIC_Weight, BIC_Rank,
      LogLik, Site_Variance, Patient_Variance, Dispersion,
      N_Sites, N_Patients
    ) %>%
    arrange(AIC)
}


# 7. EXECUTION & EXPORT ---------------------------------------------------

cat("=== STARTING DUAL RANDOM EFFECTS READMISSIONS GLMM ANALYSIS ===\n")
completed_datasets <- complete(imp_result, "all")

models <- list()

cat("🔧 FITTING BASIC DUAL-RE MODEL...\n")
models$basic <- tryCatch({
  fit_glmmTMB_imputation(completed_datasets, basic_formula, "Basic Model")
}, error = function(e) { cat("❌ Basic model completely failed:", e$message, "\n"); NULL })

cat("\n🔧 FITTING FULL DUAL-RE MODEL...\n")
models$full <- tryCatch({
  fit_glmmTMB_imputation(completed_datasets, full_formula, "Full Model")
}, error = function(e) { cat("❌ Full model completely failed:", e$message, "\n"); NULL })

models <- models[!vapply(models, is.null, logical(1))]

if (length(models) == 0) stop("❌ No models converged successfully.")

results_list <- list()
for (model_name in names(models)) {
  results_list[[model_name]] <- list(
    model_name         = ifelse(model_name == "basic", "Basic Model", "Full Model"),
    fixed_effects      = extract_fixed_effects_irr(models[[model_name]]),
    random_effects     = extract_random_effects_summary(models[[model_name]]),
    fit_statistics     = extract_model_fit_stats(models[[model_name]], ifelse(model_name == "basic", "Basic Model", "Full Model")),
    convergence_issues = models[[model_name]]$convergence_issues
  )
}

model_comparison <- create_model_comparison(results_list)

# Excel Export
excel_sheets <- list()
for (model_name in names(results_list)) {
  m_data <- results_list[[model_name]]
  if (!is.null(m_data$fixed_effects))  excel_sheets[[paste0(model_name, "_Fixed_Effects")]]  <- m_data$fixed_effects
  if (!is.null(m_data$random_effects)) excel_sheets[[paste0(model_name, "_Random_Effects")]] <- m_data$random_effects
  if (!is.null(m_data$fit_statistics)) excel_sheets[[paste0(model_name, "_Fit_Statistics")]] <- m_data$fit_statistics
}
if (!is.null(model_comparison)) excel_sheets[["Model_Comparison"]] <- model_comparison

output_file <- "GLMM_Readmit_DualRE_Results.xlsx"
write_xlsx(excel_sheets, output_file)
cat("\n✅ SUCCESS: Complete dual random-effects results saved to '", output_file, "'\n", sep = "")