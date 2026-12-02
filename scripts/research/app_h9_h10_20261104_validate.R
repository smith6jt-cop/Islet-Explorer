#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(survival))
out <- 'output/app_hypotheses_20261104/h9_h10/h10/data'
d <- read.csv(file.path(out, 'donor_inputs.csv'))
d$C_peptide_censored <- tolower(as.character(d$C_peptide_censored)) == 'true'
d$donor_status <- factor(d$donor_status, levels = c('ND', 'Aab+', 'T1D'))
for (v in c('tissue_beta_density_mm2', 'age_years_npod', 'admission_glucose_mg_dL',
            'mean_boundary_coverage', 'mean_immune_localization')) {
  d[[paste0(v, '_z')]] <- as.numeric(scale(d[[v]]))
}
d$spatial_score <- 0.5 * (d$mean_boundary_coverage_z - d$mean_immune_localization_z)
y <- Surv(log(d$C_peptide_ng_mL), !d$C_peptide_censored, type = 'left')
checks <- list()
for (disease in c(FALSE, TRUE)) for (score in c(FALSE, TRUE)) {
  predictors <- c('tissue_beta_density_mm2_z', 'age_years_npod_z', 'admission_glucose_mg_dL_z',
                  if (disease) 'donor_status', if (score) 'spatial_score')
  fit <- survreg(reformulate(predictors, response = 'y'), data = d, dist = 'gaussian',
                 control = survreg.control(maxiter = 1000, rel.tolerance = 1e-12))
  checks[[length(checks)+1L]] <- data.frame(
    analysis = if (disease) 'censored_disease_conditioned' else 'censored',
    model = if (score) 'augmented' else 'baseline',
    R_log_likelihood = fit$loglik[2], R_residual_sigma = fit$scale)
}
py <- read.csv(file.path(out, 'censored_model_diagnostics.csv'))
result <- merge(do.call(rbind, checks), py[,c('analysis','model','log_likelihood','residual_sigma')],
                by = c('analysis','model'))
result$log_likelihood_difference <- result$R_log_likelihood - result$log_likelihood
result$sigma_difference <- result$R_residual_sigma - result$residual_sigma
write.csv(result, file.path(out, 'censored_independent_validation.csv'), row.names = FALSE)
stopifnot(max(abs(result$log_likelihood_difference)) < 1e-7, max(abs(result$sigma_difference)) < 1e-6)
print(result)
