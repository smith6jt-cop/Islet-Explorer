test_that("legacy donation and tissue columns stay out of selectable donor fields", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/mod_spatial_server.R"), envir = env)
  sys.source(.find_source("R/plot_types.R"), envir = env)
  removed <- c("cause_of_death", "recovery_type", "ICU_days", "transit_time_min",
               "pancreas_weight_g", "RIN", "ABO_group")
  retained <- c("age", "HbA1c_percent", "C_peptide_ng_mL", "n_aab", "peak_glucose_mg_dL")
  cols <- c("Donor Status", "immune_frac_peri", retained, removed)
  choices <- env$spatial_umap_colour_choices(cols)
  expect_false("Donation and tissue" %in% names(choices))
  expect_setequal(unname(unlist(choices)), c("leiden", "donor", "donor_status", "immune_frac_peri", retained))
  expect_false(any(removed %in% env$PLOT_CLINICAL_CHOICES))
  expect_true(all(retained %in% env$PLOT_CLINICAL_CHOICES))

  sys.source(.find_source("R/trajectory_donor_metadata.R"), envir = env)
  expect_false(any(removed %in% env$TRAJ_DONOR_FIELDS))
  expect_true(all(retained %in% env$TRAJ_DONOR_FIELDS))
  legacy <- as.data.frame(as.list(setNames(rep(1, length(cols)), cols)))
  legacy$case_id <- "1"
  file <- tempfile(fileext = ".csv")
  utils::write.csv(legacy, file, row.names = FALSE)
  annotations <- env$trajectory_donor_metadata(file)
  expect_false(any(removed %in% names(annotations)))
  expect_true(all(retained %in% names(annotations)))
  sys.source(.find_source("R/trajectory_links.R"), envir = env)
  sys.source(.find_source("R/mod_trajectory_server.R"), envir = env)
  fit <- data.frame(case_id = "1", islet_id = "1_Islet_1", donor_status = "ND", leiden = "1", pseudotime = .5)
  for (field in removed) {
    fit[[field]] <- 1
    expect_identical(env$paga_display_data(fit, field, clinical_fields = env$TRAJ_DONOR_FIELDS)$colour_by, "pseudotime")
  }
})
