# Singles (owner, 2026-11-24): counted by their analysed cell only. A Single whose cell fails the cell QC (no nucleus
# etc.) or is Excluded enters no count, density or type, and every analysed Single is Beta, Alpha, Delta or CHGA+
# hormone-negative.
.object_counts_env <- function() {
  env <- new.env(parent = globalenv())
  for (e in parse(.find_source("R/object_counts.R"), keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) eval(e, env)
  }
  env$phenotype_text <- function(x) x
  env$plotly_islet_fonts <- function() list(axis_title = list(), axis_tick = list(), legend_text = list())
  env$plotly_islet_config <- function(p, ...) p
  env$plotly_islet_empty <- function(msg) structure(list(msg = msg), class = "empty_plot")
  env
}

.donor <- function(analysed = 235) {
  d <- data.frame(case_id = "6450", donor_status = "Aab+", tissue_area_mm2 = 10, islets = 67, clusters = 199,
                  singles = 312, singles_excluded = 2, `singles_CHGAplus_hormone-negative` = 16,
                  singles_Beta_cell = 13, singles_Alpha_cell = 186, singles_Delta_cell = 20, check.names = FALSE)
  if (!is.null(analysed)) d$singles_analysed <- analysed
  d
}

test_that("only the four endocrine types are series", {
  env <- .object_counts_env()
  expect_identical(unname(env$SINGLE_TYPE_COLUMNS), c("singles_Beta_cell", "singles_Alpha_cell",
    "singles_Delta_cell", "singles_CHGAplus_hormone-negative"))
  expect_length(env$SINGLE_TYPE_COLORS, length(env$SINGLE_TYPE_COLUMNS))
})

test_that("counts and densities use the analysed Singles, which the four types add up to", {
  env <- .object_counts_env()
  d <- env$analysed_singles(.donor())
  expect_null(attr(d, "singles_unavailable"))
  expect_equal(d$singles, 235)
  expect_equal(d$singles_per_mm2, 23.5)
  expect_equal(sum(unlist(d[, env$SINGLE_TYPE_COLUMNS])), d$singles)
  p <- plotly::plotly_build(env$object_counts_plot(d, "singles_by_type", NULL))
  expect_identical(vapply(p$x$data, function(t) t$name, ""), names(env$SINGLE_TYPE_COLUMNS))
})

test_that("Singles are unavailable, never shown with QC-failed or untyped cells", {
  env <- .object_counts_env()
  for (d in list(env$analysed_singles(.donor(NULL)), env$analysed_singles(.donor(290)))) {
    expect_false(is.null(attr(d, "singles_unavailable")))
    expect_true(all(is.na(d$singles)) && all(is.na(d$singles_per_mm2)))
    expect_equal(d$islets, 67)
    for (m in env$SINGLE_MEASURES) expect_s3_class(env$object_counts_plot(d, m, NULL), "empty_plot")
  }
})
