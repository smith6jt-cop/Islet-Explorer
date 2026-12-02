# Enrichment heatmap color range (owner, 2026-11-24: 6533's CD8a washed out every other donor and cell type).
.enrich_limit_env <- function() {
  env <- new.env(parent = globalenv())
  for (e in parse(.find_source("R/spatial_helpers.R"), keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("enrichment_color_limit")))
      eval(e, env)
  }
  env
}

test_that("one extreme donor does not set the color range", {
  env <- .enrich_limit_env()
  set.seed(1)
  m <- matrix(rnorm(340, 0, 0.5), 20)
  m[5, 3] <- 3.66
  lim <- env$enrichment_color_limit(m)
  expect_lt(lim$limit, 1.5)
  expect_gte(lim$clipped, 1)
  expect_equal(lim$clipped, sum(abs(m) > lim$limit))
})

test_that("proportions use a one-sided limit and degenerate input has a floor", {
  env <- .enrich_limit_env()
  expect_equal(env$enrichment_color_limit(matrix(c(0, 0, 0.2, 0.4), 2), symmetric = FALSE,
                                          quantile = 1)$limit, 0.4)
  expect_equal(env$enrichment_color_limit(matrix(NA_real_, 2, 2))$limit, 1)
  expect_equal(env$enrichment_color_limit(matrix(0, 2, 2), symmetric = FALSE)$limit, 0.1)
})
