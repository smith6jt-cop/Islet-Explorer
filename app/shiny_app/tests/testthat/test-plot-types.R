# The Plot tab's plot types and Composition by donor card (owner, 2026-10-21): the pure tables behind them.

.plot_types_env <- function() {
  env <- new.env(parent = globalenv())
  defs <- c("PHENOTYPE_RETIRED", "phenotype_is_kept", "phenotype_keep", "phenotype_retired",
            "phenotype_is_conflict", "phenotype_partition_labels", "PHENOTYPE_GROUP_AGGREGATES",
            "is_phenotype_aggregate", "macrophage_profile", "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label",
            "UNCLASSIFIED_KEYS", "UNCLASSIFIED_PARENT", "UNCLASSIFIED_RAW_TO_KEY", "unclassified_collapse",
            "phenotype_is_unclassified", "phenotype_selectable")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% defs) eval(expr, env)
  }
  for (expr in parse(.find_source("R/drilldown_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name("phenotype_palette_for"))) eval(expr, env)
  }
  sys.source(.find_source("R/plot_types.R"), envir = env)
  sys.source(.find_source("R/donor_composition.R"), envir = env)
  env
}

.composition_palette_env <- function() {
  env <- .plot_types_env()
  globals <- c("MACROPHAGE_LABELS", "MACROPHAGE_LEGACY_LABELS", "MACROPHAGE_MARKERS", "macrophage_collapse",
               "TOP_MARKER_BASE", "TOP_MARKER_LABELS", "CD45_RULE_LABEL", "CD45_TOP_MARKER_LABEL")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% globals) eval(expr, env)
  }
  env$root_has_top_marker_labels <- function() FALSE
  env$root_cd45_is_rule_label <- function() FALSE
  palette_defs <- c("PHENOTYPE_COLORS", "PHENOTYPE_COLORS_HIGH_CONTRAST", "PHENOTYPE_COLORS_COLORBLIND",
                    "PHENOTYPE_COLORS_MAX_DISTINCT",
                    "with_macrophage_family", "top_marker_family", "with_top_marker_family",
                    "with_unclassified_family", "PHENOTYPE_PALETTES")
  for (expr in parse(.find_source("R/drilldown_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% palette_defs) eval(expr, env)
  }
  env
}

.plot_rows <- function() {
  data.frame(`Case ID` = c(1, 1, 1, 2, 2, 3, 3, 3, 3), islet_key = paste0("Islet_", 1:9),
             donor_status = c("ND", "ND", "ND", "T1D", "T1D", "Aab+", "Aab+", "Aab+", "Aab+"),
             value = c(0, 10, 20, 5, NA, 1, 2, 3, 4), age = c(10, 10, 10, 20, 20, 30, 30, 30, 30),
             HbA1c_percent = c(0, 0, 0, 6, 6, 5, 5, 5, 5), check.names = FALSE, stringsAsFactors = FALSE)
}

test_that("donor medians are one row per donor in status order, over finite values", {
  env <- .plot_types_env()
  med <- env$donor_median_table(.plot_rows(), extra = "age")
  expect_equal(med$case_id, c("1", "3", "2"))
  expect_equal(med$donor_status, c("ND", "Aab+", "T1D"))
  expect_equal(med$n_objects, c(3, 4, 1))
  expect_equal(med$median, c(10, 2.5, 5))
  expect_equal(med$q1, c(5, 1.75, 5))
  expect_equal(med$age, c(10, 30, 20))
})

test_that("the cumulative table reaches 1 within each status", {
  env <- .plot_types_env()
  tab <- env$ecdf_table(.plot_rows())
  expect_equal(unique(tab$donor_status), c("ND", "Aab+", "T1D"))
  expect_equal(tab$cum_prop[tab$donor_status == "ND"], c(1, 2, 3) / 3)
  expect_equal(tab$value[tab$donor_status == "ND"], c(0, 10, 20))
  expect_equal(tapply(tab$cum_prop, tab$donor_status, max)[["T1D"]], 1)
})

test_that("a donor with fewer than three objects has no curve; curves peak at 1", {
  env <- .plot_types_env()
  curves <- env$donor_density_curves(.plot_rows(), n = 50)
  expect_equal(vapply(curves, `[[`, "", "case_id"), c("1", "3", "2"))
  expect_null(curves[[3]]$curve)
  expect_equal(max(curves[[1]]$curve$y), 1)
  expect_equal(nrow(curves[[2]]$curve), 50)
})

test_that("HbA1c 0 is not recorded; Spearman needs four pairs", {
  env <- .plot_types_env()
  expect_equal(env$plot_clinical_values(.plot_rows(), "HbA1c_percent")[1:4], c(NA, NA, NA, 6))
  expect_null(env$plot_spearman(1:3, 3:1))
  expect_equal(env$plot_spearman(1:5, c(2, 4, 6, 8, 10))$rho, 1)
})

test_that("x values are looked up per object and proportions given in %", {
  env <- .plot_types_env()
  comp <- data.frame(`Case ID` = c(1, 1), islet_key = c("Islet_2", "Islet_1"), `prop_Beta cell` = c(0.25, 0.5),
                     check.names = FALSE)
  rows <- .plot_rows()[1:3, ]
  expect_equal(env$plot_x_values(rows, comp, "prop_Beta cell"), c(50, 25, NA))
})

test_that("core+peri x proportions pool counts and retain the available compartment", {
  env <- .plot_types_env()
  comp <- data.frame(`Case ID` = c(1, 1, 2, 2, 3, 3), islet_key = rep(c("Islet_1", "Islet_2"), 3),
    total_cells_core = c(10, 10, 0, NA, 0, 10), total_cells_peri = c(90, 0, 20, 20, 0, NA),
    `prop_CD8a Tcell` = c(0.2, 0.3, NA, NA, NA, 0.4),
    peri_prop_CD8a_Tcell = c(0.1, NA, 0.25, 0.5, NA, NA), check.names = FALSE)
  pairs <- data.frame(stem = "CD8a_Tcell", label = "CD8a Tcell",
    core_col = "prop_CD8a Tcell", peri_col = "peri_prop_CD8a_Tcell")
  rows <- comp[c(6:1, 1), c("Case ID", "islet_key")]
  rows$`Case ID`[7] <- 99
  expect_equal(env$plot_x_values(rows, comp, "combined_prop_CD8a_Tcell", pairs),
               c(40, NA, 50, 25, 30, 11, NA))
  # Unequal compartment sizes must not become an unweighted mean of 20% and 10%.
  expect_equal(env$plot_x_values(comp, comp, "combined_prop_CD8a_Tcell", pairs)[1], 11)
  expect_true(all(is.na(env$plot_x_values(rows, comp, "combined_prop_missing", pairs))))
  expect_true(all(is.na(env$plot_x_values(rows, comp, "combined_prop_CD8a_Tcell"))))
  comp$total_cells_peri <- NULL
  expect_true(all(is.na(env$plot_x_values(rows, comp, "combined_prop_CD8a_Tcell", pairs))))
})

test_that("combined x choices use combined nonzero coverage and require cell totals", {
  env <- .plot_types_env()
  env$phenotype_text <- identity
  sys.source(.find_source("R/plot_helpers.R"), envir = env)
  comp <- data.frame(`prop_B cell` = c(0.2, rep(0, 149)),
    peri_prop_B_cell = c(0, 0.1, rep(0, 148)), total_cells_core = 10, total_cells_peri = 90,
    check.names = FALSE)
  pairs <- data.frame(stem = "B_cell", label = "B cell", core_col = "prop_B cell", peri_col = "peri_prop_B_cell")
  choices <- env$plot_x_measure_choices(names(comp), pairs, comp)
  expect_null(choices[["Core proportion"]])
  expect_null(choices[["Peri-islet proportion"]])
  expect_equal(unname(choices[["Core+Peri proportion"]]), "combined_prop_B_cell")
  expect_match(names(choices[["Core+Peri proportion"]]), "core\\+peri %")
  comp$total_cells_core <- NULL
  expect_null(env$plot_x_measure_choices(names(comp), pairs, comp)[["Core+Peri proportion"]])
})

test_that("donor composition pools cells over objects and closes each bar with No subtype", {
  env <- .plot_types_env()
  comp <- data.frame(`Case ID` = c(1, 1, 2), `Donor Status` = c("ND", "ND", "T1D"),
                     total_cells_core = c(10, 30, 20), total_cells_peri = c(100, 0, NA),
                     `prop_Beta cell` = c(0.5, 0.5, 0), `prop_Immune` = c(0.1, 0, 0.5),
                     peri_prop_Beta_cell = c(0.01, 0, NA), peri_prop_Immune = c(0.2, 0, NA), check.names = FALSE)
  pairs <- data.frame(label = c("Beta cell", "Immune"), core_col = c("prop_Beta cell", "prop_Immune"),
                      peri_col = c("peri_prop_Beta_cell", "peri_prop_Immune"), stringsAsFactors = FALSE)
  core <- env$donor_composition_table(comp, pairs, "core")
  d1 <- core[core$case_id == "1", ]
  expect_equal(d1$phenotype, c("Beta cell", env$DONOR_COMPOSITION_OTHER))  # Immune is a general class: in No subtype
  expect_equal(d1$cells, c(20, 20))
  expect_equal(d1$proportion, c(50, 50))
  expect_equal(unique(d1$n_objects), 2)
  both <- env$donor_composition_table(comp, pairs, "both")
  b1 <- both[both$case_id == "1", ]
  expect_equal(b1$total_cells, c(140, 140))
  expect_equal(b1$cells[b1$phenotype == "Beta cell"], 21)
  expect_equal(sum(both$proportion[both$case_id == "2"]), 100)
  expect_equal(env$donor_composition_order(core, "beta"), c("1", "2"))
})

test_that("donor categories count leaves once and never turn hidden QC cells into No subtype", {
  env <- .plot_types_env()
  labels <- c("Beta cell", "T cell", "CD4 Tcell", "Hematopoietic CD45+", "Hematopoietic CD45-",
              "Macrophage_LGALS3+", "Macrophage_LGALS3-", "Macrophage", "Conflict B/T", "All T cells")
  core <- c(30, 10, 20, 5, 5, 10, 10, 20, 10, 30)
  peri <- c(20, 20, 20, 30, 20, 20, 20, 40, 50, 40)
  comp <- data.frame(`Case ID` = "1", `Donor Status` = "ND", total_cells_core = 100,
                     total_cells_peri = 200, check.names = FALSE)
  pairs <- data.frame(label = labels, core_col = paste0("prop_", labels),
                     peri_col = paste0("peri_prop_", labels))
  for (i in seq_along(labels)) {
    comp[[pairs$core_col[i]]] <- core[i] / 100
    comp[[pairs$peri_col[i]]] <- peri[i] / 200
  }
  original <- comp
  tab <- env$donor_composition_table(comp, pairs, "both")
  expect_identical(tab$phenotype, c(labels[c(1, 3, 6, 7)], env$DONOR_COMPOSITION_OTHER))
  expect_equal(tab$cells, c(50, 40, 30, 30, 90))
  expect_true(all(tab$total_cells == 300))
  expect_equal(sum(tab$proportion), 80) # 60 hidden cells stay in the original denominator.
  shown <- env$donor_composition_shown(tab)
  expect_equal(sum(shown$proportion), 100)
  expect_true(all(shown$shown_cells == 240))
  # Frozen releases may have no pair for labels with a sanitized slash. Hidden
  # counts still come from the complete source regional columns.
  without_conflict_pair <- pairs[pairs$label != "Conflict B/T", , drop = FALSE]
  expect_equal(env$donor_composition_table(comp, without_conflict_pair, "both"), tab)
  core_tab <- env$donor_composition_table(comp, without_conflict_pair, "core")
  peri_tab <- env$donor_composition_table(comp, without_conflict_pair, "peri")
  expect_equal(core_tab$cells[core_tab$phenotype == env$DONOR_COMPOSITION_OTHER], 20)
  expect_equal(peri_tab$cells[peri_tab$phenotype == env$DONOR_COMPOSITION_OTHER], 70)
  expect_equal(sum(core_tab$cells), 90)
  expect_equal(sum(peri_tab$cells), 150)
  expect_identical(comp, original)
})

test_that("the fitted axis ends above the 99th percentile only when a few values stretch it", {
  env <- .plot_types_env()
  bulk <- c(rep(0, 60), seq(0.5, 5, length.out = 139))
  expect_null(env$plot_axis_upper(bulk))
  stretched <- c(bulk, 100)
  upper <- env$plot_axis_upper(stretched)
  expect_true(upper < 10 && upper > 4)
  expect_equal(env$plot_axis_upper(stretched, keep = 50), 52.5)
  # 99 % zeros: the axis fits the nonzero values' median.
  expect_equal(env$plot_axis_upper(c(rep(0, 300), 2, 4, 100)), 4.4)
  expect_null(env$plot_axis_upper(1:10))
})

test_that("included phenotypes share one displayed denominator without changing source proportions", {
  env <- .plot_types_env()
  tab <- data.frame(case_id = "1", donor_status = "ND", phenotype = c("Beta cell", "Macrophage", env$DONOR_COMPOSITION_OTHER),
                    cells = c(90, 6, 4), total_cells = 100, proportion = c(90, 6, 4), n_objects = 2)
  original <- tab
  included <- c("Macrophage", env$DONOR_COMPOSITION_OTHER)
  shown <- env$donor_composition_shown(tab, included)
  expect_equal(shown$phenotype, included)
  expect_equal(shown$proportion, c(60, 40))
  expect_equal(shown$proportion_all, c(6, 4))
  expect_equal(shown$shown_cells, c(10, 10))
  expect_identical(tab, original)

  # The CSV shares the plotted rows but keeps the historical original-denominator column.
  exported <- env$donor_composition_export(shown)
  expect_equal(exported$phenotype, included)
  expect_equal(exported$proportion, c(6, 4))
  expect_equal(exported$proportion_selected, c(60, 40))
  expect_equal(exported$total_cells, c(100, 100))
  expect_equal(exported$shown_cells, c(10, 10))

  # All and None are distinct, including a well-formed empty CSV.
  expect_equal(env$donor_composition_shown(tab)$proportion, tab$proportion)
  empty <- env$donor_composition_shown(tab, character(0))
  expect_equal(nrow(empty), 0L)
  expect_equal(nrow(env$donor_composition_export(empty)), 0L)
  expect_true(all(c("shown_cells", "proportion_selected") %in% names(env$donor_composition_export(empty))))

  choices <- c(env$DONOR_COMPOSITION_ENDOCRINE, "Exocrine", included)
  expect_equal(env$donor_composition_default_include("core", choices), c("Exocrine", included))
  expect_equal(env$donor_composition_default_include("peri", choices), c(env$DONOR_COMPOSITION_ENDOCRINE, included))
  expect_equal(env$donor_composition_default_include("both", choices), included)
})

test_that("composition inclusion normalizes each donor independently and handles zero selected cells", {
  env <- .plot_types_env()
  tab <- data.frame(case_id = rep(c("1", "2", "3"), each = 2), donor_status = rep(c("ND", "Aab+", "T1D"), each = 2),
    phenotype = rep(c("Beta cell", "Macrophage"), 3), cells = c(90, 10, 25, 25, 10, 0),
    total_cells = rep(c(100, 50, 10), each = 2), proportion = c(90, 10, 50, 50, 100, 0), n_objects = 1)
  shown <- env$donor_composition_shown(tab, "Macrophage")
  expect_equal(shown$proportion, c(100, 100, NA_real_))
  expect_equal(shown$shown_cells, c(10, 25, 0))
  expect_equal(shown$proportion_all, c(10, 50, 0))
  expect_equal(shown$total_cells, c(100, 50, 10))
})

test_that("composition bars render only included rows and use the selected palette", {
  skip_if_not_installed("plotly")
  env <- .plot_types_env()
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% c("ISLET_FONT_SIZES", "plotly_islet_fonts")) eval(expr, env)
  }
  env$plotly_islet_config <- function(p, ...) p
  env$phenotype_text <- identity
  tab <- data.frame(case_id = "1", donor_status = "ND", phenotype = c("Beta cell", "Macrophage", "B cell"),
    cells = c(90, 6, 4), total_cells = 100, proportion = c(90, 6, 4), n_objects = 2)
  shown <- env$donor_composition_shown(tab, c("Macrophage", "B cell"))
  render <- function(pal) plotly::plotly_build(env$donor_composition_figure(
    shown, "1", pal, c(ND = "#3366CC"), "core"))
  first <- render(c(Macrophage = "#112233", `B cell` = "#445566"))
  bars <- Filter(function(trace) identical(trace$type, "bar"), first$x$data)
  expect_equal(vapply(bars, `[[`, "", "name"), c("Macrophage", "B cell"))
  expect_equal(vapply(bars, function(trace) as.numeric(trace$y), numeric(1)), c(60, 40))
  expect_equal(vapply(bars, function(trace) trace$marker$color, ""), c("#112233", "#445566"))
  second <- render(c(Macrophage = "#778899", `B cell` = "#AABBCC"))
  next_bars <- Filter(function(trace) identical(trace$type, "bar"), second$x$data)
  expect_equal(vapply(next_bars, function(trace) trace$marker$color, ""), c("#778899", "#AABBCC"))
  expect_equal(first$x$layout$yaxis$title$text, "Proportion of selected phenotypes")
  expect_false(grepl("<br>|<sup>", first$x$layout$title$text))
})

test_that("deployed phenotypes have distinct stable colors across palettes and macrophage splits", {
  env <- .composition_palette_env()
  # Deployed component labels, plus the four unclassified leaves used by other views.
  fixed <- c("Alpha cell", "Beta cell", "CHGA+ hormone-negative", "Delta cell", "CD4 Tcell", "CD8a Tcell",
             "B cell", unname(env$UNCLASSIFIED_KEYS), "Endothelium Blood Vessel", "Endothelium Lymphatic",
             "Exocrine", "Neural", "Stromal")
  for (palette in env$PHENOTYPE_PALETTES) {
    for (mask in 0:1) {
      markers <- env$MACROPHAGE_MARKERS[as.logical(mask)]
      labels <- c(fixed, unique(env$macrophage_collapse(env$MACROPHAGE_LABELS, markers)))
      colors <- env$phenotype_palette_for(labels, palette)
      expect_false(anyNA(palette[labels]))
      expect_equal(anyDuplicated(tolower(colors)), 0L)
      expect_identical(unname(colors), unname(palette[labels]))
      # A phenotype keeps its color in a different view or a narrower selection.
      expect_identical(env$phenotype_palette_for(rev(labels), palette)[labels], colors)
      expect_identical(env$phenotype_palette_for(labels[c(1, 12, 13, 16)], palette), colors[c(1, 12, 13, 16)])
    }
  }
})

test_that("composition uses the shared palette for deployed and new phenotype labels", {
  skip_if_not_installed("plotly")
  env <- .composition_palette_env()
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% c("ISLET_FONT_SIZES", "plotly_islet_fonts")) eval(expr, env)
  }
  env$plotly_islet_config <- function(p, ...) p
  env$phenotype_text <- identity
  labels <- c("Endothelium Blood Vessel", "Endothelium Lymphatic", "Stromal", "New phenotype A", "New phenotype B")
  tab <- data.frame(case_id = "1", donor_status = "ND", phenotype = labels, cells = 1,
                    total_cells = 5, proportion = 20, n_objects = 1)
  shown <- env$donor_composition_shown(tab)
  for (palette in env$PHENOTYPE_PALETTES) {
    plot <- plotly::plotly_build(env$donor_composition_figure(shown, "1", palette, c(ND = "#3366CC"), "core"))
    bars <- Filter(function(trace) identical(trace$type, "bar"), plot$x$data)
    actual <- stats::setNames(vapply(bars, function(trace) trace$marker$color, ""),
                              vapply(bars, `[[`, "", "name"))
    expect_identical(actual[labels], env$phenotype_palette_for(labels, palette))
    expect_equal(anyDuplicated(tolower(actual)), 0L)
    expect_false(any(tolower(actual) == "#8f8f8f"))
    fallback_rgb <- grDevices::col2rgb(actual[c("New phenotype A", "New phenotype B")])
    expect_gt(sum(abs(diff(t(fallback_rgb)))), 75)
  }
})

test_that("a measure nonzero in under 1% of objects is not offered", {
  env <- new.env(parent = globalenv())
  env$`%||%` <- function(x, y) if (is.null(x)) y else x
  env$phenotype_is_kept <- function(x) TRUE
  env$phenotype_is_unclassified <- function(x) rep(FALSE, length(x))
  env$extract_phenotype_from_column <- function(x) sub("^(peri_prop_|prop_)", "", x)
  env$phenotype_text <- function(x) x
  sys.source(.find_source("R/plot_helpers.R"), envir = env)
  comp <- data.frame(`prop_Beta cell` = c(rep(0, 150), 0.5, 0.2), `prop_B cell` = c(rep(0, 151), 0.5),
                     peri_prop_Beta_cell = 0, check.names = FALSE)
  pairs <- data.frame(stem = "Beta_cell", label = "Beta cell", core_col = "prop_Beta cell",
                      peri_col = "peri_prop_Beta_cell")
  choices <- env$plot_composition_selection_choices(names(comp), pairs, comp = comp)
  expect_equal(unname(choices[["Core — Phenotype Proportions"]]), "prop_Beta cell")
  expect_null(choices[["Peri-Islet — Phenotype Proportions"]])
  expect_equal(unname(choices[["Core+Peri — Phenotype Proportions"]]), "combined_prop_Beta_cell")
})

# Density against diameter (owner, 2026-11-24: the 2-D histogram contours were "poorly constructed" and "not scaled
# properly"): kernel density on one grid per figure, contours at fixed shares of each status's objects.
test_that("density contours enclose fixed shares of each status and follow the axis fit", {
  env <- .plot_types_env()
  set.seed(3)
  n <- 400
  rows <- data.frame(donor_status = rep(c("ND", "T1D"), each = n),
                     islet_diam_um = c(rlnorm(n, 3.5, 0.5), rlnorm(n, 3.2, 0.5)),
                     value = c(rbinom(n, 1, 0.3) * runif(n, 0, 20), rbinom(n, 1, 0.6) * runif(n, 0, 60)))
  rows$islet_diam_um[1:3] <- c(2000, 2500, 3000)      # a few huge objects the 99 % fit cuts off
  est <- env$plot_kde2d_hdr(rows$islet_diam_um[1:n], rows$value[1:n],
                            seq(0, 200, length.out = 50), seq(0, 20, length.out = 50))
  expect_true(all(diff(est$thresholds) < 0))           # 25 % is the densest level, 90 % the widest
  cols <- c(ND = "#3366CC", T1D = "#109618")
  env$plot_type_layout <- function(p, title, subtitle = NULL, xaxis = list(), yaxis = list(), ...)
    plotly::layout(p, xaxis = xaxis, yaxis = yaxis)
  p <- plotly::plotly_build(env$plot_density_figure(rows, "y", "m", cols, clip = TRUE))
  types <- vapply(p$x$data, function(t) t$type, "")
  expect_true(all(types == "scatter"))
  expect_false(any(types == "histogram2dcontour"))
  shown <- vapply(p$x$data, function(t) isTRUE(t$showlegend), TRUE)
  expect_equal(sum(shown), 2)
  xr <- p$x$layout$xaxis$range
  expect_lt(xr[2], 2000)
  xs <- unlist(lapply(p$x$data, `[[`, "x"))
  expect_true(all(xs <= xr[2] & xs >= xr[1]))
  # mostly-zero, few-valued measures keep a usable bandwidth instead of one blob per value
  expect_gt(env$plot_kde_bandwidth(c(rep(0, 300), rep(c(50, 100, 33.3), 20))), 1)
})
