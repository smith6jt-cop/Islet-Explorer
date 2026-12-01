# Measure actual raster viewports: dense legends must add height instead of
# taking width from the fixed-aspect tissue map.
.spatial_layout_env <- function() {
  env <- new.env(parent = globalenv())
  env$ISLET_FONT_SIZES <- list(legend_text = 16)
  env$phenotype_text <- identity
  sys.source(.find_source("R/mod_spatial_server.R"), envir = env)
  env
}

test_that("tissue scatter filters core and peri cells by donor-specific object membership", {
  env <- .spatial_layout_env()
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name("islet_canonical_donor_id"))) eval(expr, env)
  }
  comp <- data.frame(`Case ID` = c(112, 112, 6505),
                     islet_key = c("Islet_Islet_4", "Cluster_7", "Islet_8"),
                     object_class = c("Islet", "EndocrineCluster", "Islet"), check.names = FALSE)
  cells <- data.frame(id = 1:7, cell_region = c("core", "peri", "core", "peri", "tissue", "tissue", "core"),
                      islet_name = c("Islet_4", "Islet_Islet_4", "Cluster_7", "Cluster_7", "", NA, "Islet_8"))
  shown <- function(classes) {
    keys <- env$spatial_donor_object_keys(comp[comp$object_class %in% classes, ], "0112")
    env$spatial_tissue_cells_for_objects(cells, keys)$id
  }
  expect_identical(shown(c("Islet", "EndocrineCluster")), 1:6)
  expect_identical(shown("Islet"), c(1L, 2L, 5L, 6L))
  expect_identical(shown("EndocrineCluster"), 3:6)
  expect_identical(shown(character()), 5:6)
  expect_identical(env$spatial_donor_object_keys(comp, "6505"), "Islet_8")
})

test_that("class filters treat legacy tables without a class column as islets", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/data_loading.R"), envir = env)
  comp <- data.frame(islet_key = c("Islet_1", "Islet_2"))
  pd <- list(comp = comp, targets_all = comp, markers_all = comp)
  expect_identical(env$filter_prepared_by_object_class(pd, "Islet"), pd)
  for (classes in list("EndocrineCluster", character())) {
    expect_identical(lapply(env$filter_prepared_by_object_class(pd, classes), nrow), lapply(pd, function(x) 0L))
  }
})

.spatial_layout_plot <- function(env, labels, width) {
  cells <- data.frame(X_centroid = rep(c(0, 6000), length(labels)),
                      Y_centroid = rep(c(0, 4000), length(labels)),
                      phenotype = rep(labels, each = 2))
  ggplot2::ggplot() +
    ggplot2::geom_point(data = cells, ggplot2::aes(X_centroid, Y_centroid, colour = phenotype)) +
    ggplot2::scale_colour_manual(values = stats::setNames(scales::hue_pal()(length(labels)), labels),
      breaks = labels, labels = function(x) env$spatial_tissue_legend_labels(x, width),
      guide = ggplot2::guide_legend(ncol = env$spatial_tissue_legend_columns(width), byrow = TRUE)) +
    ggplot2::coord_fixed() + ggplot2::scale_y_reverse() +
    ggplot2::labs(title = "Donor 112 (ND)", subtitle = "Foreground and background cells", colour = "Phenotype") +
    ggplot2::theme_minimal(base_size = 18) +
    ggplot2::theme(legend.position = "bottom", legend.direction = "horizontal",
      legend.title.position = "top", legend.text = ggplot2::element_text(size = 16),
      plot.margin = ggplot2::margin(r = 24, t = 5.5, b = 5.5, l = 5.5))
}

.spatial_raster_dimensions <- function(env, plot, width) {
  height <- env$spatial_tissue_plot_height(plot, width)
  ragg::agg_capture(width = width, height = height, res = 72)
  on.exit(grDevices::dev.off(), add = TRUE)
  grob <- ggplot2::ggplotGrob(plot)
  grid::grid.newpage(); grid::grid.draw(grob); grid::grid.force()
  panel <- grob$layout[grob$layout$name == "panel", ]
  grid::seekViewport(paste0("panel.", panel$t, "-", panel$l, "-", panel$b, "-", panel$r))
  map_width <- grid::convertWidth(grid::unit(1, "npc"), "in", valueOnly = TRUE) * 72
  map_height <- grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly = TRUE) * 72
  guide <- grob$grobs[[which(grob$layout$name == "guide-box-bottom")]]
  legend_width <- sum(grid::convertWidth(guide$widths, "in", valueOnly = TRUE)) * 72
  c(height = height, map_width = map_width, map_height = map_height, legend_width = legend_width)
}

test_that("responsive dense tissue legends preserve the full-width map and fit the raster", {
  env <- .spatial_layout_env()
  basic <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
  dense <- c(basic, "Unclassified — Insufficient typing evidence",
    "Unclassified — Insufficient evidence after reassessment",
    "Unclassified — Lineage or subtype unresolved",
    "Unclassified — Competing compartment or lineage evidence",
    c("Macrophage Gal3⁺", "Macrophage Gal3⁻", "T Cell CD8a⁺", "T Cell CD4⁺"))
  for (width in c(600, 850, 1200)) {
    one <- .spatial_raster_dimensions(env, .spatial_layout_plot(env, basic, width), width)
    all <- .spatial_raster_dimensions(env, .spatial_layout_plot(env, dense, width), width)
    expect_equal(unname(one["map_width"]), unname(all["map_width"]), tolerance = 1)
    expect_gt(unname(all["height"]), unname(one["height"]))
    expect_gt(unname(all["map_width"]), width - 140)
    expect_lte(unname(all["legend_width"]), width)
    expect_equal(unname(all["map_height"] / all["map_width"]), 2 / 3, tolerance = 0.001)
  }
})

test_that("initial hidden-output widths and empty tissue extents remain valid", {
  env <- .spatial_layout_env()
  for (width in list(NULL, 0, NA_real_, Inf)) {
    expect_true(is.finite(env$spatial_tissue_width(width)))
    expect_gt(env$spatial_tissue_width(width), 0)
  }
  empty <- ggplot2::ggplot() + ggplot2::theme_minimal()
  expect_gt(env$spatial_tissue_plot_height(empty, 600), 0)
  expect_equal(env$spatial_tissue_map_aspect(empty), 0.75)
})


test_that("zoomed tissue panels size from the visible spatial aspect", {
  env <- .spatial_layout_env()
  labels <- c("Beta cell", "Alpha cell")
  for (width in c(600, 850)) {
    original <- .spatial_layout_plot(env, labels, width)
    zoomed <- suppressMessages(original + ggplot2::coord_fixed(
      xlim = c(1000, 5000), ylim = c(1000, 2000)))
    one <- .spatial_raster_dimensions(env, original, width)
    zoom <- .spatial_raster_dimensions(env, zoomed, width)
    expect_equal(env$spatial_tissue_map_aspect(zoomed), 1 / 4)
    expect_gt(unname(zoom["map_width"]), width - 140)
    expect_equal(unname(zoom["map_height"] / zoom["map_width"]), 1 / 4, tolerance = 0.001)
    expect_lt(unname(zoom["height"]), unname(one["height"]))
  }
})
