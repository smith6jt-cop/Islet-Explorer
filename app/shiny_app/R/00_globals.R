# Debug modes are a deployment error in production. Keep this check before
# package loading and other startup work so a misconfigured worker fails closed
# without entering either diagnostic path.
DEBUG_CREDS <- islet_flag_enabled(Sys.getenv("DEBUG_CREDENTIALS", "0"))
VIEWER_DEBUG_ENABLED <- islet_flag_enabled(Sys.getenv("VIEWER_DEBUG", "0"))
if (identical(tolower(trimws(Sys.getenv("ISLET_RUNTIME_MODE", "development"))),
              "production") &&
    (DEBUG_CREDS || VIEWER_DEBUG_ENABLED)) {
  islet_log_event("runtime_profile_rejected")
  stop("Production does not permit credential or viewer debug modes.", call. = FALSE)
}

library(shiny)
library(shinyjs)
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(plotly)
library(broom)
library(jsonlite)

# Pixel size constant for coordinate conversion (micrometers per pixel)
# GeoJSON polygons use pixel coordinates, while islet_spatial_lookup.csv uses micrometers
PIXEL_SIZE_UM <- 0.3774  # micrometers per pixel

# Donor status color palettes
DONOR_COLORS <- c("ND" = "#4477AA", "Aab+" = "#CC6633", "T1D" = "#228833")

DONOR_COLORS_BRIGHT <- c("ND" = "#3366CC", "Aab+" = "#FF6600", "T1D" = "#109618")

DONOR_COLORS_COLORBLIND <- c("ND" = "#0072B2", "Aab+" = "#D55E00", "T1D" = "#009E73")

DONOR_COLORS_CLASSIC <- c("ND" = "#2166AC", "Aab+" = "#B2182B", "T1D" = "#1B7837")

# Bright is the default selection (app.R, the three palette selectors); no choice is labeled "(default)".
DONOR_PALETTES <- list(
  "Bright"             = DONOR_COLORS_BRIGHT,
  "Paul Tol"           = DONOR_COLORS,
  "Okabe-Ito"          = DONOR_COLORS_COLORBLIND,
  "Diverging"          = DONOR_COLORS_CLASSIC
)

get_donor_color_palette <- function(name = "Bright") {
  DONOR_PALETTES[[name]] %||% DONOR_COLORS_BRIGHT
}

# Load sf package for GeoJSON/spatial operations (islet segmentation viewer)
SF_AVAILABLE <- FALSE
suppressPackageStartupMessages({
  if (requireNamespace("sf", quietly = TRUE)) {
    library(sf)
    SF_AVAILABLE <- TRUE
    islet_log_event("sf_ready")
  } else {
    islet_log_event("sf_unavailable")
  }
})

# Check for httr2 package (required for AI assistant)
httr2_available <- requireNamespace("httr2", quietly = TRUE)
if (!httr2_available) {
  islet_log_event("httr2_unavailable")
}

# Load anndata package for trajectory analysis (install with BiocManager::install('anndata'))
suppressPackageStartupMessages({
  if (!requireNamespace("anndata", quietly = TRUE)) {
    islet_log_event("anndata_unavailable")
  }
})

# Load vitessceR for embedded image viewer (GitHub v0.1.0 required)
VITESSCE_AVAILABLE <- FALSE
suppressPackageStartupMessages({
  if (!requireNamespace("vitessceR", quietly = TRUE)) {
    islet_log_event("vitessce_unavailable")
  } else {
    # Verify we have the GitHub version with required features
    tryCatch({
      pkg_version <- packageVersion("vitessceR")
      if (pkg_version < "0.1.0") {
        islet_log_event("vitessce_version_unsupported")
      }
      test_vc <- vitessceR::VitessceConfig$new(schema_version = "1.0.16", name = "Test")
      islet_log_event("vitessce_ready")
      VITESSCE_AVAILABLE <<- TRUE
    }, error = function(e) {
      islet_log_event("vitessce_check_failed")
    })

    # CRITICAL FIX: Ensure all child routes from MultiImageWrapper are registered
    # This fixes segmentation layers not loading properly and appearing at wrong sizes
    if (VITESSCE_AVAILABLE) {
      tryCatch({
        vitessceR::MultiImageWrapper$set("public", "get_routes", function() {
          routes <- list()
          if (length(self$image_wrappers) == 0L) return(routes)
          for (w in self$image_wrappers) {
            wr <- w$get_routes()
            if (wr > 0L) routes <- c(routes, wr)
          }
          routes
        }, overwrite = TRUE)
        islet_log_event("vitessce_routes_ready")
      }, error = function(e) {
        islet_log_event("vitessce_routes_failed")
      })
    }
  }
})

## for base64 encoding channel_config payload to Avivator
suppressPackageStartupMessages({
  if (!requireNamespace("base64enc", quietly = TRUE)) {
    stop("Package 'base64enc' is required. Run scripts/install_shiny_deps.R to install dependencies.")
  }
})

# ---- Runtime diagnostics ----
APP_VERSION <- "modular-v1"
try({
  islet_log_event("app_loaded")
  # Publication containers keep the application and release mounts read-only.
  # Write a load flag only when an operator explicitly requests one, and only
  # below the process temporary directory (never below the source tree).
  flag_path <- Sys.getenv("ISLET_APP_LOAD_FLAG", unset = "")
  if (nzchar(flag_path)) {
    temp_root <- normalizePath(tempdir(), mustWork = TRUE)
    flag_path <- normalizePath(flag_path, mustWork = FALSE)
    is_below_temp <- identical(flag_path, temp_root) ||
      startsWith(flag_path, paste0(temp_root, .Platform$file.sep))
    if (!is_below_temp) {
      islet_log_event("app_load_flag_rejected")
    } else {
      if (!dir.exists(dirname(flag_path))) {
        dir.create(dirname(flag_path), recursive = TRUE, showWarnings = FALSE)
      }
      writeLines(paste0('loaded ', Sys.time(), ' version=', APP_VERSION), flag_path)
    }
  }
}, silent = TRUE)

# Runtime paths. Production points ISLET_DATA_ROOT at its verified release;
# development uses one selected root, defaulting to the repository data dir.
.repo_data_root <- file.path("..", "..", "data")
data_root <- Sys.getenv("ISLET_DATA_ROOT", unset = .repo_data_root)
data_root <- tryCatch(normalizePath(data_root, mustWork = FALSE),
                      error = function(e) data_root)
data_path <- function(...) file.path(data_root, ...)

master_path <- data_path("master_results.xlsx")
h5ad_path   <- data_path("islet_explorer.h5ad")
project_root <- tryCatch(normalizePath(file.path("..", ".."), mustWork = FALSE), error = function(e) NULL)

# Donors removed from the app and all analysis by owner direction. Keep in step
# with scripts/excluded_donors.csv (a pipeline test checks that they match).
# Donor 78 (HDL078 / HPAP-078) was removed on 2026-10-15.
ISLET_EXCLUDED_DONORS <- c("78")

#' Bare numeric donor ID: drops an HPAP/HDL prefix, separators and leading
#' zeros, so "0078", "HPAP-078" and "HDL078" all compare as "78".
islet_canonical_donor_id <- function(x) {
  x <- trimws(as.character(x))
  sub("^(?:HPAP|HDL)?[-_ ]?0*([0-9]+)(?:\\.0+)?$", "\\1", x, ignore.case = TRUE, perl = TRUE)
}

#' The supplied donor IDs that name an excluded donor.
islet_excluded_donors_in <- function(ids) {
  ids <- unique(as.character(ids[!is.na(ids)]))
  ids[islet_canonical_donor_id(ids) %in% ISLET_EXCLUDED_DONORS]
}

# Ensure reticulate/anndata can discover a Python binary when RETICULATE_PYTHON
# isn't set (shiny-server environments often lack PATH).
#
# The interpreter MUST have the python `anndata` module, otherwise read_h5ad()
# throws and load_master_auto() silently falls back to the Excel source — which
# lacks the prop_*/peri_prop_* columns, gutting the Plot tab's cell-type
# selector. We therefore can't just grab the first python on PATH: the deploying
# user's venv (which ships anndata) may live under a different home than the one
# running the app. shiny-server runs as `shiny` (home /home/shiny), so the old
# path.expand("~") lookup found nothing and fell through to a bare system
# python3 with no anndata. Search several candidate locations and pick the first
# interpreter that can actually `import anndata`.
if (!nzchar(Sys.getenv("RETICULATE_PYTHON", ""))) {
  .venv_rel <- file.path(".local", "share", "islet-explorer-py", "bin", "python")
  .py_candidates <- unique(c(
    file.path(path.expand("~"), .venv_rel),               # current user's venv
    Sys.glob(file.path("/home", "*", .venv_rel)),         # any user's venv (deployment)
    Sys.glob(file.path("/srv", "*", .venv_rel)),
    Sys.getenv("PYTHON", ""),
    Sys.which("python3"),
    Sys.which("python")
  ))
  .py_candidates <- .py_candidates[nzchar(.py_candidates) & file.exists(.py_candidates)]

  .py_has_anndata <- function(py) {
    status <- suppressWarnings(tryCatch(
      system2(py, c("-c", shQuote("import anndata")),
              stdout = FALSE, stderr = FALSE),
      error = function(e) 1L))
    identical(as.integer(status), 0L)
  }

  candidate_python <- ""
  for (.py in .py_candidates) {
    if (.py_has_anndata(.py)) { candidate_python <- .py; break }
  }
  # If none advertised anndata (e.g. the capability probe couldn't run), fall
  # back to the first existing candidate so behavior is no worse than before.
  if (!nzchar(candidate_python) && length(.py_candidates)) {
    candidate_python <- .py_candidates[[1]]
    islet_log_event("python_anndata_unavailable")
  }

  if (nzchar(candidate_python)) {
    Sys.setenv(RETICULATE_PYTHON = candidate_python)
    islet_log_event("python_configured")
  } else {
    islet_log_event("python_unavailable")
  }
}

# Feature flags
#
# Inflammation tab: HIDDEN by default (Aug 2026, at the user's request). The
# module and its docs are untouched — this only controls whether the tab is
# mounted, so re-enabling is a one-line env change rather than a code revert.
# Both the tabPanel and the inflammation_server() call in app.R are gated on it;
# leaving the server running without its UI would be harmless (Shiny reactives
# are lazy) but would still be dead wiring, so both are gated together.
#   SHOW_INFLAMMATION_TAB=1 in .Renviron  ->  tab reappears
SHOW_INFLAMMATION_TAB <- identical(Sys.getenv("SHOW_INFLAMMATION_TAB", "0"), "1")

# Statistics tab: HIDDEN by default (Aug 2026, at the user's request). Same
# pattern as the Inflammation tab above — the module, its docs and its tests are
# untouched, so re-enabling is a one-line env change rather than a code revert.
# Both the tabPanel and the statistics_server() call in app.R are gated on it.
# The Plot sidebar's visibility condition still names 'Statistics' in both the
# layout JS and the conditionalPanel: with the tab absent `input.tabs` can never
# equal 'Statistics', so those branches are inert, and leaving them means
# flipping this flag back on needs no second edit.
#   SHOW_STATISTICS_TAB=1 in .Renviron  ->  tab reappears
SHOW_STATISTICS_TAB <- identical(Sys.getenv("SHOW_STATISTICS_TAB", "0"), "1")

# ---------------------------------------------------------------------------
# Trajectory: the single pseudotime definition, and the islet cell-count range.
# ---------------------------------------------------------------------------
#
# There is deliberately ONE pseudotime. The tab previously offered five
# selectable "modes" (core / core+peri scVI, two cell-count strata, and a
# composition one); every additional mode was another axis whose numbers were
# not comparable with the others', which is a garden-of-forking-paths surface
# rather than a feature. The one that survived is the islet-composition
# diffusion map -- it gave the strongest beta-cell correlation measured
# (rho -0.70 to -0.73 above 25 cells/islet, against -0.57 for the scVI variants)
# and the least compressed axis. See app/shiny_app/docs/trajectory.md.
#
# Total measured core cells of any phenotype define trajectory size eligibility for both
# Islets and EndocrineClusters. Core endocrine count is the feature denominator.
TRAJ_MIN_CELLS <- 4L


# AI chat card: OFF, so it is both disabled and hidden. Gating rather than
# deleting keeps the module files intact and makes this a one-line env change
# rather than a code revert, exactly as with the Inflammation tab above. With it
# off nothing reads the UF Navigator credentials (KEY/BASE), so no key is needed
# to run the app, and the Plot tab's Distribution card widens 4 -> 6 to fill the
# row the chat card used to occupy.
#   ISLET_ENABLE_AI=TRUE in .Renviron  ->  card reappears
AI_ENABLED <- isTRUE(as.logical(Sys.getenv("ISLET_ENABLE_AI", "FALSE")))

# ============================================================================
# Plot font + theme helpers (May 2026)
# ============================================================================
# Centralized font sizing so every plot in the app reads clearly on screen and
# downloads as a presentation/publication-ready PNG. "Presentation-first"
# baseline: base 16pt, 18pt titles, 14pt legends, 12pt minimum for dense rows.

ISLET_FONT_SIZES <- list(
  base         = 18,
  title        = 18,
  subtitle     = 15,
  axis_title   = 16,
  axis_text    = 16,
  legend_title = 16,
  legend_text  = 16,
  strip        = 16,
  dense_min    = 14,  # heatmap row labels, in-cell values, dense tick labels
  hover        = 15,  # plotly tooltips — NOT covered by layout(font=)
  annotation   = 15   # plotly annotations / ggplotly facet strips
)

# ggplot's `annotate("text", size = N)` / `geom_text(size = N)` take
# MILLIMETERS, not points. Passing a point-like number (14, 16) silently
# produces enormous text; passing 4 or 5 — as this app did — produces 11.4pt /
# 14.2pt, i.e. BELOW the 18pt base. Convert explicitly.
ISLET_ANNOTATE_SIZE <- ISLET_FONT_SIZES$base / ggplot2::.pt

# Standard ggplot theme. Use directly: `theme_islet()` or extend with
# additional `theme(...)` calls for plot-specific overrides.
# URL of one of the app's own www/ files, versioned by its content. shiny-server sends them with Last-Modified
# and no Cache-Control, so a browser may keep using an old copy after the file changes (2026-10-19: both header
# logos showed because a cached islet-theme.css lacked the rule that hides one).
islet_asset <- function(path) {
  file <- file.path("www", path)
  if (!file.exists(file)) return(path)
  paste0(path, "?v=", substr(unname(tools::md5sum(file)), 1, 10))
}

# ---- Color theme (2026-10-18: dark by default, after VS Code's Dark Modern) ----
# The page theme is the <html data-theme> attribute (www/islet-theme.css / islet-theme.js), mirrored to the server
# as input$app_theme. theme_islet() and plotly_islet_config() read it, so every plot drawn inside a render
# depends on it and redraws when the reviewer switches theme. Downloads stay white (islet_ggsave(), and the
# plotly camera button re-draws the figure in light colors).
ISLET_THEME_PALETTE <- list(
  dark  = list(paper = "#1f1f1f", ink = "#cccccc", muted = "#9d9d9d", grid = "#333333", zero = "#555555",
               line = "#6b6b6b"),
  light = list(paper = "#ffffff", ink = "#000000", muted = "#555555", grid = "#ebebeb", zero = "#bdbdbd",
               line = "#444444"))

#' The theme's foreground color, for lines and text a plot draws in a fixed color (medians, reference lines).
islet_ink <- function() ISLET_THEME_PALETTE[[islet_theme_mode()]]$ink

#' "dark" or "light": the reviewer's theme for the current session (dark when there is no session or input).
islet_theme_mode <- function() {
  forced <- getOption("islet.theme")
  if (!is.null(forced)) return(if (identical(forced, "light")) "light" else "dark")
  session <- shiny::getDefaultReactiveDomain()
  # Inside a module the domain is the module's proxy, whose input is namespaced; the theme is an app-level input.
  if (!is.null(session) && is.function(session$rootScope)) session <- session$rootScope()
  mode <- if (is.null(session)) NULL else tryCatch(session$input$app_theme, error = function(e) NULL)
  if (identical(mode, "light")) "light" else "dark"
}

theme_islet <- function(base_size = ISLET_FONT_SIZES$base, mode = islet_theme_mode()) {
  pal <- ISLET_THEME_PALETTE[[mode]]
  # ggplot2 4: ink / paper also set the default colors of geoms, so text and lines drawn without an explicit
  # color follow the theme.
  ggplot2::theme_minimal(base_size = base_size, ink = pal$ink, paper = pal$paper) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = pal$paper, colour = NA),
      plot.title    = ggplot2::element_text(size = ISLET_FONT_SIZES$title, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = ISLET_FONT_SIZES$subtitle, color = pal$muted),
      axis.title    = ggplot2::element_text(size = ISLET_FONT_SIZES$axis_title),
      axis.text     = ggplot2::element_text(size = ISLET_FONT_SIZES$axis_text),
      legend.title  = ggplot2::element_text(size = ISLET_FONT_SIZES$legend_title, face = "bold"),
      legend.text   = ggplot2::element_text(size = ISLET_FONT_SIZES$legend_text),
      strip.text    = ggplot2::element_text(size = ISLET_FONT_SIZES$strip, face = "bold")
    )
}

# Named list of plotly `list(size = N)` font specs ready to splice into
# layout() calls. Keys: global, title, axis_title, axis_tick, legend_title,
# legend_text, colorbar_title.
plotly_islet_fonts <- function() {
  list(
    global         = list(size = ISLET_FONT_SIZES$base),
    title          = list(size = ISLET_FONT_SIZES$title),
    axis_title     = list(size = ISLET_FONT_SIZES$axis_title),
    axis_tick      = list(size = ISLET_FONT_SIZES$axis_text),
    legend_title   = list(size = ISLET_FONT_SIZES$legend_title),
    legend_text    = list(size = ISLET_FONT_SIZES$legend_text),
    colorbar_title = list(size = ISLET_FONT_SIZES$legend_title),
    hover          = list(size = ISLET_FONT_SIZES$hover),
    annotation     = list(size = ISLET_FONT_SIZES$annotation)
  )
}

# Apply publication-quality PNG download config AND the in-plot text defaults
# that `layout(font = ...)` does NOT cascade to.
#
# Two plotly settings control text the global font never reaches, and both were
# unset on every plot in this app:
#   * `hoverlabel.font` — tooltips render at plotly's ~13px default regardless of
#     `layout(font=)`. This is the single largest "text is tiny" surface, since
#     several plots (Leiden UMAP, tissue scatter) are read primarily via hover.
#   * `uniformtext`     — for bar/heatmap traces plotly silently SHRINKS in-cell
#     text to fit the box, so a `textfont = list(size = 14)` can render at 8px.
#     `minsize` establishes a floor; `mode` decides what happens when it will not
#     fit: "hide" drops the label (right for numeric heatmap values, which
#     overlap illegibly), "show" forces it (right for single-glyph significance
#     stars, which must never disappear).
#
# This function is already piped last on every plotly output, so applying the
# layout here covers them all with no call-site changes.
# Resulting PNG is `width * scale` x `height * scale` px (default 2800x1800).
plotly_islet_config <- function(p, filename_root = "islet_explorer_plot",
                                width = 1400, height = 900, scale = 2,
                                uniform_text_mode = "hide") {
  p <- plotly::layout(p,
    hoverlabel  = list(font = list(size = ISLET_FONT_SIZES$hover)),
    uniformtext = list(minsize = ISLET_FONT_SIZES$dense_min,
                       mode    = uniform_text_mode)
  )
  if (identical(islet_theme_mode(), "dark")) p <- plotly_islet_dark(p)
  # The camera button is replaced by one that exports on a white background whatever the screen theme
  # (www/islet-theme.js isletDownloadLightPng); same file name, size and scale as before.
  opts <- jsonlite::toJSON(list(format = "png", filename = filename_root, width = width, height = height,
                                scale = scale), auto_unbox = TRUE)
  plotly::config(p,
    toImageButtonOptions = list(
      format   = "png",
      filename = filename_root,
      width    = width,
      height   = height,
      scale    = scale
    ),
    modeBarButtonsToRemove = list("toImage"),
    modeBarButtonsToAdd = list(list(
      name  = "Download plot as a PNG (white background)",
      icon  = htmlwidgets::JS("Plotly.Icons.camera"),
      click = htmlwidgets::JS(sprintf("function(gd) { window.isletDownloadLightPng(gd, %s); }", opts)))),
    displaylogo = FALSE
  )
}

#' Recolor a built plotly figure for the dark theme: backgrounds, text, every axis, legend, annotations and
#' color bars. Trace colors are left alone.
plotly_islet_dark <- function(p) {
  pal <- ISLET_THEME_PALETTE$dark
  p <- plotly::plotly_build(p)
  L <- p$x$layout
  L$paper_bgcolor <- pal$paper
  L$plot_bgcolor <- pal$paper
  L$font$color <- pal$ink
  if (is.list(L$title)) L$title$font$color <- pal$ink
  for (k in grep("^[xy]axis[0-9]*$", names(L), value = TRUE)) {
    ax <- L[[k]]
    ax$gridcolor <- pal$grid; ax$zerolinecolor <- pal$zero; ax$linecolor <- pal$line; ax$tickcolor <- pal$line
    ax$tickfont$color <- pal$ink
    if (is.list(ax$title)) ax$title$font$color <- pal$ink
    L[[k]] <- ax
  }
  L$legend$bgcolor <- "rgba(0,0,0,0)"
  L$legend$font$color <- pal$ink
  if (is.list(L$legend$title)) L$legend$title$font$color <- pal$ink
  if (length(L$annotations)) {
    L$annotations <- lapply(L$annotations, function(a) { a$font$color <- pal$ink; a })
  }
  # Hover labels (owner, 2026-10-26: the grey hover text was hard to read on the ND blue): plotly paints the label
  # text in the border color when no font color is set, so the text was #6b6b6b on the trace color. A dark box with
  # white text and a light border reads on every trace color; the light theme keeps plotly's trace-colored label.
  L$hoverlabel$bgcolor <- "#252526"
  L$hoverlabel$bordercolor <- pal$muted
  L$hoverlabel$font <- utils::modifyList(L$hoverlabel$font %||% list(), list(color = "#ffffff"))
  p$x$layout <- L
  p$x$data <- lapply(p$x$data, function(tr) {
    recolour <- function(cb) { cb$tickfont$color <- pal$ink; if (is.list(cb$title)) cb$title$font$color <- pal$ink; cb }
    if (!is.null(tr$colorbar)) tr$colorbar <- recolour(tr$colorbar)
    if (!is.null(tr$marker$colorbar)) tr$marker$colorbar <- recolour(tr$marker$colorbar)
    tr
  })
  p
}

#' ggsave() for downloadHandlers: publication PNGs stay on a white background whatever the screen theme, by
#' overriding only the theme's colors (the plot's own theme tweaks are kept).
islet_ggsave <- function(file, plot, ...) {
  pal <- ISLET_THEME_PALETTE$light
  light <- ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = pal$paper, colour = NA),
    panel.background = ggplot2::element_rect(fill = pal$paper, colour = NA),
    legend.background = ggplot2::element_rect(fill = pal$paper, colour = NA),
    legend.key = ggplot2::element_rect(fill = pal$paper, colour = NA),
    text = ggplot2::element_text(colour = pal$ink),
    axis.text = ggplot2::element_text(colour = "#4d4d4d"),
    plot.subtitle = ggplot2::element_text(colour = pal$muted),
    panel.grid = ggplot2::element_line(colour = pal$grid),
    strip.text = ggplot2::element_text(colour = pal$ink),
    geom = ggplot2::element_geom(ink = pal$ink, paper = pal$paper))
  ggplot2::ggsave(file, plot = plot + light, bg = "white", ...)
}

#' One small text draw for app.R's warm-up: the process's first PNG draw builds the font cache (ragg + systemfonts
#' in a fresh container, about 4 s, paid by the first renderPlot() a reviewer triggered: 4.2 s on the first
#' Trajectory open of the Level 2 staging process, 2026-10-26). The margins are zero because a 64 px figure cannot
#' hold the default ones: plot.new() stopped with "figure margins too large", and the warm-up of 080714b-c8d942b
#' failed there before warming the trajectory caches (found on the v20 release container, 2026-11-01).
islet_warm_png <- function() {
  path <- tempfile(fileext = ".png")
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(path, width = 64, height = 64) else
    grDevices::png(path, width = 64, height = 64)
  device <- grDevices::dev.cur()
  on.exit({ grDevices::dev.off(device); unlink(path) }, add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::text(0.5, 0.5, "warm")
  invisible(TRUE)
}

# ============================================================================
# CSV export helper
# ============================================================================
# Every CSV the app emits should carry a `#`-commented provenance block naming
# the filters that produced it — otherwise two files with different row sets are
# indistinguishable after download. Writing to an open connection (rather than
# writeLines() + write.table(append = TRUE)) also avoids R's "appending column
# names to file" warning.
#
# @param file    Path or connection from a downloadHandler `content` function.
# @param df      Data frame to write. NULL/empty writes the header alone.
# @param header  Character vector of provenance lines (the "# " is added here).
write_islet_csv <- function(file, df, header = character(0)) {
  if (is.data.frame(df)) {
    # Labels are a presentation projection, not an aggregation operation. In
    # particular, z scores, distances and fitted features must never be summed
    # here just because two old labels now belong to the same display leaf.
    prefix_pattern <- "^(combined_prop_|peri_prop_|peri_count_|enrich_z_|min_dist_|prop_|core_|peri_|count_|n_)"
    decode <- function(x) {
      x <- as.character(x)
      encoded <- !is.na(x) & grepl(prefix_pattern, x, perl = TRUE)
      label <- x
      label[encoded] <- gsub("_", " ", gsub("plus", "+", sub(prefix_pattern, "", x[encoded], perl = TRUE),
                                            fixed = TRUE), fixed = TRUE)
      list(label = label, prefix = ifelse(encoded, sub(paste0("(", prefix_pattern, ").*$"), "\\1", x, perl = TRUE), ""))
    }
    project <- function(x) {
      parts <- decode(x)
      key <- unclassified_collapse(parts$label)
      hit <- !is.na(key) & key %in% c(unname(UNCLASSIFIED_KEYS), UNCLASSIFIED_PARENT, "Panel undected")
      out <- as.character(x)
      out[hit] <- paste0(parts$prefix[hit], phenotype_text(key[hit]))
      out
    }
    before <- c(nrow(df), ncol(df))
    df <- phenotype_filter_conflict_columns(df)
    label_columns <- intersect(c("phenotype", "cell_type", "Phenotype", "Cell type", "item", "feature_name"), names(df))
    for (column in label_columns) {
      df <- df[!phenotype_is_conflict(decode(df[[column]])$label), , drop = FALSE]
    }
    omitted <- before - c(nrow(df), ncol(df))
    if (any(omitted > 0)) header <- c(header, sprintf(
      "Display projection: omitted %d Conflict-labeled rows and %d Conflict phenotype columns; source records are unchanged.",
      omitted[1], omitted[2]))
    for (column in label_columns) {
      original <- as.character(df[[column]])
      projected <- project(original)
      if (!identical(projected, original)) {
        source_column <- paste0(column, "_source_label")
        while (source_column %in% names(df)) source_column <- paste0(source_column, "_original")
        df[[source_column]] <- original
        df[[column]] <- projected
      }
    }
    original_names <- names(df)
    display_names <- project(original_names)
    if (anyDuplicated(display_names)) stop(
      "Unclassified export headers overlap; prepare mutually exclusive display metrics before export. Values were not combined.",
      call. = FALSE)
    renamed <- which(display_names != original_names)
    if (length(renamed)) header <- c(header, paste0("Source column: ", original_names[renamed], " -> ", display_names[renamed]))
    names(df) <- display_names
    if (length(renamed) || any(grepl("_source_label(_original)*$", names(df)))) header <- c(header,
      "Unclassified names are display groups; source-label columns and source-column mappings preserve their inputs. Rows and measured values are not merged or recomputed at export; source data are unchanged.")
  }
  con <- base::file(file, open = "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  if (length(header) > 0) {
    writeLines(paste("#", header), con)
    writeLines("", con)
  }
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) {
    writeLines("# No data for the current selection", con)
  } else {
    utils::write.csv(df, con, row.names = FALSE)
  }
  invisible(TRUE)
}

# Standard first lines of a provenance block. Callers append their own.
islet_csv_header <- function(title, ...) {
  c(title, paste("Generated:", Sys.time()), ...)
}

# Empty-state placeholder with the standard title font. `plotly_empty()` on its
# own renders its title at plotly's default size, so the nine "No data" messages
# across the app read noticeably smaller than everything around them.
plotly_islet_empty <- function(msg) {
  # Supplying an explicit trace type/mode keeps plotly_build() from guessing
  # (and warning) every time an empty-state widget is rendered.
  plotly::layout(plotly::plotly_empty(type = "scatter", mode = "markers"),
                 title = list(text = msg,
                              font = list(size = ISLET_FONT_SIZES$title)))
}

# Payload trims for built plotly figures (performance baseline, 2026-10-24: each Plot change sent 1.7 MB over
# the WebSocket, 58 % of it the hover text ggplotly() composes from every mapped aesthetic and 27 % full-precision
# coordinates; off campus that payload, not the hosting, is what a reviewer waits for).

#' Round the numeric x/y arrays of every trace to `digits` significant figures. Five keep every digit an axis or
#' hover shows (a 2,000 px axis resolves about three) and halve the bytes of the coordinate arrays.
plotly_round_coordinates <- function(p, digits = 5) {
  if (is.null(p$x$data)) return(p)
  for (i in seq_along(p$x$data)) {
    for (axis in c("x", "y")) {
      v <- p$x$data[[i]][[axis]]
      if (is.numeric(v)) p$x$data[[i]][[axis]] <- signif(v, digits)
    }
  }
  p
}

#' Replace the hover text of the keyed object traces (those `trajectory_link_plot()` links) with one compact text
#' per object key, `hover_by_key` being a named character vector. Traces without a key, and points whose key has
#' no text, keep what ggplotly() produced.
plotly_compact_point_hover <- function(p, hover_by_key) {
  if (!length(hover_by_key) || is.null(p$x$data)) return(p)
  for (i in seq_along(p$x$data)) {
    key <- p$x$data[[i]]$key
    if (is.null(key)) next
    key <- as.character(unlist(key))
    text <- unname(hover_by_key[key])
    if (!length(text) || all(is.na(text))) next
    old <- as.character(unlist(p$x$data[[i]]$text))
    if (length(old) == length(text)) text[is.na(text)] <- old[is.na(text)]
    p$x$data[[i]]$text <- text
    p$x$data[[i]]$hoverinfo <- "text"
  }
  p
}

# Islet-level UMAP markers, shared by the Spatial and Trajectory UMAPs. Coloring a plotly scatter by a group makes
# one trace per group, drawn in turn, so the last group (T1D) was painted over the others wherever they met and hid
# where each disease state sat. Here every point is one trace in a fixed interleaved order (golden-ratio stride over
# the rows, which come grouped by donor), and an empty trace per group carries the legend, whose clicks are turned
# off because they could only hide the empty trace. The thin outline in the background color keeps touching points
# apart; the white-background PNG export swaps it to white (www/islet-theme.js).
# Size 4 px: on the v7 layout (min_dist 3, spread 3) in a Spatial UMAP, 7 % of points lie within half a marker of a
# neighbor (13 % at 5 px; 42 % at 4 px on v6's layout).
ISLET_UMAP_MARKER <- list(size = 4, opacity = 0.9, outline = 0.6)

#' Row order for drawing UMAP points: a fixed interleave (golden-ratio stride), the same on every render.
islet_umap_order <- function(n) order((seq_len(n) * 0.6180339887498949) %% 1)

#' `color` names a discrete column (colored by `pal`, a named vector) or a numeric one (inferno, scaled to its
#' range, with a color bar titled `colorbar_title`; NA gray).
islet_umap_plotly <- function(df, x, y, colour, pal = NULL, text, key = NULL, source = NULL,
                              colorbar_title = NULL, size = ISLET_UMAP_MARKER$size, colorbar_ticks = list()) {
  numeric_colour <- is.numeric(df[[colour]])
  levels <- if (numeric_colour) character(0) else if (is.factor(df[[colour]]))
    levels(droplevels(df[[colour]])) else sort(unique(as.character(df[[colour]])))
  df <- df[islet_umap_order(nrow(df)), , drop = FALSE]
  paper <- ISLET_THEME_PALETTE[[islet_theme_mode()]]$paper
  marker <- list(size = size, opacity = ISLET_UMAP_MARKER$opacity,
                 line = list(color = paper, width = ISLET_UMAP_MARKER$outline))
  if (numeric_colour) {
    v <- df[[colour]]
    lim <- if (any(is.finite(v))) range(v, na.rm = TRUE) else c(0, 1)
    stops <- substr(viridisLite::inferno(11), 1, 7)
    scale <- lapply(seq_along(stops), function(i) list((i - 1) / (length(stops) - 1), stops[i]))
    marker <- c(marker, list(color = ifelse(is.finite(v), v, NA), colorscale = scale, cmin = lim[1], cmax = lim[2],
                             showscale = TRUE, colorbar = c(list(title = list(text = colorbar_title %||% colour)), colorbar_ticks)))
  } else {
    col <- unname(pal[as.character(df[[colour]])])
    col[is.na(col)] <- "#9d9d9d"
    marker$color <- col
  }
  p <- plotly::plot_ly(source = source %||% "A")
  # Five significant figures on the coordinates (payload; see plotly_round_coordinates()).
  p <- plotly::add_trace(p, x = signif(df[[x]], 5), y = signif(df[[y]], 5), type = "scatter", mode = "markers",
                         text = df[[text]], hoverinfo = "text", showlegend = FALSE,
                         key = if (!is.null(key)) df[[key]] else NULL, marker = marker)
  # The legend stubs are added after the build: plot_ly() drops an all-NA trace's name along with its data.
  p <- plotly::plotly_build(p)
  for (lv in levels) {
    lc <- unname(pal[lv])
    if (is.na(lc)) lc <- "#9d9d9d"
    p$x$data[[length(p$x$data) + 1L]] <- list(type = "scatter", mode = "markers", x = list(NA), y = list(NA),
                                              name = lv, showlegend = TRUE, hoverinfo = "skip",
                                              marker = list(color = lc, size = 10))
  }
  plotly::layout(p, legend = list(itemclick = FALSE, itemdoubleclick = FALSE))
}

# ggplotly() silently DROPS `labs(subtitle = ...)`. Several plots put their
# p-value / correction annotations there, so those lines simply never rendered.
# Build a plotly title string that carries the subtitle as a `<sup>` second line
# and pass it to `layout(title = list(text = ...))`.
plotly_title_with_sub <- function(title, subtitle = NULL) {
  if (is.null(subtitle) || !nzchar(trimws(subtitle))) return(title)
  paste0(title, "<br><sup>", subtitle, "</sup>")
}

# Restyle the layout ANNOTATIONS that ggplotly() creates and that no `layout()`
# overlay can reach.
#
# For an unfaceted plot ggplotly keeps axis titles in `layout.xaxis.title`, so
# the usual `layout(xaxis = list(title = list(font = ...)))` works. Add a facet
# and it relocates BOTH the strip labels and the axis titles into
# `layout.annotations` — where that overlay is silently ignored and they render
# at ggplot's converted default (~14.6px). Verified with plotly_build().
#
# Strip labels have no `annotationType`; axis titles carry `"axis"`.
plotly_islet_strip_fonts <- function(gg,
                                     strip_size = ISLET_FONT_SIZES$strip,
                                     axis_title_size = ISLET_FONT_SIZES$axis_title) {
  ann <- gg$x$layout$annotations
  if (is.null(ann) || length(ann) == 0) return(gg)
  for (i in seq_along(ann)) {
    gg$x$layout$annotations[[i]]$font$size <-
      if (identical(ann[[i]]$annotationType, "axis")) axis_title_size else strip_size
  }
  gg
}

# Standard PNG download dimensions for ggplot ggsave() in downloadHandlers.
# Default: 10x7 in at 300 dpi -> 3000x2100 px. Heatmaps use wider 12x8.
ISLET_PNG_DIMS  <- list(width = 10, height = 7, dpi = 300, units = "in")
ISLET_HEATMAP_PNG_DIMS <- list(width = 12, height = 8, dpi = 300, units = "in")

islet_png_filename <- function(stem) {
  paste0(stem, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png")
}

# ============================================================================
# Phenotype rules (May 2026) — marker -> celltype definitions surfaced in UI
# ============================================================================
# UI reference: data/phenotype_rules.csv (parsed once at startup). This is not
# verified as the complete original method that produced all shipped labels.
# Column-1 is the parent rule, column-2 the phenotype, columns 3+ are markers
# with cell values:
#   "pos"    -> required positive
#   "anypos" -> at least one of the marker(s) in the same `anypos` group
#               (the parser groups all `anypos` cells per phenotype together)
#   "allneg" -> required negative
#
# PHENOTYPE_COLORS (drilldown_helpers.R) uses 21 names; a few don't have rows
# in the CSV (residuals from the upstream single-cell pipeline). Those get
# hand-written descriptions in PHENOTYPE_RESIDUALS below. The alias map
# normalizes PHENOTYPE_COLORS keys -> CSV keys for the four known mismatches.

PHENOTYPE_RULES_PATH <- data_path("phenotype_rules.csv")

# PHENOTYPE_COLORS-form -> CSV-form (and back via reverse lookup). Used to
# resolve a UI label to its rule row.
PHENOTYPE_ALIASES <- c(
  "CD8a Tcell"   = "CD8 T cell",
  "CD4 Tcell"    = "CD4 T cell",
  "Blood Vessel" = "Blood vessel",
  "SMA+"         = "Smooth Muscle"
)

# CSV/rule-form -> canonical display label (the PHENOTYPE_COLORS / data
# `phenotype`-column form used everywhere else in the app: drill-down legend,
# composition chart, Plot and Spatial selectors). The reference modal reads the
# CSV, so without this map it would show "Smooth Muscle" / "Blood vessel" /
# "CD8 T cell" while the rest of the app shows "SMA+" / "Blood Vessel" /
# "CD8a Tcell" for the same phenotype. Inverse of PHENOTYPE_ALIASES.
PHENOTYPE_ALIASES_REV <- stats::setNames(names(PHENOTYPE_ALIASES), unname(PHENOTYPE_ALIASES))

# Resolve any phenotype name (CSV-form or already-canonical) to the app's
# canonical display label. Falls back to the input unchanged.
phenotype_display_label <- function(name) {
  if (is.null(name) || is.na(name) || !nzchar(name)) return(name)
  if (name %in% names(PHENOTYPE_ALIASES_REV)) return(unname(PHENOTYPE_ALIASES_REV[[name]]))
  name
}

# CD68 or CD163 positivity identifies the macrophage lineage. Gal3 (LGALS3) determines its subtype.
MACROPHAGE_LABELS <- c("Macrophage_LGALS3+", "Macrophage_LGALS3-")
MACROPHAGE_MARKERS <- "LGALS3"
# Read the two current labels and older three- or four-marker data labels from immutable releases.
MACROPHAGE_LABEL_PATTERN <- "^(Macrophage_Gal3[+-]|(CD68[+]CD163[+-]|CD68-CD163[+])?Macrophage_LGALS3[+-](CD4[+-])?)$"
MACROPHAGE_KEY_PATTERN <- "^Macrophage ((CD68|CD163|LGALS3|CD4)[+-])+$"
MACROPHAGE_LEGACY_LABELS <- local({
  heads <- c("CD68+CD163+", "CD68+CD163-", "CD68-CD163+")
  six <- paste0(rep(heads, each = 2), MACROPHAGE_LABELS)
  c(six, paste0(rep(six, each = 2), c("CD4+", "CD4-")), "Macrophage_Gal3+", "Macrophage_Gal3-")
})

is_macrophage_label <- function(x) {
  x <- as.character(x)
  !is.na(x) & (x == "Macrophage" | grepl(MACROPHAGE_LABEL_PATTERN, x) | grepl(MACROPHAGE_KEY_PATTERN, x))
}

# Normalize source labels and saved selections before displaying categories or fitting an abundance model.
# An old checkbox key without a Gal3 sign refers to pooled macrophages under the current definition.
macrophage_profile <- function(labels) {
  labels <- as.character(labels)
  types <- unique(labels)
  mac <- types[is_macrophage_label(types)]
  if (!length(mac)) return(labels)
  marker <- sub("Gal3", "LGALS3", mac, fixed = TRUE)
  has_gal3 <- grepl("LGALS3[+-]", marker)
  normalized <- rep("Macrophage", length(mac))
  normalized[has_gal3] <- sub("^.*(LGALS3[+-]).*$", "Macrophage_\\1", marker[has_gal3])
  raw <- match(labels, mac)
  hit <- !is.na(raw)
  labels[hit] <- normalized[raw[hit]]
  labels
}

macrophage_collapse <- function(labels, markers = character(0)) {
  labels <- macrophage_profile(labels)
  if (!("LGALS3" %in% markers)) labels[labels %in% MACROPHAGE_LABELS] <- "Macrophage"
  labels
}

# Presentation-only leaves: raw identity records remain unchanged. The parent has
# its own key so it cannot be confused with the literal raw Unclassified label.
UNCLASSIFIED_KEYS <- c(
  tissue = "Unclassified insufficient typing evidence",
  reassessed = "Unclassified insufficient evidence after reassessment",
  subtype = "Unclassified lineage or subtype unresolved",
  competing = "Unclassified competing lineage or compartment signals")
UNCLASSIFIED_PARENT <- "All unclassified cells"
UNCLASSIFIED_RAW_TO_KEY <- stats::setNames(
  unname(UNCLASSIFIED_KEYS[c("tissue", "reassessed", "subtype", "subtype", "subtype", "competing")]),
  c("Tissue", "Unclassified", "Hematopoietic CD45+", "Hematopoietic CD45-", "T cell", "Doublet suspected"))

#' Project raw labels to mutually exclusive Unclassified leaves; other labels and NA stay unchanged.
#' No subtype is a derived alias, not another source population to add to its members.
unclassified_collapse <- function(labels) {
  labels <- as.character(labels)
  hit <- !is.na(labels) & labels %in% names(UNCLASSIFIED_RAW_TO_KEY)
  labels[hit] <- unname(UNCLASSIFIED_RAW_TO_KEY[labels[hit]])
  labels[!is.na(labels) & labels == "No subtype"] <- UNCLASSIFIED_KEYS[["subtype"]]
  labels
}

#' The app's cell-label projection, including the selected macrophage resolution.
phenotype_collapse <- function(labels, markers = character(0)) {
  unclassified_collapse(macrophage_collapse(labels, markers))
}

#' Merge Unclassified object metrics from their original members, without adding aliases twice.
#' Proportions/counts sum, enrichment is recomputed from observed/expected counts, distance is the nearest member.
unclassified_collapse_comp <- function(comp) {
  if (is.null(comp) || !is.data.frame(comp)) return(comp)
  original <- comp
  safe <- function(x) gsub("+", "plus", gsub(" ", "_", x, fixed = TRUE), fixed = TRUE)
  families <- c("prop_", "peri_prop_", "peri_count_", "enrich_z_", "min_dist_")
  field <- function(prefix, labels) paste0(prefix, if (prefix == "prop_") labels else safe(labels))
  num <- function(col) if (col %in% names(original)) suppressWarnings(as.numeric(original[[col]])) else rep(NA_real_, nrow(original))
  total <- function(cols) {
    values <- do.call(cbind, lapply(cols, num))
    out <- rowSums(values, na.rm = TRUE)
    out[rowSums(is.finite(values)) == 0] <- NA_real_
    out
  }
  labels <- sub("^prop_", "", grep("^prop_", names(original), value = TRUE))
  for (key in c(unname(UNCLASSIFIED_KEYS), UNCLASSIFIED_PARENT)) {
    parent <- identical(key, UNCLASSIFIED_PARENT)
    if (parent) {
      original <- comp
      labels <- sub("^prop_", "", grep("^prop_", names(original), value = TRUE))
    }
    raw <- if (parent) unname(UNCLASSIFIED_KEYS) else names(UNCLASSIFIED_RAW_TO_KEY)[UNCLASSIFIED_RAW_TO_KEY == key]
    aliases <- c(key, if (identical(key, UNCLASSIFIED_KEYS[["subtype"]])) "No subtype")
    members <- intersect(raw, labels)
    if (!length(members)) members <- intersect(aliases, labels)[1L]
    members <- members[!is.na(members)]
    if (!length(members)) next
    # An existing projection is sufficient when no raw source columns remain.
    # If both are present, prefer raw members and replace the projection.
    for (prefix in c("prop_", "peri_prop_", "peri_count_")) {
      cols <- intersect(field(prefix, members), names(original))
      if (length(cols)) comp[[field(prefix, key)]] <- total(cols)
    }
    zcols <- field("enrich_z_", members)
    if (any(zcols %in% names(original))) {
      observed <- expected <- rep(0, nrow(original))
      complete <- rep(TRUE, nrow(original))
      for (member in members) {
        z <- num(field("enrich_z_", member)); n <- num(field("peri_count_", member))
        valid <- is.finite(z) & is.finite(n) & n >= 0
        root <- (-z + sqrt(pmax(z^2 + 4 * n, 0))) / 2
        expected <- expected + ifelse(valid, root^2, 0)
        observed <- observed + ifelse(valid, n, 0)
        complete <- complete & valid
      }
      comp[[field("enrich_z_", key)]] <- ifelse(complete & expected > 0,
        (observed - expected) / sqrt(expected), NA_real_)
    }
    distances <- intersect(field("min_dist_", members), names(original))
    if (length(distances)) {
      values <- lapply(distances, num)
      nearest <- do.call(pmin, c(values, na.rm = TRUE))
      nearest[!is.finite(nearest)] <- NA_real_
      comp[[field("min_dist_", key)]] <- nearest
    }
    drop <- if (parent) character(0) else unlist(lapply(families, field, labels = c(raw, aliases)), use.names = FALSE)
    destinations <- vapply(families, field, character(1), labels = key)
    comp <- comp[, setdiff(names(comp), setdiff(drop, destinations)), drop = FALSE]
  }
  comp
}

#' The data labels behind each label: a key's macrophage labels, a group aggregate's members, else the label itself.
phenotype_members <- function(labels) {
  raw <- root_phenotype_labels()
  if (is.null(raw)) raw <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative", "Endocrine",
                            "CD8a Tcell", "CD4 Tcell", "T cell", "Macrophage", MACROPHAGE_LABELS, MACROPHAGE_LEGACY_LABELS,
                            names(UNCLASSIFIED_RAW_TO_KEY))
  raw <- unique(as.character(raw[!phenotype_is_conflict(raw)]))
  out <- character(0)
  for (l in unique(macrophage_profile(labels[!is.na(labels) & !phenotype_is_conflict(labels)]))) {
    out <- c(out, if (is_phenotype_aggregate(l)) {
      phenotype_aggregate_members(l, raw)
    } else if (l %in% unname(UNCLASSIFIED_KEYS) || identical(l, "No subtype")) {
      raw[unclassified_collapse(raw) == unclassified_collapse(l)]
    } else if (identical(l, "Macrophage")) {
      raw[is_macrophage_label(raw)]
    } else if (l %in% MACROPHAGE_LABELS) {
      raw[macrophage_profile(raw) == l]
    } else l)
  }
  unique(out)
}

#' Object columns with the macrophage labels merged for the checked markers: prop_, peri_prop_ and peri_count_ sum;
#' enrich_z_ is recomputed from the summed observed and expected band counts (each member's expected count recovered
#' from its z and count); min_dist_ is the nearest member. The member columns are dropped, and so is the
#' "All macrophages" aggregate when no marker is checked (it is then the one "Macrophage").
macrophage_collapse_comp <- function(comp, markers = character(0)) {
  if (is.null(comp) || !is.data.frame(comp)) return(comp)
  markers <- intersect(MACROPHAGE_MARKERS, markers)
  core_labels <- sub("^prop_", "", grep("^prop_", names(comp), value = TRUE))
  profiles <- grep(MACROPHAGE_LABEL_PATTERN, core_labels, value = TRUE)
  if (!length(profiles)) return(comp)
  raw <- root_phenotype_labels()
  # Some prepared tables carry derived columns beside their raw members. Sum source labels once.
  prof <- intersect(profiles, raw)
  if (!length(prof)) {
    # Metadata-free inputs and already projected tables: prefer detailed members to a cached total.
    detail <- profiles[startsWith(profiles, "CD68")]
    aliases <- setdiff(profiles, detail)
    aliases <- aliases[!macrophage_profile(aliases) %in% macrophage_profile(detail)]
    aliases <- c(intersect(MACROPHAGE_LABELS, aliases), setdiff(aliases, MACROPHAGE_LABELS))
    prof <- c(detail, aliases[!duplicated(macrophage_profile(aliases))])
  }
  general <- "prop_Macrophage" %in% names(comp) && (is.null(raw) || "Macrophage" %in% raw)
  if (!length(markers) && general) prof <- c(prof, "Macrophage")
  # A destination can also be a genuine source member (the raw Macrophage
  # residual). All calculations must read its original count/z/distance,
  # including after the merged destination count has been written.
  original <- comp
  safe <- function(l) gsub("+", "plus", gsub(" ", "_", l, fixed = TRUE), fixed = TRUE)
  num <- function(col) if (col %in% names(original)) suppressWarnings(as.numeric(original[[col]])) else rep(NA_real_, nrow(original))
  total <- function(cols) {
    m <- vapply(cols, num, numeric(nrow(comp)))
    if (!is.matrix(m)) m <- matrix(m, nrow = nrow(comp))
    out <- rowSums(m, na.rm = TRUE)
    out[rowSums(is.finite(m)) == 0] <- NA_real_
    out
  }
  keys <- macrophage_collapse(prof, markers)
  dropped_aliases <- setdiff(profiles, prof)
  if (!general) dropped_aliases <- c(dropped_aliases, "Macrophage")
  drop <- unlist(lapply(dropped_aliases, function(label) {
    c(paste0("prop_", label), paste0(c("peri_prop_", "peri_count_", "enrich_z_", "min_dist_"), safe(label)))
  }), use.names = FALSE)
  destinations <- character(0)
  for (k in unique(keys)) {
    mem <- prof[keys == k]
    destinations <- c(destinations, paste0("prop_", k),
                      paste0(c("peri_prop_", "peri_count_", "enrich_z_", "min_dist_"), safe(k)))
    comp[[paste0("prop_", k)]] <- total(paste0("prop_", mem))
    for (pre in c("peri_prop_", "peri_count_")) comp[[paste0(pre, safe(k))]] <- total(paste0(pre, safe(mem)))
    if (any(paste0("enrich_z_", safe(mem)) %in% names(original))) {
      observed <- 0; expected <- 0
      for (m in mem) {
        z <- num(paste0("enrich_z_", safe(m))); n <- num(paste0("peri_count_", safe(m)))
        root <- (-z + sqrt(pmax(z^2 + 4 * n, 0))) / 2
        expected <- expected + ifelse(is.finite(root), root^2, 0)
        observed <- observed + ifelse(is.finite(n), n, 0)
      }
      comp[[paste0("enrich_z_", safe(k))]] <- ifelse(expected > 0, (observed - expected) / sqrt(expected), NA_real_)
    }
    dist <- intersect(paste0("min_dist_", safe(mem)), names(original))
    if (length(dist)) {
      d <- do.call(pmin, c(lapply(dist, num), na.rm = TRUE))
      comp[[paste0("min_dist_", safe(k))]] <- d
    }
    drop <- c(drop, paste0("prop_", mem),
              paste0(c("peri_prop_", "peri_count_", "enrich_z_", "min_dist_"), rep(safe(mem), each = 4)))
  }
  if (!length(markers)) {
    drop <- c(drop, "prop_All macrophages", "peri_prop_All_macrophages")
  } else if (length(unique(keys)) + general > 1L || "prop_All macrophages" %in% names(comp)) {
    # Include true macrophages with unmeasured Gal3 in the biological total only.
    # A cached broad total may include derived aliases, so use the same source members as the split.
    members <- c(prof, if (general) "Macrophage")
    comp[["prop_All macrophages"]] <- total(paste0("prop_", members))
    comp[["peri_prop_All_macrophages"]] <- total(paste0("peri_prop_", safe(members)))
  }
  drop <- setdiff(drop, destinations)
  comp[, setdiff(names(comp), drop), drop = FALSE]
}

#' Marker checkboxes that split macrophages under a Macrophage heading or in a tab's controls.
macrophage_marker_checkboxes <- function(input_id, selected = character(0), label = "Macrophage filtering") {
  shiny::tags$div(class = "pheno-mac-markers",
    shiny::checkboxGroupInput(input_id, label, choices = c("Split by Gal3 status" = "LGALS3"), inline = TRUE,
                              selected = MACROPHAGE_MARKERS[MACROPHAGE_MARKERS %in% selected]))
}

#' In a module server: the marker checkbox inputs `ids` set the app-wide setting (a reactiveVal), and follow it when
#' another control changes it.
bind_macrophage_marker_inputs <- function(input, session, ids, setting) {
  for (id in ids) local({
    id <- id
    # Only the user's own clicks (www/phenotype-groups.js sets <id>_user) change the setting. The checkbox's own
    # value also reports whenever a re-rendered or updated copy binds, with whatever it was drawn with, and that
    # stale echo made the copies overwrite each other in an endless loop.
    user_id <- paste0(id, "_user")
    shiny::observeEvent(input[[user_id]], {
      v <- MACROPHAGE_MARKERS[MACROPHAGE_MARKERS %in% (input[[user_id]] %||% character(0))]
      if (!identical(v, setting())) setting(v)
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
  })
  shiny::observe({
    v <- setting()
    for (id in ids) {
      cur <- shiny::isolate(input[[id]])
      if (!is.null(cur) || length(v)) {
        if (!setequal(cur %||% character(0), v)) shiny::updateCheckboxGroupInput(session, id, selected = v)
      }
    }
  })
}

#' After the macrophage categories change, keep a selection's other labels and select every new macrophage category
#' when any old one was selected (none otherwise).
remap_macrophage_selection <- function(prev, choices) {
  prev <- macrophage_profile(prev %||% character(0))
  mac <- is_macrophage_label(choices)
  keep <- choices[choices %in% prev]
  if (!any(mac & choices %in% prev) && any(is_macrophage_label(prev))) keep <- c(keep, choices[mac])
  choices[choices %in% keep]
}

# Display names (owner, 2026-10-27): "if there is a broad name e.g. T Cell, use it first followed by the subclass name
# e.g. T Cell CD4+", endocrine too, with "Cell" capitalized; "yes all superscripts" for every + and - of a label. The
# data labels, input values and column names do not change; phenotype_text() gives the display name on every root.
PHENOTYPE_DISPLAY_NAMES <- c(
  "Panel undected" = "Panel undetected",
  "Macrophage_LGALS3+" = "Macrophage Gal3+", "Macrophage_LGALS3-" = "Macrophage Gal3-",
  "Beta cell" = "Endocrine Beta", "Alpha cell" = "Endocrine Alpha", "Delta cell" = "Endocrine Delta",
  "CHGA+ hormone-negative" = "Endocrine CHGA+ hormone-negative", "Endocrine" = "Endocrine",
  "CD8a Tcell" = "T Cell CD8a+", "CD4 Tcell" = "T Cell CD4+", "T cell" = "T Cell", "B cell" = "B Cell",
  # the frozen typing's CSV forms (PHENOTYPE_ALIASES)
  "CD8 T cell" = "T Cell CD8+", "CD4 T cell" = "T Cell CD4+",
  # the group aggregates (PHENOTYPE_GROUP_AGGREGATES)
  "All endocrine cells" = "Endocrine (all)", "All T cells" = "T Cell (all)", "All macrophages" = "Macrophage (all)",
  "All unclassified cells" = "Unclassified (all)",
  "Unclassified insufficient typing evidence" = "Unclassified \u2014 Insufficient typing evidence",
  "Unclassified insufficient evidence after reassessment" = "Unclassified \u2014 Insufficient evidence after reassessment",
  "Unclassified lineage or subtype unresolved" = "Unclassified \u2014 Lineage or subtype unresolved",
  "Unclassified competing lineage or compartment signals" = "Unclassified \u2014 Competing lineage/compartment signals")

#' The display text of phenotype labels (PHENOTYPE_DISPLAY_NAMES; a marker-profile macrophage label becomes
#' "Macrophage Gal3+"), every marker's + and - as superscripts (U+207A, U+207B): a + always, a - that
#' ends a marker (before the end, a space or the next marker's capital), so "hormone-negative" keeps its hyphen.
#' Labels not listed pass unchanged apart from the superscripts. Vectorized; keeps names; NA stays NA.
phenotype_text <- function(x) {
  if (is.null(x) || !length(x)) return(x)
  out <- unclassified_collapse(macrophage_profile(x))
  ok <- !is.na(out)
  named <- ok & out %in% names(PHENOTYPE_DISPLAY_NAMES)
  out[named] <- unname(PHENOTYPE_DISPLAY_NAMES[out[named]])
  out[ok] <- gsub("+", "\u207A", out[ok], fixed = TRUE)
  out[ok] <- gsub("([A-Za-z0-9])-(?=$|[ A-Z])", "\\1\u207B", out[ok], perl = TRUE)
  names(out) <- names(x)
  out
}

#' Named choices for a selector: values stay the data labels, names are their display text.
phenotype_choices_named <- function(labels) {
  labels <- phenotype_selectable(phenotype_keep(labels))
  stats::setNames(labels, phenotype_text(labels))
}

#' Display text as HTML for a checkbox label.
phenotype_label_html <- function(x) lapply(phenotype_text(x), function(t) {
  # Wrap compact profiles between complete marker tokens, never inside CD4 or
  # LGALS3. Only display markup changes; checkbox values retain the source key.
  escaped <- htmltools::htmlEscape(t)
  htmltools::HTML(gsub("([\u207A\u207B])(?=[A-Z])", "\\1<wbr>", escaped, perl = TRUE))
})

# ---- Phenotype groups (owner, 2026-10-27) ----
# "Because of this change, wherever there are choices for phenotypes to display in the app, they need to be grouped
# with an 'all' and 'none' selection." Every phenotype choice is shown under its group: a multiple choice with All |
# None per group and for the whole list (phenotype_group_checkboxes(), www/phenotype-groups.js), a single choice as
# option groups (phenotype_grouped_choices()), with the group's aggregate ("All macrophages") where a selector can
# plot one. Labels a root lacks simply do not appear.
PHENOTYPE_GROUP_ORDER <- c("Endocrine", "T Cell", "B Cell", "Macrophage", "Immune", "Unclassified", "Other", "Top marker only")
# A group's aggregate: every cell of the group, its general class included ("Endocrine", "T cell"), which every total
# counts. The Unclassified parent also applies to roots without macrophage profiles.
PHENOTYPE_GROUP_AGGREGATES <- c("Endocrine" = "All endocrine cells", "T Cell" = "All T cells",
                                "Macrophage" = "All macrophages", "Unclassified" = "All unclassified cells")

#' The group of each phenotype label (an aggregate belongs to its own group); "Other" for the rest.
phenotype_group <- function(x) {
  x <- as.character(x)
  out <- rep("Other", length(x))
  out[x %in% c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative", "Endocrine",
               "All endocrine cells")] <- "Endocrine"
  out[x %in% c("CD8a Tcell", "CD4 Tcell", "T cell", "All T cells", "CD8 T cell", "CD4 T cell")] <- "T Cell"
  out[x %in% "B cell"] <- "B Cell"
  out[is_macrophage_label(x) | x %in% "All macrophages"] <- "Macrophage"
  # "Immune": the older roots' general class (retired from selectors) and, from v16, the CD45 rule's "CD45+".
  out[x %in% c("Immune", "Hematopoietic CD45+", if (root_cd45_is_rule_label()) CD45_RULE_LABEL)] <- "Immune"
  if (root_has_top_marker_labels()) out[x %in% top_marker_labels()] <- "Top marker only"
  out[unclassified_collapse(x) %in% c(unname(UNCLASSIFIED_KEYS), UNCLASSIFIED_PARENT)] <- "Unclassified"
  out
}

#' TRUE for a group aggregate ("All macrophages", ...), which is a sum of other labels and never a cell's label.
is_phenotype_aggregate <- function(x) as.character(x) %in% PHENOTYPE_GROUP_AGGREGATES

#' The labels among `labels` that an aggregate sums.
phenotype_aggregate_members <- function(aggregate, labels) {
  group <- names(PHENOTYPE_GROUP_AGGREGATES)[match(aggregate, PHENOTYPE_GROUP_AGGREGATES)]
  labels <- unique(as.character(labels))
  # Biological totals use source membership, independently of display groups.
  # The unresolved raw T-cell label belongs to the Unclassified display leaf,
  # but remains a T cell; neither CD45 residual is thereby added to this total.
  if (identical(aggregate, "All T cells")) return(labels[labels %in%
    c("CD8a Tcell", "CD4 Tcell", "T cell", "CD8 T cell", "CD4 T cell")])
  labels <- labels[!is.na(labels) & !phenotype_is_conflict(labels) &
           phenotype_group(labels) %in% group & !is_phenotype_aggregate(labels)]
  if (identical(aggregate, UNCLASSIFIED_PARENT)) {
    labels <- unlist(lapply(unname(UNCLASSIFIED_KEYS), function(key) {
      candidates <- labels[unclassified_collapse(labels) == key]
      raw <- intersect(candidates, names(UNCLASSIFIED_RAW_TO_KEY))
      if (length(raw)) raw else if (key %in% candidates) key else head(candidates, 1L)
    }), use.names = FALSE)
  }
  labels
}

#' Mutually exclusive categories for a multiple-selection or stacked view.
#' Parent totals are available to single-metric queries, never additive leaves.
#' With split macrophage children, the unsplit alias is the same population.
phenotype_partition_labels <- function(labels) {
  labels <- phenotype_selectable(phenotype_keep(labels))
  labels <- labels[!is_phenotype_aggregate(labels)]
  if (any(is_macrophage_label(labels) & labels != "Macrophage")) labels <- setdiff(labels, "Macrophage")
  labels
}

#' Group aggregates with two or more members; Unclassified is available on every root.
phenotype_aggregates_for <- function(labels) {
  keep <- vapply(PHENOTYPE_GROUP_AGGREGATES, function(a) length(phenotype_aggregate_members(a, labels)) >= 2,
                 logical(1))
  if (!root_has_marker_profile_labels()) keep[names(keep) != "Unclassified"] <- FALSE
  unname(PHENOTYPE_GROUP_AGGREGATES[keep])
}

#' The group aggregates as object columns (prop_<aggregate>, peri_prop_<safe aggregate>): the sum of the members'
#' proportions of the same cells, so the Plot tab offers "All macrophages" in every region (the core+peri pair follows
#' from the two). A sum over mutually exclusive labels; NA where every member is NA. Nothing on other roots.
add_phenotype_aggregate_columns <- function(comp) {
  if (is.null(comp) || !is.data.frame(comp)) return(comp)
  labels <- sub("^prop_", "", grep("^prop_", names(comp), value = TRUE))
  safe <- function(l) gsub("+", "plus", gsub(" ", "_", l, fixed = TRUE), fixed = TRUE)
  total <- function(cols) {
    cols <- intersect(cols, names(comp))
    if (!length(cols)) return(NULL)
    m <- as.matrix(as.data.frame(lapply(comp[cols], function(v) suppressWarnings(as.numeric(v)))))
    out <- rowSums(m, na.rm = TRUE)
    out[rowSums(is.finite(m)) == 0] <- NA_real_
    out
  }
  for (agg in phenotype_aggregates_for(labels)) {
    members <- phenotype_aggregate_members(agg, labels)
    core <- total(paste0("prop_", members))
    peri <- total(paste0("peri_prop_", safe(members)))
    core_name <- paste0("prop_", agg)
    peri_name <- paste0("peri_prop_", safe(agg))
    # Compute this total before projecting raw T cell into the shared subtype
    # leaf. Afterwards that leaf also contains CD45 residuals, so neither it nor
    # the remaining CD4/CD8 columns can reconstruct the original biological sum.
    keep_core <- identical(agg, "All T cells") && core_name %in% names(comp) && !("prop_T cell" %in% names(comp))
    keep_peri <- identical(agg, "All T cells") && peri_name %in% names(comp) && !("peri_prop_T_cell" %in% names(comp))
    if (!is.null(core) && !keep_core) comp[[core_name]] <- core
    if (!is.null(peri) && !keep_peri) comp[[peri_name]] <- peri
  }
  comp
}

#' `labels` split by group, in PHENOTYPE_GROUP_ORDER, each group's aggregate first and the rest in the given order.
phenotype_groups_split <- function(labels, include_aggregates = TRUE) {
  labels <- if (include_aggregates) phenotype_selectable(phenotype_keep(labels)) else phenotype_partition_labels(labels)
  if (any(is_macrophage_label(labels) & labels != "Macrophage")) labels <- setdiff(labels, "Macrophage")
  if ("Macrophage" %in% labels) labels <- setdiff(labels, "All macrophages")
  g <- phenotype_group(labels)
  # Show Gal3-positive before Gal3-negative macrophages.
  sign_order <- chartr("+-", "01", labels)
  out <- lapply(PHENOTYPE_GROUP_ORDER, function(k) {
    i <- which(g == k)
    if (k == "Macrophage") i[order(!is_phenotype_aggregate(labels[i]), sign_order[i])]
    else if (k == "Unclassified") i[order(match(labels[i], c(UNCLASSIFIED_PARENT, unname(UNCLASSIFIED_KEYS))))]
    else if (k == "Top marker only") i[order(match(labels[i], TOP_MARKER_ORDER))]
    else i[order(!is_phenotype_aggregate(labels[i]))]
  })
  out <- lapply(out, function(i) labels[i])
  names(out) <- PHENOTYPE_GROUP_ORDER
  out[lengths(out) > 0]
}

#' Option groups for a single-choice selectInput: list(<prefix><group> = list(<display text> = value)). Each group
#' is a list, so a one-label group is still an option group. `values` default to the labels.
phenotype_grouped_choices <- function(labels, values = labels, prefix = "") {
  labels <- as.character(labels)
  values <- as.character(values)
  if (length(values) != length(labels)) stop("`values` must align with `labels`.", call. = FALSE)
  keep <- !phenotype_is_unclassified(labels)
  labels <- labels[keep]
  values <- values[keep]
  # Explicit metric values must already refer to projected object columns. Raw
  # labels used as values can safely follow their leaf projection here.
  if (identical(as.character(values), labels)) values <- unclassified_collapse(macrophage_profile(values))
  labels <- unclassified_collapse(macrophage_profile(labels))
  values <- stats::setNames(as.character(values), labels)
  out <- list()
  for (k in names(groups <- phenotype_groups_split(labels))) {
    out[[paste0(prefix, k)]] <- as.list(stats::setNames(unname(values[groups[[k]]]), phenotype_text(groups[[k]])))
  }
  out
}

#' A multiple phenotype choice, grouped: one checkbox group input (`input_id`, value = the checked labels) whose
#' boxes sit under their group, each group with All | None, and All | None for the whole list. `counts` (named by
#' label) marks a label with no cells " (0)". The links act in the browser (www/phenotype-groups.js); a server
#' update may change `selected` (updateCheckboxGroupInput(selected = )), not the choices: re-render instead.
phenotype_group_checkboxes <- function(input_id, labels, selected = labels, label = NULL, counts = NULL,
                                       choice_names = NULL, marker_input_id = NULL, markers = character(0)) {
  labels <- phenotype_selectable(labels)
  selected <- phenotype_selectable(selected)
  groups <- phenotype_groups_split(labels, include_aggregates = FALSE)
  box <- function(v) {
    n <- if (is.null(counts)) NA_integer_ else suppressWarnings(as.integer(counts[v]))
    empty <- !is.null(counts) && (is.na(n) || n == 0L)
    text <- if (!is.null(choice_names) && !is.null(choice_names[[v]])) choice_names[[v]] else phenotype_label_html(v)[[1]]
    shiny::tags$div(class = "checkbox", shiny::tags$label(
      shiny::tags$input(type = "checkbox", name = input_id, value = v,
                        checked = if (v %in% selected) "checked" else NULL),
      shiny::tags$span(text, if (empty) " (0)", style = if (empty) "color: var(--islet-fg-muted);" else NULL)))
  }
  links <- function(scope, what) shiny::tags$span(class = "pheno-select-links",
    shiny::tags$a(href = "#", class = paste("pheno-select pheno-select-all", scope), role = "button",
                  `aria-label` = paste("Select all", what), "All"),
    shiny::tags$span(class = "pheno-select-sep", "|"),
    shiny::tags$a(href = "#", class = paste("pheno-select pheno-select-none", scope), role = "button",
                  `aria-label` = paste("Select none of", what), "None"))
  shiny::tags$div(id = input_id, class = "form-group shiny-input-checkboxgroup shiny-input-container pheno-group-checkboxes",
    role = "group",
    if (!is.null(label)) shiny::tags$label(class = "control-label", id = paste0(input_id, "-label"), label),
    shiny::tags$div(class = "pheno-groups-overall", links("pheno-scope-all", "phenotypes")),
    shiny::tags$div(class = "pheno-groups",
      lapply(names(groups), function(g) {
        members <- groups[[g]]
        split_controls <- g == "Macrophage" && !is.null(marker_input_id)
        split_children <- split_controls && !identical(members, "Macrophage")
        shiny::tags$div(
        class = paste0("pheno-group pheno-group-", tolower(gsub("[^A-Za-z]", "", g)),
                       if (length(groups[[g]]) > 6) " pheno-group-wide"),
        shiny::tags$div(class = "pheno-group-head", shiny::tags$span(class = "pheno-group-title", g),
                        links("pheno-scope-group", g)),
        # The master is a UI-only toggle over disjoint children, never another
        # phenotype value. It therefore cannot double-count the parent.
        if (split_children) shiny::tags$div(class = "checkbox pheno-mac-toggle", shiny::tags$label(
          shiny::tags$input(type = "checkbox", class = "pheno-group-toggle",
            checked = if (all(members %in% selected)) "checked" else NULL,
            `aria-label` = "Include all macrophages"), shiny::tags$span("Macrophage"))),
        if (!split_children) shiny::tags$div(class = "pheno-group-boxes", lapply(members, box)),
        if (split_controls) macrophage_marker_checkboxes(marker_input_id, markers),
        if (split_children) shiny::tags$div(class = "pheno-group-boxes pheno-mac-children", lapply(members, box)))
      })))
}

# Phenotypes with no CSV row — residuals from the upstream pipeline.
# Each entry: list(parent, pos, neg, anypos_groups, description).
PHENOTYPE_RESIDUALS <- list(
  `ECAD+` = list(
    parent = "Epithelial", pos = character(), neg = character(),
    anypos_groups = list(),
    description = "Epithelial cells (E-cadherin+); residual ductal/exocrine bucket from the upstream phenotyping pipeline. Not gated by the CSV rules."
  ),
  APCs = list(
    parent = "Immune", pos = character(), neg = character(),
    anypos_groups = list(),
    description = "Antigen-presenting cells aggregate (HLADR+ myeloid lineage). Used as an aggregate immune category in neighborhood metrics; not a CSV-rule phenotype."
  ),
  Structural = list(
    parent = "all", pos = character(), neg = character(),
    anypos_groups = list(),
    description = "Residual structural cells negative for all endocrine/immune markers; bucket for fibroblast/stroma-like cells."
  ),
  Unknown = list(
    parent = "all", pos = character(), neg = character(),
    anypos_groups = list(),
    description = "Default fallback for cells that match no rule above."
  )
)

# Parse the CSV into a named list of rule records keyed by phenotype name.
# Returns NULL if the file is missing — callers should guard.
.parse_phenotype_rules_csv <- function(path) {
  if (!file.exists(path)) {
    islet_log_event("phenotype_rules_unavailable")
    return(NULL)
  }
  raw <- utils::read.csv(path, header = FALSE, stringsAsFactors = FALSE,
                         na.strings = c("", "NA"), check.names = FALSE)
  # Row 1 is the header; columns 3..N are marker names.
  markers <- as.character(raw[1, 3:ncol(raw)])
  markers <- markers[!is.na(markers) & nzchar(markers)]
  data_rows <- raw[-1, , drop = FALSE]
  rules <- list()
  for (i in seq_len(nrow(data_rows))) {
    pheno <- as.character(data_rows[i, 2])
    if (is.na(pheno) || !nzchar(pheno)) next
    parent <- as.character(data_rows[i, 1])
    parent <- if (is.na(parent) || !nzchar(parent)) "all" else parent
    vals <- as.character(data_rows[i, 3:(2 + length(markers))])
    names(vals) <- markers
    pos <- names(vals)[!is.na(vals) & vals == "pos"]
    neg <- names(vals)[!is.na(vals) & vals == "allneg"]
    anypos_markers <- names(vals)[!is.na(vals) & vals == "anypos"]
    # CSV puts all `anypos` markers on one row as a single group.
    anypos_groups <- if (length(anypos_markers) > 0) list(anypos_markers) else list()
    rules[[pheno]] <- list(
      parent        = parent,
      pos           = pos,
      neg           = neg,
      anypos_groups = anypos_groups,
      description   = NA_character_
    )
  }
  rules
}

PHENOTYPE_RULES_CSV_RAW <- .parse_phenotype_rules_csv(PHENOTYPE_RULES_PATH)

# Compose hierarchical rules: a sub-rule (e.g. "CD8 T cell") inherits the
# positive/negative requirements of its parent chain ("T cell" -> "Immune").
# We walk the parent chain until we hit "all" (root) or a missing parent.
.compose_phenotype_rules <- function(raw) {
  if (is.null(raw)) return(NULL)
  composed <- list()
  compose <- function(name, seen = character()) {
    if (!is.null(composed[[name]])) return(composed[[name]])
    if (name %in% seen) return(raw[[name]])  # cycle guard
    if (!name %in% names(raw)) return(NULL)
    r <- raw[[name]]
    if (!is.null(r$parent) && nzchar(r$parent) && r$parent != "all"
        && r$parent %in% names(raw)) {
      p <- compose(r$parent, c(seen, name))
      if (!is.null(p)) {
        r$pos           <- unique(c(p$pos, r$pos))
        r$neg           <- unique(c(p$neg, r$neg))
        r$anypos_groups <- c(p$anypos_groups, r$anypos_groups)
      }
    }
    # Cleanup: drop anypos groups already satisfied by a required positive.
    r$anypos_groups <- Filter(function(grp) length(intersect(grp, r$pos)) == 0,
                              r$anypos_groups)
    # Deduplicate identical groups.
    if (length(r$anypos_groups) > 1) {
      keys <- vapply(r$anypos_groups, function(g) paste(sort(g), collapse = "|"), character(1))
      r$anypos_groups <- r$anypos_groups[!duplicated(keys)]
    }
    # Drop any group that is a strict SUPERSET of another group in the same rule
    # (the smaller group is the stricter, sufficient constraint).
    if (length(r$anypos_groups) > 1) {
      keep <- rep(TRUE, length(r$anypos_groups))
      for (i in seq_along(r$anypos_groups)) {
        for (j in seq_along(r$anypos_groups)) {
          if (i == j) next
          a <- r$anypos_groups[[i]]; b <- r$anypos_groups[[j]]
          if (length(b) < length(a) && all(b %in% a)) { keep[i] <- FALSE; break }
        }
      }
      r$anypos_groups <- r$anypos_groups[keep]
    }
    r$neg <- setdiff(r$neg, r$pos)
    composed[[name]] <<- r
    r
  }
  for (nm in names(raw)) compose(nm)
  composed
}

PHENOTYPE_RULES_CSV <- .compose_phenotype_rules(PHENOTYPE_RULES_CSV_RAW)

# Resolve a phenotype name (in either CSV or PHENOTYPE_COLORS form) to its rule.
# Returns NULL if the name has no rule and no residual entry.
get_phenotype_rule <- function(name) {
  if (is.null(name) || is.na(name) || !nzchar(name)) return(NULL)
  # Try residuals first (small set, includes "Unknown" fallback).
  if (name %in% names(PHENOTYPE_RESIDUALS)) return(PHENOTYPE_RESIDUALS[[name]])
  # Apply alias (PHENOTYPE_COLORS -> CSV).
  csv_name <- if (name %in% names(PHENOTYPE_ALIASES)) unname(PHENOTYPE_ALIASES[[name]]) else name
  if (!is.null(PHENOTYPE_RULES_CSV) && csv_name %in% names(PHENOTYPE_RULES_CSV)) {
    return(PHENOTYPE_RULES_CSV[[csv_name]])
  }
  NULL
}

# Format the rule for display. Styles:
#   "inline" -> plain text, e.g. "CD3e+, CD8a+  —  CD4−, CD20−"
#   "html"   -> HTML with strong positives and muted negatives
#   "plain"  -> minimal text, safe for plot subtitles
format_phenotype_rule <- function(name, style = c("inline", "html", "plain")) {
  style <- match.arg(style)
  rule <- get_phenotype_rule(name)
  if (is.null(rule)) {
    msg <- paste0("No marker rule recorded for “", name, "”.")
    if (style == "html") return(htmltools::HTML(paste0("<em>", msg, "</em>")))
    return(msg)
  }
  if (!is.na(rule$description) && nzchar(rule$description)) {
    # Residual phenotype — just return the description.
    if (style == "html") return(htmltools::HTML(paste0("<em>", htmltools::htmlEscape(rule$description), "</em>")))
    return(rule$description)
  }
  # Build positive-side string
  pos_parts <- character()
  for (m in rule$pos) pos_parts <- c(pos_parts, paste0(m, "+"))
  for (grp in rule$anypos_groups) {
    if (length(grp) == 1) {
      pos_parts <- c(pos_parts, paste0(grp, "+"))
    } else {
      pos_parts <- c(pos_parts, paste0("any of ", paste(paste0(grp, "+"), collapse = " / ")))
    }
  }
  neg_parts <- if (length(rule$neg) > 0) paste0(rule$neg, "−") else character()
  if (style == "html") {
    pos_html <- if (length(pos_parts) > 0)
      paste0("<strong>", paste(htmltools::htmlEscape(pos_parts), collapse = ", "), "</strong>")
    else "<span style='color:var(--islet-fg-subtle);'>(no positive requirement)</span>"
    neg_html <- if (length(neg_parts) > 0)
      paste0("<span style='color:var(--islet-fg-muted);'>", paste(htmltools::htmlEscape(neg_parts), collapse = ", "), "</span>")
    else ""
    sep <- if (nzchar(neg_html)) "  —  " else ""
    return(htmltools::HTML(paste0(pos_html, sep, neg_html)))
  }
  pos_txt <- if (length(pos_parts) > 0) paste(pos_parts, collapse = ", ") else "(no positive requirement)"
  neg_txt <- if (length(neg_parts) > 0) paste(neg_parts, collapse = ", ") else ""
  if (nzchar(neg_txt)) paste0(pos_txt, "  —  ", neg_txt) else pos_txt
}

# Order in which phenotypes are shown in the reference modal — endocrine first,
# then immune (T cell subtypes grouped), then structural/endothelial, residuals last.
PHENOTYPE_DISPLAY_ORDER <- c(
  "Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative", "Endocrine",
  "Acinar", "Ductal", "Exocrine",
  "T cell", "CD8 T cell", "CD4 T cell", "B cell",
  "Macrophage", MACROPHAGE_LABELS, "Dendritic cell", "Immune", "APCs",
  "Lymphatic", "Blood vessel", "Endothelial",
  "Smooth Muscle", "Neural", "ECAD+", "Structural",
  "Unknown"
)

# Build a tidy data.frame for the modal table.
# Returns columns: Phenotype, Category, Positive markers, Negative markers, Notes.
phenotype_rules_table_df <- function() {
  csv_names <- if (is.null(PHENOTYPE_RULES_CSV)) character() else names(PHENOTYPE_RULES_CSV)
  all_names <- c(csv_names, names(PHENOTYPE_RESIDUALS))
  all_names <- unique(all_names)
  # Order: known order first, then anything else alphabetical.
  ordered <- c(intersect(PHENOTYPE_DISPLAY_ORDER, all_names),
               sort(setdiff(all_names, PHENOTYPE_DISPLAY_ORDER)))
  ordered <- ordered[phenotype_is_kept(vapply(ordered, phenotype_display_label, character(1)))]
  rows <- lapply(ordered, function(nm) {
    rule <- get_phenotype_rule(nm)
    # Display the app's canonical label (SMA+, Blood Vessel, CD8a Tcell, …),
    # not the CSV-form name, so the modal matches every other view.
    disp <- phenotype_text(phenotype_display_label(nm))
    if (is.null(rule)) {
      return(data.frame(Phenotype = disp, Category = "?", Positive = "",
                        Negative = "", Notes = "",
                        stringsAsFactors = FALSE))
    }
    pos_parts <- character()
    for (m in rule$pos) pos_parts <- c(pos_parts, paste0(m, "+"))
    for (grp in rule$anypos_groups) {
      pos_parts <- c(pos_parts,
                     if (length(grp) == 1) paste0(grp, "+")
                     else paste0("any of ", paste(paste0(grp, "+"), collapse = " / ")))
    }
    neg_parts <- if (length(rule$neg) > 0) paste0(rule$neg, "−") else character()
    data.frame(
      Phenotype = disp,
      Category  = rule$parent,
      Positive  = if (length(pos_parts) > 0) paste(pos_parts, collapse = ", ") else "—",
      Negative  = if (length(neg_parts) > 0) paste(neg_parts, collapse = ", ") else "—",
      Notes     = if (!is.na(rule$description)) rule$description else "",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Historical protein-rule files have one row per marker combination. For each Gal3
# state, keep the shared lineage restrictions and express CD68/CD163 as alternatives.
macrophage_rule_rows <- function(rules) {
  required <- c("label", "all_positive", "any_positive", "all_negative", "note")
  if (!all(required %in% names(rules))) return(rules)
  legacy <- grepl(MACROPHAGE_LABEL_PATTERN, rules$label) & !rules$label %in% MACROPHAGE_LABELS
  if (!any(legacy)) return(rules)
  revised <- rules[legacy, , drop = FALSE]
  revised$label <- macrophage_profile(revised$label)
  # An existing canonical rule takes precedence over its older forms.
  revised <- revised[!duplicated(revised$label) & !revised$label %in% rules$label[!legacy], , drop = FALSE]
  if (nrow(revised)) {
    remove_profile_markers <- function(x) setdiff(strsplit(x, "|", fixed = TRUE)[[1]],
      c("", "CD4", "CD68", "CD163", "LGALS3"))
    positive <- revised$label == "Macrophage_LGALS3+"
    for (i in seq_len(nrow(revised))) {
      pos <- remove_profile_markers(revised$all_positive[i])
      neg <- remove_profile_markers(revised$all_negative[i])
      revised$all_positive[i] <- paste(c(pos, if (positive[i]) "LGALS3"), collapse = "|")
      revised$all_negative[i] <- paste(c(neg, if (!positive[i]) "LGALS3"), collapse = "|")
    }
    revised$any_positive <- "CD68|CD163"
    revised$note <- "CD68 or CD163 positivity identifies macrophages. Gal3 (LGALS3) determines the subtype."
  }
  rbind(rules[!legacy, , drop = FALSE], revised)
}

# Modal builder. Pure shiny — no DT dependency. Pass to showModal() from any tab's
# Phenotype-Rules button handler.
phenotype_rules_modal_ui <- function() {
  # The identity producer's assembled roots still carry the earlier rule CSV.
  # Its cohort-scale, hormone-margin and top-marker notes describe that older
  # producer, so use the recorded generation's definitions for these roots.
  if (root_has_identity_typing()) {
    return(shiny::modalDialog(
      title = "Cell Phenotype Rules", size = "l", easyClose = TRUE,
      footer = shiny::modalButton("Close"),
      identity_typing_help_ui(),
      shiny::tags$div(style = "max-height: 60vh; overflow: auto;",
        identity_phenotype_definitions_ui())))
  }
  protein_path <- data_path("protein_phenotype_rules.csv")
  if (file.exists(protein_path)) {
    rules <- utils::read.csv(protein_path, stringsAsFactors = FALSE, na.strings = "")
    rules[is.na(rules)] <- ""
    rules <- macrophage_rule_rows(rules)
    if ("label" %in% names(rules)) rules <- rules[phenotype_is_kept(rules$label), , drop = FALSE]
    if ("label" %in% names(rules)) rules$label <- phenotype_text(rules$label)
    headings <- c("Parent", "Label", "All positive", "Any positive", "All negative", "Note")
    rows <- lapply(seq_len(nrow(rules)), function(i) {
      shiny::tags$tr(lapply(unname(as.list(rules[i, ])), shiny::tags$td))
    })
    return(shiny::modalDialog(
      title = "Cell Phenotype Rules", size = "l", easyClose = TRUE,
      footer = shiny::modalButton("Close"),
      if (file.exists(data_path("uniform_release.json"))) shiny::tagList(
        shiny::tags$p("All 20 donors are typed by one workflow: the Islet-Explorer-Senior cell typing, ported to ",
          "this CODEX panel. Marker values are spillover-corrected (REDSEA), aligned between images (UniFORM) and ",
          "put on one cohort scale from background to the 99.9th percentile."),
        shiny::tags$p("Endocrine cells are called only inside an endocrine object (Islet, Cluster or Single; a ",
          "Single is then counted, not analyzed, and its cell treated as a tissue cell). Insulin, glucagon and ",
          "somatostatin are mutually exclusive: the strongest names the cell only when it is at least twice the ",
          "next, otherwise the cell is excluded. A CHGA+ cell with no hormone above the image's level is Endocrine ",
          "CHGA⁺ hormone-negative. Nerve, ",
          "capillary and lymphatic structures are areas (the Plot tab's Microenvironment layer), not cell types. ",
          positivity_text("Immune rules count a marker at 0.10 or above on the cohort scale."), " ",
          if (root_has_marker_profile_labels()) paste0("A T Cell is named T Cell CD8a⁺ or T Cell CD4⁺ by ",
            if (root_has_background_positivity()) "which of the two stands further above its own level"
            else "the higher of the two on the cohort scale", ", at any level. A macrophage (",
            if (root_has_background_positivity()) "CD68 or CD163 positive, no CD3e, E-cadherin below the epithelial edge"
            else "CD68+ or CD163+, no CD3e or epithelial marker", ") is named ",
            "by Gal3 (LGALS3) status, + ",
            if (root_has_background_positivity()) "when positive and \u2212 otherwise" else "at 0.10 or above and \u2212 below",
            ", as in ", phenotype_text("Macrophage_LGALS3+"), ". "),
          if (root_has_top_marker_labels()) paste0("Exocrine is a rule (",
            if (root_has_background_positivity()) "E-cadherin at the epithelial level" else "E-cadherin or panCK at 0.10 or above",
            "); ",
            if (root_cd45_is_rule_label()) paste0("the CD45 rule's class is ", phenotype_text(CD45_RULE_LABEL),
              " (CD45 positive, E-cadherin below the epithelial edge, no other immune rule)") else "Immune is the CD45 rule",
            ". No class is a default: a cell no rule claims is named by ",
            if (root_has_canary_top_marker()) CANARY_TOP_MARKER_TEXT
            else if (root_has_background_positivity()) "the marker furthest above its own level, in background widths"
            else "its highest marker on the cohort scale",
            " (", phenotype_text(if (root_cd45_is_rule_label()) CD45_TOP_MARKER_LABEL else "CD45+"), ", ",
            phenotype_text("VIM+"), ", ...; the Top marker only ",
            "group), and one whose highest marker is ColIV is left out. Exocrine cells inside an endocrine object and ",
            "cells without a nucleus are left out of the analysis.")
          else paste0("Every other cell is Exocrine, the residual class (acinar, ductal, stromal, endothelial and ",
            "neural cells together); residual cells inside an endocrine object and cells without a nucleus are left ",
            "out of the analysis.")),
        shiny::tags$p(if (root_cd45_is_rule_label()) "Endocrine and T Cell hold" else "Endocrine, T Cell and Immune hold",
          " the cells left without a subtype",
          if (root_has_marker_profile_labels()) paste0(" (a T Cell whose CD8a and CD4 ",
            if (root_has_background_positivity()) "stand equally far above their own levels"
            else "are equal on the cohort scale", ")"),
          ". They count in every total ",
          "but are not offered as phenotypes beside their subtypes.",
          if (root_cd45_is_rule_label()) paste0(" The CD45 rule's leukocytes are listed as ",
                                                phenotype_text(CD45_RULE_LABEL), "."))
      ) else shiny::tagList(
        shiny::tags$p("The original 15 donors retain their saved phenotype labels. ",
          "The rules below were accepted for the added donors 6090, 6232, 6520, 6539 and 6558."),
        shiny::tags$p("A marker is positive at a gate-rescaled signal of 0.5 or higher. ",
          "Rules are applied from parent to child. Conflicting lineages and unsupported cells remain Unknown; ",
          "conflicting subtypes retain their parent label. These rules do not assign Acinar, ECAD+ or Structural.")
      ),
      shiny::tags$div(style = "max-height: 60vh; overflow: auto;",
        shiny::tags$table(class = "table table-striped",
          shiny::tags$thead(shiny::tags$tr(lapply(headings, shiny::tags$th))),
          shiny::tags$tbody(rows)))
    ))
  }
  df <- phenotype_rules_table_df()
  header_row <- shiny::tags$tr(
    shiny::tags$th("Phenotype",          style = "text-align:left; padding:6px 10px;"),
    shiny::tags$th("Category",           style = "text-align:left; padding:6px 10px;"),
    shiny::tags$th("Positive markers",   style = "text-align:left; padding:6px 10px;"),
    shiny::tags$th("Negative markers",   style = "text-align:left; padding:6px 10px;"),
    shiny::tags$th("Notes",              style = "text-align:left; padding:6px 10px;")
  )
  body_rows <- lapply(seq_len(nrow(df)), function(i) {
    shiny::tags$tr(
      shiny::tags$td(shiny::tags$strong(df$Phenotype[i]), style = "padding:6px 10px;"),
      shiny::tags$td(df$Category[i],                       style = "padding:6px 10px; color:var(--islet-fg-muted);"),
      shiny::tags$td(df$Positive[i],                       style = "padding:6px 10px;"),
      shiny::tags$td(df$Negative[i],                       style = "padding:6px 10px; color:var(--islet-fg-muted);"),
      shiny::tags$td(df$Notes[i],                          style = "padding:6px 10px; color:var(--islet-fg); font-size: 13px;")
    )
  })
  shiny::modalDialog(
    title = shiny::tagList(shiny::icon("dna"), "Cell Phenotype Rule Reference"),
    size = "l", easyClose = TRUE, fade = TRUE,
    footer = shiny::modalButton("Close"),
    shiny::tags$p(
      "This table describes a documented upstream Rules1 marker-gating stage. ",
      "It does not fully reproduce the phenotype labels saved in the app data. A ",
      shiny::tags$code("+"),
      " means the marker is required to be positive; a ",
      shiny::tags$code("−"),
      " means it must be negative. “any of X+ / Y+” means at least one of the listed markers must be positive."
    ),
    shiny::tags$div(style = "max-height: 60vh; overflow-y: auto; border-top: 1px solid #ddd;",
      shiny::tags$table(
        class = "table table-striped",
        style = "width: 100%; font-size: 14px; margin: 0;",
        shiny::tags$thead(header_row),
        shiny::tags$tbody(body_rows)
      )
    ),
    shiny::tags$p(style = "margin-top: 10px; font-size: 12px; color: var(--islet-fg-subtle);",
      "Reference CSV: ",
      shiny::tags$code("data/phenotype_rules.csv"),
      " (15 markers: INS, GCG, SST, SMA, CD20, CD3e, CD68, CD163, CD8a, CD4, HLADR, PDPN, CD34, CD31, B3TUBB)."
    ),
    shiny::tags$p(style = "margin-top: 6px; font-size: 12px; color: var(--islet-fg-subtle);",
      shiny::tags$strong("Data vs. rules: "),
      "the full original rule matrix has not been verified. Some rule phenotypes ",
      "have no cells in the shipped dataset because upstream labeling merged or renamed them ",
      "(e.g. Dendritic cell folds into the ", shiny::tags$code("APCs"),
      "/Immune aggregates; Exocrine splits into Acinar/Ductal). ",
      shiny::tags$code("APCs"),
      " is an HLADR+ myeloid aggregate created upstream, not itself a ",
      shiny::tags$code("phenotype_rules.csv"), " row."
    ),
    shiny::tags$p(style = "margin-top: 6px; font-size: 12px; color: var(--islet-fg-subtle);",
      shiny::tags$strong("Panel note: "),
      "the original Rules1 template also listed ", shiny::tags$code("CD99"),
      " (Endocrine) and ", shiny::tags$code("CD56"),
      " (Neural), but neither antibody is in this 31-plex panel, so the ",
      "available Rules1 implementation omitted them. In that reference, the gates become ",
      shiny::tags$code("Endocrine = any of INS/GCG/SST+"), " and ",
      shiny::tags$code("Neural = B3TUBB+"), ". These are not a complete reconstruction of shipped labels."
    )
  )
}

# Resolve a sanitised data-column name (e.g. "prop_CD8a_Tcell", "peri_prop_Beta_cell",
# "min_dist_Macrophage", "enrich_z_B_cell") back to a phenotype label. Returns
# NULL/the input unchanged if no known prefix is recognized.
extract_phenotype_from_column <- function(col) {
  if (is.null(col) || is.na(col) || !nzchar(col)) return(NULL)
  for (pre in c("combined_prop_", "peri_prop_", "peri_count_",
                "enrich_z_", "min_dist_", "prop_")) {
    if (startsWith(col, pre)) {
      stem <- sub(paste0("^", pre), "", col)
      label <- gsub("_", " ", gsub("plus", "+", stem, fixed = TRUE), fixed = TRUE)
      # a marker-profile macrophage label keeps its own underscore ("...Macrophage_LGALS3+CD4-")
      return(sub("^((CD68[+-]CD163[+-])?Macrophage) ((?:LGALS3|Gal3)[+-](CD4[+-])?)$",
                 "\\1_\\3", label, perl = TRUE))
    }
  }
  col
}

# Human-readable label for a raw data-column / selection encoding, for use in
# plot axes, card titles and CSV headers.
#
# The Statistics tab took its feature name straight from the Plot module's
# `selection_used` attribute, so raw encodings leaked onto the page as if they
# were the feature's name: "prop_Beta cell", "peri_prop_CD8a_Tcell",
# "Capillary|islet_core". This resolves the two encodings the app actually uses:
#   - `<prefix>_<phenotype>`  (prop_ / peri_prop_ / combined_prop_ / ...)
#   - `<class>|<region>`      (Microenvironment targets)
# Anything unrecognised is returned unchanged, so this is always safe to apply.
feature_display_label <- function(col) {
  if (is.null(col) || length(col) != 1 || is.na(col) || !nzchar(col)) return(col)

  # Microenvironment encoding: "Capillary|islet_core"
  if (grepl("|", col, fixed = TRUE)) {
    parts  <- strsplit(col, "|", fixed = TRUE)[[1]]
    region <- switch(parts[2],
                     islet_core  = "islet core",
                     islet_band  = "peri-islet",
                     islet_union = "core+peri",
                     gsub("_", " ", parts[2], fixed = TRUE))
    return(paste0(parts[1], " (", region, ")"))
  }

  region <- if (startsWith(col, "combined_prop_")) "core+peri"
            else if (startsWith(col, "peri_prop_") || startsWith(col, "peri_count_")) "peri-islet"
            else if (startsWith(col, "prop_") || startsWith(col, "count_")) "core"
            else NULL

  measure <- if (grepl("^(combined_prop_|peri_prop_|prop_)", col)) "% of cells"
             else if (grepl("^(peri_count_|count_)", col)) "cells"
             else if (startsWith(col, "enrich_z_")) "enrichment z"
             else if (startsWith(col, "min_dist_")) "min distance, um"
             else NULL

  pheno <- extract_phenotype_from_column(col)
  if (is.null(pheno) || identical(pheno, col)) return(col)   # no prefix matched
  pheno <- phenotype_text(pheno)

  qual <- paste(c(region, measure), collapse = ", ")
  if (nzchar(qual)) paste0(pheno, " (", qual, ")") else pheno
}

# UI button that opens the Phenotype Rules modal. The caller chooses the input
# id (one per tab to avoid duplicate-DOM-id collisions across simultaneously
# rendered tabPanels) and registers a matching `observeEvent` that calls
# `showModal(phenotype_rules_modal_ui())`. Style mirrors the existing "About
# this tab" info banner.
phenotype_rules_button <- function(input_id,
                                   label = "Phenotype rules — marker definitions") {
  shiny::tags$div(
    style = "margin-bottom: 12px; padding: 8px 14px; background-color: var(--islet-info-bg); border: 1px solid var(--islet-border-strong); border-radius: 6px; display: inline-block;",
    shiny::actionLink(input_id,
      shiny::tagList(shiny::icon("dna", style = "color:var(--islet-link);"),
                     shiny::tags$span(style = "margin-left:6px; color:var(--islet-link); font-weight:600;",
                                      label)),
      style = "text-decoration: none;")
  )
}

# ---- Control panels (owner, 2026-10-17: one layout and separation in every tab) ----
# Every tab puts its tab-wide controls in two collapsible panels at the top of the tab: "Data controls" (what is
# selected, filtered or computed) and "View controls" (how it is drawn). Both panels start collapsed. A selector
# that only chooses what one card plots stays on that card. Downloads sit under the plot they export.
CONTROL_PANEL_CSS <- paste0(
  ".control-panel { border: 1px solid var(--islet-border-strong); border-radius: 6px; padding: 0 12px; margin-bottom: 12px; ",
  "background: var(--islet-panel-bg); } ",
  ".control-panel > summary { cursor: pointer; list-style: none; font-weight: 600; color: var(--islet-panel-fg); ",
  "padding: 10px 0; display: flex; align-items: center; gap: 8px; } ",
  ".control-panel > summary::-webkit-details-marker { display: none; } ",
  ".control-panel > summary::marker { content: ''; } ",
  ".control-panel > summary:before { content: '▸'; color: var(--islet-link); font-size: 14px; } ",
  ".control-panel[open] > summary:before { content: '▾'; } ",
  ".control-panel > summary:after { content: 'Click to show'; margin-left: auto; font-size: 12px; ",
  "font-weight: 400; color: var(--islet-panel-hint); } ",
  ".control-panel[open] > summary:after { content: 'Click to hide'; } ",
  ".control-panel[open] > summary { border-bottom: 1px solid var(--islet-border-strong); margin-bottom: 10px; } ",
  ".control-panel .form-group { margin-bottom: 6px; } ",
  ".control-panel h5 { margin: 4px 0 6px; font-size: 14px; font-weight: 600; color: var(--islet-fg); } ",
  ".control-panel .form-group:last-child { margin-bottom: 8px; }",
  # The control grid (owner, 2026-10-21: "create a more organized control center ... that limits wasted space"):
  # equal columns of titled groups, every input as wide as its column, tight vertical rhythm.
  ".control-panel > summary { padding: 7px 0; } ",
  ".control-panel[open] > summary { margin-bottom: 8px; } ",
  ".control-grid { display: grid; grid-template-columns: repeat(var(--control-cols, 4), minmax(0, 1fr)); ",
  "gap: 6px 18px; align-items: start; padding-bottom: 8px; } ",
  ".control-group { min-width: 0; } ",
  ".control-group.control-span-2 { grid-column: span 2; } ",
  ".control-group-title { font-size: 12px; font-weight: 600; letter-spacing: 0.04em; text-transform: uppercase; ",
  "color: var(--islet-panel-hint); border-bottom: 1px solid var(--islet-border-strong); padding-bottom: 2px; ",
  "margin: 0 0 6px; } ",
  ".control-grid .shiny-input-container:not(.shiny-input-container-inline), .control-grid .form-group, ",
  ".control-grid .selectize-control { width: 100% !important; max-width: 100%; } ",
  ".control-grid .form-group { margin-bottom: 6px; } ",
  ".control-grid .control-label { margin-bottom: 2px; } ",
  ".control-grid .checkbox, .control-grid .radio { margin-top: 2px; margin-bottom: 2px; } ",
  ".control-grid .shiny-options-group .checkbox-inline, .control-grid .shiny-options-group .radio-inline { ",
  "margin: 0 12px 0 0; padding-top: 2px; } ",
  # No tick grid under the sliders: the handles and the min / max labels carry the values, and the grid cost
  # ~20 px a slider with labels that collided at column width.
  ".control-grid .irs--shiny { margin-top: -2px; } ",
  ".control-grid .irs-grid { display: none; } ",
  ".control-grid .irs--shiny.irs-with-grid { height: 40px; } ",
  ".control-checkbox-grid .shiny-options-group { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); ",
  "gap: 0 12px; } ",
  ".control-checkbox-grid .shiny-options-group .checkbox { margin: 2px 0; min-width: 0; } ",
  # Grouped phenotype choices (phenotype_group_checkboxes(), owner 2026-10-27): groups side by side, the long
  # macrophage group two columns wide.
  # Shiny gives an input container 300px (.shiny-input-container:not(.shiny-input-container-inline)).
  ".shiny-input-container.pheno-group-checkboxes:not(.shiny-input-container-inline) { width: 100%; max-width: none; } ",
  ".pheno-groups { display: grid; grid-template-columns: repeat(auto-fill, minmax(200px, 1fr)); gap: 6px 18px; } ",
  ".pheno-group { min-width: 0; } ",
  ".pheno-group-wide { grid-column: span 2; } ",
  ".pheno-group-wide .pheno-group-boxes { column-count: 2; column-gap: 14px; } ",
  ".pheno-group-boxes .checkbox { margin: 2px 0; break-inside: avoid; } ",
  ".pheno-group-boxes .checkbox label { overflow-wrap: anywhere; } ",
  ".pheno-group-head { display: flex; align-items: baseline; gap: 8px; border-bottom: 1px solid var(--islet-border); ",
  "margin-bottom: 2px; } ",
  ".pheno-group-title { font-weight: 600; color: var(--islet-fg-strong); } ",
  ".pheno-groups-overall { margin-bottom: 4px; } ",
  ".pheno-select-links { font-size: 12px; white-space: nowrap; } ",
  ".pheno-select-links a { color: var(--islet-link); cursor: pointer; } ",
  ".pheno-select-sep { color: var(--islet-fg-muted); margin: 0 4px; } ",
  ".pheno-mac-markers { margin: 5px 0 6px 18px; } ",
  ".pheno-mac-markers .form-group { margin: 0; width: auto; } ",
  ".pheno-mac-markers .control-label { display: block; margin: 0 0 4px; font-size: 13px; color: var(--islet-fg-muted); } ",
  ".pheno-mac-markers .shiny-options-group { display: grid; } ",
  ".pheno-mac-toggle { margin: 2px 0; } ",
  ".pheno-mac-children { margin-top: 6px; } ",
  ".pheno-mac-markers .checkbox-inline { margin: 0 10px 0 0; padding-left: 18px; color: var(--islet-fg-muted); } ",
  ".pheno-mac-markers .checkbox-inline + .checkbox-inline { margin-left: 0; } ",
  # The macrophage labels have no spaces (owner, 2026-10-27: "Macrophage_LGALS3+"), so a long label
  # wraps inside its column instead of running under the next one.
  ".control-checkbox-grid .shiny-options-group .checkbox label { overflow-wrap: anywhere; } ",
  # The active tab's control panels stay under the frozen page header and tab bar (www/islet-theme.css) while the
  # tab scrolls (owner, 2026-10-21: "Freeze the top panel, data and view controls when scrolling down");
  # www/sticky-layout.js measures the header and tab bar into the two variables.
  # Since 2026-10-26 the tab bar sits in the header row (www/islet-theme.css), so the controls start just under
  # the logo: --islet-tabs-h is 0 then (www/sticky-layout.js).
  ".tab-controls { position: sticky; top: calc(var(--islet-header-h, 70px) + var(--islet-tabs-h, 0px)); ",
  "z-index: 1030; background: var(--islet-surface); padding-top: 6px; float: none !important; ",
  "box-shadow: 0 6px 6px -6px var(--islet-shadow); margin-bottom: 8px; } ",
  ".tab-controls .control-panel { margin-bottom: 8px; } ",
  # A second titled block inside a control group (the Clear selection button under a group's own controls).
  ".control-group-title.control-subtitle { margin-top: 10px; } ",
  # The selectors on a Plot card: label beside the box, no bottom margin.
  ".plot-type-select .form-group { display: flex; align-items: center; gap: 6px; margin: 0; } ",
  ".plot-type-select .control-label { margin: 0; white-space: nowrap; font-size: 13px; } ",
  ".control-panel-wrap { position: relative; } ",
  ".control-panel-wrap > .control-panel > summary { padding-right: 34px; } ",
  ".control-panel-wrap > .card-help { position: absolute; top: 7px; right: 4px; } ",
  ".card-help { display: inline-block; position: relative; z-index: 20; } ",
  ".card-help > summary { cursor: pointer; list-style: none; color: var(--islet-link); padding: 0 4px; ",
  "line-height: 1; } ",
  ".card-help > summary::-webkit-details-marker { display: none; } ",
  ".card-help > summary::marker { content: ''; } ",
  ".card-help > summary i { font-size: 18px; } ",
  ".card-help-panel { position: absolute; right: 0; top: 100%; width: min(420px, calc(100vw - 32px)); ",
  "max-height: 70vh; overflow-y: auto; padding: 12px; background: var(--islet-surface); text-align: left; ",
  "border: 1px solid var(--islet-border-strong); box-shadow: 0 4px 16px #0002; font-size: 13px; ",
  "font-weight: 400; color: var(--islet-fg); z-index: 1050; } ",
  ".card-help-panel p:last-child { margin-bottom: 0; }")

#' A "?" icon whose popover holds the help for the card or control panel it sits on (owner, 2026-10-20:
#' help is split by card, not gathered under one icon per tab). www/card-help.js keeps the popover inside the
#' window and closes it on an outside click or Escape. Put it beside the card's title.
card_help <- function(title, ...) {
  shiny::tags$details(class = "card-help",
    shiny::tags$summary(title = title, shiny::tags$span(class = "sr-only", title),
                        shiny::tags$i(class = "far fa-circle-question", `aria-hidden` = "true")),
    shiny::tags$div(class = "card-help-panel", ...))
}

#' Capitalize each heading word without changing acronyms or marker spelling.
card_heading_text <- function(title) {
  if (!is.character(title)) return(title)
  gsub("(^|[[:space:]-])([[:lower:]])", "\\1\\U\\2", title, perl = TRUE)
}

#' A card title (h5) with its help icon beside it. `help` is a list of tags; NULL gives the bare title.
card_title_help <- function(title, help = NULL, style = "margin: 0;") {
  title <- card_heading_text(title)
  heading <- shiny::h5(title, style = style)
  if (is.null(help)) return(heading)
  shiny::tags$div(style = "display: flex; align-items: center; gap: 4px;",
                  heading, do.call(card_help, c(list(paste(title, "help")), help)))
}

#' Control groups start collapsed. Use control_panel("Data controls", ...) and
#' control_panel("View controls", ...) at the top of a tab or section. `help`, a list of tags, puts a "?" icon at
#' the right of the panel's title bar, outside the <summary> so opening it does not open or close the panel.
control_panel <- function(title, ..., open = FALSE, help = NULL) {
  title <- card_heading_text(title)
  panel <- shiny::tags$details(class = "control-panel", open = if (isTRUE(open)) NA else NULL,
                               shiny::tags$summary(title), ...)
  if (is.null(help)) return(panel)
  shiny::tags$div(class = "control-panel-wrap", panel,
                  do.call(card_help, c(list(paste(title, "help")), help)))
}

#' The inside of a control panel: `columns` equal columns of control_group()s.
control_grid <- function(..., columns = 4) {
  shiny::tags$div(class = "control-grid", style = sprintf("--control-cols: %d;", as.integer(columns)), ...)
}

#' One titled group of related controls in a control_grid(); `span = 2` takes two columns.
control_group <- function(title, ..., span = 1) {
  shiny::tags$div(class = paste("control-group", if (span > 1) "control-span-2"),
                  if (!is.null(title)) shiny::tags$div(class = "control-group-title", title), ...)
}

#' A tab's control panels, frozen under the page header while the tab scrolls (CONTROL_PANEL_CSS
#' `.tab-controls`). Its parent must be the tab's full-height container, or it has nowhere to stick.
tab_controls <- function(...) shiny::tags$div(class = "tab-controls", ...)

#' The "Clear selection" button of a tab's Data controls: releases the pinned object (its ring in every linked plot
#' and its segmentation panel). Owner, 2026-10-26: the button belongs in the Data controls, not in a row of its own
#' under the panels. Each tab's module server observes `clear_link_selection`.
clear_selection_button <- function(ns) {
  shiny::actionButton(ns("clear_link_selection"), "Clear selection", class = "btn-sm btn-outline-secondary")
}

#' TRUE when the served root is the uniform 20-donor build (one typing workflow for every donor).
is_uniform_root <- function() file.exists(data_path("uniform_release.json"))

# The manifest identifies the producer and its measurement choices; directory
# names and the mere presence of uniform_release.json do not identify a method.
# v18/v19 record membrane positivity for four markers and whole-cell Ki67;
# v20 records whole-cell positivity and nuclear Ki67. Preserve both descriptions.
root_identity_typing_manifest <- local({
  cache <- new.env(parent = emptyenv())
  function() {
    path <- data_path("uniform_release.json")
    if (!file.exists(path)) return(NULL)
    stamp <- paste(path, file.mtime(path), file.info(path)$size)
    if (!identical(cache$stamp, stamp)) {
      manifest <- tryCatch(jsonlite::fromJSON(path), error = function(e) NULL)
      cache$manifest <- if (identical(manifest$cell_typing, "typing/identity (identity.py)") ||
          identical(manifest$review_schema, "uniform.terminal_typing/27")) manifest else NULL
      cache$stamp <- stamp
    }
    cache$manifest
  }
})
root_has_identity_typing <- function() !is.null(root_identity_typing_manifest())
root_has_terminal_review <- function() identical(
  root_identity_typing_manifest()$review_schema, "uniform.terminal_typing/27")
root_has_selected_endocrine <- function() identical(
  root_identity_typing_manifest()$component_selection$schema, "uniform.component_selection/2")

# This is the recorded schema-5 positivity signature, not a version guessed
# from a root's name. The current producer compares these four markers on the
# membrane only for differentiation. Older identity roots used it for positivity.
root_has_separate_differentiation <- function() {
  m <- root_identity_typing_manifest()$measurements
  markers <- c("ECAD", "CD3e", "CD68", "CD163")
  !is.null(m) && all(markers %in% names(m)) &&
    all(unlist(m[markers], use.names = FALSE) == "whole_cell") && identical(m$Ki67, "nucleus")
}

identity_measurements_text <- function() {
  m <- root_identity_typing_manifest()$measurements
  if (is.null(m) || !length(m)) return("The release does not record its marker measurement choices.")
  groups <- split(names(m), unlist(m, use.names = FALSE))
  names_for <- function(k) paste(groups[[k]], collapse = ", ")
  parts <- c(
    if (length(groups$whole_cell)) paste0("Whole-cell positivity: ", names_for("whole_cell"), "."),
    if (length(groups$membrane)) paste0("Membrane positivity: ", names_for("membrane"), "."),
    if (length(groups$nucleus)) paste0("Nuclear positivity: ", names_for("nucleus"), "."))
  if (root_has_separate_differentiation()) parts <- c(parts,
    "ECAD, CD3e, CD68 and CD163 use membrane measurements to compare competing identities, with separate membrane levels; their positive/negative calls still use the whole cell.")
  paste(parts, collapse = " ")
}

IDENTITY_HORMONE_TEXT <- paste0(
  "Within an Islet, Cluster or Single, a cell assigned to the endocrine lineage is named Beta, Alpha or Delta by ",
  "the unique highest scaled positive hormone (INS, GCG or SST). Each hormone is scaled within its image as ",
  "(value − positivity level) / (99.9th percentile − positivity level), floored at zero. No twofold margin is ",
  "required. CHGA-positive cells with no hormone above its level are CHGA⁺ hormone-negative. ",
  "An exact hormone tie or an object class retained without marker support is unresolved, not a named endocrine ",
  "cell type; current release checks require those unresolved definitions to be resolved.")

identity_hormone_text <- function() {
  if (root_has_terminal_review()) return(paste(
    "Endocrine subtypes use INS, GCG, SST and CHGA within accepted endocrine objects.",
    "Cells in clusters are evaluated for competing immune-lineage evidence."))
  if (!root_has_selected_endocrine()) return(IDENTITY_HORMONE_TEXT)
  paste0("Endocrine membership and subtype calls are preserved from the selected v19 endocrine cells, ",
    "with their original INS, GCG, SST and CHGA thresholds and independently checked hormone evidence. ",
    "Beta, Alpha and Delta use the unique highest scaled positive hormone; CHGA-positive cells without ",
    "a positive hormone are CHGA⁺ hormone-negative. These four named types alone define endocrine totals. ",
    "Other cells use supported non-endocrine rules. Previously unresolved object-class calls without ",
    "a supported identity retain the raw Unclassified label, shown in the Insufficient evidence after reassessment ",
    "subclass, outside endocrine totals and within total cell counts.")
}

identity_structure_text <- function() paste0(
  "Structure-qualified cell calls require the centroid inside the relevant structure, more than half the cell's ",
  "area inside that structure class, and its marker both positive and highest by fold over level among the cell's ",
  "positive typing markers: CD31 for blood vessel, B3TUBB for nerve, PDPN for lymphatic. Structure overlap is ",
  "retained for cells that keep another identity. Cell counts and structure union areas are separate measures. ",
  if (root_has_separate_differentiation())
    "In this generation, Neural and endothelial identities require the qualifying structure call. "
  else
    "This earlier identity generation also permits marker-based Neural and Endothelial assignments outside that structure step. ",
  "Collagen IV contributes area and distance measurements, not cell identity.")

identity_typing_help_ui <- function() shiny::tagList(
  shiny::tags$p("All donors use the release's panel- and tissue-specific marker registry. Positivity and canary ",
    "levels are set separately for each image and marker using the selected reference populations. Typing uses ",
    "despeckled, spillover-corrected REDSEA measurements. The plotted marker scale is per image, from its level ",
    "to its 99.9th percentile, clipped to [0, 1]."),
  shiny::tags$p(identity_measurements_text(), " Ki67 is a proliferation flag, not an identity marker."),
  shiny::tags$p(identity_hormone_text(), " Singles retain their cell identity but are counted as objects only; ",
    "they have no core or peri-islet analysis region."),
  shiny::tags$p(identity_structure_text()),
  shiny::tags$p("Canary evidence resolves competing compartments and lineages before their marker rules name ",
    "the cell. Conflict QC labels remain in the source audit and are hidden from app views and downloads. ",
    if (root_has_terminal_review())
      "Cells with structural markers alone enter Stromal. Cells with no typing marker above threshold enter Panel undetected. Competing markers without a supported identity are excluded. Cells that "
    else if (root_has_selected_endocrine())
      "The Unclassified display family preserves the distinct raw Tissue, Unclassified, unresolved-lineage and Doublet suspected evidence. Cells are not named after a top marker. Cells that "
    else
      "Cells with insufficient evidence retain their starting object or Tissue class; they are not named after a top marker. Cells that ",
    "fail measurement or nucleus eligibility checks are outside the analyzed cell universe."))

identity_phenotype_definitions_ui <- function() {
  defs <- c(
    "Beta cell" = "Endocrine lineage inside an endocrine object, with INS the unique highest scaled positive hormone.",
    "Alpha cell" = "As Beta cell, with GCG the unique highest scaled positive hormone.",
    "Delta cell" = "As Beta cell, with SST the unique highest scaled positive hormone.",
    "CHGA+ hormone-negative" = "Endocrine lineage inside an endocrine object, CHGA positive and no positive INS, GCG or SST.",
    "CD8a Tcell" = "T lineage with CD3e positive and CD8a positive; if CD4 is also positive, the higher fold over its own level names the subtype.",
    "CD4 Tcell" = "T lineage with CD3e positive and CD4 positive; if CD8a is also positive, the higher fold over its own level names the subtype.",
    "B cell" = "B lineage with CD20 and CD45 positive and a single detected hematopoietic lineage.",
    "Macrophage" = "Myeloid lineage with CD68 or CD163 positive; Gal3 (LGALS3) positivity distinguishes Gal3-positive and Gal3-negative macrophages.",
    "Exocrine" = "Epithelial compartment assigned to the exocrine lineage by the registry's epithelial evidence.",
    "Stromal" = "Mesenchymal compartment assigned to the mural lineage with SMA positive.",
    "Structure-qualified cells" = identity_structure_text())
  if (root_has_selected_endocrine()) {
    defs[c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")] <- c(
      "Selected v19 endocrine membership with INS the unique highest scaled positive hormone.",
      "Selected v19 endocrine membership with GCG the unique highest scaled positive hormone.",
      "Selected v19 endocrine membership with SST the unique highest scaled positive hormone.",
      "Selected v19 endocrine membership, CHGA positive and no positive INS, GCG or SST.")
  }
  if (root_has_terminal_review()) {
    reviewed <- utils::read.csv(data_path("protein_phenotype_rules.csv"), stringsAsFactors = FALSE)
    defs <- stats::setNames(reviewed$note, reviewed$label)
  }
  defs <- defs[phenotype_is_kept(names(defs))]
  shiny::tagList(
    shiny::tags$h6(style = "margin-top: 12px; font-weight: 700;", "Phenotype definitions"),
    shiny::tags$p("These definitions follow compartment and lineage assignment; a positive marker alone does not imply its cell type."),
    shiny::tags$ul(style = "padding-left: 18px; margin-bottom: 6px;",
      lapply(names(defs), function(n) shiny::tags$li(shiny::tags$strong(phenotype_text(n)), ": ", defs[[n]]))),
    if (!root_has_terminal_review()) unclassified_help_ui())
}

#' The cell labels a uniform root assigns (uniform_release.json "labels"); NULL for other roots.
root_phenotype_labels <- local({
  cache <- new.env(parent = emptyenv())
  function() {
    path <- data_path("uniform_release.json")
    if (!file.exists(path)) return(NULL)
    stamp <- paste(path, file.mtime(path))
    if (!identical(cache$stamp, stamp)) {     # read once per root (phenotype_group() asks often)
      labels <- tryCatch(jsonlite::fromJSON(path)$labels, error = function(e) NULL)
      cache$labels <- if (is.null(labels)) NULL else as.character(labels)
      cache$stamp <- stamp
    }
    cache$labels
  }
})

#' TRUE when the root names macrophages by marker profile and T cells by the higher of CD8a and CD4 (from v14,
#' owner 2026-10-27); the text describing those rules is shown only then.
root_has_marker_profile_labels <- function() {
  labels <- root_phenotype_labels()
  any(grepl(MACROPHAGE_LABEL_PATTERN, labels))
}

# Top-marker labels (root v15, owner 2026-10-27: "no default of any class ... call them by their top marker e.g.
# CD45+"): a cell no typing rule claims is named by its highest marker, "<marker>+" (scripts/uniform/typing/
# codex_typing.py TOP_MARKER_LABELS; ASCII in the data, "CD45⁺" in text, no broad name). They form the group "Top
# marker only", after the others, on a root that assigns them; the frozen root's "SMA+" (smooth muscle) is not one.
TOP_MARKER_BASE <- c("B3TUBB+", "CD163+", "CD20+", "CD31+", "CD34+", "CD3e+", "CD4+", "CD68+", "CD8a+", "ECAD+",
                     "GCG+", "INS+", "LGALS3+", "PDPN+", "SMA+", "SST+", "VIM+", "panCK+")
# Root v17 (owner, 2026-10-28: "The top marker needs to use the canary marker logic that the Xenium processing uses")
# adds CD163+, CD20+, CD3e+, CD68+, ECAD+ and panCK+: a lineage's defining marker no longer places a cell on its own
# (two of the lineage's markers must be detected), so a cell can be named by it.
# Root v16 (owner, 2026-10-27, "Keep them separate"): the CD45 rule's class is the label "CD45+" (it was "Immune",
# which that root no longer assigns; codex_typing.CD45_RULE_LABEL), in the Immune group and every immune total, and
# the leftover cell whose top marker is CD45 is "CD45+ (top marker)". v15 named that leftover cell "CD45+".
CD45_RULE_LABEL <- "CD45+"
CD45_TOP_MARKER_LABEL <- "CD45+ (top marker)"
TOP_MARKER_LABELS <- c(TOP_MARKER_BASE, CD45_TOP_MARKER_LABEL)      # codex_typing.TOP_MARKER_LABELS (v16)
TOP_MARKER_ORDER <- c(TOP_MARKER_BASE, CD45_RULE_LABEL, CD45_TOP_MARKER_LABEL)

#' TRUE when the root names unclaimed cells by their top marker (from v15).
root_has_top_marker_labels <- function() any(TOP_MARKER_BASE %in% root_phenotype_labels())

#' TRUE when the root's "CD45+" is the CD45 rule's class (from v16: the root lists "CD45+ (top marker)", or "CD45+"
#' and no "Immune"); on v15 "CD45+" is the leftover cell's top-marker label.
root_cd45_is_rule_label <- function() {
  labels <- root_phenotype_labels()
  CD45_TOP_MARKER_LABEL %in% labels || (CD45_RULE_LABEL %in% labels && !("Immune" %in% labels))
}

#' The root's top-marker labels: the leftover CD45 cell is "CD45+ (top marker)" from v16 and "CD45+" on v15.
top_marker_labels <- function() {
  c(TOP_MARKER_BASE, if (root_cd45_is_rule_label()) CD45_TOP_MARKER_LABEL else CD45_RULE_LABEL)
}

#' How the root's typing names the cells no rule claims (uniform_release.json `top_marker_method`): "canary" from v17
#' (the Xenium pipeline's canary-marker logic), "" before it.
root_top_marker_method <- local({
  cache <- new.env(parent = emptyenv())
  function() {
    path <- data_path("uniform_release.json")
    if (!file.exists(path)) return("")
    stamp <- paste(path, file.mtime(path))
    if (!identical(cache$stamp, stamp)) {
      m <- tryCatch(jsonlite::fromJSON(path)$top_marker_method, error = function(e) NULL)
      cache$method <- if (is.null(m)) "" else as.character(m)
      cache$stamp <- stamp
    }
    cache$method
  }
})
root_has_canary_top_marker <- function() identical(root_top_marker_method(), "canary")
CANARY_TOP_MARKER_TEXT <- paste0(
  "the canary-marker logic of the Xenium pipeline: for each lineage (Senior's lineage markers on this panel, E-cadherin ",
  "uncompensated, CD45 in the lymphoid ones) the number of its markers positive; one lineage group detected gives that ",
  "lineage, two give the dominant one when it has two or more markers and two more than the runner-up, otherwise the ",
  "cell is tagged lineage-ambiguous, and three or more tag it as a suspected doublet (both kept). A lineage names an ",
  "approved class (T Cell, B Cell, Macrophage, Exocrine) only with two of its markers including the class's defining ",
  "one; otherwise the cell is named by its top detected marker, and a cell with no lineage detected by its top marker ",
  "at any level")

#' The root's positivity rule. From v16 (owner, 2026-10-28; scripts/uniform/typing/positivity.py) a marker is positive
#' against the image's own background on the log scale; v15 and earlier used 0.10 on the cohort scale. v16 brought the
#' rule in with the CD45 labels, which is what the root is recognized by. `before_v16` is the older roots' wording.
root_has_background_positivity <- function() root_cd45_is_rule_label()
EPITHELIAL_EDGE_TEXT <- paste0("the lower edge of the image's E-cadherin-expressing population, its peak minus three ",
                               "right-side widths on the log scale, floored at the empty-slide null (its background)")
POSITIVITY_BACKGROUND_TEXT <- paste0(
  "A marker is positive when its log value exceeds the image's own background peak by three background widths, per ",
  "image and per marker (typing/positivity.py). E-cadherin, which most cells carry, has no background peak in tissue; ",
  "its level is the epithelial edge, ", EPITHELIAL_EDGE_TEXT, ": the immune rules need E-cadherin below that edge and ",
  "the Exocrine rule at it or above. panCK is in no rule, as at the cell level it separates epithelial from immune ",
  "cells poorly; its level (a two-component mixture gate on its log values, floored at the null) serves only the ",
  "top-marker step and the Marker+ flags.")
positivity_text <- function(before_v16) if (root_has_background_positivity()) POSITIVITY_BACKGROUND_TEXT else before_v16

#' The "Endocrine objects" class selector. It sits in the Data controls of the Plot tab (`object_classes`) and of
#' the Spatial tab (`spatial_object_classes`), which app.R keeps in step; both filter prepared() (owner, 2026-10-19:
#' "The selector for islets and clusters needs to go in the data controls").
object_class_selector <- function(input_id) {
  shiny::checkboxGroupInput(input_id, "Endocrine objects", choices = OBJECT_CLASSES,
                            selected = unname(OBJECT_CLASSES), inline = TRUE)
}

#' Help paragraph for the app-wide "Endocrine objects" selector, shared by every tab's help popover.
object_classes_help <- function() {
  if (!is_uniform_root()) return(NULL)
  shiny::tags$p(shiny::tags$strong("Endocrine objects."),
    " The selector in the Data controls of the Plot and Spatial tabs (the two are kept in step) chooses the ",
    "classes analyzed. An Islet has two or more whole cells and is at least ",
    "35 µm across (the mean of its largest and smallest caliper diameter); a Cluster has two or more cells ",
    "and is smaller. Rows and plots use only the selected classes. The Trajectory tab instead fits every object ",
    sprintf("with %d or more total core cells, whatever its class. ", TRAJ_MIN_CELLS),
    "A Single (one endocrine cell outside any islet or cluster) ",
    "is not an analysis object: it has no core or peri-islet band, and its cell is an ordinary tissue cell, which ",
    "may fall in a neighboring object's band. Singles are only counted (the Plot tab's Endocrine objects per ",
    "donor card) and drawn on the segmentation map.")
}

#' Help paragraph on how cells are typed, shared by every tab's help popover.
cell_typing_help <- function() {
  if (root_has_identity_typing()) return(identity_typing_help_ui())
  if (!is_uniform_root()) {
    return(shiny::tags$p(shiny::tags$strong("Cell labels."),
      " The original 15 donors retain their saved cell labels; the five additions use reviewed reconstructed ",
      "phenotype rules. Phenotype comparisons span both methods."))
  }
  shiny::tags$p(shiny::tags$strong("Cell labels."),
    " Every cell of all 20 donors is typed by one workflow. The phenotypes listed are Endocrine Beta, Alpha and ",
    "Delta, Endocrine CHGA⁺ hormone-negative (an endocrine cell with no hormone), T Cell CD8a⁺ and CD4⁺, B Cell, ",
    if (root_has_marker_profile_labels()) paste0("Macrophage named by Gal3 (LGALS3) status (e.g. ",
      phenotype_text("Macrophage_LGALS3-"), ")") else "Macrophage",
    if (root_cd45_is_rule_label()) paste0(", ", phenotype_text(CD45_RULE_LABEL), " (the CD45 rule's other leukocytes)"),
    " and ",
    if (root_has_top_marker_labels()) paste0("Exocrine (",
      if (root_has_background_positivity()) "E-cadherin at the epithelial level" else "E-cadherin or panCK",
      "); a cell no rule claims is named by ",
      if (root_has_canary_top_marker()) "the Xenium pipeline's canary-marker logic"
      else if (root_has_background_positivity()) "the marker furthest above its own level" else "its highest marker",
      " (", phenotype_text(if (root_cd45_is_rule_label()) CD45_TOP_MARKER_LABEL else "CD45+"), ", ",
      phenotype_text("VIM+"), ", ...; Top marker only)")
    else "Exocrine (the residual class)", ". Nerve, capillary and lymphatic structures are areas, not cell types. The ",
    "hormones are mutually exclusive: a cell whose strongest hormone is under twice the next one is excluded. Cells ",
    "left without a subtype (", if (root_has_marker_profile_labels()) "T Cell with equal CD8a and CD4"
    else "T Cell without CD4 or CD8", if (root_cd45_is_rule_label()) ")" else ", other leukocytes)",
    " count in every total but are not listed. ",
    if (root_has_top_marker_labels()) "Exocrine cells inside an endocrine object, cells whose highest marker is ColIV "
    else "Residual cells inside an endocrine object ", "and cells without a nucleus are left out. Endocrine cells are called ",
    "inside Islets and Clusters, and Singles' cells keep their hormone type, so a peri-islet band holds endocrine ",
    "cells only where a Single lies in it.")
}

#' One help icon for a whole tab. Since 2026-10-20 only the hidden Statistics and Inflammation tabs use it;
#' the reviewer tabs put each card's help on that card (card_help(), control_panel(help = )).
tab_help <- function(title, rules_input_id, ...) {
  shiny::tags$div(
    style = "display: flex; justify-content: flex-end; margin-bottom: 6px;",
    shiny::tags$details(style = "position: relative; z-index: 20;",
      shiny::tags$summary(title = title,
        style = "cursor: pointer; list-style: none; color: var(--islet-link); padding: 4px 8px;",
        shiny::tags$span(class = "sr-only", title),
        shiny::tags$i(class = "far fa-circle-question", `aria-hidden` = "true",
                      style = "font-size: 24px;")),
      shiny::tags$div(
        style = paste0("position: absolute; right: 0; top: 100%; width: min(420px, calc(100vw - 32px));",
                       " max-height: 70vh; overflow-y: auto; padding: 12px; background: var(--islet-surface);",
                       " border: 1px solid var(--islet-border-strong); box-shadow: 0 4px 16px #0002; font-size: 13px;"),
        phenotype_rules_button(rules_input_id), ...)
    )
  )
}

# UI helper: small muted hint block describing the currently selected phenotype.
# Pass a literal phenotype name. The output is a tagList suitable for embedding
# directly under a selectInput. `show_modal_link` controls the trailing
# "see all rules" actionLink; set to NULL to omit.
phenotype_hint_ui <- function(name, prefix = "Markers:",
                              show_modal_link = "show_phenotype_rules_inline") {
  if (is.null(name) || is.na(name) || !nzchar(name)) return(NULL)
  rule_html <- format_phenotype_rule(name, "html")
  link <- if (!is.null(show_modal_link)) {
    shiny::tagList(
      shiny::tags$span(style = "color:var(--islet-fg-subtle);", " · "),
      shiny::actionLink(show_modal_link, "see all rules →",
                        style = "font-size: 12px; color: var(--islet-link);")
    )
  }
  shiny::tags$div(
    style = "margin-top: -6px; margin-bottom: 8px; padding: 6px 10px; background-color: var(--islet-surface-2); border-left: 3px solid #4477AA; border-radius: 3px; font-size: 13px; color: var(--islet-fg); line-height: 1.4;",
    shiny::tags$strong(style = "color:var(--islet-link);", paste0(prefix, " ")),
    shiny::tags$span(rule_html),
    link
  )
}

# ============================================================================
# Retired phenotype choices (historical policy, extended to current pan residuals)
# ============================================================================
# These labels are excluded from the app everywhere a phenotype is listed,
# colored, selected or tested. Two reasons, and they are the same reason twice:
#
#   Endocrine, Immune, T cell, Endothelial   parents of other labels in the set,
#                                            so they are gate-failure residuals
#                                            ("immune, not resolvable further")
#                                            whose abundance tracks gate quality
#   Structural, Unknown                      `-rest` catch-alls, the same thing
#                                            without children to give them away
#   Acinar, ECAD+, APCs                      retired with them
#   Hematopoietic CD45+ / CD45-               current pan-marker residuals, without a named lineage
#
# Excluded rather than deleted from PHENOTYPE_COLORS: the DATA still carries
# these labels, and every lookup in this app is by exact name, so a palette
# without them would return NA and silently gray out real cells. Keeping the
# colors and filtering at the point of USE means a stray row is dropped, not
# mis-drawn.
#
# `phenotype_keep()` is the single gate. Anything enumerating phenotypes for a
# selector, a legend, a family or a test goes through it.
# "Endocrine", "T cell" and "Immune" are general classes whose subtypes are listed (Beta / Alpha / Delta cell;
# CD8a / CD4 Tcell; T cell and Macrophage), so they are not offered beside them (owner, 2026-10-17: "There should
# not be a phenotype listed that is a general class when there are subtypes"). In the uniform root they hold the
# cells left without a subtype. The current T cell and CD45 residuals now feed the
# Unclassified lineage/subtype leaf; other historical retired classes stay hidden.
# Conflict labels are different: hidden rows stay in scientific source totals, but are removed from displayed
# categories rather than folded into "No subtype". Displayed-category proportions use the displayed cells.
# This is an app presentation policy; it does not retype source cells or recompute the frozen embedding.
PHENOTYPE_RETIRED <- c("Endocrine", "Acinar", "Endothelial",
                       "Immune",
                       "Unknown", "ECAD+", "Structural", "APCs")

# Endocrine object classes analyzed by the app (owner A5, 2026-10-16, with a filter). Singles (one endocrine cell)
# are not analysis objects (owner, 2026-10-18: "Singles should not be included in any islet-level analysis except
# for quantifying or showing how many there are"); a uniform root counts them in endocrine_objects_by_donor.csv
# and draws them on the segmentation map.
OBJECT_CLASSES <- c("Islet" = "Islet", "Cluster" = "EndocrineCluster")

#' Cache-key suffix for an object-class selection (NULL = all classes).
object_class_key <- function(object_classes) {
  if (is.null(object_classes)) return("")
  paste0("_", paste(sort(as.character(object_classes)), collapse = "+"))
}

#' The selection as the Python bridge takes it (NULL = all classes).
object_class_arg <- function(object_classes) {
  if (is.null(object_classes)) NULL else as.list(as.character(object_classes))
}

#' Conflict labels remain in the scientific source, but are hidden throughout the app.
#' The underscore form also covers phenotype names in wide export columns.
phenotype_is_conflict <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & grepl("^Conflict($|[[:space:]_])", x, ignore.case = TRUE)
}

# Unclassified categories are reported in help only. They remain in source
# data and in read-only whole-cohort counts, but never appear as user choices.
phenotype_is_unclassified <- function(x) {
  value <- unclassified_collapse(as.character(x))
  !is.na(value) & value %in% c(unname(UNCLASSIFIED_KEYS), UNCLASSIFIED_PARENT)
}

phenotype_selectable <- function(x) {
  x <- macrophage_profile(x)
  unique(x[!is.na(x) & nzchar(x) & !phenotype_is_unclassified(x)])
}

#' Drop retired and Conflict labels from visible choices, preserving their order.
phenotype_keep <- function(x) unique(as.character(x[phenotype_is_kept(x)]))

#' TRUE for rows whose phenotype is still in use. NA-safe.
phenotype_is_kept <- function(x) {
  x <- as.character(x)
  !is.na(x) & nzchar(x) & !phenotype_is_conflict(x) & !(x %in% phenotype_retired())
}

#' Remove Conflict phenotype columns from an app-facing wide table or download.
#' Row counts, source labels and source provenance are unchanged by this projection.
phenotype_filter_conflict_columns <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(df)
  prefix <- "^(combined_prop_|peri_prop_|peri_count_|enrich_z_|min_dist_|prop_|core_|peri_|count_|n_)"
  labels <- sub(prefix, "", names(df), perl = TRUE)
  phenotype_field <- grepl(prefix, names(df), perl = TRUE) | grepl("^Conflict($|[[:space:]])", names(df))
  df[, !(phenotype_field & phenotype_is_conflict(labels)), drop = FALSE]
}

#' The retired labels for the current root: on a root that names cells by their top marker, "ECAD+" is one of those
#' labels (v17), not the frozen typing's retired E-cadherin-positive class.
phenotype_retired <- function() {
  if (isTRUE(tryCatch(root_has_top_marker_labels(), error = function(e) FALSE))) {
    setdiff(PHENOTYPE_RETIRED, TOP_MARKER_BASE)
  } else {
    PHENOTYPE_RETIRED
  }
}

#' Marker definition text for each retained phenotype, for help popovers.
#'
#' When the data root ships `protein_phenotype_rules.csv` (the accepted rules
#' for the five added donors), each label's rule is composed with its parents:
#' required positives and negatives accumulate down the tree, and a parent's
#' "any of" group is omitted when the child's own positive evidence already
#' satisfies it. Otherwise the Rules1 reference (`format_phenotype_rule()`) is
#' used. Returns a named character vector in palette order.
phenotype_marker_definitions <- function(path = data_path("protein_phenotype_rules.csv")) {
  kept <- phenotype_keep(names(PHENOTYPE_COLORS))
  if (!file.exists(path)) {
    out <- vapply(kept, function(n) format_phenotype_rule(n, "plain"), character(1))
    return(out[!startsWith(out, "No marker rule")])
  }
  rules <- utils::read.csv(path, stringsAsFactors = FALSE, na.strings = "", check.names = FALSE)
  rules[is.na(rules)] <- ""
  rules <- macrophage_rule_rows(rules)
  split_markers <- function(x) if (nzchar(x)) strsplit(x, "|", fixed = TRUE)[[1]] else character(0)
  by_label <- split(rules, rules$label)
  compose <- function(label) {
    row <- by_label[[label]]
    pos <- split_markers(row$all_positive); any_child <- split_markers(row$any_positive)
    neg <- split_markers(row$all_negative); groups <- list()
    if (length(any_child)) groups <- list(any_child)
    parent <- row$parent
    while (nzchar(parent) && parent != "all" && !is.null(by_label[[parent]])) {
      prow <- by_label[[parent]]
      pos <- union(pos, split_markers(prow$all_positive))
      pany <- split_markers(prow$any_positive)
      if (length(pany) && !length(intersect(pany, c(pos, any_child)))) groups <- c(groups, list(pany))
      neg <- union(neg, split_markers(prow$all_negative))
      parent <- prow$parent
    }
    parts <- c(if (length(pos)) paste0(pos, "+"),
               vapply(groups, function(g) if (length(g) == 1) paste0(g, "+")
                      else paste0("any of ", paste0(g, "+", collapse = " / ")), character(1)))
    txt <- paste(parts, collapse = ", ")
    if (length(neg)) txt <- paste0(txt, "  \u2014  ", paste0(neg, "\u2212", collapse = ", "))
    txt
  }
  kept <- kept[kept %in% names(by_label)]
  stats::setNames(vapply(kept, compose, character(1)), kept)
}

#' Help-popover block listing the retained phenotypes' marker definitions.
# The listed phenotypes of the uniform root, in words (the full rule table is in the rules modal).
UNIFORM_PHENOTYPE_DEFINITIONS <- c(
  "Beta cell" = paste("inside an Islet or Cluster, a cell admitted as endocrine whose highest hormone is insulin, at",
                      "least twice the next hormone (a cell under that margin is excluded: the hormones are mutually",
                      "exclusive, and the runner-up is mostly a touching neighbor's hormone)"),
  "Alpha cell" = "as Beta cell, with glucagon the highest hormone",
  "Delta cell" = "as Beta cell, with somatostatin the highest hormone",
  "CHGA+ hormone-negative" = paste("inside an Islet or Cluster, CHGA at or above the image's tissue CHGA level",
                                   "and insulin, glucagon and somatostatin all below the image's hormone level"),
  "CD8a Tcell" = paste("CD3e+, no epithelial marker (E-cadherin, panCK), and CD8a higher than CD4 on the cohort",
                       "scale, at any level (owner, 2026-10-27)"),
  "CD4 Tcell" = "CD3e+, no epithelial marker, and CD4 higher than CD8a on the cohort scale, at any level",
  "B cell" = "CD20+ and CD45+, CD3e\u2212, CD68\u2212, no epithelial marker",
  "Macrophage" = "CD68+, CD3e\u2212, no epithelial marker",
  "Macrophages" = paste("CD68 or CD163 positive (including both), CD3e\u2212, no epithelial marker.",
                        "Gal3 (LGALS3) at or above 0.10 defines Gal3-positive macrophages. A value below 0.10 defines Gal3-negative macrophages."),
  "CD45+" = paste("CD45 positive, no epithelial marker, and no other immune rule names the cell (the CD45 rule's",
                  "class, listed instead of Immune from v16; owner, 2026-10-27)"),
  "Exocrine" = paste("the residual class: every other cell outside the endocrine objects (acinar, ductal, stromal,",
                     "endothelial and neural cells together)"),
  "Exocrine (rule)" = paste("E-cadherin or panCK at 0.10 or above on the cohort scale, or the highest marker of a cell no",
                            "other rule claims; inside an endocrine object it is left out (owner, 2026-10-27)"),
  "Top marker only" = paste("a cell no typing rule claims, named by its highest marker on the cohort scale at any level",
                            "(e.g.", phenotype_text("CD45+"), "); a cell whose highest marker is ColIV is left out",
                            "(owner, 2026-10-27: no default class)"))

# From v16 (root_has_background_positivity()) positivity is against the image's own background, the immune rules'
# epithelial negative is E-cadherin below the epithelial edge (EPITHELIAL_EDGE_TEXT) and panCK is in no rule, so the
# entries that named the 0.10 level or panCK read differently (owner, 2026-10-28; the root's
# protein_phenotype_rules.csv carries the full notes).
UNIFORM_PHENOTYPE_DEFINITIONS_V16 <- c(
  "CD8a Tcell" = paste("CD3e positive, E-cadherin below the epithelial edge, and CD8a further above its own level than",
                       "CD4, at any level (owner, 2026-10-27)"),
  "CD4 Tcell" = paste("CD3e positive, E-cadherin below the epithelial edge, and CD4 further above its own level than",
                      "CD8a, at any level"),
  "B cell" = "CD20 and CD45 positive, CD3e\u2212, CD68\u2212, E-cadherin below the epithelial edge",
  "Macrophages" = paste("CD68 or CD163 positive (including both), CD3e\u2212, E-cadherin below the epithelial edge.",
                        "Gal3 (LGALS3) positivity defines the Gal3-positive and Gal3-negative subtypes."),
  "CD45+" = paste("CD45 positive, E-cadherin below the epithelial edge, and no other immune rule names the cell (the",
                  "CD45 rule's class, listed instead of Immune from v16; owner, 2026-10-27)"),
  "Exocrine (rule)" = paste0("E-cadherin at the epithelial level (", EPITHELIAL_EDGE_TEXT, ", or above), or, for a cell ",
                             "no rule claims, E-cadherin or panCK the marker furthest above its own level; panCK alone ",
                             "makes no cell Exocrine by rule. Inside an endocrine object it is left out (owner, ",
                             "2026-10-27/28)"),
  "Top marker only" = paste("a cell no typing rule claims, named by the marker furthest above its own positivity level",
                            "(in background widths, at any level; e.g.", phenotype_text("CD45+ (top marker)"), "); a",
                            "cell whose top marker is ColIV is left out (owner, 2026-10-27: no default class)"))

# Root v17: E-cadherin read on either measurement for Exocrine, and the canary-marker logic for the cells no rule claims
# (owner, 2026-10-28; scripts/uniform/typing/codex_typing.py CANARY_*, UNCOMPENSATED_COPIES).
UNIFORM_PHENOTYPE_DEFINITIONS_V17 <- c(
  "Exocrine (rule)" = paste0("E-cadherin at the epithelial level (", EPITHELIAL_EDGE_TEXT, ", or above) on either ",
                             "measurement: REDSEA-compensated, or QuPath's uncompensated membrane mean, since REDSEA ",
                             "subtracts a junction two epithelial cells share. A cell no rule claims becomes Exocrine when ",
                             "the canary logic finds two epithelial markers. Inside an endocrine object it is left out ",
                             "(owner, 2026-10-27/28)"),
  "Top marker only" = paste0("a cell no typing rule claims, named by ", CANARY_TOP_MARKER_TEXT, " (e.g. ",
                             phenotype_text("CD45+ (top marker)"), "); a cell named by ColIV is left out (owner, ",
                             "2026-10-27/28)"))

# The T-cell subtype rule of the uniform roots before v14 (Senior's T-CD8 / T-CD4-helper at 0.10, each forbidding the
# other).
UNIFORM_T_CELL_DEFINITIONS_BEFORE_V14 <- c(
  "CD8a Tcell" = "CD3e+ and CD8a+, CD4\u2212, no epithelial marker (E-cadherin, panCK)",
  "CD4 Tcell" = "CD3e+ and CD4+, CD8a\u2212, no epithelial marker")

phenotype_marker_definitions_ui <- function() {
  if (root_has_identity_typing()) return(shiny::tagList(
    shiny::tags$p(identity_measurements_text()),
    shiny::tags$p(identity_hormone_text()),
    identity_phenotype_definitions_ui()))
  if (is_uniform_root()) {
    defs <- UNIFORM_PHENOTYPE_DEFINITIONS
    # From v16 positivity is the image's own background and the CD45 rule's class is listed as "CD45+" (applied before
    # the macrophage entry is renamed below).
    if (root_has_background_positivity()) defs[names(UNIFORM_PHENOTYPE_DEFINITIONS_V16)] <- UNIFORM_PHENOTYPE_DEFINITIONS_V16
    if (root_has_canary_top_marker()) defs[names(UNIFORM_PHENOTYPE_DEFINITIONS_V17)] <- UNIFORM_PHENOTYPE_DEFINITIONS_V17
    if (!root_cd45_is_rule_label()) defs <- defs[setdiff(names(defs), CD45_RULE_LABEL)]
    # One macrophage entry: "Macrophage" on a root before v14, "Macrophages" (the marker-profile labels) from v14.
    profile <- root_has_marker_profile_labels()
    defs <- defs[setdiff(names(defs), if (profile) "Macrophage" else "Macrophages")]
    names(defs)[names(defs) == "Macrophages"] <- "Macrophage"
    if (!profile) defs[c("CD8a Tcell", "CD4 Tcell")] <- UNIFORM_T_CELL_DEFINITIONS_BEFORE_V14
    # From v15 Exocrine is a rule and unclaimed cells carry their top marker.
    if (root_has_top_marker_labels()) {
      defs[["Exocrine"]] <- defs[["Exocrine (rule)"]]
    } else defs <- defs[setdiff(names(defs), "Top marker only")]
    defs <- defs[setdiff(names(defs), "Exocrine (rule)")]
    return(shiny::tagList(
      shiny::tags$h6(style = "margin-top: 12px; font-weight: 700;", "Phenotype definitions"),
      shiny::tags$p(style = "color: var(--islet-fg-muted);",
        if (root_has_background_positivity()) paste0(POSITIVITY_BACKGROUND_TEXT, " Hormones use each image's own ",
                                                     "levels.")
        else paste0("For the immune and epithelial markers, + means 0.10 or above on the cohort scale (0 = background, ",
                    "1 = the cohort's 99.9th percentile). Hormones and structure markers use each image's own levels.")),
      shiny::tags$ul(style = "padding-left: 18px; margin-bottom: 6px;",
        lapply(names(defs), function(n) shiny::tags$li(shiny::tags$strong(phenotype_text(n)), ": ", defs[[n]])))))
  }
  defs <- phenotype_marker_definitions()
  if (!length(defs)) return(NULL)
  protein <- file.exists(data_path("protein_phenotype_rules.csv"))
  shiny::tagList(
    shiny::tags$h6(style = "margin-top: 12px; font-weight: 700;", "Phenotype marker definitions"),
    shiny::tags$p(style = "color: var(--islet-fg-muted);",
      if (protein) paste0("Rules accepted for the five added donors (a marker is positive at a gate-rescaled ",
                          "signal of 0.5 or higher). The original 15 donors keep their saved labels.")
      else "Rules1 marker reference (a partial reference for the saved labels)."),
    shiny::tags$ul(style = "padding-left: 18px; margin-bottom: 6px;",
      lapply(names(defs), function(n)
        shiny::tags$li(shiny::tags$strong(phenotype_text(n)), ": ", defs[[n]])))
  )
}

#' Drop retired phenotypes from a data frame with a phenotype column.
phenotype_filter_rows <- function(df, col = "phenotype") {
  if (is.null(df) || !is.data.frame(df) || !(col %in% names(df))) return(df)
  df <- df[phenotype_is_kept(df[[col]]), , drop = FALSE]
  df[[col]] <- unclassified_collapse(df[[col]])
  df
}
