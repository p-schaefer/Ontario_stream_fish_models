# Settings and helper functions shared by the steps of the pipeline. run.R sources this file once; the R workers of
# step 02 source it too. Everything is run from the publication folder.

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(readr)
  library(sf)
  library(terra)
})

# ---- Settings and paths -------------------------------------------------------------------------------------------
if (!file.exists("config.yml")) stop("config.yml not found: run from the publication folder")
if (getRversion() < "4.6.2") stop("the pipeline needs R 4.6.2 or later (this is ", getRversion(), ")")
pub_dir <- normalizePath(".", winslash = "/")
cfg <- read_yaml("config.yml")
options(scipen = 999)                          # numbers in labels and logs without scientific notation

# PUB_TEST=1: small windows around one reach per work unit (config test_windows), written to data/test/. The
# downloads in data/raw/ are shared with the full run.
pub_test <- Sys.getenv("PUB_TEST") == "1"
raw_dir <- file.path(pub_dir, "data", "raw")
interim_dir <- file.path(pub_dir, "data", if (pub_test) "test" else "interim")
outputs_dir <- if (pub_test) file.path(interim_dir, "outputs") else file.path(pub_dir, "outputs")

# PUB_DRAFT=1: a quick version of steps 06 to 10 for draft figures, written to data/draft/, with fewer CV schemes,
# draws and bootstrap resamples. It reads the outputs of steps 01 to 05 from the full run.
pub_draft <- Sys.getenv("PUB_DRAFT") == "1"
if (pub_draft && pub_test) stop("PUB_DRAFT and PUB_TEST cannot be combined")
draft_dir <- file.path(pub_dir, "data", "draft")
if (pub_draft) outputs_dir <- file.path(draft_dir, "outputs")
FOLDERS_OF_STEPS_01_TO_05 <- c("lookups", "ihydro", "attributes", "pairing", "fish", "model", "tuning")

# The workers of step 02 get a smaller terra memory limit than the main session
pub_worker <- Sys.getenv("PUB_WORKER") == "1"
memory_gb <- if (pub_worker) cfg$compute$memory_worker_gb else cfg$compute$memory_main_gb
terraOptions(memmax = memory_gb, progress = 0)

path_raw <- function(...) file.path(raw_dir, ...)

# Paths of intermediate and output files; the folder of the file is created if needed
path_int <- function(...) {
  in_draft <- pub_draft && !c(...)[1] %in% FOLDERS_OF_STEPS_01_TO_05
  path <- file.path(if (in_draft) draft_dir else interim_dir, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

path_out <- function(...) {
  path <- file.path(outputs_dir, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

lookup <- function(name) read_csv(file.path(pub_dir, "lookups", paste0(name, ".csv")), show_col_types = FALSE)

# ---- Log and done markers ---------------------------------------------------------------------------------------
# Messages go to the console and to data/interim/logs/<step>.log. Each finished task writes a marker to
# data/interim/done/, and a rerun skips it; delete a marker to redo its task.
log_file <- NULL

start_log <- function(step) {
  if (pub_draft && substr(step, 1, 2) < "06") stop("draft mode covers steps 06 to 10 only")
  log_file <<- path_int("logs", paste0(step, ".log"))
  log_msg("---- ", step, if (pub_test) " (test windows)", if (pub_draft) " (draft)", " | R ", getRversion())
}

log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  message(line)
  if (!is.null(log_file)) cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

done_marker <- function(task, unit) path_int("done", paste0(task, "_", unit, ".done"))

is_done <- function(task, unit) file.exists(done_marker(task, unit))

# Writes the marker of a finished task, with its run time and any notes given as name = value, and logs it
mark_done <- function(task, unit, started, ...) {
  minutes <- round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
  notes <- c(minutes = minutes, ...)
  writeLines(c(format(Sys.time()), paste0(names(notes), ": ", notes)), done_marker(task, unit))
  log_msg(unit, ": ", task, " done in ", minutes, " min")
}

# ---- AEC V3 work units ------------------------------------------------------------------------------------------
# One GeoPackage per work unit: data/raw/GIS/AEC_V3/<package>/.../wNN_AEC_V3_GeoHub_Rev0.gpkg
aec_work_units <- function() {
  gpkg <- list.files(path_raw("GIS", "AEC_V3"), pattern = "^w[0-9]{2}_AEC_V3_GeoHub_Rev0[.]gpkg$",
                     recursive = TRUE, full.names = TRUE)
  if (length(gpkg) == 0) stop("no AEC V3 GeoPackages found: run step 01")
  units <- tibble(work_unit = sub("_.*", "", basename(gpkg)),               # w03
                  name      = basename(dirname(gpkg)),                      # w03_Lake_Ontario_West
                  package   = sub(".*_Package([0-9]{2})_.*", "\\1", gpkg),  # 02
                  gpkg      = gpkg)
  arrange(units, work_unit)
}

# The work units of the models (config model_units); in a test, the work units of the test windows
model_units <- function() {
  units <- aec_work_units()
  wanted <- if (pub_test) names(cfg$test_windows) else unlist(cfg$model_units)
  filter(units, work_unit %in% wanted)
}

# The work units whose landscape is built (step 02): the model units, then the units that are only predicted (config
# predict_only_units), each with the OIH packages that step 01 found for it
landscape_units <- function() {
  units <- model_units()
  if (!pub_test) {
    others <- filter(aec_work_units(), work_unit %in% unlist(cfg$predict_only_units))
    units <- bind_rows(units, others)
  }
  oih <- read_csv(path_int("lookups", "work_units.csv"), show_col_types = FALSE)
  units <- left_join(units, select(oih, work_unit, oih_packages), by = "work_unit")
  if (anyNA(units$oih_packages)) stop("work units without OIH packages in lookups/work_units.csv: run step 01")
  units
}

# The boundary and the stream lines (reaches) of a work unit
aec_layers <- function(unit) {
  units <- aec_work_units()
  gpkg <- units$gpkg[units$work_unit == unit]
  list(boundary = read_sf(gpkg, paste0(unit, "_Workunit_Boundary_SimpleGeometry")),
       reaches  = read_sf(gpkg, paste0(unit, "_Reach_SimpleGeometry_GeoHub")))
}

# The area processed for a work unit: its boundary, or in a test a square of 8 km around the unit's test reach
TEST_HALF_WIDTH_M <- 4000

unit_region <- function(unit, aec) {
  if (!pub_test) return(aec$boundary)
  test_reach <- filter(aec$reaches, ProvReachID == cfg$test_windows[[unit]])
  centre <- st_centroid(st_geometry(test_reach))
  square <- st_as_sfc(st_bbox(st_buffer(centre, TEST_HALF_WIDTH_M)))
  st_sf(geometry = st_intersection(square, st_geometry(aec$boundary)))
}

# The files of step 02 for a work unit (name: w03_Lake_Ontario_West)
unit_files <- function(name) {
  list(hydrology  = path_int("ihydro", paste0(name, ".gpkg")),
       loi        = path_int("ihydro", paste0(name, "_loi.gpkg")),
       attributes = path_int("attributes", paste0(name, ".csv")),
       pairing    = path_int("pairing", paste0(name, ".csv")))
}

# ---- OIH elevation and OLCC land cover ----------------------------------------------------------------------------
OIH_CODES <- c("SW", "SE", "NE", "NC")

# The hydro-enforced 30 m DEM of one OIH data package, read in place from its zip
oih_package_dem <- function(code) {
  zip <- path_raw("GIS", paste0("OIH-Data-Package-", code, ".zip"))
  if (!file.exists(zip)) stop("OIH package missing: run step 01")
  rast(file.path("/vsizip", normalizePath(zip, winslash = "/"), paste0("IntegratedHydrology", code), "EnforcedDEM.tif"))
}

# The share of a boundary's area with DEM cells, for each OIH package
oih_coverage <- function(boundary) {
  area <- sum(as.numeric(st_area(boundary)))
  coverage <- setNames(numeric(length(OIH_CODES)), OIH_CODES)
  for (code in OIH_CODES) {
    dem <- oih_package_dem(code)
    outline <- vect(st_transform(boundary, crs(dem)))
    if (is.null(intersect(ext(dem), ext(outline)))) next
    cells <- global(crop(dem, outline, mask = TRUE), "notNA")[[1]]
    coverage[code] <- cells * prod(res(dem)) / area
  }
  coverage
}

# The DEM of a work unit from its OIH packages ("SE+SW": the main package last, so it wins where packages overlap)
oih_dem <- function(packages) {
  codes <- strsplit(packages, "+", fixed = TRUE)[[1]]
  if (length(codes) == 1) return(oih_package_dem(codes))
  files <- character(0)
  for (code in codes) files <- c(files, sources(oih_package_dem(code)))
  vrt(files)
}

# No-data cells enclosed by elevations (gaps in the DEM) act as outlets inside a work unit. Each group of them gets
# the lowest elevation around it, so that water crosses it at that level. No-data cells connected to the edge of the
# grid (outside the work unit, the large lakes and rivers it drains to) stay no data. Groups are joined in eight
# directions, as the flow directions are.
fill_enclosed_nodata <- function(dem) {
  gaps <- patches(is.na(dem), directions = 8, zeroAsNA = TRUE)
  open <- unique(c(gaps[1, ][, 1], gaps[nrow(gaps), ][, 1], gaps[, 1][, 1], gaps[, ncol(gaps)][, 1]))
  open <- open[!is.na(open)]
  if (length(open) > 0) gaps <- classify(gaps, cbind(open, NA))
  if (global(gaps, "notNA")[1, 1] == 0) return(dem)
  around <- mask(focal(gaps, w = 3, fun = "max", na.rm = TRUE), dem)      # the cells with elevation around each gap
  lowest <- as.matrix(zonal(dem, around, "min"))
  filled <- cover(dem, classify(gaps, lowest, others = NA))
  names(filled) <- names(dem)
  filled
}

# The Ontario Land Cover Compilation v2, read in place from its zip
olcc_raster <- function() {
  zip <- normalizePath(path_raw("GIS", "OntarioLandCoverComp-v2.zip"), winslash = "/")
  rast(file.path("/vsizip", zip, "OntarioLandCoverComp-v2", "OLCC_V2_TIFF", "OLCC_V2_TIFF.tif"))
}

# ---- Pairing of AEC V3 reaches with ihydro links ----------------------------------------------------------------
# The upstream area (km2) of every ihydro link: the D8 flow accumulation at the link's outlet point, plus the outlet
# cell itself
link_upstream_area <- function(gpkg) {
  outlets <- read_sf(gpkg, "stream_links")
  accum <- rast(gpkg, "dem_accum_d8")
  cells <- extract(accum, vect(outlets))[, 2] + 1
  tibble(link_id = as.numeric(outlets$link_id), ih_uca_km2 = cells * prod(res(accum)) / 1e6)
}

# A reach as one line: the longest part of a reach made of several disconnected lines
longest_part <- function(lines) {
  lines <- st_line_merge(lines)
  for (i in which(st_geometry_type(lines) == "MULTILINESTRING")) {
    parts <- st_cast(lines[i], "LINESTRING")
    lines[i] <- parts[which.max(st_length(parts))]
  }
  st_cast(lines, "LINESTRING")
}

# Each AEC real-channel reach is sampled at 9 points from 10% to 90% of its length, and each point gets its nearest
# ihydro link. The reach's links are those that hold at least 2 of the points within 50 m (or, if none does, the
# link with the most points). A reach can follow several links (ihydro splits links at confluences that AEC does
# not); its link is the most downstream of them (the largest upstream area), whose catchment matches the reach
# outlet. "follow" is the share of the points on the reach's links.
# Classes: P1 follow >= 0.6 and upstream area within 2x of AEC's; P2 within 10x; P3 more than 10x off;
# P4 follow 0.2 to 0.6; U unpaired.
PAIR_POINTS <- 9
PAIR_TOLERANCE_M <- 50
PAIR_MIN_POINTS <- 2

pair_reaches <- function(reaches, gpkg) {
  links <- read_sf(gpkg, "stream_lines") %>% select(link_id)
  real <- reaches %>%
    filter(Network_Line_Type == "Real Channel") %>%
    select(ProvReachID, Upstream_Catchment_Area) %>%
    st_zm() %>%
    st_transform(st_crs(links))

  sample_at <- seq(0.1, 0.9, length.out = PAIR_POINTS)
  points <- st_cast(st_line_sample(longest_part(st_geometry(real)), sample = sample_at), "POINT")
  nearest <- st_nearest_feature(points, links)
  points <- tibble(reach = rep(seq_len(nrow(real)), each = PAIR_POINTS),
                   link_id = links$link_id[nearest],
                   distance = as.numeric(st_distance(points, links[nearest, ], by_element = TRUE)))

  on_link <- points %>%
    filter(distance <= PAIR_TOLERANCE_M) %>%
    count(reach, link_id, name = "points") %>%
    group_by(reach) %>%
    filter(if (any(points >= PAIR_MIN_POINTS)) points >= PAIR_MIN_POINTS else points == max(points)) %>%
    ungroup() %>%
    left_join(link_upstream_area(gpkg), by = "link_id")

  per_reach <- on_link %>%
    group_by(reach) %>%
    summarise(n_links = n(),
              follow = sum(points) / PAIR_POINTS,
              link_id = link_id[which.max(ih_uca_km2)],
              ih_uca_km2 = max(ih_uca_km2), .groups = "drop")

  pairs <- st_drop_geometry(real) %>%
    mutate(reach = row_number()) %>%
    left_join(per_reach, by = "reach") %>%
    select(-reach) %>%
    mutate(n_links = coalesce(n_links, 0L),
           follow = coalesce(follow, 0),
           log10_area_ratio = log10(ih_uca_km2 / Upstream_Catchment_Area))

  pairs %>% mutate(class = case_when(
    follow >= 0.6 & abs(log10_area_ratio) <= log10(2) ~ "P1",
    follow >= 0.6 & abs(log10_area_ratio) <= 1        ~ "P2",
    follow >= 0.6                                    ~ "P3",
    follow >= 0.2                                    ~ "P4",
    TRUE                                             ~ "U"))
}

# ---- Split points for the stream links --------------------------------------------------------------------------
# An ihydro link runs from confluence to confluence. An AEC reach can end between confluences, most often where it
# enters a waterbody, and its link then runs on below the reach. reach_end_splits() returns the downstream ends of
# those real-channel reaches (the nodes with one line in and one line out) as points, with the reach in
# split_reach, so that the links can be split there. A reach end at a confluence needs no split, and an end within
# min_distance of a confluence of the AEC lines gets none. The lines are digitized downstream.
reach_end_splits <- function(reaches, min_distance) {
  single <- longest_part(st_geometry(reaches))
  line_start <- st_coordinates(st_cast(st_line_sample(single, sample = 0), "POINT"))
  line_end <- st_coordinates(st_cast(st_line_sample(single, sample = 1), "POINT"))
  start_node <- paste(round(line_start[, 1]), round(line_start[, 2]))
  end_node <- paste(round(line_end[, 1]), round(line_end[, 2]))
  lines_at <- table(c(start_node, end_node))      # lines meeting at each node
  ends_at <- table(end_node)                      # lines ending at each node

  between <- reaches$Network_Line_Type == "Real Channel" &
    as.integer(lines_at[end_node]) == 2 & as.integer(ends_at[end_node]) == 1
  splits <- st_as_sf(tibble(split_reach = reaches$ProvReachID[between],
                            x = line_end[between, 1], y = line_end[between, 2]),
                     coords = c("x", "y"), crs = st_crs(reaches))

  nodes <- rbind(line_start, line_end)
  nodes <- nodes[as.integer(lines_at[c(start_node, end_node)]) >= 3, 1:2, drop = FALSE]
  confluences <- st_as_sf(as.data.frame(unique(nodes)), coords = c("X", "Y"), crs = st_crs(reaches))
  splits[far_from(splits, confluences, min_distance), ]
}

# The confluences of the derived streams of an ihydro GeoPackage: the stream cells that two or more stream cells
# flow into, as points (WhiteboxTools D8 pointer: 1 NE, 2 E, 4 SE, 8 S, 16 SW, 32 W, 64 NW, 128 N)
derived_confluences <- function(gpkg) {
  streams <- rast(gpkg, "dem_streams_d8")
  pointer <- rast(gpkg, "dem_d8")
  cells <- which(!is.na(values(streams)[, 1]))
  direction <- as.character(pointer[cells][, 1])
  row_step <- c(`1` = -1, `2` = 0, `4` = 1, `8` = 1, `16` = 1, `32` = 0, `64` = -1, `128` = -1)
  col_step <- c(`1` = 1, `2` = 1, `4` = 1, `8` = 0, `16` = -1, `32` = -1, `64` = -1, `128` = 0)
  at <- rowColFromCell(pointer, cells)
  below <- cellFromRowCol(pointer, at[, 1] + row_step[direction], at[, 2] + col_step[direction])
  inflows <- table(below[below %in% cells])
  joined <- as.numeric(names(inflows)[inflows >= 2])
  st_as_sf(as.data.frame(xyFromCell(pointer, joined)), coords = c("x", "y"), crs = crs(pointer))
}

# TRUE for the points at least min_distance from every point of `others`
far_from <- function(points, others, min_distance) {
  if (nrow(points) == 0 || nrow(others) == 0) return(rep(TRUE, nrow(points)))
  nearest <- others[st_nearest_feature(points, others), ]
  as.numeric(st_distance(points, nearest, by_element = TRUE)) >= min_distance
}

# ---- The model: predictors and the typical survey ---------------------------------------------------------------
# Habitat predictors: model name = AEC V3 field
HABITAT_FIELDS <- c(hb_Temperature = "Temperature_30yr_MeanJuly",
                    hb_GDDair_UpstreamCatchmentMean = "GDDair_UCAmean",
                    hb_Slope = "Slope_ReachChannel_Percent",
                    hb_BFI_RCA = "BFI_RCA",
                    hb_UCA = "Upstream_Catchment_Area")

# Land-cover predictors: the share of each class in the reach's catchment under two weightings. HAiFLS weights land
# by its flow-path distance to the stream and by the flow it gathers (land next to streams throughout the
# catchment); iFLO weights land by its flow-path distance to the reach outlet (land near the reach).
LAND_COVER_CLASSES <- c("BroadleafForest", "ConiferousForest", "MixedAgriculture", "MixedForest", "UrbanDeveloped",
                        "Water", "Wetland")
LAND_COVER_PREDICTORS <- c(paste0("nr_", LAND_COVER_CLASSES, "_HAiFLS_prop"),
                           paste0("nr_", LAND_COVER_CLASSES, "_iFLO_prop"))

# Survey predictors: the year, the day of year, and the sampled area and the effort relative to the reach's typical
# survey. Predictions are for the typical survey (relative area and effort 0) on the standard day, pooled over the
# standard years.
SURVEY_PREDICTORS <- c("survey_year", "survey_day_of_year", "survey_rel_area", "survey_rel_effort")
STANDARD_YEARS <- 2021:2025

PREDICTORS <- c("taxon", names(HABITAT_FIELDS), LAND_COVER_PREDICTORS, SURVEY_PREDICTORS)

# The typical survey of a reach: log sampled area and log effort (shock seconds per m2) predicted from these reach
# predictors by linear models. Land cover enters as the iFLO shares, which describe the conditions at the site and
# sum to 1; agriculture is left out as the reference class.
TYPICAL_SURVEY_TERMS <- c("log(hb_UCA)", "log(hb_Slope + 1e-4)", "hb_BFI_RCA", "hb_Temperature",
                          "nr_BroadleafForest_iFLO_prop", "nr_ConiferousForest_iFLO_prop",
                          "nr_MixedForest_iFLO_prop", "nr_UrbanDeveloped_iFLO_prop", "nr_Water_iFLO_prop",
                          "nr_Wetland_iFLO_prop")

# The two linear models, fitted on `surveys` (one row per survey)
fit_typical_survey <- function(surveys) {
  terms <- paste(TYPICAL_SURVEY_TERMS, collapse = " + ")
  list(area = lm(as.formula(paste("survey_log_area ~", terms)), data = surveys),
       effort = lm(as.formula(paste("survey_log_effort ~", terms)), data = surveys))
}

# Adds the typical log area and log effort of each row's reach and, for survey rows, the survey's deviation from
# them (the relative area and effort). A reach with a missing predictor gets the median of the fitted values.
add_relative_survey <- function(rows, typical) {
  area <- predict(typical$area, newdata = rows)
  area[is.na(area)] <- median(fitted(typical$area))
  effort <- predict(typical$effort, newdata = rows)
  effort[is.na(effort)] <- median(fitted(typical$effort))
  rows$typical_log_area <- area
  rows$typical_log_effort <- effort
  if ("survey_log_area" %in% names(rows)) {
    rows$survey_rel_area <- rows$survey_log_area - area
    rows$survey_rel_effort <- rows$survey_log_effort - effort
  }
  rows
}

# ---- The density model --------------------------------------------------------------------------------------------
# One lightgbmlss model (DART) for all taxa: a zero-adjusted Gamma distribution of y = density per 100 m2, with
# P(y = 0) = gate and y | y > 0 ~ Gamma(concentration, rate). P(present) = 1 - gate.

# The Python modules (conda environment of config python_env), loaded once per session; taxon_trees.py cuts the
# trees of one taxon from the model for SHAP
init_python <- function() {
  if (exists("py_modules", envir = .GlobalEnv)) return(invisible(get("py_modules", envir = .GlobalEnv)))
  reticulate::use_condaenv(cfg$python_env, required = TRUE)
  modules <- list(lss = reticulate::import("lightgbmlss.model"),
                  distributions = reticulate::import("lightgbmlss.distributions"),
                  np = reticulate::import("numpy", convert = FALSE),
                  taxon_trees = reticulate::import_from_path("taxon_trees", path = file.path(pub_dir, "R")))
  assign("py_modules", modules, envir = .GlobalEnv)
  invisible(modules)
}

# The standard day of year of the predictions (written by step 04)
standard_day <- function() {
  read_csv(path_int("model", "standard_survey.csv"), show_col_types = FALSE)$survey_day_of_year
}

# Rows set to the reach's typical survey (relative area and effort 0) on the standard day of one year
with_typical_survey <- function(rows, year) {
  rows$survey_year <- year
  rows$survey_day_of_year <- standard_day()
  rows$survey_rel_area <- 0
  rows$survey_rel_effort <- 0
  rows
}

# The training and test rows of one CV fold (in_test: the held-out survey x taxon rows of the model table). The
# typical survey is refitted on the training surveys, so that nothing derived from the held-out data reaches the fit.
fold_tables <- function(table, in_test) {
  train <- table[!in_test, ]
  test <- table[in_test, ]
  typical <- fit_typical_survey(distinct(train, SampleEventID, .keep_all = TRUE))
  list(train = add_relative_survey(train, typical),
       test = add_relative_survey(test, typical),
       typical = typical)
}

# The predictors as LightGBM sees them: the taxon is a categorical with fixed levels
model_X <- function(rows, taxa) {
  X <- as.data.frame(rows[, PREDICTORS])
  X$taxon <- factor(X$taxon, levels = taxa)
  X
}

# The predictors, the density and the weights (mean 1) of the survey x taxon rows of `table`
model_data <- function(table, taxa) {
  list(X = model_X(table, taxa),
       y = table$density_100m2,
       w = table$weight / mean(table$weight),
       rows = table)
}

lss_dataset <- function(d) {
  py <- init_python()
  py$lss$Dataset(data = reticulate::r_to_py(d$X), label = py$np$array(as.numeric(d$y)),
                 weight = py$np$array(as.numeric(d$w)))
}

# An unfitted model. The second derivatives of the loss are the expected ones (Fisher information), which keep the
# fit of the Gamma concentration stable.
new_model <- function() {
  py <- init_python()
  zero_adjusted_gamma <- py$distributions$ZAGamma$ZAGamma(stabilization = "None", response_fn = "exp",
                                                          loss_fn = "nll", hessian = "fisher")
  py$lss$LightGBMLSS(zero_adjusted_gamma)
}

# The tuned settings (step 05), ready for a fit, and the tuned number of boosting rounds
tuned_params <- function() {
  tuned <- jsonlite::read_json(path_int("tuning", "params.json"), simplifyVector = TRUE)
  params <- tuned$settings
  params$num_threads <- as.integer(cfg$compute$model_threads)
  params$seed <- as.integer(cfg$seed)
  params
}

tuned_rounds <- function() {
  jsonlite::read_json(path_int("tuning", "params.json"))$rounds
}

fit_model <- function(d, params = tuned_params(), rounds = tuned_rounds()) {
  model <- new_model()
  model$train(params, lss_dataset(d), num_boost_round = as.integer(rounds))
  model
}

# The recalibration of presence (step 06, part 0): per taxon, logit P'(present) = a + b * logit P(present), from a
# logistic regression of the out-of-sample presences of the tuning folds; NULL until step 06 has fitted it. Read once.
calibration_store <- new.env()
presence_calibration <- function() {
  if (is.null(calibration_store$table)) {
    file <- path_int("models", "presence_calibration.csv")
    if (!file.exists(file)) return(NULL)
    calibration_store$table <- read_csv(file, show_col_types = FALSE)
  }
  calibration_store$table
}

# The distribution parameters of the rows of X, from the raw scores in double precision with the response functions
# that training uses (exp + 1e-6 for concentration and rate; sigmoid + 1e-6, kept within 0.001 to 0.999, for the gate).
# calibrated: the presence recalibration applied to the gate score (when it has been fitted)
# X_py: X as Python sees it; a caller that asks several models about the same rows converts them once
model_params <- function(model, X, calibrated = TRUE, X_py = reticulate::r_to_py(X)) {
  raw <- reticulate::py_to_r(model$booster$predict(X_py, raw_score = TRUE))
  raw <- matrix(raw, nrow = nrow(X))
  raw <- sweep(raw, 2, as.numeric(reticulate::py_to_r(model$start_values)), "+")
  recalibration <- if (calibrated) presence_calibration() else NULL
  if (!is.null(recalibration)) {
    i <- match(as.character(X$taxon), recalibration$taxon)
    # the gate score is minus logit P(present)
    raw[, 3] <- -(recalibration$a[i] + recalibration$b[i] * -raw[, 3])
  }
  data.frame(concentration = exp(raw[, 1]) + 1e-6,
             rate = exp(raw[, 2]) + 1e-6,
             gate = pmin(pmax(plogis(raw[, 3]) + 1e-6, 1e-3), 1 - 1e-3))
}

# A fitted model in two forms: the lightgbmlss object (pickle) for the pipeline, and the LightGBM booster as text
# with the start values, for use without lightgbmlss
save_model_files <- function(model, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  model$save_model(file.path(folder, "density.pkl"))
  model$booster$save_model(file.path(folder, "density_booster.txt"))
  jsonlite::write_json(as.numeric(reticulate::py_to_r(model$start_values)),
                       file.path(folder, "density_start_values.json"), digits = NA)
}

load_model_file <- function(folder) {
  py <- init_python()
  py$lss$LightGBMLSS$load_model(file.path(folder, "density.pkl"))
}

# ---- Measures of fit ----------------------------------------------------------------------------------------------
# y: density per 100 m2; p: the distribution parameters (model_params); w: weights

# Weighted mean negative log-likelihood under the zero-adjusted Gamma
density_nll <- function(y, p, w = rep(1, length(y))) {
  log_lik <- ifelse(y == 0, log(p$gate),
                    log1p(-p$gate) + dgamma(y, shape = p$concentration, rate = p$rate, log = TRUE))
  -sum(w * log_lik) / sum(w)
}

# Area under the ROC curve of presence against a score (weighted Mann-Whitney; ties count half)
auc <- function(present, score, w = rep(1, length(present))) {
  o <- order(score)
  present <- present[o]
  w <- w[o]
  absent_below <- cumsum(w * !present) - w * !present / 2
  sum(w * present * absent_below) / (sum(w * present) * sum(w * !present))
}

# Calibration slope of presence: the slope of a logistic regression of presence on the logit of P(present). 1 when
# the probabilities are calibrated; above 1 when they are too close to the middle, below 1 when too extreme.
presence_slope <- function(present, p_present, w = rep(1, length(present))) {
  if (length(unique(present)) < 2) return(NA_real_)
  fit <- suppressWarnings(glm(present ~ qlogis(p_present), family = quasibinomial(), weights = w))
  unname(coef(fit)[2])
}

# The share of the caught densities (y > 0) that lie inside the central 80% of their predicted Gamma distribution
coverage_80 <- function(y, p, w = rep(1, length(y))) {
  caught <- y > 0
  if (!any(caught)) return(NA_real_)
  position <- pgamma(y[caught], shape = p$concentration[caught], rate = p$rate[caught])
  weighted.mean(position > 0.1 & position < 0.9, w[caught])
}

# Probability integral transform of the whole distribution: randomised within the zero class
density_pit <- function(y, p) {
  ifelse(y == 0, runif(length(y)) * p$gate, p$gate + (1 - p$gate) * pgamma(y, shape = p$concentration, rate = p$rate))
}

# The Spearman correlation; NA with fewer than 3 complete pairs (a rare taxon in a fold or resample)
rank_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

# Calibration of observed on predicted values, on the log or the linear scale: the least-squares slope (1 when
# calibrated; above 1 when the predictions are too compressed) and the spread ratio (SD of the predictions / SD of
# the observations)
calibration <- function(observed, predicted, scale = "log") {
  none <- c(slope = NA_real_, spread_ratio = NA_real_)
  ok <- is.finite(observed) & is.finite(predicted)
  if (scale == "log") ok <- ok & observed > 0 & predicted > 0
  if (sum(ok) < 3) return(none)
  x <- predicted[ok]
  y <- observed[ok]
  if (scale == "log") {
    x <- log(x)
    y <- log(y)
  }
  if (sd(x) == 0 || sd(y) == 0) return(none)
  c(slope = unname(coef(lm(y ~ x))[2]), spread_ratio = sd(x) / sd(y))
}

# ---- Cross-validation schemes and draws ---------------------------------------------------------------------------
# The fold assignments of step 04 that the evaluation uses (the first of each kind is kept for tuning). The fold
# models of the ensemble schemes make the maps: every sampled reach is then predicted by models that did not see it.
EVALUATION_SCHEMES <- c("fold_reach_2", "fold_reach_3", "fold_quaternary_2", "fold_quaternary_3")
ENSEMBLE_SCHEMES <- c("fold_reach_2", "fold_reach_3")
N_DRAWS <- 1000                   # joint draws of the taxa of a reach at its typical survey
if (pub_draft) {
  EVALUATION_SCHEMES <- c("fold_reach_2", "fold_quaternary_2")
  ENSEMBLE_SCHEMES <- "fold_reach_2"
  N_DRAWS <- 200
}
if (pub_test) N_DRAWS <- 100

# Draws of the density of every row (a survey x taxon or a reach x taxon) from its distribution parameters `p`:
# [row, draw] matrices of the density per m2 and of presence. Given the predictors, the taxa are drawn independently.
simulate_rows <- function(p, n_draws) {
  n <- nrow(p)
  present <- matrix(runif(n * n_draws) > p$gate, n, n_draws)
  density_100m2 <- matrix(rgamma(n * n_draws, shape = p$concentration, rate = p$rate), n, n_draws) * present
  list(density = density_100m2 / 100, present = present)
}

# Draws for the typical survey of each reach (rows: one per reach x taxon), pooled over the standard years (the draws
# split evenly across them), with P(present) averaged over the years
simulate_typical <- function(rows, model, taxa, n_draws) {
  draws_per_year <- ceiling(n_draws / length(STANDARD_YEARS))
  density <- list()
  present <- list()
  p_present <- 0
  for (year in STANDARD_YEARS) {
    p <- model_params(model, model_X(with_typical_survey(rows, year), taxa))
    draws <- simulate_rows(p, draws_per_year)
    density[[length(density) + 1]] <- draws$density
    present[[length(present) + 1]] <- draws$present
    p_present <- p_present + (1 - p$gate) / length(STANDARD_YEARS)
  }
  list(density = do.call(cbind, density), present = do.call(cbind, present), p_present = p_present)
}

QUANTILES <- c(0.05, 0.16, 0.25, 0.33, 0.5, 0.66, 0.75, 0.84, 0.95)
quantile_names <- function(prefix) paste0(prefix, "_q", sprintf("%02d", round(100 * QUANTILES)))

# Per row of a [row, draw] matrix: the quantiles over all draws, the quartiles over the draws with the taxon
# present, and the mean
summarise_draws <- function(values, present, prefix) {
  all_draws <- t(apply(values, 1, quantile, probs = QUANTILES, names = FALSE))
  colnames(all_draws) <- quantile_names(prefix)
  given_presence <- matrix(NA_real_, nrow(values), 3)
  colnames(given_presence) <- paste0(prefix, c("_present_q25", "_present_median", "_present_q75"))
  for (i in seq_len(nrow(values))) {
    present_draws <- values[i, present[i, ]]
    if (length(present_draws) > 0) given_presence[i, ] <- quantile(present_draws, c(0.25, 0.5, 0.75), names = FALSE)
  }
  out <- data.frame(all_draws, given_presence, rowMeans(values))
  names(out)[ncol(out)] <- paste0(prefix, "_mean")
  out
}

# ---- Community metrics --------------------------------------------------------------------------------------------
# The metrics of lookups/vec_metrics.csv for every draw, from the taxa of each community: a list with one
# [community, draw] matrix per metric. rows: one per taxon of each community; group: the community of each row (a
# reach, or a survey); draws: the density and presence matrices of the rows (simulate_rows), or one column of
# observed values; traits: thermal_regime, tolerance and opt_temp of each taxon.
community_values <- function(rows, draws, traits, group = rows$ProvReachID) {
  trait <- traits[match(rows$taxon, traits$taxon), ]
  density <- draws$density
  present <- draws$present * 1
  has_temp <- !is.na(trait$opt_temp)
  opt_temp <- ifelse(has_temp, trait$opt_temp, 0)
  coldwater <- trait$thermal_regime %in% "coldwater"
  tolerant <- trait$tolerance %in% "tolerant"
  intolerant <- trait$tolerance %in% "intolerant"

  # sums per community and draw
  total <- rowsum(density, group, reorder = FALSE)
  temp_sum <- rowsum(density * opt_temp, group, reorder = FALSE)
  temp_density <- rowsum(density * has_temp, group, reorder = FALSE)
  no_fish <- total == 0

  values <- list()
  values$total_density <- total
  values$sati_density <- temp_sum / temp_density
  values$sati_density[temp_density == 0] <- NA
  values$coldwater_density <- 100 * rowsum(density * coldwater, group, reorder = FALSE) / total
  values$tolerant_density <- 100 * rowsum(density * tolerant, group, reorder = FALSE) / total
  values$intolerant_density <- 100 * rowsum(density * intolerant, group, reorder = FALSE) / total
  values$coldwater_density[no_fish] <- NA
  values$tolerant_density[no_fish] <- NA
  values$intolerant_density[no_fish] <- NA
  values$total_richness <- rowsum(present, group, reorder = FALSE)
  values$tolerant_richness <- rowsum(present * tolerant, group, reorder = FALSE)
  values$intolerant_richness <- rowsum(present * intolerant, group, reorder = FALSE)
  values
}

# The metrics of the expected community [community, metric]: from P(present) p and the expected density d (fish/m2)
# of every row (a taxon of a community). trait: the traits of each row's taxon (rows of fish/taxa.csv).
#   richness     the sum of p over the taxa (all, tolerant, intolerant)
#   total        the sum of d
#   shares       100 * the sum of d over a class / the sum of d
#   WSATI-WT     the sum of d * optimum temperature / the sum of d over the taxa with an optimum temperature
expected_metrics <- function(p, d, group, trait) {
  has_temp <- !is.na(trait$opt_temp)
  opt_temp <- ifelse(has_temp, trait$opt_temp, 0)
  tolerant <- trait$tolerance %in% "tolerant"
  intolerant <- trait$tolerance %in% "intolerant"
  coldwater <- trait$thermal_regime %in% "coldwater"
  total <- rowsum(d, group, reorder = FALSE)[, 1]
  with_temp <- rowsum(d * has_temp, group, reorder = FALSE)[, 1]
  cbind(total_richness = rowsum(p, group, reorder = FALSE)[, 1],
        tolerant_richness = rowsum(p * tolerant, group, reorder = FALSE)[, 1],
        intolerant_richness = rowsum(p * intolerant, group, reorder = FALSE)[, 1],
        total_density = total,
        coldwater_density = 100 * rowsum(d * coldwater, group, reorder = FALSE)[, 1] / total,
        tolerant_density = 100 * rowsum(d * tolerant, group, reorder = FALSE)[, 1] / total,
        intolerant_density = 100 * rowsum(d * intolerant, group, reorder = FALSE)[, 1] / total,
        sati_density = rowsum(d * opt_temp, group, reorder = FALSE)[, 1] / with_temp)
}

# The share metrics are shown as the mean over the draws (their median is 0 at most reaches), the totals and the
# richness as the median
COMMUNITY_MEAN_METRICS <- c("coldwater_density", "tolerant_density", "intolerant_density")

# Per community and metric: the quantiles over the draws and the mean
community_metrics <- function(rows, draws, traits, group = rows$ProvReachID) {
  values <- community_values(rows, draws, traits, group)
  out <- list()
  for (metric in names(values)) {
    m <- values[[metric]]
    quantiles <- t(apply(m, 1, quantile, probs = QUANTILES, names = FALSE, na.rm = TRUE))
    colnames(quantiles) <- quantile_names("value")
    out[[metric]] <- data.frame(community = rownames(m), metric = metric, quantiles,
                                value_mean = rowMeans(m, na.rm = TRUE))
  }
  do.call(rbind, out)
}

# ---- SHAP ---------------------------------------------------------------------------------------------------------
# Exact TreeSHAP per taxon. The model has the taxon as a predictor, and SHAP values of the whole model would give
# part of every taxon-specific response to the taxon. The SHAP values of a taxon are therefore those of the taxon's
# own trees: the model's trees with every split on the taxon resolved to the branch the taxon follows
# (R/taxon_trees.py). They predict exactly what the model predicts for the taxon; their base value is the taxon's
# mean prediction over the training surveys, and the taxon has no contribution.

# The trees of the taxa asked for, named by taxon: cut from the model the first time a taxon is asked for, and kept
# for the last model used (the store holds on to that model, so that its identifier stays its own)
taxon_tree_store <- new.env()
taxon_boosters <- function(model, taxa) {
  key <- reticulate::py_id(model$booster)
  if (!identical(taxon_tree_store$key, key)) {
    taxon_tree_store$boosters <- list()
    taxon_tree_store$model_booster <- model$booster
    taxon_tree_store$key <- key
  }
  missing <- setdiff(taxa, names(taxon_tree_store$boosters))
  if (length(missing) > 0) {
    codes <- match(missing, unlist(model$booster$pandas_categorical)) - 1L
    taxon_tree_store$boosters[missing] <- init_python()$taxon_trees$taxon_boosters(model$booster, as.list(codes))
  }
  taxon_tree_store$boosters
}

# Exact TreeSHAP (LightGBM pred_contrib) of every row from the trees of its taxon: one [row, predictor + base] matrix
# per distribution parameter, with the start value added to the bias of LightGBM, so that each row sums to the raw
# score of that parameter. The taxon is left out: it has no contribution.
shap_by_parameter <- function(model, X) {
  taxon <- as.character(X$taxon)
  boosters <- taxon_boosters(model, unique(taxon))
  start <- as.numeric(reticulate::py_to_r(model$start_values))
  width <- ncol(X) + 1
  contributions <- matrix(NA_real_, nrow(X), length(start) * width)
  for (t in unique(taxon)) {
    rows <- which(taxon == t)
    contributions[rows, ] <- reticulate::py_to_r(
      boosters[[t]]$predict(reticulate::r_to_py(X[rows, , drop = FALSE]), pred_contrib = TRUE,
                            num_threads = as.integer(cfg$compute$model_threads)))
  }
  out <- list()
  for (j in seq_along(start)) {
    m <- contributions[, ((j - 1) * width + 1):(j * width), drop = FALSE]
    colnames(m) <- c(names(X), "base")
    m[, "base"] <- m[, "base"] + start[j]
    out[[j]] <- m[, colnames(m) != "taxon", drop = FALSE]
  }
  out
}

# The two components that are additive in SHAP: presence, the logit of P(present) (minus the gate score), and
# density, the log of the Gamma mean of the density per 100 m2 (the concentration score minus the rate score).
# calibrated: the presence recalibration is linear on the logit, so every presence contribution is multiplied by the
# taxon's slope b and the base value becomes a + b * base; the contributions still add up exactly.
shap_components <- function(model, X, calibrated = TRUE) {
  by_parameter <- shap_by_parameter(model, X)
  presence <- -by_parameter[[3]]
  recalibration <- if (calibrated) presence_calibration() else NULL
  if (!is.null(recalibration)) {
    i <- match(as.character(X$taxon), recalibration$taxon)
    presence <- presence * recalibration$b[i]
    presence[, "base"] <- presence[, "base"] + recalibration$a[i]
  }
  list(presence = presence, density = by_parameter[[1]] - by_parameter[[2]])
}

# The components at the typical survey of each row's reach, in the SHAP year
SHAP_YEAR <- 2023

shap_typical <- function(model, rows, taxa, calibrated = TRUE) {
  shap_components(model, model_X(with_typical_survey(rows, SHAP_YEAR), taxa), calibrated)
}

# ---- Responses ---------------------------------------------------------------------------------------------------
# A response is the SHAP of a predictor against its value, with the mean SHAP in bins as a line: the response figures
# and the side panels of the reach figures (step 09), and the curves of the app (step 10). The bins are on the scale
# the predictor is shown on: log, log1p, or for land-cover shares a logit scale, which spreads out the low shares most
# reaches have (shares below 0.1%, none included, sit at the left edge; shares above 99.9% at the right).
RESPONSE_BINS <- 30               # the mean SHAP line: 30 equal-count and 30 equal-width bins together
SHARE_FLOOR <- 0.001

# A share in % on the logit scale
share_logit <- function(x) qlogis(pmin(pmax(x / 100, SHARE_FLOOR), 1 - SHARE_FLOOR))

# A predictor on the scale it is shown on (shares in %)
to_shown_scale <- function(x, scale_type) {
  if (scale_type == "log") return(log10(x))
  if (scale_type == "log1p") return(log1p(x))
  if (scale_type == "percent") return(share_logit(x))
  x
}

# The bin of each value for the mean SHAP line: the breaks of equal-count bins (which follow the dense data) and of
# equal-width bins (which reach into the tails) together. Tied values share a bin.
line_bin <- function(x) {
  finite <- x[is.finite(x)]
  if (length(finite) == 0) return(rep(NA_integer_, length(x)))
  breaks <- sort(unique(c(quantile(finite, seq(0, 1, length.out = RESPONSE_BINS + 1), names = FALSE),
                          seq(min(finite), max(finite), length.out = RESPONSE_BINS + 1))))
  if (length(breaks) < 2) return(rep(1L, length(x)))
  findInterval(x, breaks, rightmost.closed = TRUE)
}

# The mean SHAP in the bins of each panel (group_columns), at the median x of the bin; bins with fewer than 5 points
# are left out. d: x (shares in %), shap and the group columns.
binned_means <- function(d, group_columns, scale_type = "linear") {
  d$shown_x <- to_shown_scale(d$x, scale_type)
  d %>%
    filter(is.finite(shown_x)) %>%
    group_by(across(all_of(group_columns))) %>%
    mutate(bin = line_bin(shown_x)) %>%
    group_by(across(all_of(c(group_columns, "bin")))) %>%
    summarise(x = median(x), shap = mean(shap), n = n(), .groups = "drop") %>%
    filter(n >= 5)
}

# Density given presence is shown only where the taxon is likely enough to be present: the maps leave the predicted
# density uncoloured at or below PRESENCE_THRESHOLD, and the density responses leave those reaches (or surveys) out of
# the mean SHAP lines. Presence keeps every reach: it responds to the predictors everywhere.
PRESENCE_THRESHOLD <- 0.1         # P(present)

# P(present) of the rows of a SHAP table from its presence rows (base value + contributions, on the logit scale), one
# row per `keys` (e.g. ProvReachID and taxon)
presence_probability <- function(shap, keys) {
  presence <- shap[shap$component == "presence", ]
  columns <- setdiff(grep("^shap_", names(presence), value = TRUE), "shap_base")
  columns <- columns[!grepl("^shap_(class|group)_", columns)]
  out <- presence[, keys, drop = FALSE]
  out$p_present <- plogis(presence$shap_base + rowSums(as.matrix(presence[, columns])))
  out
}

# ---- Land cover in words ------------------------------------------------------------------------------------------
# The reach figures, the catchment summaries and the app describe land cover in five parts (forest: the three forest
# classes). A part is "limited" at a reach where the reach has less of it than the typical survey, and "extensive"
# where it has more: the mean of the percentile ranks of its nearby (iFLO) and upstream (HAiFLS) shares among the
# surveys the models were fitted to is below one half, or not. The surveys are the reference because a contribution
# (SHAP) is measured against them; they hold more agriculture and urban land, and less forest, than the stream network.
LAND_COVER_PARTS <- list(forest = c("BroadleafForest", "ConiferousForest", "MixedForest"), wetland = "Wetland",
                         `open water` = "Water", agriculture = "MixedAgriculture", `urban land` = "UrbanDeveloped")
HUMAN_PARTS <- c("agriculture", "urban land")
# a part as it reads before "cover": "limited forest and wetland cover", "extensive urban cover"
PART_ADJECTIVES <- c(forest = "forest", wetland = "wetland", `open water` = "open-water", agriculture = "agricultural",
                     `urban land` = "urban")

# The share of a part in one weighting, for rows of reach predictors
part_share <- function(rows, part, weighting) {
  rowSums(as.matrix(rows[paste0("nr_", LAND_COVER_PARTS[[part]], "_", weighting, "_prop")]))
}

# The reference: the share of each part and weighting at every percentile of the surveys. `survey_reaches`: the reach
# predictors with one row per survey (a sampled reach counts once for each of its surveys).
cover_reference <- function(survey_reaches) {
  percentiles <- seq(0, 1, 0.01)
  out <- list()
  for (part in names(LAND_COVER_PARTS)) {
    for (weighting in c("iFLO", "HAiFLS")) {
      share <- quantile(part_share(survey_reaches, part, weighting), percentiles, names = FALSE, type = 1)
      out[[paste(part, weighting)]] <- tibble(part = part, weighting = weighting, percentile = percentiles, share = share)
    }
  }
  bind_rows(out)
}

# How much of each part rows of reach predictors have: "limited" or "extensive", as a [row, part] matrix
cover_levels <- function(rows, reference) {
  levels <- matrix("", nrow(rows), length(LAND_COVER_PARTS), dimnames = list(NULL, names(LAND_COVER_PARTS)))
  for (part in names(LAND_COVER_PARTS)) {
    rank <- 0
    for (weighting in c("iFLO", "HAiFLS")) {
      r <- reference[reference$part == part & reference$weighting == weighting, ]
      # the share of the surveys with at most this much of the part (to the percentile)
      rank <- rank + c(0, r$percentile)[findInterval(part_share(rows, part, weighting), r$share) + 1] / 2
    }
    levels[, part] <- ifelse(rank < 0.5, "limited", "extensive")
  }
  levels
}
