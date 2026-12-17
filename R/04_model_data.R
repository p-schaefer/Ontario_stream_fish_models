# Step 04: model data -----------------------------------------------------------------------------------------------
#   1. Reach predictors   one row per AEC V3 real-channel reach of every work unit with step 02 outputs: the AEC V3
#                         habitat attributes and the land-cover attributes of the reach's ihydro link (step 02
#                         pairing; for a reach that follows several links, the most downstream one). A land-cover
#                         class absent from a work unit is a true zero there.
#   2. Model table        one row per survey and modelled taxon (step 03) in the model units: the density per
#                         100 m2, the survey weight, the survey conditions and the reach predictors.
#   3. Typical survey     linear models of log sampled area and log effort on reach predictors, fitted on all surveys
#                         of the model table; the typical area and effort of every reach; the relative area and
#                         effort of every survey. (Steps 05 and 06 refit the models within each CV fold.)
#   4. CV folds           by random reaches and by quaternary watersheds, each with three fold assignments.
# Writes (data/interim/model/): reach_predictors.csv, model_table.csv, typical_survey_models.csv,
# reach_typical_survey.csv, standard_survey.csv, folds.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("04_model_data")

# Reaches of these pairing classes take the land cover of their link: P1 and P2 follow a link whose catchment is
# within 2 or 10 times the reach's; P4 follows a link over part of its length. Not used: P3 (catchment more than 10
# times off) and unpaired reaches.
PAIRING_CLASSES <- c("P1", "P2", "P4")
CV_FOLDS <- 10
CV_REPEATS <- 3               # fold assignments per scheme: the first for tuning, the others for evaluation

# ---- 1. Reach predictors ------------------------------------------------------------------------------------------
units <- aec_work_units()
units$in_model <- units$work_unit %in% model_units()$work_unit
reaches <- list()
for (i in seq_len(nrow(units))) {
  wu <- units$work_unit[i]
  files <- unit_files(units$name[i])
  if (!file.exists(files$pairing) || !file.exists(files$attributes)) {
    if (units$in_model[i]) stop(wu, ": step 02 output missing")
    next
  }

  channels <- aec_layers(wu)$reaches %>%
    filter(Network_Line_Type == "Real Channel") %>%
    st_zm()
  xy <- st_coordinates(st_point_on_surface(st_geometry(channels)))
  habitat <- st_drop_geometry(channels) %>%
    select(ProvReachID, all_of(HABITAT_FIELDS)) %>%
    mutate(work_unit = wu, in_model = units$in_model[i], x = xy[, 1], y = xy[, 2], .after = ProvReachID)

  pairs <- read_csv(files$pairing, show_col_types = FALSE) %>%
    select(ProvReachID, pairing_class = class, link_id, n_links, follow)
  attributes <- read_csv(files$attributes, show_col_types = FALSE) %>%
    mutate(link_id = as.numeric(link_id))
  land_cover <- pairs %>%
    filter(pairing_class %in% PAIRING_CLASSES) %>%
    inner_join(attributes, by = "link_id") %>%
    select(-pairing_class, -link_id, -n_links, -follow)

  reaches[[wu]] <- habitat %>%
    left_join(pairs, by = "ProvReachID") %>%
    left_join(land_cover, by = "ProvReachID")
  log_msg(wu, ": ", nrow(habitat), " reaches, ", nrow(land_cover), " with land cover")
}
reaches <- bind_rows(reaches)

# A class absent from a work unit has no attribute column there: a zero share for every reach with land cover under
# that weighting. A reach without attributes under a weighting (no paired link) stays missing.
ldi_columns <- grep("^LDI_.*_mean$", names(reaches), value = TRUE)
for (ldi_column in ldi_columns) {
  weighting <- sub("^LDI_(.*)_mean$", "\\1", ldi_column)
  has_weighting <- !is.na(reaches[[ldi_column]])
  for (col in grep(paste0("^nr_.*_", weighting, "_prop$"), names(reaches), value = TRUE)) {
    reaches[[col]][has_weighting & is.na(reaches[[col]])] <- 0
    reaches[[col]][!has_weighting] <- NA
  }
}
has_land_cover <- !is.na(reaches$LDI_HAiFLS_mean)
log_msg(nrow(reaches), " reaches in ", n_distinct(reaches$work_unit), " work units, ", sum(has_land_cover),
        " with land cover (pairing classes ", paste(PAIRING_CLASSES, collapse = ", "), ")")

# ---- 2. Model table -----------------------------------------------------------------------------------------------
catch <- read_csv(path_int("fish", "catch.csv"), show_col_types = FALSE)
model_reaches <- reaches$ProvReachID[has_land_cover & reaches$in_model]

# Survey weights: every reach counts once per taxon, however often it was surveyed; scaled to a mean of 1
model <- catch %>%
  filter(ProvReachID %in% model_reaches) %>%
  group_by(ProvReachID) %>%
  mutate(weight = 1 / n_distinct(SampleEventID)) %>%
  ungroup() %>%
  mutate(weight = weight / mean(weight))

# Survey conditions: year, day of year, log sampled area, log effort (shock seconds per m2)
surveys <- read_csv(path_int("fish", "surveys.csv"), show_col_types = FALSE, num_threads = 1) %>%
  transmute(SampleEventID,
            survey_year = year,
            survey_day_of_year = as.numeric(format(as.Date(date), "%j")),
            survey_log_area = log(usable_area_m2),
            survey_log_effort = log(shock_seconds / usable_area_m2))

model <- model %>%
  select(SampleEventID, ProvReachID, work_unit, year, taxon, weight, present, n_fish, density_100m2) %>%
  left_join(surveys, by = "SampleEventID") %>%
  left_join(select(reaches, -work_unit), by = "ProvReachID")

# ---- 3. Typical survey --------------------------------------------------------------------------------------------
surveys_used <- distinct(model, SampleEventID, .keep_all = TRUE)
typical <- fit_typical_survey(surveys_used)
model <- add_relative_survey(model, typical)

area_fit <- tibble(model = "log_area", term = names(coef(typical$area)), estimate = coef(typical$area),
                   r_squared = summary(typical$area)$r.squared)
effort_fit <- tibble(model = "log_effort", term = names(coef(typical$effort)), estimate = coef(typical$effort),
                     r_squared = summary(typical$effort)$r.squared)
write_csv(bind_rows(area_fit, effort_fit), path_int("model", "typical_survey_models.csv"))

reach_typical <- add_relative_survey(filter(reaches, has_land_cover), typical) %>%
  transmute(ProvReachID, typical_area_m2 = exp(typical_log_area), typical_effort_s_per_m2 = exp(typical_log_effort))
write_csv(reach_typical, path_int("model", "reach_typical_survey.csv"))
log_msg("typical survey: log area R2 ", round(area_fit$r_squared[1], 3), ", log effort R2 ",
        round(effort_fit$r_squared[1], 3), " (", nrow(surveys_used), " surveys)")

# The standard day of the predictions: the median day of year of the surveys used
median_day <- median(surveys_used$survey_day_of_year, na.rm = TRUE)
write_csv(tibble(survey_day_of_year = median_day), path_int("model", "standard_survey.csv"))
log_msg("standard survey: the typical survey of each reach on day ", median_day, ", years ",
        paste(range(STANDARD_YEARS), collapse = " to "))

# ---- 4. CV folds --------------------------------------------------------------------------------------------------
# Random reaches; and OWB quaternary watersheds (each sampled reach in the watershed nearest its midpoint), with
# whole watersheds assigned to folds
sampled <- reaches %>%
  filter(ProvReachID %in% model$ProvReachID) %>%
  select(ProvReachID, work_unit, x, y)
points <- st_as_sf(sampled, coords = c("x", "y"), crs = st_crs(aec_layers(sampled$work_unit[1])$boundary))
gdb <- list.files(path_raw("GIS", "OWB", "OWBQUAT"), "[.]gdb$", include.dirs = TRUE, full.names = TRUE)
quaternary <- read_sf(gdb, st_layers(gdb)$name[1]) %>%
  st_make_valid() %>%
  select(WATERSHED_CODE) %>%
  st_transform(st_crs(points))
sampled$quaternary <- quaternary$WATERSHED_CODE[st_nearest_feature(points, quaternary)]

# every block (a reach or a watershed) goes to one of the folds at random
for (scheme in c("reach", "quaternary")) {
  blocks <- if (scheme == "reach") sampled$ProvReachID else sampled$quaternary
  unique_blocks <- unique(blocks)
  for (r in seq_len(CV_REPEATS)) {
    set.seed(cfg$seed + r)
    fold_of_block <- sample(rep_len(seq_len(CV_FOLDS), length(unique_blocks)))
    sampled[[paste0("fold_", scheme, "_", r)]] <- fold_of_block[match(blocks, unique_blocks)]
  }
}
write_csv(sampled, path_int("model", "folds.csv"))
log_msg("folds: ", nrow(sampled), " sampled reaches in ", n_distinct(sampled$quaternary), " quaternary watersheds")

write_csv(model, path_int("model", "model_table.csv"))
write_csv(reaches, path_int("model", "reach_predictors.csv"))
log_msg(nrow(model), " survey x taxon rows: ", n_distinct(model$SampleEventID), " surveys at ",
        n_distinct(model$ProvReachID), " reaches, ", n_distinct(model$taxon), " taxa")
log_msg("---- step 04 finished")
