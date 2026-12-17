# Step 10: release --------------------------------------------------------------------------------------------------
#   1. App database   outputs/release/explorer.duckdb, the one file the app reads:
#                     - streams (the predicted reaches as simplified lines, WGS84), the rest of the network
#                       (streams_other), work-unit outlines and regions;
#                     - taxa, labels and community metric definitions;
#                     - the predictors and the typical survey of every reach;
#                     - predictions per reach x taxon and community metrics per reach, of both prediction sets
#                       (ensemble: the CV fold models; final: the final model);
#                     - observed values, and the out-of-sample values at the reach's own surveys and at its typical
#                       survey;
#                     - SHAP of every reach (final model), SHAP of the community metrics of every reach, and SHAP
#                       of the survey predictors at the surveys with the survey's P(present) (without survey or
#                       reach identifiers);
#                     - the responses to the landscape predictors (mean SHAP in bins over the reaches of the model
#                       units) and the range of each predictor, for the side panels of the reach plots;
#                     - the area of applicability, accuracy against distance, survey effects (survey planner);
#                     - the surveys of each reach as a summary: their number and the years they span;
#                     - SHAP of every sampled reach x taxon from the fold models that held the reach out, and
#                       SHAP of the community metrics of every sampled reach built from them;
#                     - the reference for "limited" and "extensive" land cover;
#                     - for the catchment summaries, the stream network of the model units: the links with the link
#                       below each, the subbasins of the links as simplified outlines (the smallest vanish at the
#                       tolerance and have none), and for every reach its link, tributary, length, AEC thermal class
#                       and watersheds;
#                     - cross-validated accuracy, PIT, legend breaks and information on the model.
#                     The surveys enter as summaries per reach (the FWIS data terms allow summaries only), and the
#                     step stops if a table has the survey identifier. One table has rows per survey: survey_shap,
#                     with the year, the day of year and the relative area and effort of each survey, its work unit
#                     and whether the taxon was caught, and with neither the survey's nor the reach's identifier.
#                     Every table is sorted by the columns the app filters on, so that DuckDB can skip most of it.
#                     The same tables as Parquet files (zstd), one per table, for use without DuckDB.
#   2. Query check    the app's typical queries, timed (they should take under 1 s each); the step stops if one of
#                     them returns no rows
#   3. Dictionary     every table and column of the database with its description; the step stops if a column has
#                     none, or if an entry of lookups/column_descriptions.csv describes no column
#   4. Land cover     one small raster of the model units for the catchment maps of the app: four covers (natural
#                     cover, agriculture, urban land, open water) in cells of 60 m
#   5. Catchment      the two catchment summaries of the manuscript for the example catchment (CATCHMENT_OUTLET),
#                     from the database: the summary for Brook Trout (CATCHMENT_TAXON) and the summary of hot spots
#                     and refugia. The summaries are the app's (app/R/catchment.R, with the land-cover wording of
#                     app/R/plots.R): their numbers, texts, tables and maps are what the app shows for the reach.
#                     This step's own are the pages (the app shows a summary as one HTML page; catchment_pages() of
#                     the same file lays it out for print) and the basemap under the maps (the app draws none). The
#                     basemap tiles are downloaded unless they are in the cache (data/raw/basemap), so this part
#                     needs the network or the cached tiles. The step stops if the app words land cover otherwise than this pipeline (the app has
#                     its own copy of the land-cover parts and of the rule for "limited" and "extensive"), or if it
#                     makes no summaries of the reach; the database, its Parquet files and the dictionary are complete
#                     by then.
#   6. Checksums      md5 of the outputs and of the main files of the pipeline, the code of the app among them
# Writes (outputs/release/): explorer.duckdb, parquet/ (one file per table, with schema.sql and load.sql),
#   meta.json, query_times.csv, data_dictionary.csv, land_cover.tif, catchment_summary_counts.csv (the numbers in
#   the texts of the two catchment summaries), checksums.csv; outputs/figures/ (the catchment summaries) and their
#   rows of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
source(file.path("R", "map_functions.R"))
start_log("10_release")
library(DBI)

EVALUATION_IN_APP <- "fold_reach_2"           # the CV scheme whose out-of-sample values the app shows
LEGEND_QUANTILES <- c(0.02, seq(0.1, 0.9, 0.1), 0.98)
SHAP_DECIMALS <- 4                            # SHAP values are stored in fixed point with this many decimals
SUBBASIN_TOLERANCE_M <- 45                    # the subbasin outlines are simplified to this tolerance
OWB_FOLDERS <- c(quaternary = "OWBQUAT", tertiary = "OWBTERT")       # Ontario Watershed Boundaries, in data/raw/GIS/OWB
# Duffins Creek above its mouth: a heavily sampled catchment under active development
CATCHMENT_OUTLET <- "R3.1449"
CATCHMENT_TAXON <- "Brook (speckled) Trout"   # the taxon of the first catchment summary
LAND_COVER_CELL_M <- 60                       # the cells of the land-cover raster of the catchment maps
LAND_COVER_CRS <- "EPSG:3161"                 # the projection of the app's catchment maps (app/R/catchment.R)
if (pub_test) CATCHMENT_OUTLET <- cfg$test_windows[[1]]              # the test windows lie elsewhere

# The database is built from nothing. The checksums that lie in the folder are removed with it, so that a run that
# stops leaves none beside a database they do not describe.
db_file <- path_out("release", "explorer.duckdb")
checksum_file <- path_out("release", "checksums.csv")
unlink(c(db_file, paste0(db_file, ".wal"), checksum_file))
if (file.exists(db_file)) stop("the database is in use (the app or another R session has it open): close it first")
con <- dbConnect(duckdb::duckdb(), db_file)

read_interim <- function(...) read_csv(path_int(...), show_col_types = FALSE, num_threads = 1, guess_max = 1e6)

# Adds rows to a table of the database; the first rows create it
append_rows <- function(table_name, d) {
  if (dbExistsTable(con, table_name)) dbAppendTable(con, table_name, d) else dbWriteTable(con, table_name, d)
}

# Appends the per-unit files of a folder to a staging table, one file at a time, with the work unit (from the file
# name) and, when given, the prediction set as columns
stage_unit_files <- function(staging_table, folder, pattern, prediction_set = NULL) {
  for (unit_file in list.files(folder, pattern = pattern, full.names = TRUE)) {
    d <- read_csv(unit_file, show_col_types = FALSE, num_threads = 1)
    d$work_unit <- sub("[_.].*", "", basename(unit_file))
    if (!is.null(prediction_set)) d$prediction_set <- prediction_set
    append_rows(staging_table, d)
  }
}

# Turns a staging table into the final table: sorted, with the given numeric columns stored as 32-bit FLOAT and the
# SHAP columns in fixed point (DECIMAL, read back as numbers; it compresses far better than FLOAT)
finish_table <- function(staging_table, final_table, sorted_by, float_columns = character(0),
                         decimal_columns = character(0)) {
  columns <- dbListFields(con, staging_table)
  quoted <- paste0("\"", columns, "\"")
  selected <- ifelse(columns %in% float_columns, paste0("CAST(", quoted, " AS FLOAT) AS ", quoted), quoted)
  selected <- ifelse(columns %in% decimal_columns,
                     paste0("CAST(", quoted, " AS DECIMAL(9, ", SHAP_DECIMALS, ")) AS ", quoted), selected)
  dbExecute(con, paste0("CREATE TABLE ", final_table, " AS SELECT ", paste(selected, collapse = ", "), " FROM ",
                        staging_table, " ORDER BY ", paste(sorted_by, collapse = ", ")))
  dbExecute(con, paste0("DROP TABLE ", staging_table))
  log_msg(final_table, ": ", dbGetQuery(con, paste0("SELECT count(*) AS n FROM ", final_table))$n, " rows")
}

# Geometries simplified to 10 m, in WGS84, as binary values
wgs84_blob <- function(geometry, tolerance = 10) {
  geometry <- st_transform(st_simplify(geometry, dTolerance = tolerance), 4326)
  blob::as_blob(unclass(st_as_binary(geometry)))
}

# ---- 1. App database ----------------------------------------------------------------------------------------------
started <- Sys.time()
applicability <- read_interim("predictions", "applicability.csv")
# link identifiers are text: a link split at the end of a reach is "8.1", "8.2"
reaches <- read_csv(path_int("model", "reach_predictors.csv"), col_types = cols(link_id = col_character()),
                    show_col_types = FALSE, num_threads = 1, guess_max = 1e6)
model_reaches <- filter(reaches, !is.na(LDI_HAiFLS_mean), in_model)       # the reaches of the model units
aec_units <- aec_work_units()
released_units <- sort(unique(applicability$work_unit))

# Streams: the real channels with predictions. The rest of the network is kept apart (streams_other), so that the app
# can draw the network without gaps: the connectors through waterbodies, and the real channels without predictors.
# The connectors along lake shores are left out.
outlines <- list()
reach_lines <- list()
for (unit in released_units) {
  gpkg <- aec_units$gpkg[aec_units$work_unit == unit]
  aec_lines <- read_sf(gpkg, paste0(unit, "_Reach_SimpleGeometry_GeoHub"))
  is_channel <- aec_lines$Network_Line_Type == "Real Channel"
  is_connector <- aec_lines$Network_Line_Type == "Virtual Connector"
  predicted <- aec_lines$ProvReachID %in% applicability$ProvReachID

  streams <- aec_lines[is_channel & predicted, ]
  reach_lines[[unit]] <- tibble(ProvReachID = streams$ProvReachID, thermal_class = streams$Thermal_Class,
                                length_km = as.numeric(st_length(streams)) / 1000)
  d <- data.frame(ProvReachID = streams$ProvReachID, work_unit = unit,
                  uca_km2 = reaches$hb_UCA[match(streams$ProvReachID, reaches$ProvReachID)])
  d$geometry <- wgs84_blob(st_geometry(streams))
  append_rows("stage_streams", d)

  other <- aec_lines[is_connector | (is_channel & !predicted), ]
  d <- data.frame(ProvReachID = other$ProvReachID, work_unit = unit,
                  kind = ifelse(other$Network_Line_Type == "Virtual Connector", "through a waterbody", "no predictors"))
  d$geometry <- wgs84_blob(st_geometry(other))
  append_rows("stage_other", d)

  boundary <- read_sf(gpkg, paste0(unit, "_Workunit_Boundary_SimpleGeometry"))
  outlines[[unit]] <- data.frame(work_unit = unit)
  outlines[[unit]]$geometry <- wgs84_blob(st_union(st_geometry(boundary)), tolerance = 500)
}
finish_table("stage_streams", "streams", c("work_unit", "ProvReachID"))
finish_table("stage_other", "streams_other", c("work_unit", "ProvReachID"))
dbWriteTable(con, "unit_outlines", bind_rows(outlines))

regions <- aec_units %>%
  filter(work_unit %in% released_units) %>%
  transmute(work_unit, name, package, model_unit = work_unit %in% unlist(cfg$model_units))
dbWriteTable(con, "regions", regions)

# Taxa with their names as in the manuscript, labels and community metric definitions (the lookups taxon_names,
# labels and community_lookup are those of figure_functions.R)
taxa <- read_interim("fish", "taxa.csv") %>%
  filter(modelled) %>%
  mutate(name = coalesce(taxon_names$name[match(taxon, taxon_names$taxon)], taxon),
         scientific = taxon_names$scientific[match(taxon, taxon_names$taxon)])
dbWriteTable(con, "taxa", taxa)
dbWriteTable(con, "labels", labels)
dbWriteTable(con, "community_metrics", community_lookup)

# The landscape predictors and the typical survey of every reach. The land-cover shares keep their double precision:
# the app tells "limited" from "extensive" land cover by them, against the reference (table cover_reference), as the
# reach figures do from the same numbers, and a share that lies on a percentile of the reference must stay on it.
landscape <- c(names(HABITAT_FIELDS), LAND_COVER_PREDICTORS)
predictors <- reaches %>%
  filter(!is.na(LDI_HAiFLS_mean)) %>%
  select(ProvReachID, work_unit, all_of(landscape)) %>%
  left_join(read_interim("model", "reach_typical_survey.csv"), by = "ProvReachID")
dbWriteTable(con, "stage_predictors", predictors)
finish_table("stage_predictors", "predictors", c("work_unit", "ProvReachID"),
             setdiff(names(predictors), c("ProvReachID", "work_unit", LAND_COVER_PREDICTORS)))

# Predictions per reach x taxon and community metrics per reach, of both prediction sets. The mean density given
# presence (a map layer of the app) is the mean density over all draws divided by P(present).
for (set in c("ensemble", "final")) {
  stage_unit_files("stage_predictions", path_int("predictions", set), "_taxa[.]csv$", set)
  stage_unit_files("stage_community", path_int("predictions", set), "_community[.]csv$", set)
}
dbExecute(con, "ALTER TABLE stage_predictions ADD COLUMN density_present_mean DOUBLE")
dbExecute(con, "UPDATE stage_predictions SET density_present_mean = density_mean / NULLIF(p_present, 0)")
keys <- c("ProvReachID", "taxon", "metric", "work_unit", "prediction_set")
finish_table("stage_predictions", "predictions", c("taxon", "prediction_set", "work_unit", "ProvReachID"),
             setdiff(dbListFields(con, "stage_predictions"), keys))
finish_table("stage_community", "community", c("metric", "prediction_set", "work_unit", "ProvReachID"),
             setdiff(dbListFields(con, "stage_community"), keys))

# Observed values, and the out-of-sample predictions of the sampled reaches at their own surveys and at their
# typical survey
dbWriteTable(con, "observed", read_interim("evaluation", "observed_reaches.csv"))
dbWriteTable(con, "observed_community", read_interim("evaluation", "observed_community.csv"))
for (version in c("own", "typical")) {
  oos <- read_interim("evaluation", paste0("oos_", EVALUATION_IN_APP, "_", version, ".csv"))
  dbWriteTable(con, paste0("oos_", version), arrange(oos, taxon, ProvReachID))
  oos_community <- read_interim("evaluation", paste0("oos_", EVALUATION_IN_APP, "_", version, "_community.csv"))
  dbWriteTable(con, paste0("oos_", version, "_community"), arrange(oos_community, metric, ProvReachID))
}

# The surveys of each reach as a summary: every survey matched to the reach (used in the models or not), the number
# used in the models, and the first and last survey year
surveys <- read_interim("fish", "surveys.csv") %>% filter(!is.na(ProvReachID))
# with the richness of the catch at each reach (step 03): the mean number of taxa per survey and the number of taxa
# ever caught there, over the surveys used in the models, for the modelled taxa and for all taxa of the catch
reach_surveys <- surveys %>%
  group_by(work_unit, ProvReachID) %>%
  summarise(surveys = n(), surveys_used = sum(is.na(exclusion)), first_year = min(year), last_year = max(year),
            .groups = "drop") %>%
  left_join(read_interim("fish", "reach_richness.csv"), by = "ProvReachID") %>%
  arrange(work_unit, ProvReachID)
dbWriteTable(con, "reach_surveys", reach_surveys)
log_msg("reach_surveys: ", nrow(surveys), " surveys at ", nrow(reach_surveys), " reaches")

# SHAP of every reach x taxon x component (final model)
stage_unit_files("stage_shap", path_int("shap", "all"), "[.]csv[.]gz$")
finish_table("stage_shap", "shap", c("taxon", "component", "work_unit", "ProvReachID"),
             decimal_columns = grep("^shap_", dbListFields(con, "stage_shap"), value = TRUE))

# SHAP of the community metrics of every reach x metric: the expected value, the baseline and the contributions
stage_unit_files("stage_community_shap", path_int("shap", "community"), "[.]csv[.]gz$")
finish_table("stage_community_shap", "community_shap", c("metric", "work_unit", "ProvReachID"),
             float_columns = c("value", "baseline"),
             decimal_columns = grep("^shap_", dbListFields(con, "stage_community_shap"), value = TRUE))

# The responses to the landscape predictors, for the side panels of the app's reach plots: per taxon and component,
# and per community metric, the mean SHAP of each predictor over all reaches of the model units in bins of the
# predictor (as the response figures draw it; density: over the reaches with P(present) above PRESENCE_THRESHOLD).
# position: from low (0) to high (1) between the 0.5th and the 99.5th percentile of these reaches on the predictor's
# scale (response_axes); height: the mean SHAP divided by the largest |mean SHAP| of the curve.
RESPONSE_TRIM <- c(0.005, 0.995)
response_axes <- list()
for (predictor in landscape) {
  scale_type <- display_scale(predictor)
  to_shown <- if (scale_type == "percent") 100 else 1
  shown <- to_shown_scale(to_shown * model_reaches[[predictor]], scale_type)
  limits <- quantile(shown[is.finite(shown)], RESPONSE_TRIM, names = FALSE)
  response_axes[[predictor]] <- tibble(predictor = predictor, scale = scale_type, low = limits[1], high = limits[2])
}
response_axes <- bind_rows(response_axes)

curves <- list()
key_columns <- c(shap = "taxon", community_shap = "metric")
for (shap_table in names(key_columns)) {
  key_column <- key_columns[[shap_table]]
  keys <- dbGetQuery(con, paste0("SELECT DISTINCT ", key_column, " AS key FROM ", shap_table))$key
  for (key in keys) {
    rows <- as_tibble(dbGetQuery(con, paste0("SELECT * FROM ", shap_table, " WHERE ", key_column, " = ?"),
                                 params = list(key)))
    rows <- rows[rows$ProvReachID %in% model_reaches$ProvReachID, ]
    shap_columns <- grep("^shap_", names(rows), value = TRUE)
    rows[shap_columns] <- lapply(rows[shap_columns], as.numeric)
    if (shap_table == "community_shap") rows$component <- "metric"
    # the reaches where the taxon is likely enough to be present for its density response
    likely_ids <- character(0)
    if (shap_table == "shap") {
      p_reaches <- presence_probability(rows, "ProvReachID")
      likely_ids <- p_reaches$ProvReachID[p_reaches$p_present > PRESENCE_THRESHOLD]
    }
    for (component in unique(rows$component)) {
      in_component <- rows$component == component
      if (component == "density") in_component <- in_component & rows$ProvReachID %in% likely_ids
      values <- model_reaches[match(rows$ProvReachID[in_component], model_reaches$ProvReachID), ]
      for (i in seq_len(nrow(response_axes))) {
        predictor <- response_axes$predictor[i]
        to_shown <- if (response_axes$scale[i] == "percent") 100 else 1
        d <- tibble(component = component, x = to_shown * values[[predictor]],
                    shap = rows[[paste0("shap_", predictor)]][in_component])
        means <- binned_means(filter(d, !is.na(x), !is.na(shap)), "component", response_axes$scale[i])
        position <- (to_shown_scale(means$x, response_axes$scale[i]) - response_axes$low[i]) /
          (response_axes$high[i] - response_axes$low[i])
        keep <- position >= 0 & position <= 1
        if (!any(keep)) next
        curves[[paste(shap_table, key, component, predictor)]] <- tibble(
          key = key, component = component, predictor = predictor, position = position[keep],
          height = means$shap[keep] / max(abs(means$shap[keep]), 1e-12))
      }
    }
  }
}
response_curves <- bind_rows(curves)
dbWriteTable(con, "response_curves", arrange(response_curves, key, component, predictor, position))
dbWriteTable(con, "response_axes", response_axes)
log_msg("response_curves: ", n_distinct(paste(response_curves$key, response_curves$component)), " curve sets, ",
        nrow(response_curves), " rows")

# SHAP of the survey predictors at the surveys' own conditions, with the values of these predictors and the survey's
# P(present) (for the density responses of the app; the survey and reach identifiers only join the two files)
survey_rows <- read_interim("shap", "surveys.csv.gz")
survey_shap <- survey_rows %>%
  select(SampleEventID, taxon, component, all_of(paste0("shap_", SURVEY_PREDICTORS))) %>%
  left_join(presence_probability(survey_rows, c("SampleEventID", "taxon")), by = c("SampleEventID", "taxon")) %>%
  left_join(select(read_interim("model", "model_table.csv"), SampleEventID, taxon, work_unit, present,
                   all_of(SURVEY_PREDICTORS)),
            by = c("SampleEventID", "taxon")) %>%
  select(-SampleEventID)
dbWriteTable(con, "stage_survey_shap", survey_shap)
finish_table("stage_survey_shap", "survey_shap", c("taxon", "component", "work_unit"),
             float_columns = c(SURVEY_PREDICTORS, "p_present"), decimal_columns = paste0("shap_", SURVEY_PREDICTORS))

# Applicability, accuracy and survey effects
dbWriteTable(con, "applicability", arrange(applicability, work_unit, ProvReachID))
dbWriteTable(con, "applicability_weights", read_interim("predictions", "applicability_weights.csv"))
dbWriteTable(con, "accuracy_distance", read_interim("predictions", "accuracy_distance_curve.csv"))
dbWriteTable(con, "survey_effects", read_interim("predictions", "survey_effects.csv"))
dbWriteTable(con, "cv_measures", read_interim("evaluation", "measures.csv"))
dbWriteTable(con, "pit", read_interim("evaluation", "pit.csv"))

# SHAP at the sampled reaches from the fold models that held the reach out (step 08, part 5): every taxon and
# component, and the community metrics of every reach built from them, with the work unit of the reach
unit_of <- setNames(model_reaches$work_unit, model_reaches$ProvReachID)
held_out <- read_csv(path_int("shap", "held_out", "taxa.csv.gz"), col_types = cols(models = col_integer()),
                     show_col_types = FALSE, num_threads = 1)
held_out$work_unit <- unname(unit_of[held_out$ProvReachID])
dbWriteTable(con, "stage_shap_held_out", held_out)
finish_table("stage_shap_held_out", "shap_held_out", c("taxon", "component", "work_unit", "ProvReachID"),
             decimal_columns = grep("^shap_", names(held_out), value = TRUE))
community_held_out <- read_interim("shap", "held_out", "community.csv.gz")
community_held_out$work_unit <- unname(unit_of[community_held_out$ProvReachID])
dbWriteTable(con, "stage_community_shap_held_out", community_held_out)
finish_table("stage_community_shap_held_out", "community_shap_held_out", c("metric", "work_unit", "ProvReachID"),
             float_columns = c("value", "baseline"),
             decimal_columns = grep("^shap_", names(community_held_out), value = TRUE))

# "Limited" and "extensive" land cover: the shares of the five land-cover parts at every percentile of the surveys
# the models were fitted to (a sampled reach counts once for each of its surveys)
survey_reach <- distinct(read_interim("model", "model_table.csv"), SampleEventID, ProvReachID)$ProvReachID
dbWriteTable(con, "cover_reference", cover_reference(reaches[match(survey_reach, reaches$ProvReachID), ]))

# The stream network of the model units, for the catchment summaries: every link with the link below it and its
# tributary, and its subbasin as a simplified outline in WGS84. Link identifiers are text ("8.1": a link split at the
# end of a reach) and, like the tributaries, numbered within a work unit. The smallest subbasins vanish at the
# tolerance and get no outline. Two parts of an outline that touch can come to overlap in WGS84: such an outline is
# repaired, so that every stored outline is valid.
network <- list()
for (i in which(aec_units$work_unit %in% model_reaches$work_unit)) {
  unit <- aec_units$work_unit[i]
  hydrology <- unit_files(aec_units$name[i])$hydrology
  links <- read_sf(hydrology, query = "SELECT link_id, dslink_id1, trib_id FROM stream_links_attr")
  network[[unit]] <- tibble(work_unit = unit, link_id = as.character(links$link_id),
                            downstream_link = as.character(links$dslink_id1), tributary = as.integer(links$trib_id))
  subbasins <- read_sf(hydrology, "Subbasins_poly")
  outline <- st_simplify(st_geometry(subbasins), dTolerance = SUBBASIN_TOLERANCE_M)
  kept <- !st_is_empty(outline)
  outline <- st_transform(outline[kept], 4326)
  overlapping <- !st_is_valid(outline) %in% TRUE
  if (any(overlapping)) outline[overlapping] <- st_make_valid(outline[overlapping])
  d <- data.frame(work_unit = unit, link_id = as.character(subbasins$link_id)[kept])
  d$geometry <- blob::as_blob(unclass(st_as_binary(outline)))
  append_rows("stage_subbasins", d)
}
network <- bind_rows(network)
dbWriteTable(con, "network_links", network)
finish_table("stage_subbasins", "subbasins", c("work_unit", "link_id"))

# The reaches of the model units on that network: the link each follows and its tributary, its length and thermal
# class (AEC), and the quaternary and tertiary watershed its midpoint lies in (Ontario Watershed Boundaries; the
# quaternary layer has no watersheds along much of the shores of the Great Lakes, and a reach there gets none)
reach_attributes <- model_reaches %>%
  transmute(ProvReachID, work_unit, link_id, x, y) %>%
  left_join(network, by = c("work_unit", "link_id")) %>%
  select(-downstream_link) %>%
  left_join(bind_rows(reach_lines), by = "ProvReachID")
midpoints <- st_as_sf(reach_attributes, coords = c("x", "y"),
                      crs = st_crs(aec_layers(model_reaches$work_unit[1])$boundary))
for (level in names(OWB_FOLDERS)) {
  gdb <- list.files(path_raw("GIS", "OWB", OWB_FOLDERS[[level]]), "[.]gdb$", include.dirs = TRUE, full.names = TRUE)
  watersheds <- st_transform(st_make_valid(read_sf(gdb, st_layers(gdb)$name[1])), st_crs(midpoints))
  inside <- st_intersects(midpoints, watersheds)
  watershed_row <- rep(NA_integer_, nrow(midpoints))
  for (i in which(lengths(inside) > 0)) watershed_row[i] <- inside[[i]][1]
  reach_attributes[[paste0(level, "_code")]] <- watersheds$WATERSHED_CODE[watershed_row]
  reach_attributes[[paste0(level, "_name")]] <- watersheds$WATERSHED_NAME[watershed_row]
}
dbWriteTable(con, "reach_attributes", arrange(select(reach_attributes, -x, -y), work_unit, ProvReachID))
log_msg("catchments: ", nrow(network), " links, ", nrow(reach_attributes), " reaches, ",
        sum(is.na(reach_attributes$quaternary_code)), " of them outside the quaternary watersheds")

# Legend breaks per taxon (or community metric) and map layer, from the ensemble predictions: tenths for P(present);
# otherwise the quantiles 2%, 10%, ..., 90%, 98%. A layer that is mostly zero (e.g. % Cold Water Stenotherm) gets 0
# followed by the quantiles of its positive values, and a layer of whole numbers (richness) one class per value.
legend_breaks <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0) return(numeric(0))
  if (all(values == round(values))) return(seq(min(values), max(values) + 1))
  positive <- values[values > 0]
  if (mean(values == 0) > 0.2 && length(positive) > 0) {
    return(unique(c(0, quantile(positive, LEGEND_QUANTILES, names = FALSE))))
  }
  unique(quantile(values, LEGEND_QUANTILES, names = FALSE))
}
break_rows <- list()
for (layer in c("density_present_mean", "density_mean")) {
  values <- dbGetQuery(con, paste0("SELECT taxon, ", layer, " AS value FROM predictions",
                                   " WHERE prediction_set = 'ensemble'"))
  for (taxon in unique(values$taxon)) {
    breaks <- legend_breaks(values$value[values$taxon == taxon])
    break_rows[[paste(taxon, layer)]] <- tibble(key = taxon, layer = layer, rank = seq_along(breaks), value = breaks)
  }
}
for (taxon in taxa$taxon) {
  break_rows[[paste(taxon, "p_present")]] <- tibble(key = taxon, layer = "p_present", rank = 1:11,
                                                    value = seq(0, 1, 0.1))
}
for (layer in c("value_q50", "value_mean")) {
  values <- dbGetQuery(con, paste0("SELECT metric, ", layer, " AS value FROM community",
                                   " WHERE prediction_set = 'ensemble'"))
  for (metric in unique(values$metric)) {
    breaks <- legend_breaks(values$value[values$metric == metric])
    break_rows[[paste(metric, layer)]] <- tibble(key = metric, layer = layer, rank = seq_along(breaks), value = breaks)
  }
}
dbWriteTable(con, "value_breaks", bind_rows(break_rows))

# No table may have the survey identifier
with_identifier <- dbGetQuery(con, paste("SELECT table_name FROM information_schema.columns",
                                         "WHERE column_name = 'SampleEventID'"))
if (nrow(with_identifier) > 0) {
  stop("tables with the survey identifier SampleEventID: ", paste(with_identifier$table_name, collapse = ", "))
}

# Information on the model and the run (the FWIS extract: the newest download in data/raw/fwis). The commit of the
# code is recorded when the files of this folder are tracked by git; otherwise it stays empty, and the checksums
# identify the code.
fwis_extracts <- sort(list.dirs(path_raw("fwis"), recursive = FALSE))
fwis_dir <- fwis_extracts[length(fwis_extracts)]
tuned <- jsonlite::read_json(path_int("tuning", "params.json"))
git_commit <- ""
if (Sys.which("git") != "") {
  in_folder <- c("-C", shQuote(pub_dir))
  tracked <- suppressWarnings(system2("git", c(in_folder, "ls-files", "run.R"), stdout = TRUE, stderr = FALSE))
  if (length(tracked) == 1) {
    git_commit <- system2("git", c(in_folder, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)
  }
}
meta <- list(created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             test_windows = pub_test,
             draft = pub_draft,
             r_version = as.character(getRversion()),
             git_commit = git_commit,
             fwis_extract = basename(fwis_dir),
             fish_years = paste(range(surveys$year[is.na(surveys$exclusion)]), collapse = "-"),
             aec = "AEC V3 GeoHub Rev0",
             response = "density per 100 m2, zero-adjusted Gamma (lightgbmlss, DART)",
             predictors = PREDICTORS,
             model_units = unlist(cfg$model_units),
             evaluation_in_app = EVALUATION_IN_APP,
             maps = paste0("ensemble: the fold models of ", paste(ENSEMBLE_SCHEMES, collapse = " and "),
                           " (sampled reaches by the models that did not see them); final: the final model"),
             standard_survey = "the typical survey of the reach (relative area and effort 0)",
             standard_years = STANDARD_YEARS,
             standard_day_of_year = standard_day(),
             simulation_draws = N_DRAWS,
             rounds = tuned$rounds,
             cv_nll_search = tuned$cv_nll_search,
             seed = cfg$seed)
meta_rows <- tibble(key = names(meta), value = NA_character_)
for (i in seq_along(meta)) meta_rows$value[i] <- paste(meta[[i]], collapse = ", ")
dbWriteTable(con, "meta", meta_rows)
jsonlite::write_json(meta, path_out("release", "meta.json"), auto_unbox = TRUE, pretty = TRUE)
log_msg("database: ", length(dbListTables(con)), " tables in ",
        round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " min")

# The dropped staging tables leave free blocks in the file: the tables are copied into a compact file, which takes
# its place. From here on the database is only read.
compact_file <- path_out("release", "explorer_compact.duckdb")
if (file.exists(compact_file)) file.remove(compact_file)
dbExecute(con, paste0("ATTACH '", compact_file, "' AS compact"))
dbExecute(con, "COPY FROM DATABASE explorer TO compact")
dbExecute(con, "DETACH compact")
dbExecute(con, "CHECKPOINT")
size_before <- file.size(db_file)
dbDisconnect(con, shutdown = TRUE)
file.rename(compact_file, db_file)
con <- dbConnect(duckdb::duckdb(), db_file, read_only = TRUE)
log_msg("database compacted: ", round(size_before / 1e6), " MB to ", round(file.size(db_file) / 1e6), " MB")

# The tables as Parquet files; load.sql rebuilds the database from them
parquet_dir <- path_out("release", "parquet")
unlink(parquet_dir, recursive = TRUE)
dbExecute(con, paste0("EXPORT DATABASE '", normalizePath(parquet_dir, winslash = "/", mustWork = FALSE),
                      "' (FORMAT parquet, COMPRESSION zstd)"))
# load.sql names the files with the full path of this machine: file names only, to be run from that folder
load_sql <- readLines(file.path(parquet_dir, "load.sql"))
writeLines(gsub(paste0("'", normalizePath(parquet_dir, winslash = "/"), "/"), "'", load_sql, fixed = TRUE),
           file.path(parquet_dir, "load.sql"))
parquet_files <- list.files(parquet_dir, "[.]parquet$", full.names = TRUE)
log_msg("Parquet: ", length(parquet_files), " tables, ", round(sum(file.size(parquet_files)) / 1e6), " MB")

# ---- 2. Query check -----------------------------------------------------------------------------------------------
example_taxon <- taxa$taxon[1]
example_reach <- applicability$ProvReachID[1]
example_unit <- applicability$work_unit[1]
model_unit <- model_reaches$work_unit[1]
held_out_reach <- held_out$ProvReachID[1]                 # a sampled reach
queries <- c(
  map_layer = paste0("SELECT ProvReachID, p_present, density_present_median FROM predictions WHERE taxon = '",
                     example_taxon, "' AND prediction_set = 'ensemble' AND work_unit = '", example_unit, "'"),
  map_all_units = paste0("SELECT ProvReachID, p_present FROM predictions WHERE taxon = '", example_taxon,
                         "' AND prediction_set = 'ensemble'"),
  streams_unit = paste0("SELECT * FROM streams WHERE work_unit = '", example_unit, "'"),
  reach_card = paste0("SELECT * FROM predictions WHERE ProvReachID = '", example_reach, "'"),
  reach_shap = paste0("SELECT * FROM shap WHERE ProvReachID = '", example_reach, "'"),
  response_surface = paste0("SELECT ProvReachID, shap_hb_Temperature FROM shap WHERE taxon = '", example_taxon,
                            "' AND component = 'presence'"),
  community_layer = paste0("SELECT ProvReachID, value_q50 FROM community WHERE metric = 'sati_density'",
                           " AND prediction_set = 'ensemble'"),
  community_shap_reach = paste0("SELECT * FROM community_shap WHERE ProvReachID = '", example_reach, "'"),
  community_shap_response = paste0("SELECT ProvReachID, shap_hb_Temperature FROM community_shap",
                                   " WHERE metric = 'sati_density'"),
  catchment_links = paste0("SELECT link_id, downstream_link, tributary FROM network_links WHERE work_unit = '",
                           model_unit, "'"),
  catchment_subbasins = paste0("SELECT link_id, geometry FROM subbasins WHERE work_unit = '", model_unit, "'"),
  held_out_layer = paste0("SELECT * FROM shap_held_out WHERE taxon = '", example_taxon,
                          "' AND component = 'presence' AND work_unit = '", held_out$work_unit[1], "'"),
  held_out_reach = paste0("SELECT * FROM shap_held_out WHERE ProvReachID = '", held_out_reach, "'"),
  community_held_out_reach = paste0("SELECT * FROM community_shap_held_out WHERE ProvReachID = '", held_out_reach,
                                    "'"))
query_times <- tibble(query = names(queries), sql = unname(queries), rows = NA_integer_, seconds = NA_real_)
for (i in seq_along(queries)) {
  timing <- system.time(result <- dbGetQuery(con, queries[[i]]))
  query_times$rows[i] <- nrow(result)
  query_times$seconds[i] <- round(timing[["elapsed"]], 3)
}
write_csv(query_times, path_out("release", "query_times.csv"))
without_rows <- query_times$query[query_times$rows == 0]
if (length(without_rows) > 0) stop("queries of the check that return no rows: ", paste(without_rows, collapse = ", "))
slow <- query_times$query[query_times$seconds > 1]
log_msg("query check: slowest ", max(query_times$seconds), " s",
        if (length(slow) > 0) paste0("; over 1 s: ", paste(slow, collapse = ", ")) else "; all under 1 s")

# ---- 3. Data dictionary -------------------------------------------------------------------------------------------
# Every table and column of the database. A description comes from lookups/column_descriptions.csv (an entry for the
# table first, then one for any table); the SHAP and percentile columns are described from their names and the
# predictors from lookups/labels.csv.
column_notes <- lookup("column_descriptions")

# The row of the lookup that describes a column of a table (NA: none)
note_row <- function(table_name, column) {
  noted <- which(column_notes$table %in% table_name & column_notes$column == column)
  if (length(noted) == 0) noted <- which(is.na(column_notes$table) & column_notes$column == column)
  if (length(noted) == 0) return(NA_integer_)
  noted[1]
}

# The description of a column from its name, for a column that the lookup does not list ("": the name says nothing)
named_description <- function(table_name, column) {
  if (column == "shap_base") {
    return(paste("SHAP base value of the taxon: its mean prediction over the training surveys, from its own trees",
                 "(start value + LightGBM bias); base + contributions = the component"))
  }
  if (grepl("^shap_", column)) {
    predictor <- sub("^shap_", "", column)
    i <- match(predictor, labels$name)
    to <- " to the component"
    if (table_name %in% c("community_shap", "community_shap_held_out")) {
      to <- " to the metric (Shapley value, the metric's unit)"
    }
    if (table_name == "shap_held_out") to <- paste0(to, ": the mean of the fold models that held the reach out")
    if (table_name == "community_shap_held_out") to <- paste0(to, ", from the contributions of table shap_held_out")
    return(paste0("SHAP contribution of ", if (is.na(i)) predictor else labels$label[i], to))
  }
  if (grepl("_q[0-9]{2}$", column)) {
    what <- sub("_q[0-9]{2}$", "", column)
    percentile <- as.integer(sub(".*_q", "", column))
    measured_in <- if (what == "density") "fish/m2" else "the unit of the metric"
    return(paste0(percentile, "th percentile over the simulation draws of ", what, " (", measured_in, ")"))
  }
  i <- match(column, labels$name)
  if (is.na(i)) return("")
  # a land-cover share is stored from 0 to 1 (its label gives the unit it is shown in, %)
  if (labels$scale[i] %in% "percent") return(paste0(labels$label[i], ": share of the catchment, from 0 to 1"))
  paste0(labels$label[i], if (!is.na(labels$unit[i])) paste0(" (", labels$unit[i], ")"))
}

dictionary <- list()
note_used <- rep(FALSE, nrow(column_notes))
for (table_name in dbListTables(con)) {
  columns <- dbGetQuery(con, paste0("DESCRIBE ", table_name))
  table_rows <- dbGetQuery(con, paste0("SELECT count(*) AS n FROM ", table_name))$n
  descriptions <- character(nrow(columns))
  for (j in seq_len(nrow(columns))) {
    noted <- note_row(table_name, columns$column_name[j])
    if (is.na(noted)) {
      descriptions[j] <- named_description(table_name, columns$column_name[j])
    } else {
      descriptions[j] <- column_notes$description[noted]
      note_used[noted] <- TRUE
    }
  }
  dictionary[[table_name]] <- tibble(table = table_name, rows = table_rows, column = columns$column_name,
                                     type = columns$column_type, description = descriptions)
}
dictionary <- bind_rows(dictionary)
write_csv(dictionary, path_out("release", "data_dictionary.csv"))
undescribed <- dictionary[dictionary$description == "", ]
if (nrow(undescribed) > 0) {
  stop(nrow(undescribed), " released columns have no description in lookups/column_descriptions.csv: ",
       paste(unique(paste0(undescribed$table, ".", undescribed$column)), collapse = ", "))
}
unused <- column_notes[!note_used, ]
if (nrow(unused) > 0) {
  stop(nrow(unused), " entries of lookups/column_descriptions.csv describe no column of the database: ",
       paste(paste0(coalesce(unused$table, "(any table)"), ".", unused$column), collapse = ", "))
}
log_msg("data dictionary: ", n_distinct(dictionary$table), " tables, ", nrow(dictionary), " columns")

# ---- 4. Land cover for the catchment maps -------------------------------------------------------------------------
# The land cover of the model units as one small raster beside the database: OLCC reduced to four covers (1 natural
# cover, 2 agriculture, 3 urban land, 4 open water) and to cells of LAND_COVER_CELL_M, each with the most frequent
# cover of the OLCC cells in it, in the projection of the app's catchment maps. It changes only with the land-cover
# lookup, so it is built once.
land_cover_file <- path_out("release", "land_cover.tif")
if (!file.exists(land_cover_file) || !is_done("release_land_cover", "all")) {
  started <- Sys.time()
  classes <- lookup("landcover")
  cover_number <- ifelse(classes$narrow == "MixedAgriculture", 2,
                         ifelse(classes$narrow == "UrbanDeveloped", 3, ifelse(classes$narrow == "Water", 4, 1)))
  olcc <- olcc_raster()
  temp <- tempfile("pub_")
  dir.create(temp)
  unit_rasters <- list()
  for (unit in unique(model_reaches$work_unit)) {
    # the area of a unit: its boundary (in a test run, the box around the reaches of its test window)
    unit_area <- st_union(st_geometry(aec_layers(unit)$boundary))
    if (pub_test) {
      window <- model_reaches[model_reaches$work_unit == unit, ]
      window_box <- st_bbox(c(xmin = min(window$x), ymin = min(window$y), xmax = max(window$x), ymax = max(window$y)),
                            crs = st_crs(unit_area))
      unit_area <- st_buffer(st_as_sfc(window_box), 3000)
    }
    covers <- classify(crop(olcc, vect(st_transform(unit_area, crs(olcc))), snap = "out"),
                       cbind(classes$code, cover_number), others = NA)
    unit_area <- vect(st_transform(unit_area, LAND_COVER_CRS))
    # the cells of every unit lie on one grid, so that the units fit together
    grid_edges <- LAND_COVER_CELL_M * c(floor(xmin(unit_area) / LAND_COVER_CELL_M),
                                        ceiling(xmax(unit_area) / LAND_COVER_CELL_M),
                                        floor(ymin(unit_area) / LAND_COVER_CELL_M),
                                        ceiling(ymax(unit_area) / LAND_COVER_CELL_M))
    cells <- rast(ext(grid_edges), resolution = LAND_COVER_CELL_M, crs = LAND_COVER_CRS)
    unit_rasters[[unit]] <- mask(project(covers, cells, method = "mode"), unit_area,
                                 filename = file.path(temp, paste0(unit, ".tif")), datatype = "INT1U")
  }
  all_units <- if (length(unit_rasters) > 1) merge(sprc(unit_rasters)) else unit_rasters[[1]]
  writeRaster(all_units, land_cover_file, datatype = "INT1U", overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  unlink(temp, recursive = TRUE)
  mark_done("release_land_cover", "all", started, megabytes = round(file.size(land_cover_file) / 1e6, 1))
}

# ---- 5. Catchment summaries of the manuscript -------------------------------------------------------------------
# The functions of the app, read into an environment of their own, so that they use the app's land-cover parts and
# wording and not this pipeline's: the reach summaries (app/R/plots.R), then the catchment summaries
# (app/R/catchment.R). They read the database through `con`.
app_functions <- new.env()
sys.source(file.path("app", "R", "plots.R"), envir = app_functions)
sys.source(file.path("app", "R", "catchment.R"), envir = app_functions)
# The app's copy of the land-cover parts and of the rule for "limited" and "extensive" must say of every reach what
# this pipeline's says (R/functions.R), by which the reach figures are worded
stored_predictors <- dbReadTable(con, "predictors")
stored_reference <- dbReadTable(con, "cover_reference")
if (!identical(app_functions$LAND_COVER_PARTS, LAND_COVER_PARTS) ||
    !identical(app_functions$HUMAN_PARTS, HUMAN_PARTS) ||
    !identical(app_functions$PART_ADJECTIVES, PART_ADJECTIVES) ||
    !identical(app_functions$cover_levels(stored_predictors, stored_reference),
               cover_levels(stored_predictors, stored_reference))) {
  stop("the app (app/R/plots.R) and the pipeline (R/functions.R) describe land cover differently")
}
# the two summaries of the example catchment, with the name of each in the file of counts, its figure and its
# description in the figure index
catchment_summaries <- list(
  list(summary = app_functions$catchment_summary(con, CATCHMENT_OUTLET, CATCHMENT_TAXON, FALSE),
       name = "Brook Trout", figure = "fig_supp_catchment_summary", item = "Fig S5"),
  list(summary = app_functions$priority_summary(con, CATCHMENT_OUTLET),
       name = "hot spots and refugia", figure = "fig_supp_catchment_hot_spots", item = "Fig S6"))
for (entry in catchment_summaries) {
  if (is.null(entry$summary)) {
    stop("no catchment summary: reach ", CATCHMENT_OUTLET, " is not a reach of the model units in the database")
  }
  if (!is.null(entry$summary$declined)) {
    stop("no catchment summary of reach ", CATCHMENT_OUTLET, ": ", entry$summary$declined)
  }
}
# the numbers in the texts of the summaries, for the manuscript, and the summaries laid out as pages with the maps as
# the app draws them, over a basemap
map_area <- st_bbox(st_buffer(catchment_summaries[[1]]$summary$outline, 800))
basemap <- basemap_layer(map_area)
counts <- list()
figure_rows <- list()
for (entry in catchment_summaries) {
  summary_counts <- unlist(entry$summary$counts)
  counts[[entry$name]] <- tibble(summary = entry$name, measure = names(summary_counts),
                                 value = unname(summary_counts))
  summary_maps <- app_functions$catchment_maps(entry$summary, base = basemap, land_cover = land_cover_file)
  summary_pages <- app_functions$catchment_pages(entry$summary, summary_maps)
  figure_rows[[entry$name]] <- save_pages(
    summary_pages, entry$figure, PAGE_WIDTH_IN, PAGE_HEIGHT_IN, entry$item,
    paste0(entry$summary$title, " (", length(summary_pages), " pages): the numbers, texts, tables and maps of the ",
           "app's summary of the reach, laid out as pages over a basemap by step 10"), raster = FALSE)
  log_msg("catchment summary of ", entry$name, ": ",
          paste(names(summary_counts), signif(summary_counts, 4), collapse = ", "))
}
write_csv(bind_rows(counts), path_out("release", "catchment_summary_counts.csv"))
write_figure_index(figure_rows, "10")
dbDisconnect(con, shutdown = TRUE)

# ---- 6. Checksums -------------------------------------------------------------------------------------------------
# The outputs and the main files of the pipeline: the models and the tuning, the tables the models were fitted to,
# the code (the steps, and the app, which draws the catchment summary; not the compiled Python file), the settings
# and the lookups
checked <- c(list.files(outputs_dir, recursive = TRUE, full.names = TRUE),
             list.files(path_int("models"), recursive = TRUE, full.names = TRUE),
             list.files(path_int("tuning"), pattern = "[.](json|csv)$", full.names = TRUE),
             file.path(interim_dir, "model", c("model_table.csv", "reach_predictors.csv", "reach_typical_survey.csv",
                                               "folds.csv")),
             list.files(file.path(pub_dir, "R"), recursive = TRUE, full.names = TRUE),
             list.files(file.path(pub_dir, "app"), recursive = TRUE, full.names = TRUE),
             file.path(pub_dir, c("config.yml", "run.R", "setup.R", "environment.yml")),
             list.files(file.path(pub_dir, "lookups"), full.names = TRUE))
checked <- checked[file.exists(checked) & !grepl("/__pycache__/", checked)]
checked <- setdiff(checked, checksum_file)
checksums <- tibble(file = sub(paste0("^", pub_dir, "/"), "", checked),
                    bytes = file.size(checked),
                    md5 = unname(tools::md5sum(checked)))
write_csv(checksums, checksum_file)
log_msg("checksums: ", nrow(checksums), " files; database ", round(file.size(db_file) / 1e6), " MB")
log_msg("---- step 10 finished")
