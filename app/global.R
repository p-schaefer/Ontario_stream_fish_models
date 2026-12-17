# Fish landscape model explorer: settings, database connection and lookup tables shared by all sessions.
# The database is outputs/release/explorer.duckdb (built by R/10_release.R); set EXPLORER_DB to use another file,
# e.g. EXPLORER_DB=../data/draft/outputs/release/explorer.duckdb for the draft run. A deployed app carries its
# database beside it (explorer.duckdb in the folder of the app), which is used when EXPLORER_DB is not set.

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(leaflet)
})
# hexbin draws the hexagons of ggplot2's stat_summary_hex(); named here so that a deployment installs it
requireNamespace("hexbin", quietly = TRUE)

options(scipen = 999)        # numbers in labels without scientific notation
enableBookmarking(store = "url")

db_file <- Sys.getenv("EXPLORER_DB", "")
if (db_file == "" && file.exists("explorer.duckdb")) db_file <- "explorer.duckdb"
if (db_file == "") db_file <- file.path("..", "outputs", "release", "explorer.duckdb")
if (!file.exists(db_file)) stop("database not found: ", db_file, " (run R/10_release.R or set EXPLORER_DB)")
con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_file, read_only = TRUE)
onStop(function() DBI::dbDisconnect(con, shutdown = TRUE))

labels <- DBI::dbReadTable(con, "labels")
taxa <- DBI::dbReadTable(con, "taxa")
regions <- DBI::dbReadTable(con, "regions")
community_metrics <- DBI::dbReadTable(con, "community_metrics")
meta <- DBI::dbReadTable(con, "meta")
value_breaks <- DBI::dbReadTable(con, "value_breaks")
survey_effects <- DBI::dbReadTable(con, "survey_effects")
accuracy_curve <- DBI::dbReadTable(con, "accuracy_distance")

MAX_REGIONS <- 8
PRESENCE_MIN <- 0.1          # density layers: not coloured at or below this P(present)
PRESENCE_FADE <- 0.5         # their opacity just above PRESENCE_MIN; it rises to 1 at P(present) = 1
COMPONENTS <- c(presence = "Presence (logit P)", density = "Density given presence (log mean)")
# the prediction sets; the first is shown at the start
PREDICTION_SETS <- c(`Cross-validation ensemble` = "ensemble", `Final model` = "final")
GROUPS <- c("Habitat (AEC)", "Land cover (OLCC)", "Survey")
GROUP_COLOURS <- c(`Habitat (AEC)` = "#1b9e77", `Land cover (OLCC)` = "#d95f02", Survey = "#666666")
SOURCE_COLOURS <- c(`Sampled reaches` = "#1f78b4", `All reaches` = "#e66101")

# Map layers: predictions of a taxon (columns of table predictions), and how far to trust them
# (means over the simulation draws, the quantities the SHAP values of the reach report add up to)
TAXON_LAYERS <- c(`Probability of presence` = "p_present",
                  `Mean density given presence (fish/m²)` = "density_present_mean",
                  `Mean density (fish/m²)` = "density_mean")
RELIABILITY_LAYERS <- c(`Area of applicability` = "in_aoa",
                        `Expected AUC of presence (distance to the nearest survey)` = "expected_auc",
                        `Expected ρ of density (distance to the nearest survey)` = "expected_rho_density",
                        `Uncertainty of density (75th / 25th percentile)` = "density_spread")
# the layers of the page on where to trust the predictions, and the distance classes of its last layer (those of
# the evaluation by distance)
TRUST_LAYERS <- c(`Area of applicability` = "in_aoa", `Expected AUC of presence` = "expected_auc",
                  `Expected ρ of density given presence` = "expected_rho_density",
                  `Distance to the nearest sampled reach (km)` = "nearest_sample_km")
DISTANCE_BREAKS_KM <- c(0, 2, 5, 10, 20, 50, 100000)
DISTANCE_LABELS <- c("0–2", "2–5", "5–10", "10–20", "20–50", "over 50")
OBSERVED_COLUMNS <- c(p_present = "observed_present", density_present_mean = "observed_density_present",
                      density_mean = "observed_density_present")
LOG_LAYERS <- c("density_present_mean", "density_mean")
GIVEN_PRESENCE_LAYERS <- "density_present_mean"

# Predictors: the landscape predictors (reach properties), the land-cover classes with their weighting in the name
predictor_names <- labels$name[labels$type == "predictor" & labels$name != "taxon"]
predictor_labels <- labels$short_label[match(predictor_names, labels$name)]
weighting <- labels$weighting[match(predictor_names, labels$name)]
predictor_labels <- ifelse(is.na(weighting), predictor_labels, paste0(predictor_labels, " (", weighting, ")"))
predictor_choices <- setNames(predictor_names, predictor_labels)
land_cover <- labels[labels$group %in% "Land cover (OLCC)", ]
shap_predictors <- labels$name[labels$type %in% c("predictor", "survey") & labels$name != "taxon"]
# those of the model
shap_predictors <- shap_predictors[paste0("shap_", shap_predictors) %in% DBI::dbListFields(con, "shap")]

# The survey predictors (not reach properties): their SHAP at the surveys (table survey_shap), for the components
# they enter
OTHER_PREDICTORS <- list(survey_rel_area = c("presence", "density"), survey_rel_effort = c("presence", "density"),
                         survey_year = c("presence", "density"), survey_day_of_year = c("presence", "density"))
has_survey_shap <- DBI::dbExistsTable(con, "survey_shap")
if (has_survey_shap) {                                     # only the predictors the model has
  in_model <- paste0("shap_", names(OTHER_PREDICTORS)) %in% DBI::dbListFields(con, "survey_shap")
  OTHER_PREDICTORS <- OTHER_PREDICTORS[in_model]
}
other_choices <- setNames(names(OTHER_PREDICTORS), labels$short_label[match(names(OTHER_PREDICTORS), labels$name)])
has_surveys <- DBI::dbExistsTable(con, "reach_surveys")    # the surveys of each reach as a summary (map popup)
has_community_shap <- DBI::dbExistsTable(con, "community_shap")   # SHAP of the community metrics
# The responses to the landscape predictors (mean SHAP in bins over all reaches of the model units) and the range of
# each predictor on its scale: the side panels of the reach plots
has_response_curves <- DBI::dbExistsTable(con, "response_curves")
if (has_response_curves) {
  response_curves <- DBI::dbReadTable(con, "response_curves")
  response_axes <- DBI::dbReadTable(con, "response_axes")
}

# The reference for "limited" and "extensive" land cover in the reach summaries (each part and weighting in the order
# of its shares); the stream network of the catchment summaries, when the database has it, and the land-cover raster
# of their maps (land_cover.tif beside the database; NULL when it is not there)
if (!DBI::dbExistsTable(con, "cover_reference")) {
  stop("the database has no table cover_reference: rebuild it with R/10_release.R")
}
cover_reference <- DBI::dbGetQuery(con, "SELECT * FROM cover_reference ORDER BY part, weighting, share")
has_catchments <- DBI::dbExistsTable(con, "network_links")
LAND_COVER_FILE <- file.path(dirname(db_file), "land_cover.tif")
if (!file.exists(LAND_COVER_FILE)) LAND_COVER_FILE <- NULL

# taxa are chosen by their manuscript names (AFS names list); the database keeps the pipeline's labels
if (!"name" %in% names(taxa)) taxa$name <- taxa$taxon
taxon_name <- function(x) taxa$name[match(x, taxa$taxon)]
taxon_choices <- setNames(taxa$taxon, taxa$name)
metric_choices <- setNames(community_metrics$metric, paste0(community_metrics$family, " (",
                                                            tolower(community_metrics$type), ")"))
region_names <- gsub("_", " ", sub("^w[0-9]+_", "", regions$name))
region_choices <- setNames(regions$work_unit, paste(regions$work_unit, region_names))
# the work units shown when the app opens (the first model unit if the database does not have them)
first_region <- intersect(c("w03", "w04"), regions$work_unit)
if (length(first_region) == 0) first_region <- regions$work_unit[regions$model_unit][1]
