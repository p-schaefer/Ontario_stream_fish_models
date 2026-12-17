# Step 09f: the numbers quoted in the text --------------------------------------------------------------------------
# Every number that the manuscript and its supplementary methods quote as a result, with the file it comes from: the
# surveys and reaches, the taxa list and the thermal classes of the surveys, distances and the area of applicability,
# the predictors, the typical-survey models, the tuning and the recalibration of presence, the tree shapes, accuracy,
# predictor importance and responses, the example reaches, the maps, the catchment summary, survey area and effort,
# and the software versions. The manuscript names each number {{name}}.
# Each number is kept as it was computed (value) and as the text prints it (printed: the digits its sentence uses, a
# true minus sign, a no-break space between the thousands from 10 000 on).
# The numbers of the supporting analyses (S02, S04, S06, S07) and of the catchment summary of step 10 are read from
# their files when these are there; a file that is not there yet is named in the log and its numbers are left out,
# so this step is run again after them.
# Writes: outputs/ms_numbers.csv (name, value, printed, source)

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("09f_numbers")

WATERSHED_SCHEME <- "fold_quaternary_2"       # the watershed scheme quoted next to the scheme of the main figures
FEW_SURVEYS <- 50                 # work units with fewer surveys than this
LARGE_RIVER_KM2 <- 3000           # the catchments of the largest rivers
FAR_KM <- 50                      # held-out reaches beyond this distance to the nearest training reach
COLDEST_CLASS <- "Cold"           # the coldest thermal class of the AEC V3
TROUTS <- c("Brook Trout", "Brown Trout", "Rainbow Trout")
LIKELY_P <- 0.5                   # likely present: a probability of presence of at least this
COLDWATER_HIGH <- 50              # a high % Cold Water Stenotherm (%)
# The responses quoted in the text: the mean SHAP over the reaches of the model units at, below or above these values
COLDEST_C <- 14
COLD_C <- 16
WARM_C <- 22
TEMPERATURE_BREAKS <- c(-Inf, 14, 16, 18, 20, 22, Inf)
TEMPERATURE_BINS <- c("14 or less", "14\u201316", "16\u201318", "18\u201320", "20\u201322", "above 22")
SMALL_KM2 <- 3
LARGE_KM2 <- 300
AREA_BREAKS <- c(-Inf, 3, 10, 30, 100, 300, Inf)
URBAN_HIGH <- 0.7                 # share of urban land in the upstream-weighted (HAiFLS) catchment
# The area of the reach figures, as step 09e draws it: the box around the sampled reaches of the quaternary watersheds
# whose sampled reaches centre within AREA_KM of those of AREA_CENTRE, widened by AREA_MARGIN_M
AREA_CENTRE <- "02HG-01"
AREA_KM <- 20
AREA_MARGIN_M <- 2000
MINUS <- "\u2212"
THOUSANDS_MARK <- "\u00a0"        # a no-break space, as in the tables of step 09g
# mean |SHAP| features of outputs/tables/shap_importance.csv, by the short name of the numbers
IMPORTANCE_FEATURES <- c(habitat = "group_Habitat (AEC)", land_cover = "group_Land cover (OLCC)",
                         survey = "group_Survey", taxon = "group_Taxon identity", catchment_area = "hb_UCA",
                         slope = "hb_Slope", temperature = "hb_Temperature", gdd = "hb_GDDair_UpstreamCatchmentMean",
                         baseflow = "hb_BFI_RCA", urban = "class_Urban", wetland = "class_Wetland",
                         coniferous = "class_Coniferous forest", agriculture = "class_Agriculture",
                         year = "survey_year", rel_area = "survey_rel_area", rel_effort = "survey_rel_effort")
REACH_SETS <- c(sampled = "sampled reaches", all = "all reaches")

# ---- Helpers ------------------------------------------------------------------------------------------------------
# A number as the text prints it: `digits` decimals (significant digits if `significant`), rounded half away from
# zero as text is (round() works on the binary value, which holds 22.45 as 22.4499...), a true minus sign, a plus
# sign if `signed`, and a no-break space between the thousands from 10 000 on. Text is kept as it is.
printed_number <- function(value, digits, significant = FALSE, signed = FALSE) {
  if (length(value) != 1 || is.na(value)) return(NA_character_)
  if (!is.numeric(value)) return(as.character(value))
  decimals <- digits
  if (significant && value != 0) decimals <- max(0, digits - 1 - floor(log10(abs(value))))
  power <- 10^decimals
  rounded <- floor(abs(value) * power + 0.5 + 1e-9) / power
  mark <- if (rounded >= 10000) THOUSANDS_MARK else ""
  formatted <- formatC(rounded, format = "f", digits = decimals, big.mark = mark)
  if (rounded > 0 && value < 0) formatted <- paste0(MINUS, formatted)
  if (rounded > 0 && value > 0 && signed) formatted <- paste0("+", formatted)
  formatted
}

numbers <- list()
# adds one number with its source and the way it is printed; a number that could not be computed (no value, or
# several) is kept as NA
add_number <- function(name, value, from, digits, significant = FALSE, signed = FALSE) {
  if (length(value) != 1) value <- NA
  printed <- printed_number(value, digits, significant, signed)
  numbers[[name]] <<- tibble(name = name, value = as.character(value), printed = printed, source = from)
}

# adds several numbers that share a source and the way they are printed
add_numbers <- function(from, digits, ..., significant = FALSE, signed = FALSE) {
  values <- list(...)
  for (name in names(values)) add_number(name, values[[name]], from, digits, significant, signed)
}

# whether a file of a supporting analysis or of another step is there; if not, the log says so and the numbers that
# come from it are left out
available <- function(path) {
  if (file.exists(path)) return(TRUE)
  log_msg("not there yet: ", sub(paste0(pub_dir, "/"), "", path, fixed = TRUE), "; its numbers are left out (run ",
          "the step or supporting analysis that writes it, then this step again)")
  FALSE
}

# the lowest and the highest of values that may be missing (NA when there are none)
lowest <- function(x) if (any(!is.na(x))) min(x, na.rm = TRUE) else NA
highest <- function(x) if (any(!is.na(x))) max(x, na.rm = TRUE) else NA

# a taxon or metric name as part of the name of a number: "Brook Trout" -> "brook_trout"
name_part <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))

# one decimal for a catchment area below 100 km2, none above (4.3 km2, 348 km2)
area_digits <- function(km2) if (length(km2) == 1 && !is.na(km2) && km2 >= 100) 0 else 1

# mean |SHAP| of a feature in outputs/tables/shap_importance.csv
importance <- function(reach_set, component, feature, taxon = "all taxa") {
  shap_importance$mean_abs[shap_importance$source == reach_set & shap_importance$component == component &
                             shap_importance$feature == feature & shap_importance$taxon == taxon]
}

# a number of the catchment summaries (outputs/release/catchment_summary_counts.csv)
catchment_count <- function(summary_name, measure) {
  catchment_counts$value[catchment_counts$summary == summary_name & catchment_counts$measure == measure]
}

# a number of the summary of supporting analysis S07 (outputs/support/S07_temperature_step.csv); taxon NA: a number
# of both taxa
step_value <- function(measure, taxon = NA) {
  step_summary$value[step_summary$measure == measure & step_summary$taxon %in% taxon]
}

# a measure of the site sizes of supporting analysis S06 (outputs/support/S06_site_size.csv)
site_value <- function(measure) site_size$value[site_size$measure == measure]

# the bin of the highest mean of `values` along `x` (TEMPERATURE_BREAKS), as the text names it
peak_bin <- function(values, x) {
  means <- tapply(values, cut(x, TEMPERATURE_BREAKS, labels = TEMPERATURE_BINS), mean)
  if (all(is.na(means))) return(NA)
  names(which.max(means))
}

# ---- Surveys and reaches ------------------------------------------------------------------------------------------
model_table <- read_display(path_int("model", "model_table.csv"))
surveys <- distinct(model_table, SampleEventID, .keep_all = TRUE)
surveys_per_reach <- count(surveys, ProvReachID)$n
add_numbers("model/model_table.csv", 0,
            surveys_used = nrow(surveys),
            reaches_sampled = n_distinct(surveys$ProvReachID),
            first_year = min(surveys$year),
            last_year = max(surveys$year),
            taxa = n_distinct(model_table$taxon),
            survey_taxon_rows = nrow(model_table),
            surveys_per_reach_median = median(surveys_per_reach),
            surveys_per_reach_p90 = quantile(surveys_per_reach, 0.9, names = FALSE),
            surveys_no_effort = sum(is.na(surveys$survey_log_effort)))
add_numbers("model/model_table.csv", 2, significant = TRUE,
            reaches_repeat_pct = 100 * mean(surveys_per_reach >= 2))
for (taxon in c("Brook Trout", "Creek Chub", "White Sucker")) {
  add_number(paste0(name_part(taxon), "_pct"), 100 * mean(model_table$present[model_table$taxon == taxon]),
             "model/model_table.csv", 2, significant = TRUE)
}

all_surveys <- read_csv(path_int("fish", "surveys.csv"), show_col_types = FALSE, guess_max = 1e6)
used_surveys <- all_surveys$SampleEventID %in% surveys$SampleEventID
add_numbers("fish/surveys.csv", 0,
            osap_surveys_total = nrow(all_surveys),
            surveys_implausible_effort = sum(all_surveys$effort_implausible[used_surveys]))
add_numbers("model/standard_survey.csv", 0, standard_day = standard_day())

# the thermal guilds of the modelled taxa (Table S7)
taxa_table <- read_display(path_int("fish", "taxa.csv")) %>% filter(modelled)
add_numbers("fish/taxa.csv (thermal guild of the modelled taxa)", 0,
            taxa_coldwater = sum(taxa_table$thermal_regime == "coldwater"),
            taxa_coolwater = sum(taxa_table$thermal_regime == "coolwater"),
            taxa_warmwater = sum(taxa_table$thermal_regime == "warmwater"))

# ---- Area of applicability and distances --------------------------------------------------------------------------
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1)
applicability <- read_csv(path_int("predictions", "applicability.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(in_model_units)
applicability$catchment_km2 <- reaches$hb_UCA[match(applicability$ProvReachID, reaches$ProvReachID)]
large_rivers <- applicability$catchment_km2 >= LARGE_RIVER_KM2
sampled_catchments <- reaches$hb_UCA[reaches$ProvReachID %in% surveys$ProvReachID]
surveys_per_unit <- table(factor(surveys$work_unit, levels = unique(applicability$work_unit)))
from_applicability <- "predictions/applicability.csv, model/reach_predictors.csv"
add_numbers(from_applicability, 0,
            reaches_predicted_model_units = nrow(applicability),
            work_units_model = n_distinct(applicability$work_unit),
            work_units_few_surveys = sum(surveys_per_unit < FEW_SURVEYS),
            max_sampled_uca_km2 = max(sampled_catchments, na.rm = TRUE))
add_numbers(from_applicability, 2, significant = TRUE,
            aoa_model_units_pct = 100 * mean(applicability$in_aoa),
            aoa_large_rivers_pct = 100 * mean(applicability$in_aoa[large_rivers %in% TRUE]),
            reaches_within_5km_pct = 100 * mean(applicability$nearest_sample_km <= 5, na.rm = TRUE),
            reaches_beyond_10km_pct = 100 * mean(applicability$nearest_sample_km > 10, na.rm = TRUE),
            reaches_beyond_50km_pct = 100 * mean(applicability$nearest_sample_km > 50, na.rm = TRUE),
            reaches_beyond_evaluated_pct = 100 * mean(applicability$beyond_evaluated_distance, na.rm = TRUE))
add_numbers(from_applicability, 2,
            expected_auc_median = median(applicability$expected_auc, na.rm = TRUE),
            expected_rho_median = median(applicability$expected_rho_density, na.rm = TRUE))

# ---- Thermal classes of the AEC V3: the reaches of the study area and the surveys ---------------------------------
aec <- aec_work_units()
thermal_rows <- list()
for (unit in unique(applicability$work_unit)) {
  layer <- paste0(unit, "_Reach_SimpleGeometry_GeoHub")
  aec_attributes <- terra::vect(aec$gpkg[aec$work_unit == unit], what = "attributes",
                            query = paste0("SELECT ProvReachID, Thermal_Class FROM \"", layer, "\""))
  thermal_rows[[unit]] <- tibble(ProvReachID = aec_attributes$ProvReachID,
                                 thermal_class = aec_attributes$Thermal_Class)
}
thermal <- bind_rows(thermal_rows)
reach_class <- thermal$thermal_class[match(applicability$ProvReachID, thermal$ProvReachID)]
survey_class <- thermal$thermal_class[match(surveys$ProvReachID, thermal$ProvReachID)]
add_numbers("AEC V3 reaches (Thermal_Class), predictions/applicability.csv, model/model_table.csv", 0,
            coldest_class_reaches_pct = 100 * mean(reach_class == COLDEST_CLASS, na.rm = TRUE),
            coldest_class_surveys_pct = 100 * mean(survey_class == COLDEST_CLASS, na.rm = TRUE))

# ---- Predictors: the landscape disturbance index and the two weightings -------------------------------------------
# the LDI against urban land at the sampled reaches and against agriculture over all reaches, under both weightings;
# the two weightings of each land-cover class against each other over all reaches
sampled_reaches <- reaches[reaches$ProvReachID %in% surveys$ProvReachID, ]
unit_reaches <- reaches[reaches$ProvReachID %in% applicability$ProvReachID, ]
ldi_rho <- numeric(0)
weighting_rho <- numeric(0)
for (weighting in c("HAiFLS", "iFLO")) {
  ldi <- paste0("LDI_", weighting, "_mean")
  ldi_rho <- c(ldi_rho,
               rank_cor(sampled_reaches[[ldi]], sampled_reaches[[paste0("nr_UrbanDeveloped_", weighting, "_prop")]]),
               rank_cor(unit_reaches[[ldi]], unit_reaches[[paste0("nr_MixedAgriculture_", weighting, "_prop")]]))
}
for (cover_class in LAND_COVER_CLASSES) {
  weighting_rho[cover_class] <- rank_cor(unit_reaches[[paste0("nr_", cover_class, "_iFLO_prop")]],
                                         unit_reaches[[paste0("nr_", cover_class, "_HAiFLS_prop")]])
}
add_numbers("model/reach_predictors.csv (Spearman correlations)", 2,
            ldi_rho_min = lowest(abs(ldi_rho)), ldi_rho_max = highest(abs(ldi_rho)),
            weighting_rho_min = lowest(weighting_rho), weighting_rho_max = highest(weighting_rho))

# ---- Typical-survey models ----------------------------------------------------------------------------------------
fitted_models <- read_csv(path_int("model", "typical_survey_models.csv"), show_col_types = FALSE)
add_numbers("model/typical_survey_models.csv", 2,
            typical_area_r2 = fitted_models$r_squared[fitted_models$model == "log_area"][1],
            typical_effort_r2 = fitted_models$r_squared[fitted_models$model == "log_effort"][1])
held_out_typical <- read_csv(path_int("evaluation", "measures_typical_survey.csv"), show_col_types = FALSE) %>%
  filter(scheme == EVALUATION_SHOWN)
add_numbers(paste0("evaluation/measures_typical_survey.csv (", EVALUATION_SHOWN, ")"), 2,
            typical_area_cv_r2 = held_out_typical$r_squared[held_out_typical$variable == "area"],
            typical_effort_cv_r2 = held_out_typical$r_squared[held_out_typical$variable == "effort"])

# ---- Tuning and the recalibration of presence ---------------------------------------------------------------------
trials <- read_csv(path_int("tuning", "trials.csv"), show_col_types = FALSE)
tuned <- jsonlite::read_json(path_int("tuning", "params.json"))
add_numbers("tuning/trials.csv, tuning/params.json", 0,
            tuning_trials = sum(trials$state == "COMPLETE"),
            rounds_searched = tuned$rounds_searched,
            rounds = tuned$rounds,
            num_leaves = tuned$settings$num_leaves,
            min_data_in_leaf = tuned$settings$min_data_in_leaf)
add_numbers("tuning/params.json", 3, tuning_cv_nll = tuned$cv_nll_search)

# median calibration slope of the taxa before (raw) and after recalibration, per evaluation run
calibration_check <- read_csv(path_int("evaluation", "presence_calibration_check.csv"), show_col_types = FALSE)
for (scheme in unique(calibration_check$scheme)) {
  rows <- calibration_check[calibration_check$scheme == scheme, ]
  run <- sub("^fold_", "", scheme)
  add_number(paste0("presence_slope_raw_", run), median(rows$slope_raw, na.rm = TRUE),
             "evaluation/presence_calibration_check.csv", 2)
  add_number(paste0("presence_slope_recalibrated_", run), median(rows$slope, na.rm = TRUE),
             "evaluation/presence_calibration_check.csv", 2)
}
recalibration <- read_csv(path_int("models", "presence_calibration.csv"), show_col_types = FALSE)
add_numbers("models/presence_calibration.csv (slopes b)", 2,
            recalibration_slope_min = lowest(recalibration$b), recalibration_slope_max = highest(recalibration$b),
            recalibration_slope_median = median(recalibration$b))

# ---- Tree shapes (supporting analysis S02), at the tuned number of rounds -----------------------------------------
shape_cv_file <- path_out("support", "S02_tree_shape_cv.csv")
shape_shap_file <- path_out("support", "S02_tree_shape_shap.csv")
if (available(shape_cv_file) && available(shape_shap_file)) {
  shape_cv <- read_csv(shape_cv_file, show_col_types = FALSE) %>% filter(rounds == tuned$rounds)
  shape_shares <- read_csv(shape_shap_file, show_col_types = FALSE) %>%
    filter(rounds == tuned$rounds, component == "presence")
  for (shape in c("tuned", "shallow")) {
    cv_row <- shape_cv[shape_cv$shape == shape, ]
    shares <- shape_shares[shape_shares$shape == shape, ]
    habitat_share <- shares$share_between_taxa[shares$group == "Habitat"]
    land_cover_share <- shares$share_between_taxa[shares$group == "Land cover"]
    add_number(paste0("tree_shape_auc_", shape), cv_row$auc, "support/S02_tree_shape_cv.csv", 3)
    add_number(paste0("tree_shape_nll_", shape), cv_row$nll, "support/S02_tree_shape_cv.csv", 3)
    add_number(paste0("tree_shape_taxon_share_", shape, "_pct"),
               100 * shares$share_between_taxa[shares$group == "Taxon"], "support/S02_tree_shape_shap.csv", 0)
    add_number(paste0("tree_shape_habitat_share_", shape, "_pct"), 100 * habitat_share,
               "support/S02_tree_shape_shap.csv", 0)
    add_number(paste0("tree_shape_land_cover_share_", shape, "_pct"), 100 * land_cover_share,
               "support/S02_tree_shape_shap.csv", 0)
    add_number(paste0("tree_shape_landscape_share_", shape, "_pct"), 100 * (habitat_share + land_cover_share),
               "support/S02_tree_shape_shap.csv (habitat and land cover)", 0)
  }
}

# ---- Accuracy -----------------------------------------------------------------------------------------------------
measures <- read_display(path_int("evaluation", "measures.csv"))
shown <- filter(measures, scheme == EVALUATION_SHOWN)
median_of_taxa <- filter(shown, taxon == "median of taxa")
estimate <- filter(median_of_taxa, statistic == "estimate")
of_taxa <- filter(shown, statistic == "estimate", !taxon %in% c("all taxa", "median of taxa"))
from_measures <- paste0("evaluation/measures.csv (", EVALUATION_SHOWN, ")")
add_numbers(from_measures, 2,
            auc_taxa_median = estimate$auc,
            auc_taxa_median_ci_low = median_of_taxa$auc[median_of_taxa$statistic == "ci_low"],
            auc_taxa_median_ci_high = median_of_taxa$auc[median_of_taxa$statistic == "ci_high"],
            auc_taxa_min = lowest(of_taxa$auc),
            auc_taxa_max = highest(of_taxa$auc),
            presence_slope_taxa_median = estimate$presence_slope,
            own_rho_density_taxa_median = estimate$own_rho_density,
            own_rho_density_taxa_min = lowest(of_taxa$own_rho_density),
            own_rho_density_taxa_max = highest(of_taxa$own_rho_density),
            own_slope_density_taxa_median = estimate$own_slope_density,
            typical_rho_density_taxa_median = estimate$typical_rho_density,
            auc_rainbow_darter = of_taxa$auc[of_taxa$taxon == "Rainbow Darter"],
            auc_central_mudminnow = of_taxa$auc[of_taxa$taxon == "Central Mudminnow"],
            auc_trouts_min = lowest(of_taxa$auc[of_taxa$taxon %in% TROUTS]),
            auc_trouts_max = highest(of_taxa$auc[of_taxa$taxon %in% TROUTS]),
            auc_pumpkinseed = of_taxa$auc[of_taxa$taxon == "Pumpkinseed"],
            auc_creek_chub = of_taxa$auc[of_taxa$taxon == "Creek Chub"],
            auc_white_sucker = of_taxa$auc[of_taxa$taxon == "White Sucker"],
            own_rho_density_rainbow_darter = of_taxa$own_rho_density[of_taxa$taxon == "Rainbow Darter"],
            own_spread_density_rainbow_darter = of_taxa$own_spread_density[of_taxa$taxon == "Rainbow Darter"])
add_numbers(from_measures, 2, significant = TRUE, coverage_80_taxa_median_pct = 100 * estimate$coverage_80)

watershed <- filter(measures, scheme == WATERSHED_SCHEME, taxon == "median of taxa", statistic == "estimate")
add_numbers(paste0("evaluation/measures.csv (", WATERSHED_SCHEME, ")"), 2,
            auc_quaternary_median = watershed$auc,
            rho_quaternary_median = watershed$own_rho_density)

# the share of the held-out surveys in each tenth of the PIT histograms (median of the taxa): the lowest and the
# highest of the tenths below the top one, and the top one
pit <- read_display(path_int("evaluation", "pit.csv")) %>%
  filter(scheme == EVALUATION_SHOWN, !taxon %in% c("all taxa", "median of taxa"))
pit_tenths <- pit %>%
  group_by(bin) %>%
  summarise(share = median(share), .groups = "drop")
top_tenth <- pit_tenths$bin == highest(pit_tenths$bin)
add_numbers(paste0("evaluation/pit.csv (", EVALUATION_SHOWN, ", median of the taxa)"), 1,
            pit_tenth_min_pct = 100 * lowest(pit_tenths$share[!top_tenth]),
            pit_tenth_max_pct = 100 * highest(pit_tenths$share[!top_tenth]),
            pit_top_tenth_pct = 100 * pit_tenths$share[top_tenth])

community <- read_csv(path_int("evaluation", "measures_community.csv"), show_col_types = FALSE) %>%
  filter(scheme == EVALUATION_SHOWN, prediction == "own")
from_community <- paste0("evaluation/measures_community.csv (", EVALUATION_SHOWN, ", own surveys)")
add_numbers(from_community, 2,
            community_rho_min = lowest(community$rho),
            community_rho_max = highest(community$rho))
for (metric in community$metric) {
  add_number(paste0("community_rho_", metric), community$rho[community$metric == metric], from_community, 2)
}

# accuracy at the shortest and the longest distances to the nearest training reach, and the evaluated distance (the
# median distance of the last bin)
distance_curve <- read_csv(path_int("predictions", "accuracy_distance_curve.csv"), show_col_types = FALSE)
nearest <- distance_curve[1, ]
farthest <- distance_curve[nrow(distance_curve), ]
add_numbers("predictions/accuracy_distance_curve.csv", 2,
            auc_bin_near = nearest$auc, auc_bin_far = farthest$auc,
            rho_bin_near = nearest$typical_rho_density, rho_bin_far = farthest$typical_rho_density)
add_numbers("predictions/accuracy_distance_curve.csv", 0,
            bin_near = gsub("-", "\u2013", nearest$bin), bin_far = gsub("-", "\u2013", farthest$bin),
            evaluated_distance_km = farthest$km)

# the distances of the held-out reaches of the four evaluation runs
run_distances <- read_csv(path_int("evaluation", "run_distances.csv"), show_col_types = FALSE)
add_numbers("evaluation/run_distances.csv", 1,
            oos_reach_nearest_km = run_distances$nearest_train_km_median[run_distances$scheme == EVALUATION_SHOWN],
            oos_quaternary_nearest_km = run_distances$nearest_train_km_median[run_distances$scheme ==
                                                                                 WATERSHED_SCHEME])
distance_rows <- list()
for (scheme in run_distances$scheme) {
  held_out_distances <- read_csv(path_int("evaluation", paste0("oos_", scheme, "_distances.csv")),
                                 show_col_types = FALSE)
  distance_rows[[scheme]] <- tibble(scheme = scheme, km = held_out_distances$nearest_train_km)
}
distances <- bind_rows(distance_rows)
far_per_run <- distances %>%
  group_by(scheme) %>%
  summarise(far = sum(km > FAR_KM), .groups = "drop")
add_numbers("evaluation/oos_<scheme>_distances.csv (the four evaluation runs)", 0,
            oos_quaternary_p99_km = quantile(distances$km[distances$scheme == WATERSHED_SCHEME], 0.99, names = FALSE),
            oos_beyond_50km_reaches_max = highest(far_per_run$far),
            oos_nearest_km_max = highest(distances$km))

# ---- Community metrics of the modelled taxa against the full catch (supporting analysis S04) ----------------------
share_file <- path_int("support", "S04", "modelled_share.csv")
comparison_file <- path_int("support", "S04", "comparison.csv")
if (available(share_file) && available(comparison_file)) {
  modelled_share <- read_csv(share_file, show_col_types = FALSE)
  comparison <- read_csv(comparison_file, show_col_types = FALSE)
  add_numbers("support/S04/modelled_share.csv (median of the surveys)", 0,
              modelled_share_density_pct = 100 * median(modelled_share$density_share, na.rm = TRUE),
              modelled_share_richness_pct = 100 * median(modelled_share$richness_share, na.rm = TRUE))
  add_numbers("support/S04/comparison.csv (reaches)", 2,
              full_catch_rho_min = lowest(comparison$rho), full_catch_rho_max = highest(comparison$rho))
}

# ---- Predictor importance -----------------------------------------------------------------------------------------
shap_importance <- read_csv(path_out("tables", "shap_importance.csv"), show_col_types = FALSE)
for (component in COMPONENTS) {
  for (reach_set in names(REACH_SETS)) {
    for (short in names(IMPORTANCE_FEATURES)) {
      add_number(paste("importance", component, short, reach_set, sep = "_"),
                 importance(REACH_SETS[[reach_set]], component, IMPORTANCE_FEATURES[[short]]),
                 paste0("tables/shap_importance.csv (all taxa, ", REACH_SETS[[reach_set]], ")"), 2)
    }
  }
}
# for single taxa (presence, sampled reaches)
from_taxa <- "tables/shap_importance.csv (presence, sampled reaches)"
add_numbers(from_taxa, 2,
            importance_presence_temperature_brook_trout =
              importance("sampled reaches", "presence", "hb_Temperature", "Brook Trout"),
            importance_presence_catchment_area_rainbow_darter =
              importance("sampled reaches", "presence", "hb_UCA", "Rainbow Darter"),
            importance_presence_catchment_area_rock_bass =
              importance("sampled reaches", "presence", "hb_UCA", "Rock Bass"),
            importance_presence_taxon_creek_chub =
              importance("sampled reaches", "presence", "group_Taxon identity", "Creek Chub"),
            importance_presence_taxon_white_sucker =
              importance("sampled reaches", "presence", "group_Taxon identity", "White Sucker"))
# the share of the summed land-cover importance for presence that comes through the nearby (iFLO) shares, per taxon
# (all reaches)
weighting_shares <- shap_importance %>%
  filter(component == "presence", source == "all reaches", taxon != "all taxa",
         version %in% c("HAiFLS", "iFLO")) %>%
  group_by(taxon) %>%
  summarise(nearby = sum(mean_abs[version == "iFLO"]) / sum(mean_abs), .groups = "drop")
add_numbers("tables/shap_importance.csv (presence, all reaches, the taxa)", 0,
            nearby_share_min_pct = 100 * lowest(weighting_shares$nearby),
            nearby_share_max_pct = 100 * highest(weighting_shares$nearby))

# the community metrics: the habitat and land-cover groups (sampled reaches)
community_importance <- read_csv(path_out("tables", "shap_importance_community.csv"), show_col_types = FALSE) %>%
  filter(source == "sampled reaches")
for (metric in COMMUNITY_SHOWN) {
  rows <- community_importance[community_importance$metric == metric, ]
  add_number(paste0("community_importance_habitat_", metric), rows$mean_abs[rows$feature == "group_Habitat (AEC)"],
             "tables/shap_importance_community.csv (sampled reaches)", 2)
  add_number(paste0("community_importance_land_cover_", metric),
             rows$mean_abs[rows$feature == "group_Land cover (OLCC)"],
             "tables/shap_importance_community.csv (sampled reaches)", 2)
}

# the checks of the contributions: the taxon trees reproduce the model (the power of ten of the largest error), and
# the sampling error of the community Shapley values
additivity <- read_csv(path_int("shap", "additivity.csv"), show_col_types = FALSE)
community_checks <- read_csv(path_int("shap", "community_checks.csv"), show_col_types = FALSE)
add_numbers("shap/additivity.csv", 0, shap_reproduction_exponent = ceiling(log10(max(additivity$max_abs_error))))
add_numbers("figure_functions.R (FOCAL_METRIC), shap/community_checks.csv", 0,
            focal_metric = community_lookup$family[community_lookup$metric == FOCAL_METRIC],
            community_shap_noise_pct = 100 * max(community_checks$sampling_noise))
add_numbers("shap/community_checks.csv", 2, significant = TRUE,
            community_shap_additivity_error = max(community_checks$max_additivity_error))

# ---- Responses: the SHAP of the final model over the reaches of the model units ------------------------------------
# presence of every taxon; density of the focal taxa where the taxon is likely enough (as in the response figures)
shap_rows <- list()
for (unit_file in list.files(path_int("shap", "all"), pattern = "[.]csv[.]gz$", full.names = TRUE)) {
  unit_shap <- read_csv(unit_file, show_col_types = FALSE, num_threads = 4)
  unit_shap$taxon <- display_taxon(unit_shap$taxon)
  keep <- unit_shap$ProvReachID %in% applicability$ProvReachID &
    (unit_shap$component == "presence" | unit_shap$taxon %in% FOCAL_TAXA)
  shap_rows[[unit_file]] <- unit_shap[keep, ]
}
shap_all <- bind_rows(shap_rows)
predictor_columns <- grep("^shap_(hb|nr|survey)_", names(shap_all), value = TRUE)
shap_all$model_value <- shap_all$shap_base + rowSums(as.matrix(shap_all[, predictor_columns]))
shap_all$land_cover <- rowSums(as.matrix(shap_all[, grep("^shap_nr_", names(shap_all), value = TRUE)]))
at_reach <- match(shap_all$ProvReachID, reaches$ProvReachID)
shap_all$temperature <- reaches$hb_Temperature[at_reach]
shap_all$catchment_km2 <- reaches$hb_UCA[at_reach]
shap_all$urban_share <- reaches$nr_UrbanDeveloped_HAiFLS_prop[at_reach]
presence <- shap_all[shap_all$component == "presence", ]
density_rows <- shap_all[shap_all$component == "density", ]
presence_key <- paste(presence$ProvReachID, presence$taxon)
density_rows$p_present <- plogis(presence$model_value[match(paste(density_rows$ProvReachID, density_rows$taxon),
                                                            presence_key)])
density_rows <- density_rows[density_rows$p_present > PRESENCE_THRESHOLD, ]

# urban land: the upstream-weighted (HAiFLS) predictor, as the response figures show it
from_responses <- "shap/all (final model, presence), model/reach_predictors.csv"
for (taxon in FOCAL_TAXA) {
  rows <- presence[presence$taxon == taxon, ]
  prefix <- paste0(name_part(taxon), "_")
  coldest <- (rows$temperature <= COLDEST_C) %in% TRUE
  cold <- (rows$temperature <= COLD_C) %in% TRUE
  warm <- (rows$temperature > WARM_C) %in% TRUE
  small <- (rows$catchment_km2 <= SMALL_KM2) %in% TRUE
  large <- (rows$catchment_km2 > LARGE_KM2) %in% TRUE
  urban <- (rows$urban_share >= URBAN_HIGH) %in% TRUE
  area_means <- tapply(rows$shap_hb_UCA, cut(rows$catchment_km2, AREA_BREAKS), mean)
  add_number(paste0(prefix, "temperature_14_or_less"), mean(rows$shap_hb_Temperature[coldest]), from_responses, 1,
             signed = TRUE)
  add_number(paste0(prefix, "temperature_below_16"), mean(rows$shap_hb_Temperature[cold]), from_responses, 1,
             signed = TRUE)
  add_number(paste0(prefix, "temperature_above_22"), mean(rows$shap_hb_Temperature[warm]), from_responses, 1,
             signed = TRUE)
  add_number(paste0(prefix, "temperature_peak"), peak_bin(rows$shap_hb_Temperature, rows$temperature),
             from_responses, 0)
  add_number(paste0(prefix, "catchment_3_or_less"), mean(rows$shap_hb_UCA[small]), from_responses, 1, signed = TRUE)
  add_number(paste0(prefix, "catchment_above_300"), mean(rows$shap_hb_UCA[large]), from_responses, 1, signed = TRUE)
  add_number(paste0(prefix, "catchment_bin_min"), lowest(area_means), from_responses, 1, signed = TRUE)
  add_number(paste0(prefix, "catchment_bin_max"), highest(area_means), from_responses, 1, signed = TRUE)
  add_number(paste0(prefix, "urban_above_70"), mean(rows$shap_nr_UrbanDeveloped_HAiFLS_prop[urban]), from_responses,
             1, signed = TRUE)
}
brook_trout_density <- density_rows[density_rows$taxon == "Brook Trout", ]
small <- (brook_trout_density$catchment_km2 <= SMALL_KM2) %in% TRUE
large <- (brook_trout_density$catchment_km2 > LARGE_KM2) %in% TRUE
add_numbers("shap/all (final model, density where P(present) > PRESENCE_THRESHOLD)", 1, signed = TRUE,
            brook_trout_density_catchment_3_or_less = mean(brook_trout_density$shap_hb_UCA[small]),
            brook_trout_density_catchment_above_300 = mean(brook_trout_density$shap_hb_UCA[large]))

# land cover moves the probability of presence across 0.5 (reach x taxon): without its summed contribution the
# prediction would lie on the other side
crosses <- (presence$model_value > 0) != (presence$model_value - presence$land_cover > 0)
add_numbers("shap/all (final model, presence, every reach x taxon)", 1,
            land_cover_crosses_half_pct = 100 * mean(crosses),
            land_cover_crosses_half_brown_trout_pct = 100 * mean(crosses[presence$taxon == "Brown Trout"]))
add_numbers("shap/all (final model, presence, every reach x taxon)", 0,
            land_cover_crosses_half_central_mudminnow_pct = 100 * mean(crosses[presence$taxon == "Central Mudminnow"]))

# the habitat contribution to the presence of Brook Trout at the sampled reaches, from the final model and from the
# fold models that held the reach out, at the reaches where it was caught in at least half of the surveys and where
# it was never caught
final_sampled <- read_display(path_int("shap", "sampled.csv.gz"))
held_out <- read_display(path_int("shap", "held_out", "taxa.csv.gz"))
final_sampled <- final_sampled[final_sampled$taxon == "Brook Trout" & final_sampled$component == "presence", ]
held_out <- held_out[held_out$taxon == "Brook Trout" & held_out$component == "presence", ]
both <- intersect(final_sampled$ProvReachID, held_out$ProvReachID)
final_sampled <- final_sampled[match(both, final_sampled$ProvReachID), ]
held_out <- held_out[match(both, held_out$ProvReachID), ]
habitat_columns <- grep("^shap_hb_", names(final_sampled), value = TRUE)
final_habitat <- rowSums(as.matrix(final_sampled[, habitat_columns]))
held_out_habitat <- rowSums(as.matrix(held_out[, habitat_columns]))
brook_trout_rows <- model_table[model_table$taxon == "Brook Trout", ]
caught_share <- tapply(brook_trout_rows$present, brook_trout_rows$ProvReachID, mean)[both]
from_held_out <- "shap/sampled.csv.gz, shap/held_out/taxa.csv.gz, model/model_table.csv (Brook Trout, presence)"
add_numbers(from_held_out, 1, signed = TRUE,
            brook_trout_habitat_caught_final = mean(final_habitat[caught_share >= 0.5]),
            brook_trout_habitat_caught_held_out = mean(held_out_habitat[caught_share >= 0.5]))
add_numbers(from_held_out, 2, signed = TRUE,
            brook_trout_habitat_never_final = mean(final_habitat[caught_share == 0]),
            brook_trout_habitat_never_held_out = mean(held_out_habitat[caught_share == 0]))

# ---- What the surveys found ---------------------------------------------------------------------------------------
rainbow_darter_rows <- model_table[model_table$taxon == "Rainbow Darter", ]
rock_bass_rows <- model_table[model_table$taxon == "Rock Bass", ]
brook_trout_temperature <- brook_trout_rows$hb_Temperature
breaks <- unique(quantile(brook_trout_rows$hb_BFI_RCA, seq(0, 1, 0.2), na.rm = TRUE, names = FALSE))
baseflow_fifth <- cut(brook_trout_rows$hb_BFI_RCA, breaks, include.lowest = TRUE, labels = FALSE)
from_surveys <- "model/model_table.csv (surveys)"
add_numbers(from_surveys, 0,
            brook_trout_caught_14_16_pct =
              100 * mean(brook_trout_rows$present[brook_trout_temperature > COLDEST_C &
                                                    brook_trout_temperature <= COLD_C]),
            brook_trout_catches_above_22 = sum(brook_trout_rows$present[brook_trout_temperature > WARM_C]),
            brook_trout_caught_baseflow_lowest_pct = 100 * mean(brook_trout_rows$present[baseflow_fifth %in% 1]),
            brook_trout_caught_baseflow_highest_pct =
              100 * mean(brook_trout_rows$present[baseflow_fifth %in% highest(baseflow_fifth)]),
            rainbow_darter_caught_catchment_km2 = median(rainbow_darter_rows$hb_UCA[rainbow_darter_rows$present > 0]),
            rock_bass_caught_catchment_km2 = median(rock_bass_rows$hb_UCA[rock_bass_rows$present > 0]),
            surveys_catchment_km2 = median(surveys$hb_UCA),
            rainbow_darter_caught_peak = peak_bin(rainbow_darter_rows$present, rainbow_darter_rows$hb_Temperature))

# ---- The step of density at the warm end (supporting analysis S07) ------------------------------------------------
step_file <- path_out("support", "S07_temperature_step.csv")
if (available(step_file)) {
  step_summary <- read_csv(step_file, show_col_types = FALSE)
  add_numbers("support/S07_temperature_step.csv", 1, temperature_step_at = step_value("step at (C)"))
  add_numbers("support/S07_temperature_step.csv", 0,
              temperature_step_surveys = step_value("surveys behind the step"),
              temperature_step_reaches = step_value("reaches behind the step"))
  step_taxa <- unique(na.omit(step_summary$taxon))
  for (taxon in step_taxa) {
    add_number(paste0("temperature_step_", name_part(taxon)), step_value("step, final model", taxon),
               "support/S07_temperature_step.csv", 1, signed = TRUE)
    add_number(paste0("temperature_step_refit_", name_part(taxon)), step_value("step, refit without them", taxon),
               "support/S07_temperature_step.csv", 2, signed = TRUE)
  }
  add_numbers("support/S07_temperature_step.csv (mean of the taxa)", 1, signed = TRUE,
              temperature_step_mean = mean(step_summary$value[step_summary$measure == "step, final model"]))
}

# ---- The example reaches of the reach figures (step 09e) ----------------------------------------------------------
# the prediction of the final model (as the figures and Table S9 show it); the contributions of models that have not
# seen the reach (as the reaches were chosen and Table S9 gives them): the final model at an unsampled reach, the
# fold models that held it out at a sampled reach
examples <- read_csv(path_out("tables", "reach_examples.csv"), show_col_types = FALSE)
observed_community <- read_csv(path_int("evaluation", "observed_community.csv"), show_col_types = FALSE)
metric_name <- community_lookup$family[community_lookup$metric == FOCAL_METRIC]
example_presence <- add_shap_sums(presence[presence$taxon == "Brook Trout" &
                                             presence$ProvReachID %in% examples$ProvReachID, ])
held_out_presence <- read_display(path_int("shap", "held_out", "taxa.csv.gz"))
held_out_presence <- add_shap_sums(held_out_presence[held_out_presence$taxon == "Brook Trout" &
                                                       held_out_presence$component == "presence" &
                                                       held_out_presence$ProvReachID %in% examples$ProvReachID, ])
metric_rows <- list()
for (unit in unique(reaches$work_unit[reaches$ProvReachID %in% examples$ProvReachID])) {
  unit_community <- read_csv(path_int("shap", "community", paste0(unit, ".csv.gz")), show_col_types = FALSE)
  metric_rows[[unit]] <- unit_community[unit_community$metric == FOCAL_METRIC &
                                          unit_community$ProvReachID %in% examples$ProvReachID, ]
}
example_metric <- add_shap_sums(bind_rows(metric_rows))
held_out_metric <- read_csv(path_int("shap", "held_out", "community.csv.gz"), show_col_types = FALSE)
held_out_metric <- add_shap_sums(held_out_metric[held_out_metric$metric == FOCAL_METRIC &
                                                   held_out_metric$ProvReachID %in% examples$ProvReachID, ])
from_examples <- paste("tables/reach_examples.csv, model/reach_predictors.csv; prediction: shap/all, shap/community",
                       "(final model); contributions: shap/held_out at a sampled reach")
for (i in seq_len(nrow(examples))) {
  reach <- examples$ProvReachID[i]
  is_taxon <- examples$target[i] == "Brook Trout"
  prefix <- paste0("reach_", name_part(examples$target[i]), "_", tolower(examples$letter[i]), "_")
  reach_row <- reaches[reaches$ProvReachID == reach, ]
  add_number(paste0(prefix, "km2"), reach_row$hb_UCA, from_examples, area_digits(reach_row$hb_UCA))
  add_number(paste0(prefix, "temperature"), reach_row$hb_Temperature, from_examples, 1)
  if (is_taxon) {
    final_row <- example_presence[example_presence$ProvReachID == reach, ]
    unseen_row <- held_out_presence[held_out_presence$ProvReachID == reach, ]
    if (nrow(unseen_row) == 0) unseen_row <- final_row
    reach_surveys <- model_table[model_table$ProvReachID == reach & model_table$taxon == "Brook Trout", ]
    add_number(paste0(prefix, "surveys"), nrow(reach_surveys), from_examples, 0)
    add_number(paste0(prefix, "caught"), sum(reach_surveys$present), from_examples, 0)
    add_number(paste0(prefix, "p"), plogis(final_row$model_value), from_examples, 2)
    add_number(paste0(prefix, "agriculture_pct"), 100 * reach_row$nr_MixedAgriculture_HAiFLS_prop, from_examples, 0)
    add_number(paste0(prefix, "wetland_pct"), 100 * reach_row$nr_Wetland_HAiFLS_prop, from_examples, 0)
    for (cover_class in c("Agriculture", "Wetland", "Coniferous forest", "Mixed forest")) {
      add_number(paste0(prefix, name_part(cover_class)), unseen_row[[paste0("shap_class_", cover_class)]],
                 from_examples, 2, signed = TRUE)
    }
  } else {
    final_row <- example_metric[example_metric$ProvReachID == reach, ]
    unseen_row <- held_out_metric[held_out_metric$ProvReachID == reach, ]
    if (nrow(unseen_row) == 0) unseen_row <- final_row
    observed_row <- observed_community[observed_community$ProvReachID == reach &
                                         observed_community$metric == FOCAL_METRIC, ]
    add_number(paste0(prefix, "surveys"), if (nrow(observed_row) == 0) 0 else observed_row$surveys, from_examples, 0)
    add_number(paste0(prefix, "observed"), observed_row$observed, from_examples, 1)
    add_number(paste0(prefix, "predicted"), final_row$value, from_examples, 1)
  }
  add_number(paste0(prefix, "habitat"), unseen_row[["shap_group_Habitat (AEC)"]], from_examples, 2, signed = TRUE)
  add_number(paste0(prefix, "land_cover"), unseen_row[["shap_group_Land cover (OLCC)"]], from_examples, 2,
             signed = TRUE)
}

# the reaches of the model units that meet every condition of a kind (A to D), from the log of step 09e (its table
# holds the first of each kind only)
candidates_log <- path_int("logs", "09e_figures_reaches.log")
if (available(candidates_log)) {
  log_lines <- readLines(candidates_log, encoding = "UTF-8")
  for (target in c("Brook Trout", metric_name)) {
    counted <- grep(paste0(target, ": reaches of the model units that meet every condition"), log_lines,
                    value = TRUE, fixed = TRUE)
    kinds_text <- sub(".*of a kind: ", "", tail(counted, 1))
    for (kind in c("A", "B", "C", "D")) {
      found <- regmatches(kinds_text, regexpr(paste0(kind, " [0-9]+"), kinds_text))
      add_number(paste0("candidates_", name_part(target), "_", tolower(kind)),
                 as.numeric(sub("^[A-D] ", "", found)), "logs/09e_figures_reaches.log (candidates)", 0)
    }
  }
}

# the area of the reach figures
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE)
centres <- folds %>%
  group_by(quaternary) %>%
  summarise(x = mean(x), y = mean(y), .groups = "drop")
area_centre <- if (pub_test) names(which.max(table(folds$quaternary))) else AREA_CENTRE
centre <- centres[centres$quaternary == area_centre, ]
near_centre <- sqrt((centres$x - centre$x)^2 + (centres$y - centre$y)^2) <= 1000 * AREA_KM
area_sampled <- folds[folds$quaternary %in% centres$quaternary[near_centre], ]
add_numbers("model/folds.csv (the area of the reach figures, as step 09e draws it)", 0,
            reach_area_width_km = (diff(range(area_sampled$x)) + 2 * AREA_MARGIN_M) / 1000,
            reach_area_height_km = (diff(range(area_sampled$y)) + 2 * AREA_MARGIN_M) / 1000)

# ---- Maps: the cross-validation ensemble over the reaches of the model units --------------------------------------
ensemble <- read_unit_files(path_int("predictions", "ensemble"), "_taxa[.]csv$")
ensemble <- ensemble[ensemble$ProvReachID %in% applicability$ProvReachID, ]
at_sampled <- ensemble$ProvReachID %in% surveys$ProvReachID
for (taxon in FOCAL_TAXA) {
  rows <- ensemble$taxon == taxon
  add_number(paste0(name_part(taxon), "_likely_pct"), 100 * mean(ensemble$p_present[rows] >= LIKELY_P),
             "predictions/ensemble (all reaches)", 2, significant = TRUE)
  add_number(paste0(name_part(taxon), "_likely_sampled_pct"),
             100 * mean(ensemble$p_present[rows & at_sampled] >= LIKELY_P),
             "predictions/ensemble (sampled reaches)", 2, significant = TRUE)
}
ensemble_community <- read_unit_files(path_int("predictions", "ensemble"), "_community[.]csv$")
ensemble_community <- ensemble_community[ensemble_community$ProvReachID %in% applicability$ProvReachID, ]
focal <- ensemble_community[ensemble_community$metric == FOCAL_METRIC, ]
focal_value <- if (FOCAL_METRIC %in% COMMUNITY_MEAN_METRICS) focal$value_mean else focal$value_q50
coldwater <- ensemble_community[ensemble_community$metric == "coldwater_density", ]
add_numbers("predictions/ensemble (all reaches; the metric as mapped)", 1,
            focal_metric_median = median(focal_value, na.rm = TRUE),
            focal_metric_p10 = quantile(focal_value, 0.1, na.rm = TRUE, names = FALSE),
            focal_metric_p90 = quantile(focal_value, 0.9, na.rm = TRUE, names = FALSE))
add_numbers("predictions/ensemble (all reaches)", 2, significant = TRUE,
            coldwater_high_pct = 100 * mean(coldwater$value_mean >= COLDWATER_HIGH, na.rm = TRUE))

# ---- The catchment summaries of the example catchment (step 10) ---------------------------------------------------
counts_file <- path_out("release", "catchment_summary_counts.csv")
if (available(counts_file)) {
  catchment_counts <- read_csv(counts_file, show_col_types = FALSE)
  log_msg("catchment summary counts of ", format(file.mtime(counts_file), "%Y-%m-%d %H:%M"))
  taxon_summary <- "Brook Trout"
  priority <- "hot spots and refugia"
  from_counts <- "release/catchment_summary_counts.csv"
  # the reaches where land cover lowers Brook Trout through limited forest cover, alone or with limited wetland cover
  # (NA where the file of counts holds no counts of the land cover behind the lowered reaches)
  taxon_measures <- catchment_counts$measure[catchment_counts$summary == taxon_summary]
  limited_forest <- NA
  if (any(grepl("^lowers_", taxon_measures))) {
    stories <- grep("^lowers_limited_forest_(and_wetland_)?cover$", taxon_measures, value = TRUE)
    limited_forest <- 0
    for (story in stories) limited_forest <- limited_forest + catchment_count(taxon_summary, story)
  }
  add_numbers(from_counts, 0,
              duffins_km2 = catchment_count(taxon_summary, "outlet_km2"),
              duffins_reaches = catchment_count(taxon_summary, "reaches"),
              duffins_km = catchment_count(taxon_summary, "km"),
              duffins_surveys = catchment_count(taxon_summary, "surveys"),
              duffins_sampled = catchment_count(taxon_summary, "sampled"),
              duffins_brook_trout_likely = catchment_count(taxon_summary, "meets"),
              duffins_brook_trout_likely_km = catchment_count(taxon_summary, "meets_km"),
              duffins_brook_trout_likely_unsampled = catchment_count(taxon_summary, "unsampled_meets"),
              duffins_brook_trout_lowered = catchment_count(taxon_summary, "land_cover_lowers"),
              duffins_brook_trout_lowered_limited_forest = limited_forest,
              duffins_brook_trout_lowered_km = catchment_count(taxon_summary, "land_cover_lowers_km"),
              duffins_brook_trout_lowered_pct = 100 * catchment_count(taxon_summary, "land_cover_lowers_share"),
              duffins_brook_trout_raised_km = catchment_count(taxon_summary, "land_cover_raises_km"),
              duffins_brook_trout_raised_pct = 100 * catchment_count(taxon_summary, "land_cover_raises_share"),
              duffins_hot_spots = catchment_count(priority, "hot_spots"),
              duffins_refugia = catchment_count(priority, "refugia"),
              duffins_refugia_km = catchment_count(priority, "refugia_km"),
              duffins_unsampled = catchment_count(priority, "unsampled"),
              duffins_unsampled_refugia = catchment_count(priority, "unsampled_refugia"),
              duffins_unsampled_hot_spots = catchment_count(priority, "unsampled_hot_spots"),
              duffins_tributaries = catchment_count(priority, "tributaries"),
              duffins_tributaries_without_survey = catchment_count(priority, "tributaries_without_survey"),
              duffins_outlet_wetland_upstream_pct = 100 * catchment_count(taxon_summary, "outlet_wetland_upstream"),
              duffins_outlet_wetland_nearby_pct = 100 * catchment_count(taxon_summary, "outlet_wetland_nearby"),
              duffins_outlet_urban_upstream_pct = 100 * catchment_count(taxon_summary, "outlet_urban_upstream"),
              duffins_outlet_urban_nearby_pct = 100 * catchment_count(taxon_summary, "outlet_urban_nearby"))
  # where land cover lowers the presence of a taxon: below minus this on the logit scale
  add_numbers(from_counts, 2, brook_trout_land_cover_lowers = -catchment_count(taxon_summary, "land_cover_threshold"))
}

# ---- Survey area and effort (supporting analysis S06) -------------------------------------------------------------
within_file <- path_out("support", "S06_within_reach.csv")
detection_file <- path_out("support", "S06_detection.csv")
site_file <- path_out("support", "S06_site_size.csv")
if (available(within_file) && available(detection_file) && available(site_file)) {
  within_reach <- read_csv(within_file, show_col_types = FALSE)
  detection <- read_csv(detection_file, show_col_types = FALSE)
  site_size <- read_csv(site_file, show_col_types = FALSE)
  density_term <- within_reach$response == "density where caught (log)"
  presence_term <- within_reach$response == "presence (log odds)"
  area_term <- within_reach$term == "log sampled area"
  effort_term <- within_reach$term == "log effort"
  add_numbers("support/S06_within_reach.csv (median of the taxa)", 2, signed = TRUE,
              within_density_area = median(within_reach$estimate[density_term & area_term]),
              within_density_effort = median(within_reach$estimate[density_term & effort_term]),
              within_presence_area = median(within_reach$estimate[presence_term & area_term]),
              within_presence_effort = median(within_reach$estimate[presence_term & effort_term]))
  add_numbers("support/S06_within_reach.csv", 0,
              within_density_area_negative_taxa = sum(within_reach$estimate[density_term & area_term] < 0))
  add_numbers("support/S06_detection.csv (range over the taxa)", 2,
              detection_four_times_min = lowest(detection$p_present[detection$area_factor == 4]),
              detection_four_times_max = highest(detection$p_present[detection$area_factor == 4]),
              detection_quarter_min = lowest(detection$p_present[detection$area_factor == 0.25]),
              detection_quarter_max = highest(detection$p_present[detection$area_factor == 0.25]))
  add_numbers("support/S06_site_size.csv", 2,
              site_area_exponent = site_value("exponent of sampled area on catchment area"),
              site_area_r2 = site_value("R2 of log sampled area on log catchment area"))
  add_numbers("support/S06_site_size.csv", 0,
              site_typical_area_pct = 100 * site_value("share of surveys within 1.5 times of the typical area"),
              effort_in_protocol_pct = 100 * site_value("share of surveys with effort inside the protocol range"))
  add_numbers("support/S06_site_size.csv", 1,
              effort_p05 = site_value("effort (s/m2): 5th percentile"),
              effort_median = site_value("effort (s/m2): median"),
              effort_p95 = site_value("effort (s/m2): 95th percentile"))
}

# ---- Software -----------------------------------------------------------------------------------------------------
init_python()
python_package <- reticulate::import("importlib.metadata")$version
# the ihydro version is recorded in the done markers of step 02
hydrology_marker <- readLines(list.files(file.path(interim_dir, "done"), "^hydrology_", full.names = TRUE)[1])
add_numbers("the software of this run", 0,
            r_version = as.character(getRversion()),
            python_version = as.character(reticulate::py_config()$version),
            lightgbmlss_version = python_package("lightgbmlss"),
            lightgbm_version = python_package("lightgbm"),
            optuna_version = python_package("optuna"),
            ihydro_version = sub("^ihydro: ", "", grep("^ihydro: ", hydrology_marker, value = TRUE)))

numbers <- bind_rows(numbers)
without_value <- numbers$name[is.na(numbers$value)]
if (length(without_value) > 0) log_msg("numbers without a value: ", paste(without_value, collapse = ", "))
write_csv(numbers, path_out("ms_numbers.csv"))
log_msg("---- step 09f finished: ", nrow(numbers), " numbers")
