# Step 09a: tables --------------------------------------------------------------------------------------------------
# The tables of the manuscript and its supplement, as CSV files:
#   community metric definitions; the modelled taxa (occurrence and density) and their traits; the landscape
#   predictors at the sampled reaches and at all reaches; survey attrition; the typical-survey models and their
#   cross-validated accuracy; the tuning (search ranges, caps, chosen settings, number of rounds); cross-validated
#   accuracy per scheme and taxon, and condensed; the accuracy of the community metrics; the area of applicability
#   by stream size.
# The CSV files are the machine-readable record: one value per cell, codes as the pipeline names them (schemes,
# metrics, predictors), values not rounded. Step 09g prints them for the journal. Densities are per m2. Taxa carry
# their manuscript names.
# Writes: outputs/tables/*.csv (file names with the table number of lookups/figure_numbers.csv)

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("09a_tables")

PERCENTILES <- c(0.5, 0.1, 0.9)               # the median and the 10th and 90th percentiles

model_table <- read_display(path_int("model", "model_table.csv"))
reaches <- read_display(path_int("model", "reach_predictors.csv")) %>% filter(!is.na(LDI_HAiFLS_mean))
taxa_table <- read_display(path_int("fish", "taxa.csv")) %>% filter(modelled)
taxa <- sort(taxa_table$taxon)
sampled_ids <- unique(model_table$ProvReachID)
measures <- read_display(path_int("evaluation", "measures.csv"))
scheme_order <- unique(measures$scheme)       # the order of the evaluation step, used in every table of schemes

# ---- Community metrics, taxa and traits ---------------------------------------------------------------------------
write_csv(community_lookup, table_file("table_vec_definitions"))

traits <- taxa_table %>%
  transmute(taxon, scientific_name = taxon_names$scientific[match(taxon, taxon_names$name)],
            thermal_guild = thermal_regime, optimum_temperature_c = opt_temp, tolerance)
write_csv(arrange(traits, taxon), table_file("table_traits"))

# occurrence over the surveys of the models; the density per m2 over all surveys, and its median and 10th and 90th
# percentiles over the surveys that caught the taxon
taxa_rows <- list()
for (taxon in taxa) {
  rows <- model_table[model_table$taxon == taxon, ]
  density <- rows$density_100m2 / 100
  present <- density > 0
  caught <- quantile(density[present], PERCENTILES, names = FALSE)
  taxa_rows[[taxon]] <- tibble(taxon = taxon,
                               scientific_name = taxon_names$scientific[match(taxon, taxon_names$name)],
                               surveys_present = sum(present),
                               occurrence_pct = 100 * mean(present),
                               reaches_present = n_distinct(rows$ProvReachID[present]),
                               density_mean = mean(density),
                               density_present_median = caught[1],
                               density_present_p10 = caught[2],
                               density_present_p90 = caught[3])
}
write_csv(arrange(bind_rows(taxa_rows), desc(occurrence_pct)), table_file("table_taxa"))

# ---- Landscape predictors -----------------------------------------------------------------------------------------
# The median and the 10th and 90th percentiles at the sampled reaches and at all reaches of the model units, in the
# unit of lookups/labels.csv. The definition is the long label of the predictor without its weighting, which has a
# column of its own.
model_unit_reaches <- filter(reaches, in_model)
is_sampled <- model_unit_reaches$ProvReachID %in% sampled_ids
predictor_rows <- list()
for (predictor_name in LANDSCAPE_PREDICTORS) {
  to_shown <- if (display_scale(predictor_name) == "percent") 100 else 1
  values <- to_shown * model_unit_reaches[[predictor_name]]
  at_sampled <- quantile(values[is_sampled], PERCENTILES, na.rm = TRUE, names = FALSE)
  at_all <- quantile(values, PERCENTILES, na.rm = TRUE, names = FALSE)
  i <- match(predictor_name, labels$name)
  predictor_rows[[predictor_name]] <- tibble(predictor = predictor_name,
                                             definition = sub(" \\((HAiFLS|iFLO)\\)$", "", labels$label[i]),
                                             weighting = labels$weighting[i],
                                             unit = labels$unit[i],
                                             sampled_median = at_sampled[1],
                                             sampled_p10 = at_sampled[2],
                                             sampled_p90 = at_sampled[3],
                                             all_median = at_all[1],
                                             all_p10 = at_all[2],
                                             all_p90 = at_all[3])
}
write_csv(bind_rows(predictor_rows), table_file("table_predictors"))

# ---- Land-cover classes -------------------------------------------------------------------------------------------
# The OLCC v2 classes and the land-cover class of the predictors each one counts towards (lookups/landcover.csv);
# classes in no predictor (exposed land, grassland and other natural land) are marked as such
landcover <- lookup("landcover")
predictor_class <- land_cover_labels$short_label[match(paste0("nr_", landcover$narrow, "_HAiFLS_prop"),
                                                        land_cover_labels$name)]
landcover_table <- tibble(olcc_code = landcover$code, olcc_class = landcover$label,
                          predictor_class = coalesce(predictor_class, "not a predictor"),
                          ldi_weight = landcover$ldi) %>%
  filter(olcc_code > 0)
write_csv(landcover_table, table_file("table_landcover_classes"))

# ---- Survey attrition ---------------------------------------------------------------------------------------------
# The exclusions of step 03, then the surveys that step 04 leaves out (reaches without land-cover attributes),
# ending with the surveys of the models and, of these, the surveys whose implausible effort was set to missing
attrition <- read_csv(path_int("fish", "attrition.csv"), show_col_types = FALSE)
all_surveys <- read_csv(path_int("fish", "surveys.csv"), show_col_types = FALSE, guess_max = 1e6)
in_models <- all_surveys$SampleEventID %in% model_table$SampleEventID
last_rows <- tibble(step = c("excluded: reach without land-cover attributes", "surveys used",
                             "of these: implausible effort set to missing"),
                    surveys = c(sum(is.na(all_surveys$exclusion) & !in_models), sum(in_models),
                                sum(all_surveys$effort_implausible[in_models])))
attrition <- bind_rows(filter(attrition, step != "surveys used"), last_rows)
write_csv(attrition, table_file("table_attrition"))

# ---- Typical-survey models ----------------------------------------------------------------------------------------
write_csv(read_csv(path_int("model", "typical_survey_models.csv"), show_col_types = FALSE),
          table_file("table_typical_survey_models"))
typical_accuracy <- read_csv(path_int("evaluation", "measures_typical_survey.csv"), show_col_types = FALSE) %>%
  arrange(match(scheme, scheme_order))
write_csv(typical_accuracy, table_file("table_cv_typical_survey"))

# ---- Tuning -------------------------------------------------------------------------------------------------------
# every searched setting: the range the search started with, the range it ended with, the capped bound and the
# chosen value; then the round counts of the second part
space <- read_csv(path_int("tuning", "search_space.csv"), show_col_types = FALSE, na = character())
tuned <- jsonlite::read_json(path_int("tuning", "params.json"))
tuning <- space %>%
  transmute(setting = parameter, searched_on = if_else(log, "log scale", "linear scale"),
            start_low, start_high, end_low = low, end_high = high, capped_bound = capped,
            chosen = NA_real_)
for (i in seq_len(nrow(tuning))) {
  value <- tuned$settings[[tuning$setting[i]]]
  if (tuning$setting[i] == "rounds") value <- tuned$rounds_searched
  tuning$chosen[i] <- value
}
write_csv(tuning, table_file("table_tuning"))
write_csv(read_csv(path_int("tuning", "rounds.csv"), show_col_types = FALSE), table_file("table_tuning_rounds"))

# ---- Cross-validated accuracy -------------------------------------------------------------------------------------
# A row per measure, scheme and taxon (or summary over the taxa), with the estimate and its 95% bootstrap interval;
# the three tables of statistics have the same rows
estimate <- filter(measures, statistic == "estimate")
ci_low <- filter(measures, statistic == "ci_low")
ci_high <- filter(measures, statistic == "ci_high")
measure_columns <- c("auc", "presence_slope", "density_nll", "coverage_80", "own_rho_density", "own_slope_density",
                     "typical_rho_density", "typical_slope_density")
SUMMARY_ROWS <- c("median of taxa", "all taxa")
taxon_order <- c(sort(setdiff(unique(estimate$taxon), SUMMARY_ROWS)), SUMMARY_ROWS)

# per taxon: the taxa in alphabetical order, then the median of the taxa and all taxa pooled
per_taxon <- list()
for (column in measure_columns) {
  per_taxon[[column]] <- tibble(measure = column, taxon = estimate$taxon, scheme = estimate$scheme,
                                estimate = estimate[[column]], ci_low = ci_low[[column]], ci_high = ci_high[[column]])
}
per_taxon <- bind_rows(per_taxon) %>%
  arrange(match(measure, measure_columns), match(taxon, taxon_order), match(scheme, scheme_order))
write_csv(per_taxon, table_file("table_cv_metrics"))

# condensed: per measure and scheme, the median over the taxa (95% bootstrap interval) and the lowest and highest
# value of the taxa; the NLL is pooled over all surveys (taxon "all taxa"), so it has no range over the taxa. Pooled
# correlations mostly reflect the differences between taxa, so they are not shown.
condensed <- list()
for (column in measure_columns) {
  pooled <- column == "density_nll"
  summary_row <- if (pooled) "all taxa" else "median of taxa"
  for (scheme in scheme_order) {
    pick <- which(estimate$scheme == scheme & estimate$taxon == summary_row)
    of_taxa <- estimate[[column]][estimate$scheme == scheme & !estimate$taxon %in% SUMMARY_ROWS]
    condensed[[paste(column, scheme)]] <- tibble(measure = column, scheme = scheme, taxon = summary_row,
                                                 estimate = estimate[[column]][pick],
                                                 ci_low = ci_low[[column]][pick],
                                                 ci_high = ci_high[[column]][pick],
                                                 taxa_min = if (pooled) NA_real_ else min(of_taxa, na.rm = TRUE),
                                                 taxa_max = if (pooled) NA_real_ else max(of_taxa, na.rm = TRUE))
  }
}
write_csv(bind_rows(condensed), table_file("table_cv_metrics_condensed"))

# community metrics: per metric, the predictions at the own surveys, then at the typical survey, each in scheme order
community_accuracy <- read_csv(path_int("evaluation", "measures_community.csv"), show_col_types = FALSE) %>%
  arrange(match(metric, community_lookup$metric), prediction, match(scheme, scheme_order))
write_csv(community_accuracy, table_file("table_cv_metrics_community"))

# ---- Area of applicability by stream size -------------------------------------------------------------------------
# Classes of catchment area from their lower limit up to (not including) the next; the last has no upper limit
applicability <- read_csv(path_int("predictions", "applicability.csv"), show_col_types = FALSE, num_threads = 1)
size_breaks <- c(0, 3, 10, 30, 100, 1000, 3000, Inf)
aoa_by_size <- applicability %>%
  filter(in_model_units) %>%
  mutate(catchment_km2 = reaches$hb_UCA[match(ProvReachID, reaches$ProvReachID)],
         size_class = cut(catchment_km2, size_breaks, right = FALSE, labels = FALSE)) %>%
  group_by(size_class) %>%
  summarise(reaches = n(), sampled = sum(ProvReachID %in% sampled_ids), inside_pct = 100 * mean(in_aoa),
            .groups = "drop") %>%
  mutate(catchment_km2_at_least = size_breaks[size_class], catchment_km2_less_than = size_breaks[size_class + 1],
         .before = 1) %>%
  select(-size_class)
aoa_by_size$catchment_km2_less_than[is.infinite(aoa_by_size$catchment_km2_less_than)] <- NA
write_csv(aoa_by_size, table_file("table_aoa_by_size"))
log_msg("---- step 09a finished: ", length(list.files(dirname(table_file("x")))), " tables")
