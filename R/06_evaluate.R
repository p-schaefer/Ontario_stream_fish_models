# Step 06: evaluation -----------------------------------------------------------------------------------------------
#   0. Calibration      the recalibration of presence: per taxon, a logistic regression of the out-of-sample
#                       presences of the tuning folds on the logit of P(present); used by every later prediction
#   1. Out of sample    for each CV scheme and fold: the model fitted on the training reaches (with the typical
#                       survey from the training part) and the held-out reaches predicted
#                       - per survey row: the distribution parameters at the survey's own conditions, and the PIT;
#                       - per reach at its own surveys: joint draws of all taxa at each of its surveys (its own area,
#                         effort, day and year), pooled over the surveys behind each observed value;
#                       - per reach at its typical survey (as the maps): joint draws pooled over the standard years;
#                       - the distance from each held-out reach to the nearest training reach (straight line).
#                       The fold models of the ensemble schemes are saved (step 07 maps with them).
#   2. Typical survey   the linear models of log sampled area and log effort, refitted per fold and scored on the
#                       held-out surveys (R2, RMSE, rho, calibration slope)
#   3. Observed         per reach and taxon: the share of surveys present and the median density given presence; per
#                       survey the community metrics of the catch, then per reach the mean (share metrics) or the
#                       median over its surveys
#   4. Measures         per scheme and taxon: NLL, AUC and calibration slope of presence, interval coverage of the
#                       caught densities (surveys); rho, calibration slope and spread ratio of density given presence
#                       (reaches, at their own surveys and at the typical survey); the community metrics likewise;
#                       PIT histograms; bootstrap confidence intervals over reaches
#   5. Distance         within each scheme, the held-out reaches in bins of their distance to the nearest training
#                       reach, and the measures of each bin with enough reaches (for the accuracy-by-distance figure
#                       and the expected-accuracy map)
#   6. Final model      the model fitted on all surveys (for SHAP, step 08)
# Random reaches test the use of the model (a reach among sampled reaches); quaternary watersheds test the transfer to
# watersheds without surveys.
# Writes: data/interim/evaluation/*.csv, data/interim/models/presence_calibration.csv, models/<scheme>/fold_<k>/ and
#   models/final/

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("06_evaluate")
init_python()

N_DRAWS_SURVEY <- 200             # joint draws per survey at its own conditions
N_BOOTSTRAP <- 200                # resamples of reaches for the confidence intervals
DISTANCE_BINS_KM <- c(0, 2, 5, 10, 20, 50)      # lower edges of the distance bins
DISTANCE_MIN_REACHES <- 50        # bins with fewer held-out reaches are left out
N_BOOTSTRAP_DISTANCE <- 50        # resamples of reaches per distance bin
TUNING_SCHEME <- "fold_reach_1"   # the folds of the tuning (step 05), on which the presence recalibration is fitted
MIN_CALIBRATION_CASES <- 50       # a taxon is recalibrated only with at least this many presences and absences
if (pub_draft) {
  N_DRAWS_SURVEY <- 100
  N_BOOTSTRAP <- 50
  N_BOOTSTRAP_DISTANCE <- 20
}
if (pub_test) {
  N_DRAWS_SURVEY <- 20
  N_BOOTSTRAP <- 5
  N_BOOTSTRAP_DISTANCE <- 5
  DISTANCE_MIN_REACHES <- 2
}

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
traits <- read_csv(path_int("fish", "taxa.csv"), show_col_types = FALSE) %>% filter(modelled)
community_lookup <- lookup("vec_metrics")
sampled <- unique(model_table$ProvReachID)
log_msg(length(sampled), " sampled reaches, ", length(taxa), " taxa, ", tuned_rounds(), " rounds; schemes ",
        paste(EVALUATION_SCHEMES, collapse = ", "))

# One value per group (a reach x taxon, or a reach) from the draws of its rows: `summary` of the cells of
# `values` ([row, draw]) that are TRUE in `use`, e.g. the median density over the draws with the taxon present at
# the surveys that caught it
pool_draws <- function(values, use, group, summary = median) {
  groups <- unique(group)
  out <- setNames(rep(NA_real_, length(groups)), groups)
  rows_of <- split(seq_along(group), group)
  for (g in names(rows_of)) {
    rows <- rows_of[[g]]
    pooled <- values[rows, , drop = FALSE][use[rows, , drop = FALSE]]
    pooled <- pooled[!is.na(pooled)]
    if (length(pooled) > 0) out[g] <- summary(pooled)
  }
  out
}

# ---- 0. Presence recalibration ------------------------------------------------------------------------------------
# The number of rounds is set so that the density distributions keep their coverage (step 05), which leaves the
# probabilities of presence too cautious (calibration slope above 1). They are recalibrated per taxon by one logistic
# regression with a taxon intercept and slope on the logit of P(present): presence ~ taxon + taxon:logit P, weighted
# by the survey weights, on the out-of-sample predictions of the tuning folds (the tuned settings refitted per fold).
# The evaluation folds below are separate partitions, so they measure the recalibrated predictions out of sample.
# From here on every prediction and SHAP value of the pipeline is recalibrated (model_params, shap_components).
if (!is_done("calibration", "presence")) {
  started <- Sys.time()
  reach_fold <- folds[[TUNING_SCHEME]][match(sampled, folds$ProvReachID)]
  held_out <- list()
  for (k in sort(unique(reach_fold))) {
    fold <- fold_tables(model_table, model_table$ProvReachID %in% sampled[reach_fold == k])
    model <- fit_model(model_data(fold$train, taxa))
    p <- model_params(model, model_X(fold$test, taxa), calibrated = FALSE)
    held_out[[k]] <- tibble(taxon = fold$test$taxon, present = fold$test$present, weight = fold$test$weight,
                            logit_p = qlogis(1 - p$gate))
    log_msg("calibration: tuning fold ", k, " of ", length(unique(reach_fold)))
  }
  held_out <- bind_rows(held_out)
  held_out$taxon <- factor(held_out$taxon, levels = taxa)
  fit <- glm(present ~ 0 + taxon + taxon:logit_p, family = quasibinomial, data = held_out, weights = weight)
  coefficients <- coef(fit)
  recalibration <- tibble(taxon = taxa,
                          a = unname(coefficients[paste0("taxon", taxa)]),
                          b = unname(coefficients[paste0("taxon", taxa, ":logit_p")]),
                          surveys = as.integer(table(held_out$taxon)[taxa]),
                          presences = as.integer(tapply(held_out$present, held_out$taxon, sum)[taxa]))
  # a taxon with too few presences or absences out of sample, or no positive slope, keeps its probabilities (a = 0,
  # b = 1)
  too_few <- pmin(recalibration$presences, recalibration$surveys - recalibration$presences) < MIN_CALIBRATION_CASES |
    is.na(recalibration$b) | recalibration$b <= 0
  recalibration$a[too_few] <- 0
  recalibration$b[too_few] <- 1
  recalibration$recalibrated <- !too_few
  write_csv(recalibration, path_int("models", "presence_calibration.csv"))
  write_csv(held_out, path_int("evaluation", "calibration_held_out.csv"))
  log_msg("presence recalibration: slope b ", paste(round(range(recalibration$b), 2), collapse = "-"),
          " (median ", round(median(recalibration$b), 2), "), intercept a ",
          paste(round(range(recalibration$a), 2), collapse = " to "),
          if (any(too_few)) paste0("; not recalibrated (too few cases): ", paste(taxa[too_few], collapse = ", ")))
  mark_done("calibration", "presence", started)
}

# ---- 1. Out-of-sample predictions ---------------------------------------------------------------------------------
for (scheme in EVALUATION_SCHEMES) {
  if (is_done("oos", scheme)) next
  started <- Sys.time()
  set.seed(cfg$seed)
  reach_fold <- folds[[scheme]][match(sampled, folds$ProvReachID)]
  results <- list(surveys = list(), own = list(), own_community = list(), typical = list(),
                  typical_community = list(), distances = list())

  for (k in sort(unique(reach_fold))) {
    test_reaches <- sampled[reach_fold == k]
    train_reaches <- sampled[reach_fold != k]
    if (length(train_reaches) < 10) {
      log_msg(scheme, ": fold ", k, " skipped (", length(train_reaches), " training reaches left)")
      next
    }
    log_msg(scheme, ": fold ", k, " (", length(test_reaches), " test reaches, ", length(train_reaches),
            " training reaches)")
    fold <- fold_tables(model_table, model_table$ProvReachID %in% test_reaches)
    model <- fit_model(model_data(fold$train, taxa))
    if (scheme %in% ENSEMBLE_SCHEMES) save_model_files(model, path_int("models", scheme, paste0("fold_", k)))
    test <- fold$test
    split <- as.character(k)

    # per survey row, at its own conditions
    p <- model_params(model, model_X(test, taxa))
    p_raw <- model_params(model, model_X(test, taxa), calibrated = FALSE)
    results$surveys[[split]] <- test %>%
      select(SampleEventID, ProvReachID, taxon, weight, density_100m2) %>%
      bind_cols(p) %>%
      mutate(p_present_raw = 1 - p_raw$gate, pit = density_pit(density_100m2, p), split = k)

    # per reach and taxon at its own surveys: P(present) averaged over the surveys, and the median density over the
    # draws with the taxon present at the surveys that caught it
    draws <- simulate_rows(p, N_DRAWS_SURVEY)
    reach_taxon <- paste(test$ProvReachID, test$taxon, sep = "|")
    keys <- unique(reach_taxon)
    caught_and_drawn <- test$present & draws$present
    p_present <- tapply(1 - p$gate, reach_taxon, mean)
    density_present <- pool_draws(draws$density, caught_and_drawn, reach_taxon)
    results$own[[split]] <- tibble(ProvReachID = sub("[|].*", "", keys),
                                   taxon = sub(".*[|]", "", keys),
                                   p_present = as.numeric(p_present[keys]),
                                   density_present_median = as.numeric(density_present[keys]),
                                   split = k)

    # community metrics of every simulated survey, then per reach the mean or median over its surveys and draws
    survey_values <- community_values(test, draws, traits, group = test$SampleEventID)
    survey_reach <- test$ProvReachID[match(rownames(survey_values[[1]]), test$SampleEventID)]
    for (metric in community_lookup$metric) {
      values <- survey_values[[metric]]
      summary <- if (metric %in% COMMUNITY_MEAN_METRICS) mean else median
      pooled <- pool_draws(values, !is.na(values), survey_reach, summary)
      results$own_community[[paste(split, metric)]] <- tibble(ProvReachID = names(pooled), metric = metric,
                                                              predicted = as.numeric(pooled), split = k)
    }

    # per reach at its typical survey, as the maps
    rows <- distinct(test, ProvReachID, taxon, .keep_all = TRUE)
    typical <- simulate_typical(rows, model, taxa, N_DRAWS)
    results$typical[[split]] <- rows %>%
      select(ProvReachID, taxon) %>%
      mutate(p_present = typical$p_present) %>%
      bind_cols(summarise_draws(typical$density, typical$present, "density")) %>%
      mutate(split = k)
    results$typical_community[[split]] <- community_metrics(rows, typical, traits) %>%
      rename(ProvReachID = community) %>%
      mutate(predicted = if_else(metric %in% COMMUNITY_MEAN_METRICS, value_mean, value_q50), split = k)

    # how far the test reaches are from the training reaches
    test_xy <- as.matrix(folds[match(test_reaches, folds$ProvReachID), c("x", "y")])
    train_xy <- as.matrix(folds[match(train_reaches, folds$ProvReachID), c("x", "y")])
    nearest_km <- nabor::knn(train_xy, test_xy, k = 1)$nn.dists[, 1] / 1000
    results$distances[[split]] <- tibble(ProvReachID = test_reaches, nearest_train_km = nearest_km, split = k)
  }

  for (part in names(results)) {
    write_csv(bind_rows(results[[part]]), path_int("evaluation", paste0("oos_", scheme, "_", part, ".csv")))
  }
  mark_done("oos", scheme, started)
}

read_oos <- function(scheme, part) {
  read_csv(path_int("evaluation", paste0("oos_", scheme, "_", part, ".csv")), show_col_types = FALSE, num_threads = 1)
}

# ---- 2. Typical-survey models: cross-validated accuracy -----------------------------------------------------------
survey_rows <- distinct(model_table, SampleEventID, .keep_all = TRUE)
typical_cv <- list()
for (scheme in EVALUATION_SCHEMES) {
  survey_fold <- folds[[scheme]][match(survey_rows$ProvReachID, folds$ProvReachID)]
  for (k in sort(unique(survey_fold))) {
    fit <- fit_typical_survey(survey_rows[survey_fold != k, ])
    test <- add_relative_survey(survey_rows[survey_fold == k, ], fit)
    area <- tibble(scheme = scheme, split = k, variable = "area", SampleEventID = test$SampleEventID,
                   ProvReachID = test$ProvReachID, observed = test$survey_log_area, predicted = test$typical_log_area)
    effort <- tibble(scheme = scheme, split = k, variable = "effort", SampleEventID = test$SampleEventID,
                     ProvReachID = test$ProvReachID, observed = test$survey_log_effort,
                     predicted = test$typical_log_effort)
    typical_cv[[paste(scheme, k)]] <- bind_rows(area, effort)
  }
}
typical_cv <- bind_rows(typical_cv)
write_csv(typical_cv, path_int("evaluation", "typical_survey_cv.csv"))

# held-out R2 (1 - residual / total sum of squares), RMSE, Spearman rho and calibration slope, on the log scale
typical_measures <- typical_cv %>%
  filter(is.finite(observed), is.finite(predicted)) %>%
  group_by(scheme, variable) %>%
  summarise(surveys = n(),
            r_squared = 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2),
            rmse = sqrt(mean((observed - predicted)^2)),
            rho = cor(observed, predicted, method = "spearman"),
            slope = unname(coef(lm(observed ~ predicted))[2]),
            .groups = "drop")
write_csv(typical_measures, path_int("evaluation", "measures_typical_survey.csv"))
area_r2 <- typical_measures$r_squared[typical_measures$variable == "area"]
effort_r2 <- typical_measures$r_squared[typical_measures$variable == "effort"]
log_msg("typical-survey models, held-out R2: area ", paste(round(range(area_r2), 3), collapse = "-"), ", effort ",
        paste(round(range(effort_r2), 3), collapse = "-"))

# ---- 3. Observed values -------------------------------------------------------------------------------------------
observed <- model_table %>%
  mutate(density = density_100m2 / 100) %>%
  group_by(ProvReachID, taxon) %>%
  summarise(surveys = n(),
            observed_present = mean(present),
            observed_density_present = if (any(present)) median(density[present]) else NA_real_,
            .groups = "drop")
write_csv(observed, path_int("evaluation", "observed_reaches.csv"))

# the community metrics of each survey's catch (as one "draw"), then per reach the mean or median over its surveys
catch <- list(density = matrix(model_table$density_100m2 / 100), present = matrix(model_table$present))
survey_values <- community_values(model_table, catch, traits, group = model_table$SampleEventID)
survey_reach <- model_table$ProvReachID[match(rownames(survey_values[[1]]), model_table$SampleEventID)]
observed_community <- list()
for (metric in community_lookup$metric) {
  summary <- if (metric %in% COMMUNITY_MEAN_METRICS) mean else median
  per_survey <- tibble(ProvReachID = survey_reach, value = survey_values[[metric]][, 1])
  observed_community[[metric]] <- per_survey %>%
    filter(!is.na(value)) %>%
    group_by(ProvReachID) %>%
    summarise(observed = summary(value), surveys = n(), .groups = "drop") %>%
    mutate(metric = metric)
}
observed_community <- bind_rows(observed_community)
write_csv(observed_community, path_int("evaluation", "observed_community.csv"))

# ---- 4. Measures --------------------------------------------------------------------------------------------------
# The measures of one group of held-out rows: surveys (per survey row), and the reaches at their own surveys and at
# the typical survey (per reach x taxon, joined to the observed values)
measures_of <- function(surveys, own, typical) {
  present <- surveys$density_100m2 > 0
  out <- tibble(density_nll = density_nll(surveys$density_100m2, surveys, surveys$weight),
                auc = auc(present, 1 - surveys$gate, surveys$weight),
                presence_slope = presence_slope(present, 1 - surveys$gate, surveys$weight),
                coverage_80 = coverage_80(surveys$density_100m2, surveys, surveys$weight))
  for (version in c("own", "typical")) {
    reaches <- if (version == "own") own else typical
    reaches <- filter(reaches, observed_present > 0)
    fit <- calibration(reaches$observed_density_present, reaches$density_present_median)
    out[[paste0(version, "_rho_density")]] <- rank_cor(reaches$observed_density_present, reaches$density_present_median)
    out[[paste0(version, "_slope_density")]] <- fit[["slope"]]
    out[[paste0(version, "_spread_density")]] <- fit[["spread_ratio"]]
  }
  out
}

# The measures of every taxon, of all taxa pooled, and their median over the taxa. Pooled correlations mostly reflect
# the differences between taxa, so the median of taxa is the summary to report; the pooled values are for reference.
measures_by_taxon <- function(surveys, own, typical) {
  out <- list(mutate(measures_of(surveys, own, typical), taxon = "all taxa"))
  for (taxon in taxa) {
    out[[taxon]] <- measures_of(surveys[surveys$taxon == taxon, ], own[own$taxon == taxon, ],
                                typical[typical$taxon == taxon, ])
    out[[taxon]]$taxon <- taxon
  }
  out <- bind_rows(out)
  median_of_taxa <- out %>%
    filter(taxon != "all taxa") %>%
    summarise(across(-taxon, ~ median(.x, na.rm = TRUE))) %>%
    mutate(taxon = "median of taxa")
  bind_rows(out, median_of_taxa)
}

# The measures with 95% intervals from a bootstrap over the reaches `ids`: one resample of reaches serves every
# taxon, so the median of taxa gets an interval too
measures_with_intervals <- function(surveys, own, typical, ids, n_bootstrap) {
  estimate <- measures_by_taxon(surveys, own, typical)
  resampled <- list()
  for (b in seq_len(n_bootstrap)) {
    pick <- tibble(ProvReachID = sample(ids, replace = TRUE))
    resampled[[b]] <- measures_by_taxon(inner_join(pick, surveys, by = "ProvReachID", relationship = "many-to-many"),
                                        inner_join(pick, own, by = "ProvReachID", relationship = "many-to-many"),
                                        inner_join(pick, typical, by = "ProvReachID", relationship = "many-to-many"))
  }
  resampled <- bind_rows(resampled) %>% group_by(taxon)
  ci_low <- summarise(resampled, across(everything(), ~ quantile(.x, 0.025, na.rm = TRUE)))
  ci_high <- summarise(resampled, across(everything(), ~ quantile(.x, 0.975, na.rm = TRUE)))
  ci_low <- ci_low[match(estimate$taxon, ci_low$taxon), names(estimate)]       # rows and columns as the estimates
  ci_high <- ci_high[match(estimate$taxon, ci_high$taxon), names(estimate)]
  bind_rows(mutate(estimate, statistic = "estimate"),
            mutate(ci_low, statistic = "ci_low"),
            mutate(ci_high, statistic = "ci_high"))
}

measures <- list()
community <- list()
pit <- list()
run_distances <- list()
set.seed(cfg$seed)
for (scheme in EVALUATION_SCHEMES) {
  surveys <- read_oos(scheme, "surveys")
  own <- inner_join(read_oos(scheme, "own"), observed, by = c("ProvReachID", "taxon"))
  typical <- inner_join(read_oos(scheme, "typical"), observed, by = c("ProvReachID", "taxon"))

  measures[[scheme]] <- measures_with_intervals(surveys, own, typical, unique(surveys$ProvReachID), N_BOOTSTRAP) %>%
    mutate(scheme = scheme, .before = 1) %>%
    relocate(taxon, .after = scheme)

  # community metrics at the reach's own surveys and at its typical survey, against the observed
  for (version in c("own", "typical")) {
    predicted <- read_oos(scheme, paste0(version, "_community")) %>%
      select(ProvReachID, metric, predicted) %>%
      inner_join(observed_community, by = c("ProvReachID", "metric"))
    for (metric in community_lookup$metric) {
      values <- predicted[predicted$metric == metric, ]
      fit <- calibration(values$observed, values$predicted, community_lookup$scale[community_lookup$metric == metric])
      community[[paste(scheme, version, metric)]] <- tibble(
        scheme = scheme, prediction = version, metric = metric, reaches = nrow(values),
        rho = rank_cor(values$observed, values$predicted), slope = fit[["slope"]], spread_ratio = fit[["spread_ratio"]])
    }
  }

  # PIT histogram in tenths, with the survey weights
  pit[[scheme]] <- surveys %>%
    mutate(bin = pmin(floor(pit * 10), 9) / 10) %>%
    group_by(taxon, bin) %>%
    summarise(n = n(), weight = sum(weight), .groups = "drop") %>%
    group_by(taxon) %>%
    mutate(share = weight / sum(weight)) %>%
    ungroup() %>%
    mutate(scheme = scheme, .before = 1)

  # the distance of the test reaches to the nearest training reach
  distance <- read_oos(scheme, "distances")
  run_distances[[scheme]] <- tibble(scheme = scheme, test_reaches = nrow(distance),
                                    nearest_train_km_q25 = quantile(distance$nearest_train_km, 0.25, names = FALSE),
                                    nearest_train_km_median = median(distance$nearest_train_km),
                                    nearest_train_km_q75 = quantile(distance$nearest_train_km, 0.75, names = FALSE))
}
write_csv(bind_rows(measures), path_int("evaluation", "measures.csv"))
write_csv(bind_rows(community), path_int("evaluation", "measures_community.csv"))
write_csv(bind_rows(pit), path_int("evaluation", "pit.csv"))
write_csv(bind_rows(run_distances), path_int("evaluation", "run_distances.csv"))
log_msg("measures: ", length(EVALUATION_SCHEMES), " schemes x ", length(taxa) + 2, " taxon groups")

# The presence recalibration on the evaluation folds: AUC and calibration slope of presence before (raw) and after,
# per scheme and taxon (the AUC cannot change: the recalibration keeps the order of a taxon's surveys)
calibration_check <- list()
for (scheme in EVALUATION_SCHEMES) {
  surveys <- read_oos(scheme, "surveys")
  for (taxon in taxa) {
    rows <- surveys[surveys$taxon == taxon, ]
    present <- rows$density_100m2 > 0
    calibration_check[[paste(scheme, taxon)]] <- tibble(
      scheme = scheme, taxon = taxon,
      auc_raw = auc(present, rows$p_present_raw, rows$weight), auc = auc(present, 1 - rows$gate, rows$weight),
      slope_raw = presence_slope(present, rows$p_present_raw, rows$weight),
      slope = presence_slope(present, 1 - rows$gate, rows$weight))
  }
}
calibration_check <- bind_rows(calibration_check)
write_csv(calibration_check, path_int("evaluation", "presence_calibration_check.csv"))
by_scheme <- calibration_check %>%
  group_by(scheme) %>%
  summarise(slope_raw = median(slope_raw, na.rm = TRUE), slope = median(slope, na.rm = TRUE), .groups = "drop")
log_msg("presence calibration slope, median of taxa, raw -> recalibrated: ",
        paste0(by_scheme$scheme, " ", round(by_scheme$slope_raw, 2), " -> ", round(by_scheme$slope, 2),
               collapse = "; "))

# ---- 5. Accuracy against distance ---------------------------------------------------------------------------------
# Random-reach folds give the short distances, watershed folds the longer ones. Kept per bin: the rows of all taxa
# pooled and of the median of taxa.
bin_labels <- paste0(DISTANCE_BINS_KM, c(paste0("-", DISTANCE_BINS_KM[-1]), "+"), " km")
distance_rows <- list()
for (scheme in EVALUATION_SCHEMES) {
  distance <- read_oos(scheme, "distances")
  distance$bin <- cut(distance$nearest_train_km, c(DISTANCE_BINS_KM, Inf), right = FALSE, labels = bin_labels)
  surveys <- read_oos(scheme, "surveys")
  own <- inner_join(read_oos(scheme, "own"), observed, by = c("ProvReachID", "taxon"))
  typical <- inner_join(read_oos(scheme, "typical"), observed, by = c("ProvReachID", "taxon"))

  for (bin in bin_labels) {
    in_bin <- distance$bin %in% bin
    ids <- distance$ProvReachID[in_bin]
    if (length(ids) < DISTANCE_MIN_REACHES) next
    km <- distance$nearest_train_km[in_bin]
    bin_measures <- measures_with_intervals(surveys[surveys$ProvReachID %in% ids, ], own[own$ProvReachID %in% ids, ],
                                            typical[typical$ProvReachID %in% ids, ], ids, N_BOOTSTRAP_DISTANCE)
    distance_rows[[paste(scheme, bin)]] <- bin_measures %>%
      filter(taxon %in% c("all taxa", "median of taxa")) %>%
      mutate(scheme = scheme, bin = bin, reaches = length(ids), km_q25 = quantile(km, 0.25, names = FALSE),
             km_median = median(km), km_q75 = quantile(km, 0.75, names = FALSE), .before = 1)
  }
}
write_csv(bind_rows(distance_rows), path_int("evaluation", "measures_distance_bins.csv"))
log_msg("accuracy against distance: ", length(distance_rows), " scheme x distance bins")

# ---- 6. Final model -----------------------------------------------------------------------------------------------
# All surveys, with the typical survey fitted on all of them (step 04)
if (!is_done("final_model", "density")) {
  started <- Sys.time()
  model <- fit_model(model_data(model_table, taxa))
  save_model_files(model, path_int("models", "final"))
  mark_done("final_model", "density", started, rounds = tuned_rounds())
}
log_msg("---- step 06 finished")
