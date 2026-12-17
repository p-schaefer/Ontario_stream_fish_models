# Supporting analysis S01: survey predictors ------------------------------------------------------------------------
# Part of the variation of density lies between the surveys of one reach, which the landscape predictors (constant
# within a reach) cannot explain. The model therefore has four survey predictors. This compares sets of survey
# predictors, each added to the taxon and the landscape predictors, by cross-validation on random reaches with the
# tuned settings and number of rounds:
#   landscape only        no survey predictor
#   timing                + year, day of year
#   relative size         + sampled area and effort relative to the reach's typical survey
#   model                 + all four (the predictors of the model), with three seeds: the differences between them
#                         show how much a measure moves by chance
#   absolute size         + year, day of year, and the log sampled area and log effort as recorded
# Per set: the NLL, the AUC and calibration slope of presence, and the interval coverage of the caught densities
# (per taxon, then the median of the taxa; the NLL also pooled over all surveys).
# Informs: SURVEY_PREDICTORS in R/functions.R. Reads data/interim/model and data/interim/tuning (steps 04 and 05).
# Writes: data/interim/support/S01/cv_by_set.csv; outputs/support/S01_survey_predictors.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("S01_survey_predictors")
init_python()

FOLDS <- "fold_reach_2"
landscape <- c("taxon", names(HABITAT_FIELDS), LAND_COVER_PREDICTORS)
timing <- c("survey_year", "survey_day_of_year")
relative_size <- c("survey_rel_area", "survey_rel_effort")
absolute_size <- c("survey_log_area", "survey_log_effort")
sets <- tibble::tribble(
  ~set,              ~seed, ~columns,
  "landscape only",  0,     list(landscape),
  "timing",          0,     list(c(landscape, timing)),
  "relative size",   0,     list(c(landscape, relative_size)),
  "model",           0,     list(c(landscape, timing, relative_size)),
  "model",           1,     list(c(landscape, timing, relative_size)),
  "model",           2,     list(c(landscape, timing, relative_size)),
  "absolute size",   0,     list(c(landscape, timing, absolute_size)))

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
row_fold <- folds[[FOLDS]][match(model_table$ProvReachID, folds$ProvReachID)]
params <- tuned_params()
rounds <- tuned_rounds()
if (pub_test) sets <- sets[c(1, 4), ]

# the training and test rows of every fold, with the typical survey fitted on the training part
fold_rows <- list()
for (k in sort(unique(row_fold))) fold_rows[[as.character(k)]] <- fold_tables(model_table, row_fold == k)

results_file <- path_int("support", "S01", "cv_by_set.csv")
results <- if (file.exists(results_file)) read_csv(results_file, show_col_types = FALSE) else NULL

for (i in seq_len(nrow(sets))) {
  set <- sets$set[i]
  seed <- sets$seed[i]
  columns <- sets$columns[[i]][[1]]
  if (any(results$set == set & results$seed == seed)) next
  started <- Sys.time()
  params$seed <- as.integer(cfg$seed + seed)

  held_out <- list()
  for (k in names(fold_rows)) {
    train <- fold_rows[[k]]$train
    test <- fold_rows[[k]]$test
    train_X <- as.data.frame(train[, columns])
    test_X <- as.data.frame(test[, columns])
    train_X$taxon <- factor(train_X$taxon, levels = taxa)
    test_X$taxon <- factor(test_X$taxon, levels = taxa)
    model <- new_model()
    model$train(params, lss_dataset(list(X = train_X, y = train$density_100m2, w = train$weight / mean(train$weight))),
                num_boost_round = as.integer(rounds))
    held_out[[k]] <- bind_cols(select(test, taxon, density_100m2, weight),
                               model_params(model, test_X, calibrated = FALSE))
  }
  held_out <- bind_rows(held_out)

  per_taxon <- list()
  for (taxon in taxa) {
    rows <- held_out[held_out$taxon == taxon, ]
    present <- rows$density_100m2 > 0
    per_taxon[[taxon]] <- tibble(nll = density_nll(rows$density_100m2, rows, rows$weight),
                                 auc = auc(present, 1 - rows$gate, rows$weight),
                                 presence_slope = presence_slope(present, 1 - rows$gate, rows$weight),
                                 coverage_80 = coverage_80(rows$density_100m2, rows, rows$weight))
  }
  per_taxon <- bind_rows(per_taxon)
  result <- tibble(set = set, seed = seed, predictors = length(columns),
                   nll_pooled = density_nll(held_out$density_100m2, held_out, held_out$weight),
                   nll = median(per_taxon$nll, na.rm = TRUE),
                   auc = median(per_taxon$auc, na.rm = TRUE),
                   presence_slope = median(per_taxon$presence_slope, na.rm = TRUE),
                   coverage_80 = median(per_taxon$coverage_80, na.rm = TRUE),
                   minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1))
  results <- bind_rows(results, result)
  write_csv(results, results_file)
  log_msg(set, " (seed ", seed, "): NLL ", round(result$nll_pooled, 4), ", AUC ", round(result$auc, 4),
          ", presence slope ", round(result$presence_slope, 3), ", coverage ", round(100 * result$coverage_80), "%")
}

write_csv(results, path_out("support", "S01_survey_predictors.csv"))
log_msg("---- S01 finished")
