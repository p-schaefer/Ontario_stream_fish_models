# Supporting analysis S05: benchmark --------------------------------------------------------------------------------
# How much does the model gain over ordinary regressions? For every taxon on its own, two generalised linear models
# with the predictors of the model as linear terms:
#   presence   logistic regression of presence
#   density    Gamma regression (log link) of the density per 100 m2 of the surveys that caught the taxon
# Catchment area enters as its log and slope as log(1 + slope); a missing predictor value gets the median of the
# training rows. The Gamma regression starts glm() at the minimum of its deviance (found by BFGS from a least-squares
# fit of the log density): glm()'s own iterations do not settle for taxa with a few very high densities.
# The benchmark is cross-validated like the model: the same folds (random reaches and quaternary
# watersheds), the same survey weights, the typical survey refitted in each fold. Its measures are those of step 06:
# per taxon, then the median of the taxa, the NLL, the AUC and calibration slope of presence, and Spearman's rho and
# the calibration slope of the median density given presence per reach (each reach at its own surveys).
# Reads data/interim/model and data/interim/evaluation/measures.csv (steps 04 and 06).
# Writes: data/interim/support/S05/by_taxon.csv; outputs/support/S05_benchmark.csv (benchmark next to the model)

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("S05_benchmark")

SCHEMES <- c("fold_reach_2", "fold_quaternary_2")
MIN_CAUGHT <- 30                  # a taxon caught in fewer training surveys of a fold is not fitted in that fold
terms <- setdiff(PREDICTORS, "taxon")

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
model_table$present <- model_table$density_100m2 > 0
presence_formula <- reformulate(terms, response = "present")
density_formula <- reformulate(terms, response = "density_100m2")
log_density_formula <- reformulate(terms, response = "log(density_100m2)")

# The deviance of a Gamma regression with log link, and its gradient, for optim()
gamma_deviance <- function(beta, X, y, w) {
  mu <- exp(drop(X %*% beta))
  2 * sum(w * ((y - mu) / mu - log(y / mu)))
}
gamma_gradient <- function(beta, X, y, w) {
  mu <- exp(drop(X %*% beta))
  drop(2 * crossprod(X, w * (1 - y / mu)))
}

by_taxon <- list()
for (scheme in SCHEMES) {
  row_fold <- folds[[scheme]][match(model_table$ProvReachID, folds$ProvReachID)]
  held_out <- list()
  for (k in sort(unique(row_fold))) {
    fold <- fold_tables(model_table, row_fold == k)
    train <- fold$train
    test <- fold$test
    train$hb_UCA <- log(train$hb_UCA)
    test$hb_UCA <- log(test$hb_UCA)
    train$hb_Slope <- log1p(pmax(train$hb_Slope, 0))
    test$hb_Slope <- log1p(pmax(test$hb_Slope, 0))
    for (term in terms) {                                  # missing values: the median of the training rows
      middle <- median(train[[term]], na.rm = TRUE)
      train[[term]][is.na(train[[term]])] <- middle
      test[[term]][is.na(test[[term]])] <- middle
    }

    for (taxon in taxa) {
      train_rows <- train[train$taxon == taxon, ]
      test_rows <- test[test$taxon == taxon, ]
      caught <- train_rows[train_rows$present, ]
      if (nrow(caught) < MIN_CAUGHT) next
      presence_fit <- suppressWarnings(glm(presence_formula, family = quasibinomial(), data = train_rows,
                                           weights = weight))
      start <- coef(lm(log_density_formula, data = caught, weights = weight))
      start[is.na(start)] <- 0
      best <- optim(start, gamma_deviance, gamma_gradient, X = model.matrix(density_formula, caught),
                    y = caught$density_100m2, w = caught$weight, method = "BFGS",
                    control = list(maxit = 2000, reltol = 1e-12))
      density_fit <- suppressWarnings(glm(density_formula, family = Gamma(link = "log"), data = caught,
                                          weights = weight, start = best$par))
      if (!density_fit$converged) log_msg(scheme, " fold ", k, ", ", taxon, ": density regression did not converge")
      p_present <- predict(presence_fit, newdata = test_rows, type = "response")
      mean_density <- predict(density_fit, newdata = test_rows, type = "response")
      # the Gamma distribution of each row: shape = 1 / dispersion, rate = shape / mean
      shape <- 1 / summary(density_fit)$dispersion
      held_out[[paste(k, taxon)]] <- tibble(ProvReachID = test_rows$ProvReachID, taxon = taxon,
                                            density_100m2 = test_rows$density_100m2, weight = test_rows$weight,
                                            gate = pmin(pmax(1 - p_present, 1e-3), 1 - 1e-3),
                                            concentration = shape, rate = shape / mean_density)
    }
  }
  held_out <- bind_rows(held_out)

  for (taxon in taxa) {
    rows <- held_out[held_out$taxon == taxon, ]
    present <- rows$density_100m2 > 0
    # per reach: the observed and the predicted median density of the surveys that caught the taxon
    reach_values <- rows[present, ] %>%
      group_by(ProvReachID) %>%
      summarise(observed = median(density_100m2), predicted = median(qgamma(0.5, concentration, rate)),
                .groups = "drop")
    fit <- calibration(reach_values$observed, reach_values$predicted)
    by_taxon[[paste(scheme, taxon)]] <- tibble(
      scheme = scheme, taxon = taxon,
      density_nll = density_nll(rows$density_100m2, rows, rows$weight),
      auc = auc(present, 1 - rows$gate, rows$weight),
      presence_slope = presence_slope(present, 1 - rows$gate, rows$weight),
      coverage_80 = coverage_80(rows$density_100m2, rows, rows$weight),
      own_rho_density = rank_cor(reach_values$observed, reach_values$predicted),
      own_slope_density = fit[["slope"]])
  }
  log_msg(scheme, ": benchmark fitted for ", length(taxa), " taxa")
}
by_taxon <- bind_rows(by_taxon)
write_csv(by_taxon, path_int("support", "S05", "by_taxon.csv"))

# the median of the taxa, next to that of the model
measure_columns <- setdiff(names(by_taxon), c("scheme", "taxon"))
benchmark <- by_taxon %>%
  group_by(scheme) %>%
  summarise(across(all_of(measure_columns), ~ median(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(model = "benchmark (regressions per taxon)", .before = 1)
main_model <- read_csv(path_int("evaluation", "measures.csv"), show_col_types = FALSE) %>%
  filter(scheme %in% SCHEMES, taxon == "median of taxa", statistic == "estimate") %>%
  select(scheme, all_of(measure_columns)) %>%
  mutate(model = "model", .before = 1)
comparison <- arrange(bind_rows(main_model, benchmark), scheme, model)
write_csv(comparison, path_out("support", "S05_benchmark.csv"))
log_msg("median of taxa, benchmark against the model:\n",
        paste(capture.output(print(as.data.frame(mutate(comparison, across(where(is.numeric), ~ signif(.x, 3)))))),
              collapse = "\n"))
log_msg("---- S05 finished")
