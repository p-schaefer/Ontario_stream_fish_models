# Step 05: tuning ---------------------------------------------------------------------------------------------------
# The settings of the density model (lightgbmlss, DART), in two parts, both on the tuning folds (random reaches).
#   1. Search   Optuna's multivariate TPE sampler proposes settings, each trial is scored by the weighted
#               cross-validated negative log-likelihood (NLL), and the score is reported back. DART cannot stop
#               early, so the number of boosting rounds is one of the settings and every fit runs to it. The search
#               runs in chunks of four hours. After each chunk it ends if it is stable and none of the best trials
#               lies near a bound of the search space; a bound that binds is moved out and the search goes on. It
#               also ends at the time ceiling. The best trial gives the settings.
#               The tree-size, split and taxon-split settings are capped on the side of shallow trees with large
#               leaves, and a capped bound is never moved out. Such trees fit the densities of the common taxa
#               slightly better, but leave little room for taxon-specific responses to habitat and land cover: the
#               taxon identity then takes nearly all of the differences between taxa (supporting analysis S02).
#   2. Rounds   More rounds sharpen the probabilities of presence but make the density distributions too narrow, and
#               the NLL does not weigh the two as the predictions are used. The settings of part 1 are refitted for
#               a grid of round counts around the searched one. The chosen count is the one whose calibration slope
#               of presence is closest to 1, among the counts where the central 80% of the predicted distributions
#               still holds at least 75% of the caught densities (medians over the taxa).
# The typical survey is refitted within each fold (fold_tables). The search is stored, so a rerun continues it.
# Writes (data/interim/tuning/): optuna.db, search_space.csv, bounds.csv, trials.csv, rounds.csv, params.json

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("05_tune")

TUNING_FOLDS <- "fold_reach_1"
N_STARTUP <- 30                   # random trials before the sampler starts to learn
CHUNK_MIN <- 240                  # the search is checked for stability and binding bounds after every chunk
MAX_SEARCH_MIN <- 3 * 24 * 60     # time ceiling of the search
# Stable: at least 60 trials, less than 5% of the whole gain made in the last quarter of the trials, and less than
# 0.002 NLL gained over the last 10 trials
STABLE_MIN_TRIALS <- 60
STABLE_LAST_QUARTER <- 0.05
STABLE_LAST_10 <- 0.002
# A bound binds if one of the 10 best trials lies within 5% of the range from it; it then moves out by a factor of 2
# (settings searched on the log scale) or by half the range, never beyond the hard limit of the setting
TOP_TRIALS <- 10
BOUND_MARGIN <- 0.05
BOUND_WIDEN <- 2

# The search space. capped: the bound that is never moved out (low or high).
SEARCH_SPACE <- tibble::tribble(
  ~parameter,                ~type,   ~low,  ~high, ~log,  ~capped, ~hard_low, ~hard_high,
  # deep trees with small leaves: at least 300 leaves, at most 30 rows in a leaf
  "num_leaves",              "int",   300,   1024,  TRUE,  "low",   2,         131072,
  "min_data_in_leaf",        "int",   10,    30,    TRUE,  "high",  1,         Inf,
  # at most 55% of the predictors offered at a split, so that the strongest ones cannot take every split
  "feature_fraction_bynode", "float", 0.35,  0.55,  FALSE, "high",  0.05,      1,
  # weak penalties on leaves and splits; strong ones would act as a second limit on the leaf size
  "lambda_l1",               "float", 1e-4,  0.01,  TRUE,  "high",  0,         Inf,
  "lambda_l2",               "float", 1e-4,  1,     TRUE,  "high",  0,         Inf,
  "min_sum_hessian_in_leaf", "float", 1e-4,  1,     TRUE,  "high",  0,         Inf,
  "min_gain_to_split",       "float", 1e-4,  0.01,  TRUE,  "high",  0,         Inf,
  # splits on the taxon: taxa are split in groups, small groups allowed, weak smoothing and penalty
  "max_cat_to_onehot",       "int",   1,     3,     FALSE, "high",  1,         Inf,
  "cat_smooth",              "float", 0.01,  25,    TRUE,  "high",  0,         Inf,
  "cat_l2",                  "float", 1e-4,  2,     TRUE,  "high",  0,         Inf,
  "min_data_per_group",      "int",   1,     10,    TRUE,  "high",  1,         Inf,
  # the other settings are free
  "bagging_fraction",        "float", 0.3,   1,     FALSE, "",      0.05,      1,
  "drop_rate",               "float", 0.01,  0.5,   FALSE, "",      0,         1,
  "skip_drop",               "float", 0.1,   0.8,   FALSE, "",      0,         1,
  "learning_rate",           "float", 0.005, 0.1,   TRUE,  "",      1e-5,      1,
  "rounds",                  "int",   250,   1500,  TRUE,  "",      10,        10000)

# Settings that are not searched (xgboost_dart_mode is searched as well: TRUE or FALSE)
FIXED_SETTINGS <- list(boosting = "dart", max_depth = -1L, bagging_freq = 1L, max_drop = 50L,
                       feature_pre_filter = FALSE,      # needed when min_data_in_leaf is searched
                       verbose = -1L)

# Part 2: the round counts tried, as multiples of the searched count, and the coverage that must be kept
ROUNDS_GRID <- c(0.8, 1, 1.2, 1.5, 1.85, 2.2)
COVERAGE_FLOOR <- 0.75

if (pub_test) {                   # test windows: a few trials of few rounds
  CHUNK_MIN <- 1
  MAX_SEARCH_MIN <- 3
  STABLE_MIN_TRIALS <- 3
  N_STARTUP <- 2
  SEARCH_SPACE$low[SEARCH_SPACE$parameter == "rounds"] <- 5
  SEARCH_SPACE$high[SEARCH_SPACE$parameter == "rounds"] <- 20
}

library(reticulate)
init_python()
optuna <- import("optuna")
optuna$logging$set_verbosity(optuna$logging$WARNING)
package_version <- import("importlib.metadata")$version
log_msg("Python ", py_config()$version, " | lightgbmlss ", package_version("lightgbmlss"), " | lightgbm ",
        package_version("lightgbm"), " | optuna ", package_version("optuna"))

# ---- The tuning folds ---------------------------------------------------------------------------------------------
model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
row_fold <- folds[[TUNING_FOLDS]][match(model_table$ProvReachID, folds$ProvReachID)]

fold_sets <- list()
for (k in sort(unique(row_fold))) {
  fold <- fold_tables(model_table, row_fold == k)
  train <- model_data(fold$train, taxa)
  test <- model_data(fold$test, taxa)
  fold_sets[[length(fold_sets) + 1]] <- list(train = lss_dataset(train), X = test$X, y = test$y, w = test$w,
                                             taxon = fold$test$taxon)
}
log_msg(length(fold_sets), " folds (", TUNING_FOLDS, "), ", length(PREDICTORS), " predictors, ", nrow(model_table),
        " survey x taxon rows")

# ---- 1. Search ----------------------------------------------------------------------------------------------------
# The trials stored so far, in order, with the time searched and the best score up to each trial
stored_trials <- function(study) {
  frame <- py_to_r(study$trials_dataframe(attrs = c("number", "value", "state", "params", "user_attrs")))
  if (nrow(frame) == 0) return(NULL)
  frame <- as_tibble(frame) %>% arrange(number)
  if (!"user_attrs_minutes" %in% names(frame)) frame$user_attrs_minutes <- 0
  frame %>%
    mutate(value = as.numeric(value),
           minutes = coalesce(as.numeric(user_attrs_minutes), 0),
           best_so_far = cummin(if_else(state == "COMPLETE" & is.finite(value), value, Inf)),
           search_min = cumsum(minutes))
}

is_stable <- function(trials) {
  finished <- filter(trials, state == "COMPLETE", is.finite(value))
  if (nrow(finished) < 2) return(FALSE)
  best <- min(finished$value)
  gain <- finished$value[1] - best
  n <- nrow(trials)
  share_last_quarter <- if (gain > 0) (trials$best_so_far[ceiling(0.75 * n)] - best) / gain else 0
  gain_last_10 <- if (n > 10) trials$best_so_far[n - 10] - best else Inf
  n >= STABLE_MIN_TRIALS && share_last_quarter < STABLE_LAST_QUARTER && gain_last_10 < STABLE_LAST_10
}

# For each searched setting: the range of its values in the best trials, and whether its low or high bound binds
binding_bounds <- function(trials, space) {
  top <- trials %>%
    filter(state == "COMPLETE", is.finite(value)) %>%
    arrange(value) %>%
    head(TOP_TRIALS)
  bounds <- select(space, parameter, low, high)
  bounds$best_low <- NA_real_
  bounds$best_high <- NA_real_
  bounds$binds_low <- FALSE
  bounds$binds_high <- FALSE
  for (i in seq_len(nrow(space))) {
    values <- top[[paste0("params_", space$parameter[i])]]
    values <- values[!is.na(values)]
    if (length(values) == 0) next
    to_scale <- if (space$log[i]) log else identity
    position <- (to_scale(values) - to_scale(space$low[i])) / (to_scale(space$high[i]) - to_scale(space$low[i]))
    bounds$best_low[i] <- min(values)
    bounds$best_high[i] <- max(values)
    bounds$binds_low[i] <- min(position) < BOUND_MARGIN && space$low[i] > space$hard_low[i] &&
      space$capped[i] != "low"
    bounds$binds_high[i] <- max(position) > 1 - BOUND_MARGIN && space$high[i] < space$hard_high[i] &&
      space$capped[i] != "high"
  }
  bounds
}

space_file <- path_int("tuning", "search_space.csv")
storage <- paste0("sqlite:///", normalizePath(path_int("tuning", "optuna.db"), winslash = "/", mustWork = FALSE))

if (!is_done("tune", "search")) {
  started <- Sys.time()

  # the search space as stored (with any bounds moved out), or as listed above
  if (file.exists(space_file)) {
    space <- read_csv(space_file, show_col_types = FALSE, na = character())
  } else {
    space <- mutate(SEARCH_SPACE, start_low = low, start_high = high)
  }

  # the sampler's seed moves on with the stored trials, so a search that is continued does not repeat its first draws
  n_stored <- tryCatch(length(optuna$load_study(study_name = "density", storage = storage)$trials),
                       error = function(e) 0L)
  sampler <- optuna$samplers$TPESampler(n_startup_trials = as.integer(N_STARTUP), multivariate = TRUE,
                                        warn_independent_sampling = FALSE, seed = as.integer(cfg$seed + n_stored))
  study <- optuna$create_study(study_name = "density", storage = storage, direction = "minimize", sampler = sampler,
                               load_if_exists = TRUE)

  repeat {
    trials <- stored_trials(study)
    searched_min <- if (is.null(trials)) 0 else max(trials$search_min)

    # stable: end the search, or move out the bounds that bind and go on
    if (!is.null(trials) && is_stable(trials)) {
      bounds <- binding_bounds(trials, space)
      binding <- which(bounds$binds_low | bounds$binds_high)
      if (length(binding) == 0) {
        log_msg("search stable after ", nrow(trials), " trials; no bound binds")
        break
      }
      for (i in binding) {
        half_range <- (space$high[i] - space$low[i]) / 2
        if (bounds$binds_low[i]) {
          new_low <- if (space$log[i]) space$low[i] / BOUND_WIDEN else space$low[i] - half_range
          space$low[i] <- max(new_low, space$hard_low[i])
        }
        if (bounds$binds_high[i]) {
          new_high <- if (space$log[i]) space$high[i] * BOUND_WIDEN else space$high[i] + half_range
          space$high[i] <- min(new_high, space$hard_high[i])
        }
        if (space$type[i] == "int") {
          space$low[i] <- floor(space$low[i])
          space$high[i] <- ceiling(space$high[i])
        }
      }
      log_msg("bounds moved out for ", paste(space$parameter[binding], collapse = ", "), "; the search goes on")
    }
    if (searched_min >= MAX_SEARCH_MIN) {
      log_msg("time ceiling reached (", round(searched_min), " min)")
      break
    }
    write_csv(space, space_file)

    # one chunk of trials
    chunk_started <- Sys.time()
    chunk_min <- min(CHUNK_MIN, MAX_SEARCH_MIN - searched_min)
    while (as.numeric(difftime(Sys.time(), chunk_started, units = "mins")) < chunk_min) {
      trial_started <- Sys.time()
      trial <- study$ask()

      # the settings of this trial
      params <- FIXED_SETTINGS
      for (i in seq_len(nrow(space))) {
        name <- space$parameter[i]
        if (space$type[i] == "int") {
          params[[name]] <- trial$suggest_int(name, as.integer(space$low[i]), as.integer(space$high[i]),
                                              log = space$log[i])
        } else {
          params[[name]] <- trial$suggest_float(name, space$low[i], space$high[i], log = space$log[i])
        }
      }
      params$xgboost_dart_mode <- trial$suggest_categorical("xgboost_dart_mode", c(TRUE, FALSE))
      rounds <- as.integer(params$rounds)
      params$rounds <- NULL
      params$num_threads <- as.integer(cfg$compute$model_threads)
      params$seed <- as.integer(cfg$seed)

      # the mean NLL of the held-out parts; a setting whose training fails or diverges scores Inf
      fold_nll <- rep(Inf, length(fold_sets))
      for (k in seq_along(fold_sets)) {
        fold <- fold_sets[[k]]
        model <- new_model()
        trained <- tryCatch({
          model$train(params, fold$train, num_boost_round = rounds)
          TRUE
        }, error = function(e) {
          log_msg("trial ", trial$number, " fold ", k, " failed: ", conditionMessage(e))
          FALSE
        })
        if (!trained) break
        fold_nll[k] <- density_nll(fold$y, model_params(model, fold$X, calibrated = FALSE), fold$w)
      }
      score <- mean(fold_nll)
      if (!is.finite(score)) score <- Inf
      minutes <- as.numeric(difftime(Sys.time(), trial_started, units = "mins"))
      trial$set_user_attr("minutes", minutes)
      study$tell(trial, score)
      log_msg("trial ", trial$number, " CV NLL ", signif(score, 6), " (", rounds, " rounds, ", round(minutes, 1),
              " min)")
    }
    log_msg("best CV NLL so far ", signif(study$best_value, 6))
  }

  trials <- stored_trials(study)
  bounds <- binding_bounds(trials, space)
  still_binding <- bounds$parameter[bounds$binds_low | bounds$binds_high]
  if (length(still_binding) > 0) log_msg("bounds still binding at the end: ", paste(still_binding, collapse = ", "))
  write_csv(space, space_file)
  write_csv(trials, path_int("tuning", "trials.csv"))
  write_csv(bounds, path_int("tuning", "bounds.csv"))

  # the settings of the best trial
  best <- study$best_trial
  settings <- FIXED_SETTINGS
  for (name in setdiff(space$parameter, "rounds")) settings[[name]] <- best$params[[name]]
  settings$xgboost_dart_mode <- best$params$xgboost_dart_mode
  searched <- list(settings = settings, rounds_searched = best$params$rounds, cv_nll = best$value)
  jsonlite::write_json(searched, path_int("tuning", "searched.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  mark_done("tune", "search", started, trials = nrow(trials), best_trial = best$number,
            cv_nll = signif(best$value, 6), rounds = best$params$rounds, stable = is_stable(trials),
            binding_bounds = length(still_binding))
}

# ---- 2. Rounds ----------------------------------------------------------------------------------------------------
if (!is_done("tune", "rounds")) {
  started <- Sys.time()
  searched <- jsonlite::read_json(path_int("tuning", "searched.json"), simplifyVector = TRUE)
  params <- searched$settings
  params$num_threads <- as.integer(cfg$compute$model_threads)
  params$seed <- as.integer(cfg$seed)
  grid <- unique(pmax(1, round(ROUNDS_GRID * searched$rounds_searched)))

  # a count that is already in the table is not fitted again
  rounds_file <- path_int("tuning", "rounds.csv")
  results <- if (file.exists(rounds_file)) read_csv(rounds_file, show_col_types = FALSE) else NULL

  for (rounds in setdiff(grid, results$rounds)) {
    count_started <- Sys.time()
    held_out <- list()
    for (k in seq_along(fold_sets)) {
      fold <- fold_sets[[k]]
      model <- new_model()
      model$train(params, fold$train, num_boost_round = as.integer(rounds))
      held_out[[k]] <- bind_cols(tibble(taxon = fold$taxon, density = fold$y, weight = fold$w),
                                 model_params(model, fold$X, calibrated = FALSE))
    }
    held_out <- bind_rows(held_out)

    # the measures of each taxon, then their medians
    per_taxon <- list()
    for (taxon in taxa) {
      rows <- held_out[held_out$taxon == taxon, ]
      present <- rows$density > 0
      per_taxon[[taxon]] <- tibble(auc = auc(present, 1 - rows$gate, rows$weight),
                                   presence_slope = presence_slope(present, 1 - rows$gate, rows$weight),
                                   coverage_80 = coverage_80(rows$density, rows, rows$weight),
                                   nll = density_nll(rows$density, rows, rows$weight))
    }
    per_taxon <- bind_rows(per_taxon)
    result <- tibble(rounds = rounds,
                     auc = median(per_taxon$auc, na.rm = TRUE),
                     presence_slope = median(per_taxon$presence_slope, na.rm = TRUE),
                     coverage_80 = median(per_taxon$coverage_80, na.rm = TRUE),
                     nll = median(per_taxon$nll, na.rm = TRUE),
                     minutes = round(as.numeric(difftime(Sys.time(), count_started, units = "mins")), 1))
    results <- bind_rows(results, result)
    write_csv(select(results, -any_of("chosen")), rounds_file)
    log_msg(rounds, " rounds: presence slope ", round(result$presence_slope, 3), ", AUC ", round(result$auc, 4),
            ", coverage ", round(100 * result$coverage_80), "%, NLL ", round(result$nll, 4), " (", result$minutes,
            " min)")
  }

  # the count with the slope closest to 1 among those that keep the coverage; if none does, the best covered
  results <- results %>% filter(rounds %in% grid) %>% arrange(rounds)
  off_one <- abs(results$presence_slope - 1)
  off_one[is.na(off_one) | is.na(results$coverage_80) | results$coverage_80 < COVERAGE_FLOOR] <- Inf
  if (any(is.finite(off_one))) {
    chosen <- results$rounds[which.min(off_one)]
  } else {
    chosen <- results$rounds[which.max(coalesce(results$coverage_80, 0))]
    log_msg("no round count keeps the coverage of ", 100 * COVERAGE_FLOOR, "%: the best covered count is taken")
  }
  results$chosen <- results$rounds == chosen
  write_csv(results, rounds_file)

  tuned <- list(settings = searched$settings, rounds = chosen, rounds_searched = searched$rounds_searched,
                cv_nll_search = searched$cv_nll)
  jsonlite::write_json(tuned, path_int("tuning", "params.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  mark_done("tune", "rounds", started, rounds = chosen, rounds_searched = searched$rounds_searched)
}
log_msg("---- step 05 finished")
