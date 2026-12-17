# Step 08: SHAP -----------------------------------------------------------------------------------------------------
# Exact TreeSHAP of the final model (step 06, all surveys), per taxon from the taxon's own trees (shap_by_parameter in
# functions.R), for the two components that are additive in SHAP:
#   presence   the logit of P(present)
#   density    the log of the mean density per 100 m2 given presence
# For every row: shap_base (the taxon's base value: its mean prediction over the training surveys) + the
# shap_<predictor> contributions = the component (checked against the model on a sample of rows).
#   1. Sampled reaches   presence and density of every sampled reach x taxon, at the reach's typical survey (relative
#                        area and effort 0, the standard day) in the SHAP year
#   2. Surveys           presence and density of every survey x taxon at its own conditions, for the response
#                        figures of the survey predictors
#   3. All reaches       presence and density of every reach with land cover x taxon, at its typical survey
#   4. Community metrics Shapley values of the community metrics of every reach's expected community, built from
#                        the taxon SHAP of part 3 (the metrics are not additive in the taxon SHAP); and the taxa
#                        that carry each predictor group's contribution to richness and total density
#   5. Held out          presence and density of every sampled reach x taxon from the fold models of the ensemble
#                        that held the reach out (step 07), at the settings of part 3, as the mean over these models;
#                        and the community metrics of these contributions by the game of part 4
# Writes (data/interim/shap/): sampled.csv.gz, surveys.csv.gz, all/<unit>.csv.gz, community/<unit>.csv.gz,
#   community_taxa/<unit>.csv, additivity.csv, community_checks.csv, held_out/taxa.csv.gz, held_out/community.csv.gz

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("08_shap")
init_python()

SIGNIFICANT_DIGITS <- 4           # SHAP values are stored to this precision (file size)

final_model <- load_model_file(path_int("models", "final"))
model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))

# The components (a list of [row, predictor + base] matrices) as one table: a row per input row and component, with
# shap_base and one shap_ column per predictor
shap_table <- function(components, keys) {
  out <- list()
  for (component in names(components)) {
    m <- signif(components[[component]], SIGNIFICANT_DIGITS)
    colnames(m) <- paste0("shap_", colnames(m))
    out[[component]] <- bind_cols(keys, component = component, as_tibble(m))
  }
  bind_rows(out)
}

# Additivity: the largest difference between the contributions + base and the raw score of each distribution
# parameter of the model of all taxa, on the first 2,000 rows of X (so it also checks the trees of the taxa)
check_additivity <- function(X, label) {
  X <- X[seq_len(min(2000, nrow(X))), , drop = FALSE]
  by_parameter <- shap_by_parameter(final_model, X)
  raw <- reticulate::py_to_r(final_model$booster$predict(reticulate::r_to_py(X), raw_score = TRUE))
  raw <- matrix(raw, nrow = nrow(X))
  raw <- sweep(raw, 2, as.numeric(reticulate::py_to_r(final_model$start_values)), "+")
  max_abs_error <- numeric(length(by_parameter))
  for (j in seq_along(by_parameter)) max_abs_error[j] <- max(abs(rowSums(by_parameter[[j]]) - raw[, j]))
  tibble(check = label, parameter = seq_along(by_parameter), max_abs_error = max_abs_error)
}

additivity <- list()

# ---- 1. Sampled reaches -------------------------------------------------------------------------------------------
if (!is_done("shap_sampled", "all")) {
  started <- Sys.time()
  sampled <- distinct(model_table, ProvReachID, taxon, .keep_all = TRUE)
  out <- shap_table(shap_typical(final_model, sampled, taxa), select(sampled, ProvReachID, taxon))
  write_csv(out, path_int("shap", "sampled.csv.gz"))
  additivity$sampled <- check_additivity(model_X(with_typical_survey(sampled, SHAP_YEAR), taxa), "sampled reaches")
  mark_done("shap_sampled", "all", started, rows = nrow(out))
}

# ---- 2. Surveys at their own conditions ---------------------------------------------------------------------------
if (!is_done("shap_surveys", "all")) {
  started <- Sys.time()
  components <- shap_components(final_model, model_X(model_table, taxa))
  out <- shap_table(components, select(model_table, SampleEventID, ProvReachID, taxon))
  write_csv(out, path_int("shap", "surveys.csv.gz"))
  mark_done("shap_surveys", "all", started, rows = nrow(out))
}

# ---- 3. Every reach x taxon ---------------------------------------------------------------------------------------
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(!is.na(LDI_HAiFLS_mean))
if (pub_draft) reaches <- filter(reaches, in_model)      # draft: the model units only
units <- unique(reaches$work_unit)

for (unit in units) {
  if (is_done("shap_all", unit)) next
  started <- Sys.time()
  unit_reaches <- filter(reaches, work_unit == unit)
  rows <- tidyr::expand_grid(ProvReachID = unit_reaches$ProvReachID, taxon = taxa) %>%
    left_join(unit_reaches, by = "ProvReachID")
  out <- shap_table(shap_typical(final_model, rows, taxa), select(rows, ProvReachID, taxon))
  write_csv(out, path_int("shap", "all", paste0(unit, ".csv.gz")))
  if (unit == units[1]) {
    additivity$all <- check_additivity(model_X(with_typical_survey(rows, SHAP_YEAR), taxa), paste("all reaches,", unit))
  }
  mark_done("shap_all", unit, started, rows = nrow(out))
}

# ---- 4. Community metrics -----------------------------------------------------------------------------------------
# A community metric combines the taxa on the natural scale (sums, counts and ratios), so the taxon SHAP do not add up
# to it; the metric itself is attributed. The game: with a set S of predictors switched on, every taxon's components
# are its base value + the sum of the SHAP of the predictors in S, and the metric is computed from them for the
# expected community (expected_metrics): P(present) p = plogis(presence); expected density D = p * the mean density
# given presence. The empty set gives the baseline (every taxon at its base value, the same at every reach), the full
# set the expected metric. A predictor's Shapley value is its mean marginal effect on the metric over the orders in
# which the predictors are switched on, estimated from sampled orders (each with its reverse; the same orders for
# every reach of a work unit). Within every order the contributions add up exactly to the metric minus its baseline.
N_ORDERS <- 200                   # half of them the reverse of the others
COMMUNITY_METRICS <- c("total_richness", "tolerant_richness", "intolerant_richness", "total_density",
                       "coldwater_density", "tolerant_density", "intolerant_density", "sati_density")
traits <- read_csv(path_int("fish", "taxa.csv"), show_col_types = FALSE) %>% filter(modelled)
labels <- lookup("labels")

# The game for the reaches of a SHAP table (presence and density rows of every taxon at every reach). The orders are
# drawn after setting the seed of the configuration, so every call plays the same orders. Returns the presence rows
# (reach and taxon of each row), the reaches, the predictors, the expected metrics and their baseline
# [reach, metric], the marginal effects on the metrics summed over the orders and over their reverses apart
# [reach, metric, predictor, half], their mean phi (the Shapley values), and the mean marginal effects on each
# taxon's p and d [row, predictor]
community_game <- function(shap) {
  set.seed(cfg$seed)
  shap <- arrange(shap, component, ProvReachID, taxon)
  presence <- shap[shap$component == "presence", ]
  density <- shap[shap$component == "density", ]
  stopifnot(identical(presence$ProvReachID, density$ProvReachID), identical(presence$taxon, density$taxon))
  features <- setdiff(grep("^shap_", names(shap), value = TRUE), "shap_base")
  reach <- presence$ProvReachID
  reach_ids <- unique(reach)
  trait <- traits[match(presence$taxon, traits$taxon), ]
  s_p <- as.matrix(presence[, features])
  s_d <- as.matrix(density[, features])

  # every taxon at the base value, and with all its contributions
  p_base <- plogis(presence$shap_base)
  d_base <- p_base * exp(density$shap_base) / 100
  baseline <- expected_metrics(p_base, d_base, reach, trait)[, COMMUNITY_METRICS]
  p_full <- plogis(presence$shap_base + rowSums(s_p))
  d_full <- p_full * exp(density$shap_base + rowSums(s_d)) / 100
  value <- expected_metrics(p_full, d_full, reach, trait)[, COMMUNITY_METRICS]

  # the marginal effect of each predictor on the metrics [reach, metric, predictor], summed over the orders, kept
  # apart for the orders and their reverses (their difference measures the sampling noise); and on each taxon's p
  # and d [row, predictor], whose sums over the taxa are the contributions to richness and total density
  half <- array(0, c(length(reach_ids), length(COMMUNITY_METRICS), length(features), 2))
  row_p <- matrix(0, nrow(s_p), length(features))
  row_d <- matrix(0, nrow(s_p), length(features))
  for (i in seq_len(N_ORDERS / 2)) {
    order <- sample(length(features))
    for (h in 1:2) {
      logit <- presence$shap_base
      log_mean <- density$shap_base
      before <- baseline
      p_before <- p_base
      d_before <- d_base
      for (j in if (h == 1) order else rev(order)) {
        logit <- logit + s_p[, j]
        log_mean <- log_mean + s_d[, j]
        p <- plogis(logit)
        d <- p * exp(log_mean) / 100
        after <- expected_metrics(p, d, reach, trait)[, COMMUNITY_METRICS]
        half[, , j, h] <- half[, , j, h] + (after - before)
        row_p[, j] <- row_p[, j] + (p - p_before)
        row_d[, j] <- row_d[, j] + (d - d_before)
        before <- after
        p_before <- p
        d_before <- d
      }
    }
  }
  half <- half / (N_ORDERS / 2)
  list(presence = select(presence, ProvReachID, taxon), reach_ids = reach_ids, features = features, value = value,
       baseline = baseline, half = half, phi = (half[, , , 1] + half[, , , 2]) / 2, row_p = row_p / N_ORDERS,
       row_d = row_d / N_ORDERS)
}

# Per reach and metric of a game: the expected value, the baseline and the contributions
game_table <- function(game) {
  out <- list()
  for (m in seq_along(COMMUNITY_METRICS)) {
    contributions <- signif(game$phi[, m, ], SIGNIFICANT_DIGITS)
    colnames(contributions) <- game$features
    out[[m]] <- bind_cols(tibble(ProvReachID = game$reach_ids, metric = COMMUNITY_METRICS[m],
                                 value = game$value[, m], baseline = game$baseline[, m]),
                          as_tibble(contributions))
  }
  bind_rows(out)
}

# The checks of a game per metric: additivity, and the sampling noise relative to the size of the contributions
game_checks <- function(game) {
  max_additivity_error <- numeric(length(COMMUNITY_METRICS))
  sampling_noise <- numeric(length(COMMUNITY_METRICS))
  for (m in seq_along(COMMUNITY_METRICS)) {
    phi <- game$phi[, m, ]
    max_additivity_error[m] <- max(abs(rowSums(phi) - (game$value[, m] - game$baseline[, m])), na.rm = TRUE)
    sampling_noise[m] <- sum(abs(game$half[, m, , 1] - game$half[, m, , 2]), na.rm = TRUE) / 2 /
      sum(abs(phi), na.rm = TRUE)
  }
  tibble(metric = COMMUNITY_METRICS, reaches = length(game$reach_ids), max_additivity_error = max_additivity_error,
         sampling_noise = sampling_noise)
}

community_checks <- list()
for (unit in units) {
  if (is_done("shap_community", unit)) next
  started <- Sys.time()
  shap <- read_csv(path_int("shap", "all", paste0(unit, ".csv.gz")), show_col_types = FALSE, num_threads = 1)
  game <- community_game(shap)

  # which taxa carry the contributions of each predictor group to richness and total density: per taxon and group,
  # the sums over the reaches of the signed and of the absolute contribution
  groups <- labels$group[match(sub("^shap_", "", game$features), labels$name)]
  taxa_parts <- list()
  for (metric in c("total_richness", "total_density")) {
    rows <- if (metric == "total_richness") game$row_p else game$row_d
    for (group in unique(groups)) {
      in_group <- rowSums(rows[, groups == group, drop = FALSE])
      taxa_parts[[paste(metric, group)]] <- tibble(taxon = game$presence$taxon, value = in_group) %>%
        group_by(taxon) %>%
        summarise(reaches = n(), sum_signed = sum(value), sum_abs = sum(abs(value)), .groups = "drop") %>%
        mutate(metric = metric, group = group, .before = 1)
    }
  }
  write_csv(bind_rows(taxa_parts), path_int("shap", "community_taxa", paste0(unit, ".csv")))
  write_csv(game_table(game), path_int("shap", "community", paste0(unit, ".csv.gz")))
  community_checks[[unit]] <- bind_cols(work_unit = unit, game_checks(game))
  mark_done("shap_community", unit, started, reaches = length(game$reach_ids))
}
if (length(community_checks) > 0) {
  community_checks <- bind_rows(community_checks)
  file <- path_int("shap", "community_checks.csv")
  if (file.exists(file)) community_checks <- bind_rows(read_csv(file, show_col_types = FALSE), community_checks)
  write_csv(community_checks, file)
  log_msg("community SHAP: largest additivity error ", signif(max(community_checks$max_additivity_error), 3),
          ", largest sampling noise ", signif(100 * max(community_checks$sampling_noise), 2), "% of the contributions")
}

# ---- 5. Held-out contributions at the sampled reaches -------------------------------------------------------------
# The final model has seen the surveys of a sampled reach, and its contributions there are drawn towards what they
# found. These are the contributions of models that have not seen the reach: the fold models of the ensemble (as in
# step 07) that held it out, one per scheme. Every fold model gives the contributions of every taxon at the sampled
# reaches it held out, with the settings of part 3; per reach, taxon and component the mean over these models is kept,
# with their number (column models). The community metrics of these means come from the game of part 4.
if (!is_done("shap_held_out", "all")) {
  started <- Sys.time()
  folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
  sampled_reaches <- filter(reaches, in_model, ProvReachID %in% model_table$ProvReachID)
  from_folds <- list()
  for (scheme in ENSEMBLE_SCHEMES) {
    for (k in sort(unique(folds[[scheme]]))) {
      fold_started <- Sys.time()
      fold_model <- load_model_file(path_int("models", scheme, paste0("fold_", k)))
      fold_reaches <- sampled_reaches[sampled_reaches$ProvReachID %in% folds$ProvReachID[folds[[scheme]] == k], ]
      if (nrow(fold_reaches) == 0) next
      rows <- tidyr::expand_grid(ProvReachID = fold_reaches$ProvReachID, taxon = taxa) %>%
        left_join(fold_reaches, by = "ProvReachID")
      components <- shap_typical(fold_model, rows, taxa)
      for (component in names(components)) {
        m <- components[[component]]
        colnames(m) <- paste0("shap_", colnames(m))
        from_folds[[paste(scheme, k, component)]] <- bind_cols(select(rows, ProvReachID, taxon),
                                                               component = component, as_tibble(m))
      }
      log_msg(scheme, " fold ", k, ": ", nrow(fold_reaches), " reaches in ",
              round(as.numeric(difftime(Sys.time(), fold_started, units = "secs"))), " s")
    }
  }
  from_folds <- bind_rows(from_folds)

  # the mean over the models of each reach, taxon and component, in the layout of the files of part 3
  key <- paste(from_folds$ProvReachID, from_folds$taxon, from_folds$component, sep = "|")
  shap_columns <- grep("^shap_", names(from_folds), value = TRUE)
  sums <- rowsum(as.matrix(from_folds[, shap_columns]), key, reorder = FALSE)
  models <- rowsum(rep(1L, length(key)), key, reorder = FALSE)[, 1]
  first_row <- from_folds[match(rownames(sums), key), c("ProvReachID", "taxon", "component")]
  held_out <- bind_cols(first_row, models = unname(models), as_tibble(signif(sums / models, SIGNIFICANT_DIGITS))) %>%
    arrange(taxon, component, ProvReachID)
  write_csv(held_out, path_int("shap", "held_out", "taxa.csv.gz"))

  # the community metrics of these contributions
  game <- community_game(select(held_out, -models))
  write_csv(game_table(game), path_int("shap", "held_out", "community.csv.gz"))
  checks <- game_checks(game)
  per_reach <- distinct(held_out, ProvReachID, models)
  log_msg("held out: ", nrow(per_reach), " sampled reaches; models per reach: ",
          paste0(names(table(per_reach$models)), " (", table(per_reach$models), " reaches)", collapse = ", "),
          "; community metrics: largest additivity error ", signif(max(checks$max_additivity_error), 3),
          ", largest sampling noise ", signif(100 * max(checks$sampling_noise), 2), "% of the contributions")
  mark_done("shap_held_out", "all", started, reaches = nrow(per_reach), rows = nrow(held_out))
}

if (length(additivity) > 0) {
  additivity <- bind_rows(additivity)
  file <- path_int("shap", "additivity.csv")
  if (file.exists(file)) additivity <- bind_rows(read_csv(file, show_col_types = FALSE), additivity)
  write_csv(additivity, file)
  log_msg("additivity: largest |sum of SHAP - raw score| ", signif(max(additivity$max_abs_error), 3))
}
log_msg("---- step 08 finished")
