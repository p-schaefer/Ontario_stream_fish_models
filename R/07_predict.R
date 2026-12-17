# Step 07: predictions ----------------------------------------------------------------------------------------------
#   1. Predictions      every reach with land cover x modelled taxon, at the reach's typical survey, from joint draws:
#                       P(present); the density per m2 as quantiles over all draws, as quartiles given presence and
#                       as the mean; the community metrics of the reach. Two sets:
#                       - ensemble: the fold models of the ensemble schemes (step 06). A reach without surveys is
#                         predicted by all of them; a sampled reach only by the models that did not see it (one per
#                         scheme). Each model gives an equal share of the draws.
#                       - final: the model fitted on all surveys (the model of the SHAP values, step 08); at sampled
#                         reaches its predictions are in-sample.
#   2. Applicability    per reach, the area of applicability (the dissimilarity index of Meyer and Pebesma 2021 over
#                       the landscape predictors: skewed ones transformed, all standardised and weighted by their
#                       mean |SHAP| in the final model; a missing predictor is left out), and the expected accuracy
#                       at the reach's distance to the nearest sampled reach (from the distance bins of step 06)
#   3. Survey effects   the mean change of the logit of P(present) and of the log density given presence with the
#                       relative sampled area and effort (final model, sampled reaches), for the survey planner of
#                       the app
# Writes (data/interim/predictions/): <set>/<unit>_taxa.csv, <set>/<unit>_community.csv (set: ensemble, final),
#   applicability.csv, applicability_weights.csv, accuracy_distance_curve.csv, survey_effects.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("07_predict")
init_python()

CHUNK_REACHES <- 500              # reaches simulated at once (memory: reaches x taxa x draws)
# Area of applicability: predictors transformed before they are standardised, so that a few extreme values (large
# rivers, steep reaches) do not set their scale. Land-cover shares get the logit of 0.025 + 0.95 x share.
LOG_PREDICTORS <- "hb_UCA"
LOG1P_PREDICTORS <- "hb_Slope"
LOGIT_ADJUST <- 0.025
# The threshold comes from the dissimilarity of each sampled reach to the sampled reaches of other watershed folds
# (random-reach folds nearly always hold a near-identical reach)
THRESHOLD_FOLDS <- "fold_quaternary_2"
# Survey effects: relative log area and log effort from about 0.22 to 4.5 times the typical value
EFFECT_GRID <- seq(-1.5, 1.5, by = 0.25)
EFFECT_REACHES <- 1500

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
traits <- read_csv(path_int("fish", "taxa.csv"), show_col_types = FALSE) %>% filter(modelled)
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(!is.na(LDI_HAiFLS_mean))
if (pub_draft) reaches <- filter(reaches, in_model)      # draft: the model units only
units <- unique(reaches$work_unit)
sampled <- unique(model_table$ProvReachID)

# The final model, and the fold models of the ensemble with the reaches each one did not see
final_model <- load_model_file(path_int("models", "final"))
ensemble <- list()
for (scheme in ENSEMBLE_SCHEMES) {
  for (k in sort(unique(folds[[scheme]]))) {
    ensemble[[paste0(scheme, "_", k)]] <- list(scheme = scheme,
                                               model = load_model_file(path_int("models", scheme, paste0("fold_", k))),
                                               held_out = folds$ProvReachID[folds[[scheme]] == k])
  }
}
log_msg(nrow(reaches), " reaches with land cover in ", length(units), " work units, ", length(taxa), " taxa, ",
        N_DRAWS, " draws; ensemble of ", length(ensemble), " fold models")

# the draws of a reach without surveys come in equal blocks from every model, those of a sampled reach in equal
# blocks from the one model per scheme that held it out
unsampled_block <- N_DRAWS / length(ensemble)
sampled_block <- N_DRAWS / length(ENSEMBLE_SCHEMES)
if (unsampled_block %% length(STANDARD_YEARS) != 0 || sampled_block %% length(STANDARD_YEARS) != 0) {
  stop("the number of draws (", N_DRAWS, ") must divide evenly over the ", length(ensemble), " fold models and the ",
       length(STANDARD_YEARS), " standard years")
}

# ---- 1. Predictions -----------------------------------------------------------------------------------------------
for (unit in units) {
  for (set in c("ensemble", "final")) {
    task <- paste0("predict_", set)
    if (is_done(task, unit)) next
    started <- Sys.time()
    set.seed(cfg$seed + match(unit, units))
    ids <- reaches$ProvReachID[reaches$work_unit == unit]
    chunks <- split(ids, ceiling(seq_along(ids) / CHUNK_REACHES))
    taxa_out <- list()
    community_out <- list()

    for (chunk in seq_along(chunks)) {
      # one row per reach x taxon with the reach predictors
      rows <- tidyr::expand_grid(ProvReachID = chunks[[chunk]], taxon = taxa) %>%
        left_join(reaches, by = "ProvReachID")
      n <- nrow(rows)

      if (set == "final") {
        draws <- simulate_typical(rows, final_model, taxa, N_DRAWS)
        p_present <- draws$p_present
      } else {
        draws <- list(density = matrix(NA_real_, n, N_DRAWS), present = matrix(FALSE, n, N_DRAWS))
        p_sum <- numeric(n)
        p_models <- numeric(n)
        is_sampled <- rows$ProvReachID %in% sampled
        for (m in seq_along(ensemble)) {
          member <- ensemble[[m]]
          for (group in c("unsampled", "sampled")) {
            if (group == "unsampled") {
              target <- which(!is_sampled)
              block <- unsampled_block
              position <- m
            } else {
              target <- which(is_sampled & rows$ProvReachID %in% member$held_out)
              block <- sampled_block
              position <- match(member$scheme, ENSEMBLE_SCHEMES)
            }
            if (length(target) == 0) next
            columns <- ((position - 1) * block + 1):(position * block)
            member_draws <- simulate_typical(rows[target, ], member$model, taxa, block)
            draws$density[target, columns] <- member_draws$density
            draws$present[target, columns] <- member_draws$present
            p_sum[target] <- p_sum[target] + member_draws$p_present
            p_models[target] <- p_models[target] + 1
          }
        }
        p_present <- p_sum / p_models
      }

      taxa_out[[chunk]] <- rows %>%
        select(ProvReachID, taxon) %>%
        mutate(p_present = p_present) %>%
        bind_cols(summarise_draws(draws$density, draws$present, "density"))
      community_out[[chunk]] <- community_metrics(rows, draws, traits) %>% rename(ProvReachID = community)
    }
    write_csv(bind_rows(taxa_out), path_int("predictions", set, paste0(unit, "_taxa.csv")))
    write_csv(bind_rows(community_out), path_int("predictions", set, paste0(unit, "_community.csv")))
    mark_done(task, unit, started, reaches = length(ids))
  }
}

# ---- 2. Area of applicability and expected accuracy ---------------------------------------------------------------
# The landscape predictors of a reach, standardised by the sampled reaches and weighted by their importance: the mean
# |SHAP| of the final model over the sampled reach x taxon rows, presence and density added
landscape <- c(names(HABITAT_FIELDS), LAND_COVER_PREDICTORS)
sampled_reaches <- filter(reaches, ProvReachID %in% sampled)
sampled_rows <- tidyr::expand_grid(ProvReachID = sampled_reaches$ProvReachID, taxon = taxa) %>%
  left_join(sampled_reaches, by = "ProvReachID")
shap <- shap_typical(final_model, sampled_rows, taxa)
importance <- colMeans(abs(shap$presence[, landscape])) + colMeans(abs(shap$density[, landscape]))
weights <- unname(importance / sum(importance))

logit_predictors <- grep("^nr_.*_prop$", landscape, value = TRUE)
transform_name <- rep("none", length(landscape))
transform_name[landscape %in% LOG_PREDICTORS] <- "log"
transform_name[landscape %in% LOG1P_PREDICTORS] <- "log1p"
transform_name[landscape %in% logit_predictors] <- "logit"

transformed <- function(d) {
  m <- as.matrix(d[landscape])
  for (col in LOG_PREDICTORS) m[, col] <- log(m[, col])
  for (col in LOG1P_PREDICTORS) m[, col] <- log1p(pmax(m[, col], 0))
  for (col in logit_predictors) {
    share <- LOGIT_ADJUST + (1 - 2 * LOGIT_ADJUST) * m[, col]
    m[, col] <- log(share / (1 - share))
  }
  m
}

sampled_transformed <- transformed(sampled_reaches)
centre <- colMeans(sampled_transformed, na.rm = TRUE)
spread <- apply(sampled_transformed, 2, sd, na.rm = TRUE)

# The transformed predictors, standardised by the sampled reaches and multiplied by their weight; missing values
# stay missing
scaled <- function(d) {
  m <- transformed(d)
  m <- sweep(m, 2, centre, "-")
  m <- sweep(m, 2, spread, "/")
  sweep(m, 2, weights, "*")
}

# The weighted distance from each row of `query` to every row of `train`, over the predictors both rows have. A
# missing predictor is left out and the squared distance scaled up by the share of the weight left out, so that a
# missing value neither adds dissimilarity nor makes a reach look more similar. Returns the distance to the nearest
# row, or with all = TRUE the whole [query, train] matrix.
weighted_distance <- function(query, train, all = FALSE) {
  squared_weights <- weights^2
  nearest <- numeric(nrow(query))
  full <- if (all) matrix(NA_real_, nrow(query), nrow(train)) else NULL
  for (start in seq(1, nrow(query), by = 500)) {
    rows <- start:min(start + 499, nrow(query))
    sum_squares <- matrix(0, length(rows), nrow(train))
    weight_used <- matrix(0, length(rows), nrow(train))
    for (j in seq_along(weights)) {
      difference <- outer(query[rows, j], train[, j], "-")^2
      used <- !is.na(difference)
      difference[!used] <- 0
      sum_squares <- sum_squares + difference
      weight_used <- weight_used + used * squared_weights[j]
    }
    distance <- sqrt(sum_squares * sum(squared_weights) / weight_used)
    nearest[rows] <- apply(distance, 1, min, na.rm = TRUE)
    if (all) full[rows, ] <- distance
  }
  if (all) full else nearest
}

train <- scaled(sampled_reaches)
train_pairs <- weighted_distance(train, train, all = TRUE)
mean_distance <- mean(train_pairs[upper.tri(train_pairs)], na.rm = TRUE)

# The threshold: the upper quartile + 1.5 IQR of the dissimilarity of each sampled reach to the sampled reaches of
# the other folds
reach_fold <- folds[[THRESHOLD_FOLDS]][match(sampled_reaches$ProvReachID, folds$ProvReachID)]
train_dissimilarity <- numeric(nrow(train))
for (k in unique(reach_fold)) {
  inside <- reach_fold == k
  train_dissimilarity[inside] <- weighted_distance(train[inside, , drop = FALSE], train[!inside, , drop = FALSE]) /
    mean_distance
}
threshold <- quantile(train_dissimilarity, 0.75) + 1.5 * IQR(train_dissimilarity)
dissimilarity <- weighted_distance(scaled(reaches), train) / mean_distance

# Expected accuracy: per distance bin, the measures of the held-out reaches of the bin (step 06), averaged over the
# CV schemes weighted by their reaches. AUC and rho are the medians of the taxa, the NLL is pooled over all surveys.
nearest_sample_km <- nabor::knn(as.matrix(sampled_reaches[c("x", "y")]), as.matrix(reaches[c("x", "y")]),
                                k = 1)$nn.dists[, 1] / 1000
bins <- read_csv(path_int("evaluation", "measures_distance_bins.csv"), show_col_types = FALSE) %>%
  filter(statistic == "estimate")
pooled_nll <- bins %>%
  filter(taxon == "all taxa") %>%
  select(scheme, bin, density_nll)
curve <- bins %>%
  filter(taxon == "median of taxa") %>%
  select(-density_nll) %>%
  left_join(pooled_nll, by = c("scheme", "bin")) %>%
  group_by(bin) %>%
  summarise(km = weighted.mean(km_median, reaches),
            auc = weighted.mean(auc, reaches, na.rm = TRUE),
            typical_rho_density = weighted.mean(typical_rho_density, reaches, na.rm = TRUE),
            density_nll = weighted.mean(density_nll, reaches, na.rm = TRUE),
            reaches = sum(reaches), .groups = "drop") %>%
  arrange(km)
write_csv(curve, path_int("predictions", "accuracy_distance_curve.csv"))

# the curve at a distance: linear between the bins, constant beyond its ends (with one bin only, its value)
curve_at <- function(value, km) {
  if (length(unique(curve$km)) < 2) return(rep(mean(value, na.rm = TRUE), length(km)))
  approx(curve$km, value, xout = km, rule = 2, ties = mean)$y
}

applicability <- tibble(
  ProvReachID = reaches$ProvReachID,
  work_unit = reaches$work_unit,
  in_model_units = reaches$in_model,
  dissimilarity = dissimilarity,
  in_aoa = dissimilarity <= threshold,
  nearest_sample_km = nearest_sample_km,
  expected_auc = curve_at(curve$auc, nearest_sample_km),
  expected_rho_density = curve_at(curve$typical_rho_density, nearest_sample_km),
  expected_density_nll = curve_at(curve$density_nll, nearest_sample_km),
  closer_than_evaluated = nearest_sample_km < min(curve$km),
  beyond_evaluated_distance = nearest_sample_km > max(curve$km))
write_csv(applicability, path_int("predictions", "applicability.csv"))
write_csv(tibble(predictor = landscape, transform = transform_name, weight = weights, centre = centre,
                 spread = spread),
          path_int("predictions", "applicability_weights.csv"))
log_msg("area of applicability: threshold ", signif(threshold, 3), "; inside: ",
        round(100 * mean(applicability$in_aoa[applicability$in_model_units]), 1), "% of the reaches of the model units")
log_msg("accuracy against distance from ", signif(min(curve$km), 3), " to ", signif(max(curve$km), 3), " km; ",
        round(100 * mean(applicability$closer_than_evaluated), 1), "% of reaches closer, ",
        round(100 * mean(applicability$beyond_evaluated_distance), 1), "% farther")

# ---- 3. Survey effects --------------------------------------------------------------------------------------------
# Per taxon, how the logit of P(present) and the log mean density given presence change when the relative log area
# (or log effort) of the survey is set to each value of a grid, with the other at 0: the mean over sampled reaches
# of the final model's predictions in the latest standard year. The app adds these changes to a reach's prediction
# at its typical survey, as an approximation for a planned survey of another size or effort.
set.seed(cfg$seed)
effect_reaches <- sample(sampled, min(EFFECT_REACHES, length(sampled)))
effect_rows <- tidyr::expand_grid(ProvReachID = effect_reaches, taxon = taxa) %>%
  left_join(reaches, by = "ProvReachID") %>%
  filter(!is.na(hb_UCA))
effect_rows <- with_typical_survey(effect_rows, max(STANDARD_YEARS))

mean_by_taxon <- function(rows) {
  p <- model_params(final_model, model_X(rows, taxa))
  tibble(taxon = rows$taxon, logit_p = qlogis(1 - p$gate), log_density = log(p$concentration / p$rate)) %>%
    group_by(taxon) %>%
    summarise(logit_p = mean(logit_p), log_density = mean(log_density), .groups = "drop")
}

reference <- mean_by_taxon(effect_rows)
effects <- list()
for (variable in c("survey_rel_area", "survey_rel_effort")) {
  for (value in EFFECT_GRID) {
    rows <- effect_rows
    rows[[variable]] <- value
    changed <- mean_by_taxon(rows)
    at_reference <- reference[match(changed$taxon, reference$taxon), ]
    effects[[paste(variable, value)]] <- tibble(taxon = changed$taxon,
                                                variable = sub("survey_rel_", "", variable),
                                                relative_log = value,
                                                change_logit_p = changed$logit_p - at_reference$logit_p,
                                                change_log_density = changed$log_density - at_reference$log_density)
  }
}
write_csv(bind_rows(effects), path_int("predictions", "survey_effects.csv"))
log_msg("survey effects: ", length(effect_reaches), " sampled reaches, ", length(EFFECT_GRID),
        " values each of relative log area and log effort")
log_msg("---- step 07 finished")
