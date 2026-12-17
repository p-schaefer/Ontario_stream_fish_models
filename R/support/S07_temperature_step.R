# Supporting analysis S07: the step of density at the warm end of stream temperature ---------------------------------
# The density given presence of Creek Chub and Rainbow Darter steps up at the warm end of stream temperature (Fig. 6a).
# Which training surveys put the step there, and is it still there when the model is fitted without them?
#   1. The step       from the SHAP of step 08: the mean contribution of stream temperature to density at the reaches
#                     of the model units at STEP_AT degrees C and warmer, minus that at the reaches from BAND_LOW to
#                     STEP_AT, over the reaches where the taxon is likely enough to be present (P(present) above
#                     PRESENCE_THRESHOLD, as in the response figures)
#   2. Its surveys    the density trees of the final model with the largest mean contribution at the warm reaches
#                     (TOP_TREES; per tree, from each taxon's own trees, as in step 08): each tree's contribution at
#                     these reaches is shared among the training catches in the same leaf, in proportion to their
#                     weights (a zero catch carries no gradient for the Gamma parameters, so the catches in a leaf set
#                     its value), and summed by reach. The reaches behind the step are those whose catches carry at
#                     least MIN_SHARE of it; the surveys behind it are all the surveys at these reaches.
#   3. Refit          the model refitted with the tuned settings and rounds without the surveys behind the step, and
#                     the step of part 1 from its contributions at the same reaches
# The surveys enter the summary as counts only.
# Reads data/interim/model, data/interim/models/final and data/interim/shap/all (steps 04, 06 and 08).
# Writes: data/interim/support/S07/steps.csv, attribution_by_reach.csv; outputs/support/S07_temperature_step.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("S07_temperature_step")
init_python()

STEP_TAXA <- c("Creek Chub", "Rainbow Darter")       # manuscript names
STEP_AT <- 22.45                  # the split of the density trees at the warm end (degrees C)
BAND_LOW <- 21.5                  # the reaches from here to STEP_AT are those the warm reaches are compared with
TOP_TREES <- 40                   # the trees traced to the training catches
MIN_SHARE <- 0.05                 # a reach is behind the step if its catches carry at least this share of it
# density is the concentration score minus the rate score; the columns of the two parameters in LightGBM's output
DENSITY_SIGN <- c(concentration = 1, rate = -1)
PARAMETER_COLUMN <- c(concentration = 1, rate = 2)

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
step_codes <- taxa[display_taxon(taxa) %in% STEP_TAXA]
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(!is.na(LDI_HAiFLS_mean), in_model, !is.na(hb_Temperature))
# the test windows lie elsewhere: there, the band and the warm reaches are the 70th to 90th and the warmest 10% of the
# reaches, so that every part runs
if (pub_test) {
  BAND_LOW <- quantile(reaches$hb_Temperature, 0.7, names = FALSE)
  STEP_AT <- quantile(reaches$hb_Temperature, 0.9, names = FALSE)
}

# The step of each taxon: the mean contribution at the warm reaches minus that at the reaches of the band below.
# rows: taxon, warm (at STEP_AT or warmer) and shap (the contribution of stream temperature to density)
step_means <- function(rows, model_name) {
  rows %>%
    group_by(taxon) %>%
    summarise(model = model_name, band_reaches = sum(!warm), warm_reaches = sum(warm),
              band_mean = mean(shap[!warm]), warm_mean = mean(shap[warm]), .groups = "drop") %>%
    mutate(step_size = warm_mean - band_mean)
}

# ---- 1. The step --------------------------------------------------------------------------------------------------
shap_rows <- list()
for (unit_file in list.files(path_int("shap", "all"), pattern = "[.]csv[.]gz$", full.names = TRUE)) {
  unit_shap <- read_csv(unit_file, show_col_types = FALSE, num_threads = 4)
  keep <- unit_shap$taxon %in% step_codes & unit_shap$ProvReachID %in% reaches$ProvReachID
  shap_rows[[unit_file]] <- unit_shap[keep, ]
}
shap_step <- bind_rows(shap_rows)
likely <- presence_probability(shap_step, c("ProvReachID", "taxon"))
near_step <- shap_step[shap_step$component == "density", c("ProvReachID", "taxon")]
near_step$shap <- shap_step$shap_hb_Temperature[shap_step$component == "density"]
near_step$p_present <- likely$p_present[match(paste(near_step$ProvReachID, near_step$taxon),
                                              paste(likely$ProvReachID, likely$taxon))]
near_step$temperature <- reaches$hb_Temperature[match(near_step$ProvReachID, reaches$ProvReachID)]
near_step <- near_step[near_step$p_present > PRESENCE_THRESHOLD & near_step$temperature >= BAND_LOW, ]
near_step$warm <- near_step$temperature >= STEP_AT
steps <- step_means(near_step, "final model")
log_msg("the step at ", STEP_AT, " degrees C (final model): ",
        paste(display_taxon(steps$taxon), round(steps$step_size, 3), collapse = ", "), "; likely reaches at the ",
        "warm end: ", paste(steps$warm_reaches, collapse = ", "))

# ---- 2. The surveys behind the step -------------------------------------------------------------------------------
warm <- near_step[near_step$warm, ]
by_reach <- tibble(ProvReachID = character(0), share = numeric(0), behind = logical(0))
traced <- 0
traced_trees <- 0
if (nrow(warm) == 0) {
  log_msg("no reach where a taxon is likely lies at ", STEP_AT, " degrees C or warmer: nothing to trace")
} else {
  model <- load_model_file(path_int("models", "final"))
  warm_rows <- reaches[match(warm$ProvReachID, reaches$ProvReachID), ]
  warm_rows$taxon <- warm$taxon
  X_warm <- model_X(with_typical_survey(warm_rows, SHAP_YEAR), taxa)
  boosters <- taxon_boosters(model, unique(warm$taxon))
  n_iterations <- model$booster$num_trees() %/% 3
  width <- ncol(X_warm) + 1
  column <- which(names(X_warm) == "hb_Temperature")
  # the contribution of stream temperature to the two density parameters, tree by tree, from each taxon's own trees
  per_tree <- list(concentration = matrix(0, nrow(X_warm), n_iterations),
                   rate = matrix(0, nrow(X_warm), n_iterations))
  for (code in unique(warm$taxon)) {
    rows <- which(warm$taxon == code)
    X_py <- reticulate::r_to_py(X_warm[rows, , drop = FALSE])
    for (i in seq_len(n_iterations)) {
      contributions <- reticulate::py_to_r(boosters[[code]]$predict(X_py, pred_contrib = TRUE,
                                                                    start_iteration = i - 1L, num_iteration = 1L))
      per_tree$concentration[rows, i] <- contributions[, column]
      per_tree$rate[rows, i] <- contributions[, width + column]
    }
  }
  check <- max(abs(rowSums(per_tree$concentration - per_tree$rate) - warm$shap))
  log_msg(n_iterations, " trees per parameter; largest difference of their sum from step 08: ", signif(check, 2),
          " (step 08 stores 4 significant digits)")

  # the trees with the largest mean contribution at the warm reaches
  tree_rows <- list()
  for (parameter in names(DENSITY_SIGN)) {
    warm_mean <- colMeans(DENSITY_SIGN[[parameter]] * per_tree[[parameter]])
    tree_rows[[parameter]] <- tibble(iteration = seq_len(n_iterations) - 1L, parameter = parameter,
                                     warm_mean = warm_mean)
  }
  trees <- bind_rows(tree_rows) %>%
    arrange(desc(warm_mean)) %>%
    head(TOP_TREES)
  traced_trees <- nrow(trees)
  traced <- sum(trees$warm_mean) / mean(rowSums(per_tree$concentration - per_tree$rate))

  # each tree's contribution at the warm reaches, shared among the training catches of the same leaf
  training <- model_data(model_table, taxa)
  X_train_py <- reticulate::r_to_py(training$X)
  X_warm_py <- reticulate::r_to_py(X_warm)
  caught <- model_table$density_100m2 > 0
  attributed <- numeric(nrow(model_table))
  for (k in seq_len(nrow(trees))) {
    i <- trees$iteration[k]
    parameter <- trees$parameter[k]
    leaf_warm <- reticulate::py_to_r(model$booster$predict(X_warm_py, pred_leaf = TRUE, start_iteration = i,
                                                           num_iteration = 1L))[, PARAMETER_COLUMN[[parameter]]]
    leaf_train <- reticulate::py_to_r(model$booster$predict(X_train_py, pred_leaf = TRUE, start_iteration = i,
                                                            num_iteration = 1L))[, PARAMETER_COLUMN[[parameter]]]
    contribution <- DENSITY_SIGN[[parameter]] * per_tree[[parameter]][, i + 1]
    for (leaf in unique(leaf_warm)) {
      in_leaf <- caught & leaf_train == leaf
      if (!any(in_leaf)) next
      share <- sum(contribution[leaf_warm == leaf])
      attributed[in_leaf] <- attributed[in_leaf] + share * training$w[in_leaf] / sum(training$w[in_leaf])
    }
  }
  by_reach <- tibble(ProvReachID = model_table$ProvReachID, SampleEventID = model_table$SampleEventID,
                     caught = caught, attributed = attributed) %>%
    group_by(ProvReachID) %>%
    summarise(surveys = n_distinct(SampleEventID), catches = sum(caught), attributed = sum(attributed),
              .groups = "drop") %>%
    filter(attributed != 0) %>%
    mutate(share = attributed / sum(attributed), behind = share >= MIN_SHARE) %>%
    arrange(desc(share))
  at_reach <- match(by_reach$ProvReachID, reaches$ProvReachID)
  by_reach$work_unit <- reaches$work_unit[at_reach]
  by_reach$temperature <- reaches$hb_Temperature[at_reach]
  by_reach$wetland_upstream <- reaches$nr_Wetland_HAiFLS_prop[at_reach]
  write_csv(by_reach, path_int("support", "S07", "attribution_by_reach.csv"))
}
behind <- by_reach$ProvReachID[by_reach$behind]
behind_reaches <- reaches[reaches$ProvReachID %in% behind, ]
surveys_behind <- n_distinct(model_table$SampleEventID[model_table$ProvReachID %in% behind])
log_msg(length(behind), " reaches (", surveys_behind, " surveys) carry ",
        round(100 * sum(by_reach$share[by_reach$behind])), "% of the contribution traced in ", traced_trees,
        " trees (", round(100 * traced), "% of the contribution at the warm reaches)")

# ---- 3. Refit without the surveys behind the step -----------------------------------------------------------------
if (length(behind) == 0) {
  log_msg("no reach behind the step: no refit")
} else {
  started <- Sys.time()
  refit <- fit_model(model_data(model_table[!model_table$ProvReachID %in% behind, ], taxa))
  log_msg("refit without ", surveys_behind, " surveys in ",
          round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " min")
  refit_rows <- list()
  for (code in unique(near_step$taxon)) {
    rows <- near_step[near_step$taxon == code, ]
    reach_rows <- reaches[match(rows$ProvReachID, reaches$ProvReachID), ]
    reach_rows$taxon <- code
    rows$shap <- shap_typical(refit, reach_rows, taxa, calibrated = FALSE)$density[, "hb_Temperature"]
    refit_rows[[code]] <- rows
  }
  steps <- bind_rows(steps, step_means(bind_rows(refit_rows), "refit without the surveys behind the step"))
}
steps$taxon <- display_taxon(steps$taxon)
write_csv(steps, path_int("support", "S07", "steps.csv"))

# ---- Summary ------------------------------------------------------------------------------------------------------
summary_rows <- list(
  tibble(measure = "step at (C)", taxon = NA, value = STEP_AT),
  tibble(measure = "band from (C)", taxon = NA, value = BAND_LOW),
  tibble(measure = "trees traced", taxon = NA, value = traced_trees),
  tibble(measure = "share of the contribution at the warm reaches in the traced trees", taxon = NA, value = traced),
  tibble(measure = "reaches behind the step", taxon = NA, value = length(behind)),
  tibble(measure = "surveys behind the step", taxon = NA, value = surveys_behind),
  tibble(measure = "share of the traced contribution they carry", taxon = NA,
         value = sum(by_reach$share[by_reach$behind])),
  tibble(measure = "work units of these reaches", taxon = NA, value = n_distinct(behind_reaches$work_unit)),
  tibble(measure = "upstream wetland share of these reaches, lowest", taxon = NA,
         value = if (length(behind) > 0) min(behind_reaches$nr_Wetland_HAiFLS_prop) else NA),
  tibble(measure = "upstream wetland share of these reaches, highest", taxon = NA,
         value = if (length(behind) > 0) max(behind_reaches$nr_Wetland_HAiFLS_prop) else NA),
  tibble(measure = "likely reaches at the warm end", taxon = steps$taxon[steps$model == "final model"],
         value = steps$warm_reaches[steps$model == "final model"]),
  tibble(measure = "step, final model", taxon = steps$taxon[steps$model == "final model"],
         value = steps$step_size[steps$model == "final model"]),
  tibble(measure = "step, refit without them", taxon = steps$taxon[steps$model != "final model"],
         value = steps$step_size[steps$model != "final model"]))
write_csv(bind_rows(summary_rows), path_out("support", "S07_temperature_step.csv"))
log_msg("---- S07 finished")
