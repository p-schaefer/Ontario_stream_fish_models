# Supporting analysis S02: tree shape -------------------------------------------------------------------------------
# The tuning (step 05) keeps the trees of the model dense: many leaves, few rows per leaf. This compares the tuned
# shape with three shapes of fewer and larger leaves, every other setting as tuned, each at the tuned number of rounds
# and at twice that number (larger leaves learn less per round):
#   shape     leaves   rows per leaf (minimum)
#   tuned     as tuned (at least 300, at most 30 rows)
#   medium    150      100
#   large     64       500
#   shallow   32       1800
#   1. Attribution   a model per shape and round count on all surveys; exact TreeSHAP per taxon (as in step 08) of
#                    presence and density at the typical survey of every sampled reach x taxon. Per predictor group
#                    (habitat, land cover, survey: the sum of the group's predictors; taxon: the taxon's base value
#                    against the mean of the taxa): the mean |SHAP|, its share of the differences between the taxa of
#                    a reach, and its share of the differences between the reaches of a taxon (share = covariance of
#                    the group with the total / variance of the total, of the centred contributions).
#   2. Fit           10-fold cross-validation on the tuning folds (random reaches): per taxon, then the median of the
#                    taxa, the NLL and its two parts (log loss of presence, Gamma NLL of the caught densities), the
#                    AUC and calibration slope of presence, and the interval coverage of the caught densities.
# Shallow trees fit the densities of the common taxa slightly better, but give the differences between taxa to the
# taxon identity instead of to taxon-specific responses to habitat and land cover.
# Informs: the caps of the search space in step 05. Reads data/interim/model and data/interim/tuning.
# Writes: data/interim/support/S02/shap_groups.csv, cv.csv; outputs/support/S02_tree_shape_shap.csv, _cv.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("S02_tree_shape")
init_python()

FOLDS <- "fold_reach_1"
model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
tuned <- tuned_params()
rounds <- tuned_rounds()

shapes <- tibble::tribble(
  ~shape,    ~num_leaves,       ~min_data_in_leaf,
  "tuned",   tuned$num_leaves,  tuned$min_data_in_leaf,
  "medium",  150,               100,
  "large",   64,                500,
  "shallow", 32,                1800)
cells <- tidyr::expand_grid(shapes, rounds = c(rounds, 2 * rounds))
if (pub_test) {                   # test windows: few rows, so smaller leaves and two shapes
  cells <- cells[cells$shape %in% c("tuned", "medium"), ]
  cells$min_data_in_leaf <- pmin(cells$min_data_in_leaf, 20)
}

# ---- 1. Attribution -----------------------------------------------------------------------------------------------
groups_file <- path_int("support", "S02", "shap_groups.csv")
finished <- if (file.exists(groups_file)) read_csv(groups_file, show_col_types = FALSE) else NULL
sampled <- distinct(model_table, ProvReachID, taxon, .keep_all = TRUE)
all_surveys <- model_data(model_table, taxa)

for (i in seq_len(nrow(cells))) {
  cell <- cells[i, ]
  if (any(finished$shape == cell$shape & finished$rounds == cell$rounds)) next
  started <- Sys.time()
  params <- tuned
  params$num_leaves <- as.integer(cell$num_leaves)
  params$min_data_in_leaf <- as.integer(cell$min_data_in_leaf)
  model <- fit_model(all_surveys, params, cell$rounds)
  components <- shap_typical(model, sampled, taxa, calibrated = FALSE)

  rows <- list()
  for (component in names(components)) {
    shap <- components[[component]]
    # the taxon identity: the taxon's base value against the mean of the taxa's base values
    taxon_base <- tapply(shap[, "base"], sampled$taxon, mean)
    shap <- cbind(shap[, colnames(shap) != "base", drop = FALSE], taxon = shap[, "base"] - mean(taxon_base))
    group <- case_when(colnames(shap) == "taxon" ~ "Taxon",
                       startsWith(colnames(shap), "hb_") ~ "Habitat",
                       startsWith(colnames(shap), "nr_") ~ "Land cover",
                       startsWith(colnames(shap), "survey_") ~ "Survey")
    by_group <- t(rowsum(t(shap), group))                                 # rows x groups
    between_taxa <- by_group - apply(by_group, 2, ave, sampled$ProvReachID)    # minus the mean of the reach's taxa
    between_reaches <- by_group - apply(by_group, 2, ave, sampled$taxon)       # minus the mean of the taxon's reaches
    rows[[component]] <- tibble(
      shape = cell$shape, num_leaves = cell$num_leaves, min_data_in_leaf = cell$min_data_in_leaf,
      rounds = cell$rounds, component = component, group = colnames(by_group),
      mean_abs = colMeans(abs(by_group)),
      share_between_taxa = colSums(between_taxa * rowSums(between_taxa)) / sum(rowSums(between_taxa)^2),
      share_between_reaches = colSums(between_reaches * rowSums(between_reaches)) / sum(rowSums(between_reaches)^2))
  }
  rows <- bind_rows(rows)
  write_csv(rows, groups_file, append = file.exists(groups_file))
  presence <- rows[rows$component == "presence", ]
  log_msg("SHAP ", cell$shape, " ", cell$rounds, " rounds, presence, share between taxa: ",
          paste(presence$group, round(presence$share_between_taxa, 2), collapse = ", "), " (",
          round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " min)")
}

# ---- 2. Fit on the tuning folds -----------------------------------------------------------------------------------
cv_file <- path_int("support", "S02", "cv.csv")
finished <- if (file.exists(cv_file)) read_csv(cv_file, show_col_types = FALSE) else NULL
row_fold <- folds[[FOLDS]][match(model_table$ProvReachID, folds$ProvReachID)]
fold_sets <- list()
for (k in sort(unique(row_fold))) {
  fold <- fold_tables(model_table, row_fold == k)
  test <- model_data(fold$test, taxa)
  fold_sets[[as.character(k)]] <- list(train = model_data(fold$train, taxa), X = test$X, y = test$y, w = test$w,
                                       taxon = fold$test$taxon)
}

for (i in seq_len(nrow(cells))) {
  cell <- cells[i, ]
  if (any(finished$shape == cell$shape & finished$rounds == cell$rounds)) next
  started <- Sys.time()
  params <- tuned
  params$num_leaves <- as.integer(cell$num_leaves)
  params$min_data_in_leaf <- as.integer(cell$min_data_in_leaf)
  held_out <- list()
  for (k in names(fold_sets)) {
    fold <- fold_sets[[k]]
    model <- fit_model(fold$train, params, cell$rounds)
    held_out[[k]] <- bind_cols(tibble(taxon = fold$taxon, density = fold$y, weight = fold$w),
                               model_params(model, fold$X, calibrated = FALSE))
  }
  held_out <- bind_rows(held_out)

  per_taxon <- list()
  for (taxon in taxa) {
    rows <- held_out[held_out$taxon == taxon, ]
    present <- rows$density > 0
    p_present <- 1 - rows$gate
    caught <- rows[present, ]
    gamma_nll <- -dgamma(caught$density, shape = caught$concentration, rate = caught$rate, log = TRUE)
    per_taxon[[taxon]] <- tibble(
      nll = density_nll(rows$density, rows, rows$weight),
      presence_log_loss = weighted.mean(-ifelse(present, log(p_present), log(1 - p_present)), rows$weight),
      gamma_nll_caught = weighted.mean(gamma_nll, caught$weight),
      auc = auc(present, p_present, rows$weight),
      presence_slope = presence_slope(present, p_present, rows$weight),
      coverage_80 = coverage_80(rows$density, rows, rows$weight))
  }
  result <- bind_rows(per_taxon) %>%
    summarise(across(everything(), ~ median(.x, na.rm = TRUE))) %>%
    mutate(shape = cell$shape, num_leaves = cell$num_leaves, min_data_in_leaf = cell$min_data_in_leaf,
           rounds = cell$rounds, .before = 1)
  write_csv(result, cv_file, append = file.exists(cv_file))
  log_msg("CV ", cell$shape, " ", cell$rounds, " rounds: AUC ", round(result$auc, 4), ", presence slope ",
          round(result$presence_slope, 3), ", NLL ", round(result$nll, 4), ", coverage ",
          round(100 * result$coverage_80), "% (", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
          " min)")
}

write_csv(read_csv(groups_file, show_col_types = FALSE), path_out("support", "S02_tree_shape_shap.csv"))
write_csv(read_csv(cv_file, show_col_types = FALSE), path_out("support", "S02_tree_shape_cv.csv"))
# The table of the manuscript: one row per shape and number of rounds, with the fit and, for presence and for density
# given presence, the share of the differences between the taxa of a reach that each predictor group carries
shares <- read_csv(path_out("support", "S02_tree_shape_shap.csv"), show_col_types = FALSE) %>%
  mutate(column = paste0(component, "_share_", tolower(gsub(" ", "_", group)))) %>%
  select(shape, rounds, column, share_between_taxa) %>%
  tidyr::pivot_wider(names_from = column, values_from = share_between_taxa)
read_csv(path_out("support", "S02_tree_shape_cv.csv"), show_col_types = FALSE) %>%
  left_join(shares, by = c("shape", "rounds")) %>%
  select(-shape) %>%
  write_csv(table_file("table_tree_shape"))
log_msg("---- S02 finished")
