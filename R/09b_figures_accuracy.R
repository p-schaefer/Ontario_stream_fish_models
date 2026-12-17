# Step 09b: accuracy figures ----------------------------------------------------------------------------------------
# Observed against predicted values of the held-out reaches of the scheme shown in the main text (random reaches):
#   presence        calibration over all taxa; AUC and calibration slope per taxon
#   density         median density given presence per reach and taxon, each reach predicted at its own surveys (main
#                   text) and at its typical survey (supplement)
#   community       the community metrics per reach, likewise
#   PIT             histograms of the probability integral transform per taxon
#   typical survey  the models of sampled area and effort: cross-validated accuracy and standardised coefficients
#   distance        accuracy against the distance to the nearest training reach, every scheme
# Every observed-against-predicted panel: x = predicted, y = observed, the 1:1 line (dashed), the fitted calibration
# line (solid), rho, slope and spread ratio. Densities are per m2.
# Writes: outputs/figures/ (main text: TIFF and PNG; supplement: PDF), rows of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("09b_figures_accuracy")
figure_index <- list()

model_table <- read_display(path_int("model", "model_table.csv"))
measures <- read_display(path_int("evaluation", "measures.csv"))
observed <- read_display(path_int("evaluation", "observed_reaches.csv"))
observed_community <- read_display(path_int("evaluation", "observed_community.csv"))
read_shown <- function(part) {
  read_display(path_int("evaluation", paste0("oos_", EVALUATION_SHOWN, "_", part, ".csv")))
}

# ---- Presence -----------------------------------------------------------------------------------------------------
# (a) calibration over all taxa: the weighted surveys in tenths of the predicted probability
surveys <- read_shown("surveys")
surveys$p_present <- 1 - surveys$gate
surveys$present <- surveys$density_100m2 > 0
surveys$tenth <- cut(surveys$p_present, seq(0, 1, 0.1), include.lowest = TRUE)
calibration_points <- surveys %>%
  group_by(tenth) %>%
  summarise(predicted = weighted.mean(p_present, weight), observed = weighted.mean(present, weight), .groups = "drop")
p_calibration <- ggplot(calibration_points, aes(predicted, observed)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_line() +
  geom_point() +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted P(present)", y = "Observed share present", title = "a  Calibration (all taxa)")

# (b, c) AUC and calibration slope per taxon with their bootstrap intervals, both in the order of AUC
per_taxon <- measures %>%
  filter(scheme == EVALUATION_SHOWN, !taxon %in% c("all taxa", "median of taxa")) %>%
  select(taxon, statistic, auc, presence_slope) %>%
  tidyr::pivot_longer(c(auc, presence_slope), names_to = "measure") %>%
  tidyr::pivot_wider(names_from = statistic, values_from = value)
auc_order <- per_taxon %>% filter(measure == "auc") %>% arrange(estimate) %>% pull(taxon)
per_taxon$taxon <- factor(per_taxon$taxon, levels = auc_order)

p_auc <- ggplot(filter(per_taxon, measure == "auc"), aes(estimate, taxon)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, orientation = "y") +
  geom_point() +
  labs(x = "AUC\n(95% bootstrap interval)", y = NULL, title = "b  Discrimination")
p_slope <- ggplot(filter(per_taxon, measure == "presence_slope"), aes(estimate, taxon)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, orientation = "y") +
  geom_point() +
  labs(x = "Calibration slope\n(95% bootstrap interval)", y = NULL, title = "c  Calibration slope") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
figure_index$presence <- save_figure(p_calibration + p_auc + p_slope, "fig_accuracy_presence", PAGE_WIDTH_IN, 2.6,
                                     "Fig 2", paste0("Out-of-sample presence (", EVALUATION_SHOWN, ")"))

# ---- Density given presence and community metrics -----------------------------------------------------------------
# each reach at its own surveys (main text) and at its typical survey (supplement)
for (version in c("own", "typical")) {
  where <- if (version == "own") "at its own surveys" else "at its typical survey"
  prefix <- if (version == "own") "fig_accuracy_" else "fig_supp_accuracy_typical_"

  density <- read_shown(version) %>%
    inner_join(observed, by = c("ProvReachID", "taxon")) %>%
    filter(observed_present > 0) %>%
    transmute(panel = taxon, predicted = density_present_median, observed = observed_density_present)
  p_density <- observed_predicted_plot(density, "log",
                                       paste0("Predicted median density given presence (fish/m², ", where, ")"),
                                       "Observed median density of the surveys that caught it (fish/m²)")
  figure_index[[paste(version, "density")]] <- save_figure(
    p_density, paste0(prefix, "density"), 10, 7.5, if (version == "own") "Fig 3" else "Fig S9",
    paste("Out-of-sample density given presence, each reach", where))

  # community metrics: the mean over draws and surveys for the share metrics, the median for the others
  community <- read_shown(paste0(version, "_community")) %>%
    select(ProvReachID, metric, predicted) %>%
    inner_join(observed_community, by = c("ProvReachID", "metric"))
  panels <- list()
  for (metric in community_lookup$metric) {
    definition <- community_lookup[community_lookup$metric == metric, ]
    summary_name <- if (metric %in% COMMUNITY_MEAN_METRICS) "mean" else "median"
    values <- community[community$metric == metric, ]
    values$panel <- paste0(definition$family, " (", definition$type, ")")
    panels[[metric]] <- observed_predicted_plot(values, definition$scale,
                                                paste0("Predicted ", summary_name, " (", definition$unit, ")"),
                                                paste0("Observed ", summary_name, " (", definition$unit, ")"), ncol = 1)
  }
  figure_index[[paste(version, "community")]] <- save_figure(
    wrap_plots(panels, ncol = 4), paste0(prefix, "community"), 11, 6, if (version == "own") "Fig 4" else "Fig S9",
    paste("Out-of-sample community metrics, each reach", where))
}

# ---- PIT ----------------------------------------------------------------------------------------------------------
pit <- read_display(path_int("evaluation", "pit.csv")) %>% filter(scheme == EVALUATION_SHOWN)
p_pit <- ggplot(pit, aes(bin + 0.05, share)) +
  geom_col(width = 0.09, fill = "#1f78b4") +
  geom_hline(yintercept = 0.1, linetype = 2) +
  facet_wrap(~ taxon, ncol = 5) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "PIT", y = "Weighted share of surveys")
figure_index$pit <- save_figure(p_pit, "fig_supp_pit", 9, 6, "Fig S10",
                                "Weighted PIT histograms (flat = calibrated predictive distributions)")
log_msg("accuracy figures written")

# ---- Typical-survey models ----------------------------------------------------------------------------------------
# (a) the sampled area and effort of each survey against the cross-validated typical value of its reach
typical_cv <- read_csv(path_int("evaluation", "typical_survey_cv.csv"), show_col_types = FALSE) %>%
  filter(scheme == EVALUATION_SHOWN) %>%
  transmute(panel = if_else(variable == "area", "Sampled area (m²)", "Effort (shock s/m²)"),
            predicted = exp(predicted), observed = exp(observed))
p_typical_cv <- observed_predicted_plot(typical_cv, "log", "Typical value of the reach (cross-validated)",
                                        "Observed value of the survey", ncol = 2, colour = "#7570b3")

# (b) standardised coefficients of the models fitted on all surveys (coefficient x SD of the term: the change in the
# log value per SD), with 95% confidence intervals
typical_fit <- fit_typical_survey(distinct(model_table, SampleEventID, .keep_all = TRUE))
coefficient_rows <- list()
for (variable in c("area", "effort")) {
  fit <- typical_fit[[variable]]
  term_sd <- apply(model.matrix(fit), 2, sd)
  interval <- confint(fit)
  coefficient_rows[[variable]] <- tibble(model = if (variable == "area") "Log sampled area" else "Log effort",
                                         term = names(coef(fit)), estimate = coef(fit) * term_sd,
                                         low = interval[, 1] * term_sd, high = interval[, 2] * term_sd) %>%
    filter(term != "(Intercept)")
}
coefficients <- bind_rows(coefficient_rows)
term_predictor <- gsub("^log\\((.*?)( \\+ [0-9.e-]+)?\\)$", "\\1", coefficients$term)       # log(hb_UCA) -> hb_UCA
coefficients$label <- paste0(ifelse(grepl("^log\\(", coefficients$term), "log ", ""), short_label(term_predictor))
p_typical_coefficients <- ggplot(coefficients, aes(estimate, reorder(label, estimate))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0, orientation = "y") +
  geom_point() +
  facet_wrap(~ model, scales = "free_x") +
  labs(x = "Standardised coefficient (change in the log value per SD of the term; 95% CI)", y = NULL,
       caption = "Land-cover shares (iFLO) relative to agriculture, the reference class")
figure_index$typical <- save_figure(p_typical_cv / p_typical_coefficients + plot_annotation(tag_levels = "a"),
                                    "fig_typical_survey", 9, 8, "Fig S3",
                                    "The typical-survey models: cross-validated accuracy and standardised coefficients")

# ---- Accuracy against distance ------------------------------------------------------------------------------------
# Per CV scheme and distance bin (step 06): the held-out reaches of the bin at their median distance to the nearest
# training reach (horizontal bar: interquartile range). AUC and rho are medians of the taxa, the NLL is pooled over
# all surveys; vertical bars are bootstrap intervals; a line joins the bins of one scheme.
bins <- read_csv(path_int("evaluation", "measures_distance_bins.csv"), show_col_types = FALSE)
of_taxa <- bins %>%
  filter(taxon == "median of taxa") %>%
  select(scheme, bin, reaches, km_q25, km_median, km_q75, statistic, auc, typical_rho_density) %>%
  tidyr::pivot_wider(names_from = statistic, values_from = c(auc, typical_rho_density))
pooled <- bins %>%
  filter(taxon == "all taxa") %>%
  select(scheme, bin, statistic, density_nll) %>%
  tidyr::pivot_wider(names_from = statistic, values_from = density_nll, names_prefix = "density_nll_")
by_distance <- left_join(of_taxa, pooled, by = c("scheme", "bin"))
by_distance$kind <- ifelse(grepl("^fold_reach", by_distance$scheme), "random reaches", "watershed")

distance_panels <- list()
panel_titles <- c(auc = "a  AUC (median of taxa)", density_nll = "b  Density NLL (all surveys)",
                  typical_rho_density = "c  ρ density | presence (median of taxa)")
for (measure in names(panel_titles)) {
  values <- by_distance
  values$estimate <- values[[paste0(measure, "_estimate")]]
  values$low <- values[[paste0(measure, "_ci_low")]]
  values$high <- values[[paste0(measure, "_ci_high")]]
  distance_panels[[measure]] <- ggplot(values, aes(km_median, estimate, colour = kind, group = scheme)) +
    geom_line(alpha = 0.6) +
    geom_errorbar(aes(xmin = km_q25, xmax = km_q75), width = 0, orientation = "y", alpha = 0.4) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0) +
    geom_point(aes(size = reaches, shape = kind)) +
    scale_colour_manual(values = c(`random reaches` = "#2166ac", watershed = "#e66101")) +
    scale_shape_manual(values = c(`random reaches` = 16, watershed = 15)) +
    scale_x_log10(labels = plain_number) +
    scale_size_area(max_size = 3, name = "Held-out reaches") +
    labs(x = "Distance to the nearest training reach (km; median, IQR of the bin)", y = NULL,
         title = panel_titles[[measure]], colour = NULL, shape = NULL)
}
p_distance <- wrap_plots(distance_panels, ncol = 3, guides = "collect") & theme(legend.position = "bottom")
figure_index$distance <- save_figure(p_distance, "fig_skill_distance", 11, 4, "Fig S11a",
                                     "Out-of-sample accuracy against the distance to the nearest training reach")

write_figure_index(figure_index, "09b")
log_msg("---- step 09b finished: ", length(figure_index), " figures")
