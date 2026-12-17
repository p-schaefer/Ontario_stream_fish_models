# Supporting analysis S06: sampled area and effort of the surveys ---------------------------------------------------
# How the size of the sampled site and the electrofishing effort relate to the catch, and how the surveys compare
# with what is typical for their reach.
#   1. Within reaches   among the repeat surveys of a reach, per taxon: the change of the odds of catching the taxon
#                       (conditional logistic regression, reaches as strata) and of the density where it was caught
#                       (regression on the deviations from the reach means), per unit of log sampled area and of log
#                       effort (shock seconds per m2). Differences between reaches cancel, so these are the effects
#                       of how a site was sampled.
#   2. Detection        from the model (survey effects of step 07): the probability of catching each taxon at a reach
#                       where it is caught in half of the typical surveys, when the sampled area is a quarter, half,
#                       twice or four times the typical area
#   3. Site size        the sampled area against the catchment area (the exponent of the power law and its R2); the
#                       share of surveys within 1.5 times of their reach's typical area; the effort per m2 and the
#                       share of surveys inside the range of the protocol
# Reads data/interim/model and data/interim/predictions/survey_effects.csv (steps 04 and 07).
# Writes: data/interim/support/S06/within_reach.csv, detection.csv, site_size.csv; outputs/support/S06_*.csv and
#   S06_survey_area_effort.png; the figure of the supplement (Fig. S19) in outputs/figures/ with its row of
#   outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("S06_survey_area_effort")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
})
theme_set(theme_bw(base_size = 9))

PROTOCOL_EFFORT_S_M2 <- c(7, 15)          # the effort the protocol asks for (shock seconds per m2)
MIN_REACHES <- 5                          # a taxon needs this many informative reaches for a within-reach estimate
AREA_FACTORS <- c(0.25, 0.5, 1, 2, 4)     # sampled area as a multiple of the typical area (detection)

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
surveys <- distinct(model_table, SampleEventID, .keep_all = TRUE)
log_msg(nrow(surveys), " surveys at ", n_distinct(surveys$ProvReachID), " reaches; ",
        sum(table(surveys$ProvReachID) >= 2), " reaches with repeat surveys")

# ---- 1. Within reaches --------------------------------------------------------------------------------------------
within_reach <- list()
for (taxon in taxa) {
  rows <- model_table[model_table$taxon == taxon, ] %>%
    filter(is.finite(survey_log_area), is.finite(survey_log_effort))

  # presence: only reaches where the taxon was caught in some surveys and not in others carry information
  mixed <- rows %>%
    group_by(ProvReachID) %>%
    filter(any(present), !all(present)) %>%
    ungroup()
  if (n_distinct(mixed$ProvReachID) < MIN_REACHES) next
  presence_fit <- clogit(present ~ survey_log_area + survey_log_effort + strata(ProvReachID),
                         data = mutate(mixed, present = as.integer(present)))
  presence_rows <- tibble(taxon = taxon, response = "presence (log odds)",
                          term = c("log sampled area", "log effort"),
                          estimate = coef(presence_fit), se = sqrt(diag(vcov(presence_fit))),
                          reaches = n_distinct(mixed$ProvReachID), surveys = nrow(mixed))

  # density where caught: the deviations of each survey from the means of its reach
  caught <- rows %>%
    filter(present) %>%
    group_by(ProvReachID) %>%
    filter(n() >= 2) %>%
    mutate(log_density = log(density_100m2) - mean(log(density_100m2)),
           log_area = survey_log_area - mean(survey_log_area),
           log_effort = survey_log_effort - mean(survey_log_effort)) %>%
    ungroup()
  if (n_distinct(caught$ProvReachID) < MIN_REACHES) next
  density_fit <- lm(log_density ~ 0 + log_area + log_effort, data = caught)
  density_rows <- tibble(taxon = taxon, response = "density where caught (log)",
                         term = c("log sampled area", "log effort"),
                         estimate = coef(density_fit), se = sqrt(diag(vcov(density_fit))),
                         reaches = n_distinct(caught$ProvReachID), surveys = nrow(caught))
  within_reach[[taxon]] <- bind_rows(presence_rows, density_rows)
}
within_reach <- bind_rows(within_reach) %>%
  mutate(low = estimate - 1.96 * se, high = estimate + 1.96 * se)
write_csv(within_reach, path_int("support", "S06", "within_reach.csv"))
medians <- within_reach %>%
  group_by(response, term) %>%
  summarise(median = median(estimate), .groups = "drop")
log_msg("within reaches, median of the taxa: ",
        paste0(medians$response, " per ", medians$term, " ", round(medians$median, 2), collapse = "; "))

# ---- 2. Detection against the sampled area ------------------------------------------------------------------------
# the change of the logit of P(present) with the relative log area, read from the survey effects of the final model
# at the area factors, and applied to a reach where the taxon is caught in half of the typical surveys
effects <- read_csv(path_int("predictions", "survey_effects.csv"), show_col_types = FALSE) %>%
  filter(variable == "area")
detection <- list()
for (taxon in taxa) {
  curve <- effects[effects$taxon == taxon, ]
  change <- approx(curve$relative_log, curve$change_logit_p, xout = log(AREA_FACTORS), rule = 2)$y
  detection[[taxon]] <- tibble(taxon = taxon, area_factor = AREA_FACTORS, p_present = plogis(change))
}
detection <- bind_rows(detection)
write_csv(detection, path_int("support", "S06", "detection.csv"))

# ---- 3. Site size and effort --------------------------------------------------------------------------------------
area_fit <- lm(survey_log_area ~ log(hb_UCA), data = surveys)
effort_s_m2 <- exp(surveys$survey_log_effort)
site_size <- tibble(
  measure = c("exponent of sampled area on catchment area", "R2 of log sampled area on log catchment area",
              "share of surveys within 1.5 times of the typical area",
              "effort (s/m2): 5th percentile", "effort (s/m2): median", "effort (s/m2): 95th percentile",
              "share of surveys with effort inside the protocol range",
              "correlation of log effort per m2 with log sampled area"),
  value = c(coef(area_fit)[2], summary(area_fit)$r.squared,
            mean(abs(surveys$survey_rel_area) <= log(1.5), na.rm = TRUE),
            quantile(effort_s_m2, c(0.05, 0.5, 0.95), na.rm = TRUE, names = FALSE),
            mean(effort_s_m2 >= PROTOCOL_EFFORT_S_M2[1] & effort_s_m2 <= PROTOCOL_EFFORT_S_M2[2], na.rm = TRUE),
            cor(surveys$survey_log_effort, surveys$survey_log_area, use = "complete.obs")))
write_csv(site_size, path_int("support", "S06", "site_size.csv"))

# ---- Figure -------------------------------------------------------------------------------------------------------
p_within <- ggplot(within_reach, aes(estimate, taxon)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0, orientation = "y") +
  geom_point(size = 1) +
  facet_grid(response ~ term, scales = "free_x") +
  labs(x = "Change per unit of the log (95% interval), among the surveys of a reach", y = NULL,
       title = "a  Within reaches")
p_detection <- ggplot(detection, aes(area_factor, p_present, group = taxon)) +
  geom_line(colour = "#1f78b4", alpha = 0.7) +
  scale_x_log10(breaks = AREA_FACTORS) +
  labs(x = "Sampled area / typical area", y = "P(caught), 0.5 at the typical area",
       title = "b  Detection against the sampled area (model)")
p_area <- ggplot(surveys, aes(hb_UCA, exp(survey_log_area))) +
  geom_point(size = 0.3, alpha = 0.2, colour = "#1f78b4") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Catchment area (km²)", y = "Sampled area (m²)", title = "c  Sampled area and stream size")
p_effort <- ggplot(tibble(effort = effort_s_m2[is.finite(effort_s_m2)]), aes(effort)) +
  annotate("rect", xmin = PROTOCOL_EFFORT_S_M2[1], xmax = PROTOCOL_EFFORT_S_M2[2], ymin = -Inf, ymax = Inf,
           fill = "grey85") +
  geom_histogram(bins = 40, fill = "#1f78b4") +
  scale_x_log10() +
  labs(x = "Effort (shock seconds per m²); grey: the range of the protocol", y = "Surveys",
       title = "d  Effort")
figure <- p_within / (p_detection + p_area + p_effort) + plot_layout(heights = c(2, 1))
ggsave(path_out("support", "S06_survey_area_effort.png"), figure, width = 11, height = 10, dpi = 200, bg = "white")

# The figure of the supplement (Fig. S19)
figure_row <- save_figure(figure, "fig_supp_survey_area_effort", width = 11, height = 10, item = "Fig S19",
                          description = "Sampled area and effort of the surveys")
write_figure_index(list(figure_row), "S06")

write_csv(within_reach, path_out("support", "S06_within_reach.csv"))
write_csv(detection, path_out("support", "S06_detection.csv"))
write_csv(site_size, path_out("support", "S06_site_size.csv"))
log_msg("---- S06 finished")
