# Supporting analysis S04: community metrics of the modelled taxa against those of the full catch -------------------
# The community metrics of the model are computed from the modelled taxa only. This compares them with the same
# metrics from every taxon caught, on the observed data: for each survey used (step 03: OSAP electrofishing, first
# pass), the catch of all taxa from the FWIS extract (taxa as in lookups/taxa.csv, traits from step 03), then per
# reach the mean over its surveys for the share metrics and the median for the others, as for the observed values of
# step 06. Per metric: Spearman's rho and the least-squares slope of the full-catch value on the modelled-taxa value
# (log scale for total density), and the median difference. Also the share of each survey's density and richness in
# the modelled taxa.
# Reads the FWIS extract (data/raw/fwis) and data/interim/fish (step 03).
# Writes: data/interim/support/S04/reach_metrics.csv, comparison.csv, modelled_share.csv;
#   outputs/support/S04_full_community.png; the figure of the supplement (Fig. S7) in outputs/figures/ with its row
#   of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("S04_full_community")
suppressPackageStartupMessages(library(ggplot2))
out_dir <- path_int("support", "S04")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(path_out("support"), recursive = TRUE, showWarnings = FALSE)

fwis_extracts <- sort(list.dirs(path_raw("fwis"), recursive = FALSE))
fwis_dir <- fwis_extracts[length(fwis_extracts)]             # the latest extract
metrics_lookup <- lookup("vec_metrics")

# Surveys used and their first pass; the catch of every taxon (rows of one survey and taxon added up)
used <- read_csv(path_int("fish", "surveys.csv"), show_col_types = FALSE) %>%
  filter(is.na(exclusion))
traits <- read_csv(path_int("fish", "taxa.csv"), show_col_types = FALSE)
taxa_lookup <- lookup("taxa")
catch <- read_csv(file.path(fwis_dir, "tblFishSummaryOfTotalCatches.csv"), show_col_types = FALSE,
                  guess_max = 1e6) %>%
  filter(OSAPSE == 1, SampleEventType == "(Electro) Fish Sampling") %>%
  inner_join(select(used, SampleEventID, first_run, ProvReachID), by = "SampleEventID") %>%
  filter(Run == first_run, !is.na(SpeciesCode)) %>%
  left_join(select(taxa_lookup, code, taxon), by = c("SpeciesCode" = "code")) %>%
  filter(!is.na(taxon)) %>%
  group_by(SampleEventID, ProvReachID, taxon) %>%
  summarise(density = sum(NumberOfFishPer100m2) / 100, .groups = "drop") %>%
  filter(density > 0)
log_msg(nrow(used), " surveys used; ", n_distinct(catch$taxon), " taxa caught, ",
        sum(traits$modelled), " of them modelled")

# Community metrics of each survey's catch: every taxon, or the modelled taxa only. A survey that caught none of the
# taxa of a version has a total density and richness of 0 and no shares.
survey_metrics <- function(rows, version) {
  caught <- list(density = matrix(rows$density), present = matrix(TRUE, nrow(rows), 1))
  values <- community_values(rows, caught, traits, group = rows$SampleEventID)
  out <- list()
  for (m in metrics_lookup$metric) {
    out[[m]] <- tibble(SampleEventID = rownames(values[[m]]), metric = m, value = values[[m]][, 1])
  }
  out <- bind_rows(out)
  zero_catch <- tidyr::expand_grid(SampleEventID = setdiff(used$SampleEventID, out$SampleEventID),
                                   metric = metrics_lookup$metric) %>%
    mutate(value = ifelse(grepl("^total_|_richness$", metric), 0, NA_real_))
  bind_rows(out, zero_catch) %>% mutate(version = version)
}
modelled_taxa <- traits$taxon[traits$modelled]
surveys <- bind_rows(survey_metrics(catch, "full catch"),
                     survey_metrics(filter(catch, taxon %in% modelled_taxa), "modelled taxa")) %>%
  left_join(select(used, SampleEventID, ProvReachID), by = "SampleEventID")

# Per reach: the mean over its surveys for the share metrics, the median for the others
reach_metrics <- surveys %>%
  filter(!is.na(value)) %>%
  group_by(ProvReachID, metric, version) %>%
  summarise(value = if (first(metric) %in% COMMUNITY_MEAN_METRICS) mean(value) else median(value), surveys = n(),
            .groups = "drop") %>%
  tidyr::pivot_wider(names_from = version, values_from = c(value, surveys)) %>%
  rename(full = `value_full catch`, modelled = `value_modelled taxa`)
write_csv(reach_metrics, file.path(out_dir, "reach_metrics.csv"))

# Agreement per metric
comparison <- list()
for (m in metrics_lookup$metric) {
  d <- filter(reach_metrics, metric == m, is.finite(full), is.finite(modelled))
  log_scale <- metrics_lookup$scale[metrics_lookup$metric == m] == "log"
  if (log_scale) d <- filter(d, full > 0, modelled > 0)
  x <- if (log_scale) log(d$modelled) else d$modelled
  y <- if (log_scale) log(d$full) else d$full
  comparison[[m]] <- tibble(metric = m, reaches = nrow(d),
                            rho = cor(d$modelled, d$full, method = "spearman"),
                            slope = unname(coef(lm(y ~ x))[2]),
                            median_difference = median(d$full - d$modelled))
}
comparison <- bind_rows(comparison)
write_csv(comparison, file.path(out_dir, "comparison.csv"))
log_msg("agreement of the modelled-taxa metrics with the full catch (reaches):\n",
        paste(capture.output(print(as.data.frame(mutate(comparison, across(where(is.numeric), ~ signif(.x, 3)))))),
              collapse = "\n"))

# Share of each survey's density and richness in the modelled taxa
modelled_share <- catch %>%
  group_by(SampleEventID) %>%
  summarise(density_share = sum(density[taxon %in% modelled_taxa]) / sum(density),
            richness_share = mean(taxon %in% modelled_taxa), .groups = "drop")
write_csv(modelled_share, file.path(out_dir, "modelled_share.csv"))
log_msg("modelled taxa per survey (median, P10-P90): density share ",
        paste(signif(quantile(modelled_share$density_share, c(0.5, 0.1, 0.9)), 2), collapse = ", "),
        "; richness share ", paste(signif(quantile(modelled_share$richness_share, c(0.5, 0.1, 0.9)), 2), collapse = ", "))

# Figure: per metric, the full catch (y) against the modelled taxa (x), 1:1 line and least-squares line
theme_set(theme_bw(base_size = 9))
panels <- list()
for (m in metrics_lookup$metric) {
  definition <- metrics_lookup[metrics_lookup$metric == m, ]
  d <- filter(reach_metrics, metric == m, is.finite(full), is.finite(modelled))
  log_scale <- definition$scale == "log"
  if (log_scale) d <- filter(d, full > 0, modelled > 0)
  stats <- comparison[comparison$metric == m, ]
  p <- ggplot(d, aes(modelled, full)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(size = 0.6, alpha = 0.35, colour = "#1f78b4") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5) +
    # the label at a position of the panel (I()), so that the log scales leave it alone
    annotate("text", x = I(0.03), y = I(0.97), hjust = 0, vjust = 1, size = 2.4,
             label = paste0("ρ = ", round(stats$rho, 2), ", slope = ", round(stats$slope, 2))) +
    labs(x = paste0("Modelled taxa (", definition$unit, ")"), y = paste0("Full catch (", definition$unit, ")"),
         title = definition$family, subtitle = definition$type)
  if (log_scale) p <- p + scale_x_log10() + scale_y_log10()
  panels[[m]] <- p
}
p <- patchwork::wrap_plots(panels, ncol = 4) +
  patchwork::plot_annotation(title = paste("Community metrics of the", length(modelled_taxa),
                                           "modelled taxa against the full catch, per sampled reach"))
ggsave(path_out("support", "S04_full_community.png"), p, width = 11, height = 6, dpi = 200)

# The figure of the supplement (Fig. S7)
figure_row <- save_figure(p, "fig_supp_full_community", width = 11, height = 6, item = "Fig S7",
                          description = "Community metrics of the modelled taxa against those of the full catch")
write_figure_index(list(figure_row), "S04")
log_msg("---- S04 finished")
