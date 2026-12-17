# Step 09c: SHAP figures --------------------------------------------------------------------------------------------
# From the SHAP values of the final model (step 08), for presence and for density given presence:
#   importance       mean |SHAP| of the predictor groups and of every predictor, at the sampled reaches and at all
#                    reaches of the model units; land cover per class as the sum of its two weightings, and each
#                    weighting alone; with the predictor groups, the taxon identity: the taxon's base value against
#                    the mean of the taxa. Main text: all taxa, and the focal taxa side by side; supplement: a page per
#                    taxon.
#   base values      each taxon's base value, where its SHAP values start: its mean prediction over the training surveys
#   responses        SHAP against the predictor value: the focal taxa side by side for three predictors (main text);
#                    every taxon and landscape predictor (supplement); the survey predictors at the surveys' own
#                    conditions (supplement). Density given presence matters only where the taxon can be present: in
#                    the density panels, reaches (surveys) with P(present) of PRESENCE_THRESHOLD or less are grey and
#                    left out of the mean lines
#   community        the Shapley values of the community metrics (step 08, part 4): importance in the layout of the
#                    taxa, in the metric's unit, and responses (main text: the management metric, total richness and
#                    total density; supplement: every metric); the taxa behind the contributions to richness and
#                    total density
# All reaches: every reach of the model units for the importance of the community metrics, a fixed random sample of
# them elsewhere.
# Writes: outputs/figures/, outputs/tables/shap_importance.csv, outputs/tables/shap_importance_community.csv, rows of
#   outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("09c_figures_shap")
figure_index <- list()

RESPONSE_SAMPLE <- 30000          # reaches of the model units behind the "all reaches" panels
COMPARE_PREDICTORS <- c("hb_UCA", "hb_Temperature", "nr_UrbanDeveloped_HAiFLS_prop")     # main response figure
GROUPS <- c("Habitat (AEC)", "Land cover (OLCC)", "Survey")
SOURCE_COLOURS <- c(`sampled reaches` = "#1f78b4", `all reaches` = "#e66101")
SOURCE_SHAPES <- c(`sampled reaches` = 16, `all reaches` = 15)

model_table <- read_display(path_int("model", "model_table.csv"))
reaches <- read_display(path_int("model", "reach_predictors.csv")) %>% filter(!is.na(LDI_HAiFLS_mean), in_model)
taxa <- sort(unique(model_table$taxon))
focal_taxa <- intersect(FOCAL_TAXA, taxa)
sampled_ids <- unique(model_table$ProvReachID)

# ---- The SHAP tables ----------------------------------------------------------------------------------------------
# The sum of |SHAP| and the number of rows per component, taxon and feature (added up over the files, then divided)
abs_sums <- function(shap, source) {
  shap <- add_shap_sums(shap)
  columns <- setdiff(grep("^shap_", names(shap), value = TRUE), "shap_base")
  shap %>%
    group_by(component, taxon) %>%
    summarise(n = n(), across(all_of(columns), ~ sum(abs(.x), na.rm = TRUE)), .groups = "drop") %>%
    tidyr::pivot_longer(all_of(columns), names_to = "feature", values_to = "sum_abs") %>%
    mutate(source = source)
}

# The 25th and 75th percentiles of |SHAP| over the rows, per component and feature
abs_quartiles <- function(shap, source, taxon) {
  shap <- add_shap_sums(shap)
  columns <- setdiff(grep("^shap_", names(shap), value = TRUE), c("shap_base", "shap_taxon"))
  out <- list()
  for (component in unique(shap$component)) {
    values <- abs(as.matrix(shap[shap$component == component, columns]))
    out[[component]] <- tibble(source = source, taxon = taxon, component = component,
                               feature = sub("^shap_", "", columns),
                               q25 = apply(values, 2, quantile, 0.25, na.rm = TRUE),
                               q75 = apply(values, 2, quantile, 0.75, na.rm = TRUE))
  }
  bind_rows(out)
}

shap_sampled <- read_display(path_int("shap", "sampled.csv.gz"))
sums <- list(abs_sums(shap_sampled, "sampled reaches"))
set.seed(cfg$seed)
response_reaches <- sample(reaches$ProvReachID, min(RESPONSE_SAMPLE, nrow(reaches)))
sample_rows <- list()
for (file in list.files(path_int("shap", "all"), pattern = "[.]csv[.]gz$", full.names = TRUE)) {
  shap <- read_display(file)
  shap <- shap[shap$ProvReachID %in% reaches$ProvReachID, ]
  if (nrow(shap) == 0) next
  sums[[file]] <- abs_sums(shap, "all reaches")
  sample_rows[[file]] <- shap[shap$ProvReachID %in% response_reaches, ]
}
shap_all <- bind_rows(sample_rows)
sums <- bind_rows(sums)
# P(present) of every reach and taxon of the response figures (the same rows as their SHAP values)
p_reaches <- bind_rows(presence_probability(shap_sampled, c("ProvReachID", "taxon")),
                       presence_probability(shap_all, c("ProvReachID", "taxon"))) %>%
  distinct(ProvReachID, taxon, .keep_all = TRUE)

# ---- Importance ---------------------------------------------------------------------------------------------------
per_taxon <- sums %>%
  group_by(source, component, taxon, feature) %>%
  summarise(mean_abs = sum(sum_abs) / sum(n), .groups = "drop")
all_taxa <- sums %>%
  group_by(source, component, feature) %>%
  summarise(mean_abs = sum(sum_abs) / sum(n), .groups = "drop") %>%
  mutate(taxon = "all taxa")
importance <- bind_rows(per_taxon, all_taxa)
importance$feature <- sub("^shap_", "", importance$feature)

# What a feature is: its name and label, its version (the sum of a predictor group, the sum of both weightings of a
# land-cover class, one weighting, or a predictor) and its predictor group
feature_info <- function(feature) {
  is_class <- grepl("^class_", feature)
  is_group <- grepl("^group_", feature)
  name <- sub("^(class|group)_", "", feature)
  weighting <- labels$weighting[match(name, labels$name)]
  tibble(name = name,
         label = ifelse(is_class | is_group, name, short_label(name)),
         version = ifelse(is_group, "group",
                          ifelse(is_class, "sum of both weightings", coalesce(weighting, "predictor"))),
         group = ifelse(is_group, "Predictor groups",
                        ifelse(is_class, "Land cover (OLCC)", labels$group[match(name, labels$name)])))
}
importance <- bind_cols(importance, feature_info(importance$feature))

# the spread of |SHAP| over the rows: all taxa, then every taxon
spread <- list(abs_quartiles(shap_sampled, "sampled reaches", "all taxa"),
               abs_quartiles(shap_all, "all reaches", "all taxa"))
for (taxon in taxa) {
  spread[[paste(taxon, "sampled")]] <- abs_quartiles(shap_sampled[shap_sampled$taxon == taxon, ], "sampled reaches",
                                                     taxon)
  spread[[paste(taxon, "all")]] <- abs_quartiles(shap_all[shap_all$taxon == taxon, ], "all reaches", taxon)
}
importance <- left_join(importance, bind_rows(spread), by = c("source", "component", "feature", "taxon"))

# The taxon identity: the SHAP values of a taxon start at its base value (its mean prediction over the training
# surveys; step 08), so the taxon has no contribution of its own. Its importance is the distance of its base value
# from the mean of the taxa's base values, the same at every reach; for all taxa, the mean and the quartiles of that
# distance over the taxa.
base_values <- shap_sampled %>%
  group_by(component, taxon) %>%
  summarise(base = mean(shap_base), .groups = "drop") %>%
  group_by(component) %>%
  mutate(offset = base - mean(base)) %>%
  ungroup()
identity_rows <- bind_rows(
  transmute(base_values, component, taxon, mean_abs = abs(offset), q25 = abs(offset), q75 = abs(offset)),
  base_values %>%
    group_by(component) %>%
    summarise(taxon = "all taxa", mean_abs = mean(abs(offset)), q25 = quantile(abs(offset), 0.25),
              q75 = quantile(abs(offset), 0.75), .groups = "drop"))
identity_rows <- tidyr::crossing(identity_rows, source = names(SOURCE_COLOURS)) %>%
  mutate(feature = "group_Taxon identity", name = "Taxon identity", label = "Taxon identity", version = "group",
         group = "Predictor groups")
importance <- bind_rows(importance, identity_rows)
write_csv(importance, path_out("tables", "shap_importance.csv"))

# Every importance figure has the same rows of panels: the predictor groups (and the taxon identity), then the
# predictors in one row per group, each row with its own x scales. The predictors keep the order of the all-taxa
# figure.
predictor_order <- importance %>%
  filter(taxon == "all taxa", version %in% c("sum of both weightings", "predictor"), feature != "taxon") %>%
  group_by(group, label) %>%
  summarise(largest = max(mean_abs), .groups = "drop") %>%
  arrange(largest)
row_heights <- c(length(GROUPS) + 1, as.numeric(table(factor(predictor_order$group, levels = GROUPS)))) + 1

# The rows of panels of an importance figure. d: a row per panel (a factor: the columns of the figure), source and
# feature, with mean_abs, q25, q75 and the columns of feature_info(). Points: the mean; bars: 25th to 75th percentile
# over the rows; sampled reaches and all reaches side by side. Land cover: the sum of the two weightings (filled) and
# each weighting alone (open triangles). titles: of the groups row and of the predictor rows. n_breaks: about how
# many numbers on each x axis (fewer for narrow panels).
importance_rows <- function(d, titles, x_title, n_breaks = 5) {
  d$source <- factor(d$source, levels = names(SOURCE_COLOURS))
  number_axis <- scale_x_continuous(breaks = scales::breaks_extended(n_breaks), labels = plain_number)
  dodge <- position_dodge(width = 0.7, orientation = "y")
  rows <- list()

  groups <- filter(d, version == "group")
  groups$label <- factor(groups$label, levels = c("Taxon identity", rev(GROUPS)))
  rows$groups <- ggplot(groups, aes(mean_abs, label, colour = source, group = source)) +
    geom_linerange(aes(xmin = q25, xmax = q75), position = dodge, linewidth = 1.1, alpha = 0.45) +
    geom_point(aes(shape = source), size = 1.7, position = dodge) +
    scale_shape_manual(values = SOURCE_SHAPES, guide = "none") +
    scale_colour_manual(values = SOURCE_COLOURS, guide = "none") +
    number_axis +
    expand_limits(x = 0) +
    facet_grid(~ panel, scales = "free_x") +
    labs(x = NULL, y = NULL, title = titles[1]) +
    theme(panel.spacing.x = unit(1.1, "lines"))

  predictors <- filter(d, version != "group")
  predictors$label <- factor(predictors$label, levels = predictor_order$label)
  for (group in GROUPS) {
    main <- filter(predictors, group == !!group, version %in% c("sum of both weightings", "predictor"))
    weightings <- filter(predictors, group == !!group, version %in% c("HAiFLS", "iFLO"))
    p <- ggplot(main, aes(mean_abs, label, colour = source, group = source)) +
      geom_linerange(aes(xmin = q25, xmax = q75), position = dodge, linewidth = 1.1, alpha = 0.45) +
      geom_point(aes(shape = source), size = 1.7, position = dodge) +
      geom_point(data = weightings, aes(shape = version), size = 1.4, position = dodge,
                 show.legend = c(colour = FALSE, shape = TRUE)) +
      scale_colour_manual(values = SOURCE_COLOURS) +
      scale_shape_manual(values = c(SOURCE_SHAPES, HAiFLS = 2, iFLO = 6), breaks = c("HAiFLS", "iFLO")) +
      guides(colour = guide_legend(override.aes = list(shape = unname(SOURCE_SHAPES)))) +
      number_axis +
      expand_limits(x = 0) +
      facet_grid(group ~ panel, scales = "free_x", drop = FALSE, labeller = labeller(group = label_wrap_gen(12))) +
      labs(x = NULL, y = NULL, colour = NULL, shape = "One land-cover weighting (mean)") +
      theme(legend.position = "bottom", strip.text.y = element_text(angle = 0), panel.spacing.x = unit(1.1, "lines"))
    if (group == GROUPS[1]) p <- p + labs(title = titles[2])
    if (group != GROUPS[1]) p <- p + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
    if (group == GROUPS[length(GROUPS)]) p <- p + labs(x = x_title)
    rows[[group]] <- p
  }
  rows
}

# One or more sets of rows as one figure, with one legend
stack_rows <- function(rows) {
  wrap_plots(rows, ncol = 1, heights = rep(row_heights, length(rows) / length(row_heights)), guides = "collect") &
    theme(legend.position = "bottom")
}

# all taxa, and a page per taxon: presence next to density
shown <- filter(importance, feature != "taxon")
shown$panel <- factor(shown$component, levels = COMPONENTS, labels = COMPONENT_LABELS)
SPREAD_NOTE <- "mean (point) and 25th-75th percentile (bar)"
taxon_titles <- c(paste("Predictor groups (sum of the SHAP of their predictors) and taxon identity\n(the",
                        "taxon's base value against the mean of the taxa)"), "Predictors")
p_importance <- stack_rows(importance_rows(filter(shown, taxon == "all taxa"), taxon_titles,
                                           paste0("|SHAP| over all taxa: ", SPREAD_NOTE)))
figure_index$importance <- save_figure(p_importance, "fig_importance", 7, 9, "Fig 5a",
                                       "Predictor importance (|SHAP|), sampled reaches and all reaches")
pages <- list()
for (taxon in taxa) {
  rows <- importance_rows(filter(shown, taxon == !!taxon), taxon_titles, paste0("|SHAP| of ", taxon, ": ", SPREAD_NOTE))
  pages[[taxon]] <- stack_rows(rows) + plot_annotation(title = taxon)
}
figure_index$importance_taxa <- save_pages(pages, "fig_supp_importance_taxa", 9, 9.3, "Fig S13",
                                           "Predictor importance of every taxon, sampled reaches and all reaches")

# the focal taxa side by side (main text): presence on top, density given presence below
focal <- filter(shown, taxon %in% focal_taxa)
focal$panel <- factor(focal$taxon, levels = focal_taxa)
rows_presence <- importance_rows(filter(focal, component == "presence"),
                                 c("Presence (logit P): predictor groups and taxon identity",
                                   "Presence (logit P): predictors"), NULL, n_breaks = 3)
rows_density <- importance_rows(filter(focal, component == "density"),
                                c("Density given presence (log mean): predictor groups and taxon identity",
                                  "Density given presence (log mean): predictors"),
                                paste0("|SHAP| of the taxon: ", SPREAD_NOTE), n_breaks = 3)
figure_index$importance_focal <- save_figure(stack_rows(c(rows_presence, rows_density)), "fig_importance_focal",
                                             PAGE_WIDTH_IN, PAGE_HEIGHT_IN, "Fig 5b",
                                             "Predictor importance (|SHAP|) of the focal taxa side by side")

# ---- Base values --------------------------------------------------------------------------------------------------
# Each taxon's base value, where its SHAP values start: its mean prediction over the training surveys, as P(present)
# and as the mean density given presence; taxa in the order of their presence base value
base_shown <- mutate(base_values, value = ifelse(component == "presence", plogis(base), exp(base) / 100))
taxon_order <- base_values %>% filter(component == "presence") %>% arrange(base)
base_shown$taxon <- factor(base_shown$taxon, levels = taxon_order$taxon)
base_shown$component <- factor(base_shown$component, levels = COMPONENTS,
                               labels = c("P(present)", "Mean density given presence (fish/m²)"))
p_base <- ggplot(base_shown, aes(value, taxon)) +
  geom_point(size = 1.8) +
  expand_limits(x = 0) +
  facet_grid(~ component, scales = "free_x") +
  labs(x = paste("Base value of the taxon: its mean prediction over the training surveys\non the model scale",
                 "(logit P, log mean), back-transformed"), y = NULL)
figure_index$taxon <- save_figure(p_base, "fig_supp_taxon_base", 9, 4.8, "Fig S14",
                                  "Base value of each taxon, where its SHAP values start")

# ---- Response surfaces: helpers -----------------------------------------------------------------------------------
# The value of a landscape predictor at reaches, as shown (shares in %)
reach_value <- function(predictor, ids) {
  value <- reaches[[predictor]][match(ids, reaches$ProvReachID)]
  if (display_scale(predictor) == "percent") value <- 100 * value
  value
}

# The two mean lines of a panel as layers of a plot: all reaches solid and black, the sampled reaches dashed and grey
# on top of it. means: binned_means() with a source column; name: the legend title.
MEAN_LINE_COLOURS <- c(`all reaches` = "black", `sampled reaches` = "grey65")
MEAN_LINE_TYPES <- c(`all reaches` = "solid", `sampled reaches` = "dashed")
mean_lines <- function(means, name) {
  list(geom_line(data = filter(means, source == "all reaches"), aes(colour = source, linetype = source),
                 linewidth = 0.8),
       geom_line(data = filter(means, source == "sampled reaches"), aes(colour = source, linetype = source),
                 linewidth = 0.5),
       scale_colour_manual(values = MEAN_LINE_COLOURS, name = name),
       scale_linetype_manual(values = MEAN_LINE_TYPES, name = name))
}

# The x scale of a predictor; shares on their logit scale, with ticks in %
x_scale <- function(scale_type) {
  if (scale_type == "log") return(scale_x_log10(labels = plain_number))
  if (scale_type == "log1p") return(scale_x_continuous(trans = "log1p", labels = plain_number))
  if (scale_type == "percent") {
    share_axis <- scales::new_transform("share_logit", transform = share_logit, inverse = function(x) 100 * plogis(x))
    return(scale_x_continuous(transform = share_axis, breaks = c(0.1, 1, 10, 50, 90, 99),
                              labels = c("≤0.1", "1", "10", "50", "90", "99")))
  }
  NULL
}

# The x axis title of a predictor (shares: on the logit scale)
x_title <- function(predictor) {
  if (display_scale(predictor) == "percent") return(paste0(axis_title(predictor), ", logit scale"))
  axis_title(predictor)
}

# SHAP of one predictor for one taxon against the predictor value: all reaches (sample) and sampled reaches. likely:
# the row counts in the mean lines and is coloured (presence: every reach; density: P(present) above the threshold)
response_data <- function(taxon, predictor) {
  column <- paste0("shap_", predictor)
  all <- shap_all[shap_all$taxon == taxon, c("ProvReachID", "component", column)]
  sampled <- shap_sampled[shap_sampled$taxon == taxon, c("ProvReachID", "component", column)]
  d <- bind_rows(mutate(all, source = "all reaches"), mutate(sampled, source = "sampled reaches"))
  names(d)[names(d) == column] <- "shap"
  d$x <- reach_value(predictor, d$ProvReachID)
  d$component <- factor(d$component, levels = COMPONENTS)
  p <- p_reaches[p_reaches$taxon == taxon, ]
  p_present <- p$p_present[match(d$ProvReachID, p$ProvReachID)]
  d$likely <- d$component == "presence" | (!is.na(p_present) & p_present > PRESENCE_THRESHOLD)
  filter(d, !is.na(x), !is.na(shap))
}

# The hexagons of a response panel: coloured by the number of likely rows, grey where there are none
likely_hexagons <- function(bins) {
  list(stat_summary_hex(aes(z = as.numeric(likely)), fun = count_likely, bins = bins, alpha = 0.6, drop = FALSE),
       scale_fill_viridis_c(trans = "log10", na.value = UNLIKELY_COLOUR, guide = "none"))
}
DENSITY_NOTE <- paste0("Density: grey, reaches with P(present) of ", PRESENCE_THRESHOLD,
                       " or less, left out of the lines")

# ---- Responses of the focal taxa side by side (main text) ---------------------------------------------------------
# One block of rows per predictor (presence, density), the focal taxa in columns: within a block the taxa share the
# x axis, within a row the y axis. Hexagons: all reaches; lines: the mean SHAP of all reaches (solid, black) and of
# the sampled reaches (dashed, grey).
blocks <- list()
for (predictor in COMPARE_PREDICTORS) {
  scale_type <- display_scale(predictor)
  d <- list()
  for (taxon in focal_taxa) d[[taxon]] <- mutate(response_data(taxon, predictor), taxon = taxon)
  d <- bind_rows(d)
  d$taxon <- factor(d$taxon, levels = focal_taxa)
  means <- binned_means(filter(d, likely), c("taxon", "source", "component"), scale_type)

  p <- ggplot(filter(d, source == "all reaches"), aes(x, shap)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
    likely_hexagons(35) +
    mean_lines(means, "Mean SHAP") +
    facet_grid(component ~ taxon, scales = "free_y",
               labeller = labeller(component = c(presence = "Presence\n(logit P)", density = "Density\n(log mean)"))) +
    x_scale(scale_type) +
    labs(x = x_title(predictor), y = NULL) +
    theme(legend.position = "bottom", panel.spacing.x = unit(1.2, "lines"))
  if (predictor != COMPARE_PREDICTORS[1]) {
    p <- p + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
  }
  blocks[[predictor]] <- p
}
p_compare <- wrap_plots(blocks, ncol = 1, guides = "collect") & theme(legend.position = "bottom")
p_compare <- p_compare + plot_annotation(
  subtitle = paste0("Hexagons: all reaches; lines: mean SHAP of all reaches (solid, black) and of the sampled ",
                    "reaches (dashed, grey).\n", DENSITY_NOTE))
figure_index$response_compare <- save_figure(p_compare, "fig_response_compare", PAGE_WIDTH_IN,
                                             2.6 * length(COMPARE_PREDICTORS), "Fig 6a",
                                             "Response surfaces of the focal taxa side by side")

# ---- Responses of every taxon and landscape predictor (supplement) ------------------------------------------------
# A page per taxon; per predictor, all reaches next to the sampled reaches
pages <- list()
for (taxon in taxa) {
  panels <- list()
  for (predictor in LANDSCAPE_PREDICTORS) {
    scale_type <- display_scale(predictor)
    d <- response_data(taxon, predictor)
    means <- binned_means(filter(d, likely), c("source", "component"), scale_type)
    panels[[predictor]] <- ggplot(d, aes(x, shap)) +
      geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
      likely_hexagons(35) +
      geom_line(data = means, colour = "black", linewidth = 0.7) +
      facet_grid(component ~ source, scales = "free_y", labeller = labeller(component = COMPONENT_LABELS)) +
      x_scale(scale_type) +
      labs(x = x_title(predictor), y = NULL)
  }
  pages[[taxon]] <- wrap_plots(panels, ncol = 4) +
    plot_annotation(title = paste0(taxon, ": SHAP, all reaches and sampled reaches"),
                    subtitle = paste0("Hexagons: reaches; line: the mean SHAP. ", DENSITY_NOTE))
}
figure_index$responses <- save_pages(pages, "fig_supp_responses", 20, 26, "Fig S12a",
                                     paste("Response surfaces of every taxon and landscape predictor, all reaches",
                                           "and sampled reaches"))

# ---- Survey predictors (supplement) -------------------------------------------------------------------------------
# SHAP against the predictor value at the surveys' own conditions (step 08, part 2). Hexagons: surveys; line: the
# mean SHAP in bins. Density: surveys with P(present) (at their own conditions) of PRESENCE_THRESHOLD or less are grey
# and left out of the line.
survey_shap <- read_display(path_int("shap", "surveys.csv.gz"))
p_surveys <- presence_probability(survey_shap, c("SampleEventID", "taxon"))
survey_shap <- survey_shap %>%
  left_join(select(model_table, SampleEventID, taxon, all_of(SURVEY_PREDICTORS)), by = c("SampleEventID", "taxon")) %>%
  left_join(p_surveys, by = c("SampleEventID", "taxon"))
pages <- list()
for (taxon in taxa) {
  panels <- list()
  for (predictor in SURVEY_PREDICTORS) {
    rows <- survey_shap[survey_shap$taxon == taxon, ]
    d <- tibble(component = factor(rows$component, levels = COMPONENTS), x = rows[[predictor]],
                shap = rows[[paste0("shap_", predictor)]],
                likely = rows$component == "presence" | (!is.na(rows$p_present) &
                                                         rows$p_present > PRESENCE_THRESHOLD)) %>%
      filter(!is.na(x), !is.na(shap))
    means <- binned_means(filter(d, likely), "component")
    panels[[predictor]] <- ggplot(d, aes(x, shap)) +
      geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
      likely_hexagons(35) +
      geom_line(data = means, colour = "black", linewidth = 0.6) +
      facet_wrap(~ component, nrow = 1, scales = "free_y", labeller = labeller(component = COMPONENT_LABELS)) +
      labs(x = x_title(predictor), y = NULL)
  }
  pages[[taxon]] <- wrap_plots(panels, ncol = 2) +
    plot_annotation(title = taxon, subtitle = paste0("SHAP at the surveys: hexagons, surveys; line, the mean SHAP. ",
                                                     "Density: grey, surveys with P(present) of ", PRESENCE_THRESHOLD,
                                                     " or less, left out of the line"))
}
figure_index$responses_survey <- save_pages(pages, "fig_supp_responses_other", 13, 7, "Fig S12b",
                                            "SHAP of the survey predictors, every taxon")

# ---- Community metrics --------------------------------------------------------------------------------------------
# The Shapley values of the community metrics (step 08, part 4), at all reaches of the model units and at the sampled
# reaches. Importance in the layout of the taxa: the mean and the 25th to 75th percentile of the |contribution| over
# the reaches, in the metric's unit, for the predictor groups and the predictors, a column of panels per metric.
# Main text: COMMUNITY_SHOWN; supplement: every metric, with the responses to every landscape predictor and the taxa
# that carry the contributions to richness and total density.
community_shap <- read_unit_files(path_int("shap", "community"), "[.]csv[.]gz$")
community_shap <- add_shap_sums(community_shap[community_shap$ProvReachID %in% reaches$ProvReachID, ])
community_metrics_all <- intersect(community_lookup$metric, unique(community_shap$metric))
# the metric's name: its family, and for the two community totals "Total richness" and "Total density"
is_total <- community_lookup$family == "Community Total"
metric_name <- setNames(ifelse(is_total, paste("Total", tolower(community_lookup$type)), community_lookup$family),
                        community_lookup$metric)
metric_unit <- setNames(community_lookup$unit, community_lookup$metric)
metric_panel <- setNames(paste0(metric_name, "\n(", metric_unit, ")"), names(metric_name))
contribution_columns <- setdiff(grep("^shap_", names(community_shap), value = TRUE), "shap_taxon")

# the mean and the quartiles of the |contribution| per metric, feature and source, in the metric's unit; share: of
# the mean |contribution| of the metric over the groups, or over the predictors (land cover: the class sums)
community_importance <- list()
for (reach_set in names(SOURCE_COLOURS)) {
  rows <- community_shap
  if (reach_set == "sampled reaches") rows <- rows[rows$ProvReachID %in% sampled_ids, ]
  community_importance[[reach_set]] <- rows %>%
    group_by(metric) %>%
    summarise(across(all_of(contribution_columns),
                     list(mean = ~ mean(abs(.x), na.rm = TRUE), q25 = ~ quantile(abs(.x), 0.25, na.rm = TRUE),
                          q75 = ~ quantile(abs(.x), 0.75, na.rm = TRUE)), .names = "{.col}::{.fn}"),
              .groups = "drop") %>%
    tidyr::pivot_longer(-metric, names_to = c("feature", ".value"), names_sep = "::") %>%
    mutate(source = reach_set, feature = sub("^shap_", "", feature)) %>%
    rename(mean_abs = mean)
}
community_importance <- bind_rows(community_importance)
community_importance <- bind_cols(community_importance, feature_info(community_importance$feature)) %>%
  mutate(level = ifelse(version %in% c("HAiFLS", "iFLO"), "weighting",
                        ifelse(version == "group", "group", "predictor"))) %>%
  group_by(source, metric, level) %>%
  mutate(share = ifelse(level == "weighting", NA, 100 * mean_abs / sum(mean_abs, na.rm = TRUE))) %>%
  ungroup() %>%
  select(-level)
write_csv(community_importance, path_out("tables", "shap_importance_community.csv"))

# main text: COMMUNITY_SHOWN; supplement: every metric
community_titles <- c("Predictor groups (sum of the contributions of their predictors)", "Predictors")
community_x_title <- paste0("|contribution| to the metric, in its unit: ", SPREAD_NOTE)
community_main <- filter(community_importance, metric %in% COMMUNITY_SHOWN)
community_main$panel <- factor(community_main$metric, levels = COMMUNITY_SHOWN,
                               labels = metric_panel[COMMUNITY_SHOWN])
p_community_importance <- stack_rows(importance_rows(community_main, community_titles, community_x_title))
figure_index$importance_community <- save_figure(p_community_importance, "fig_importance_community", 7, 9, "Fig 5c",
                                                 "Predictor importance for community metrics")
community_every <- community_importance
community_every$panel <- factor(community_every$metric, levels = community_metrics_all,
                                labels = metric_panel[community_metrics_all])
p_community_importance <- stack_rows(importance_rows(community_every, community_titles, community_x_title,
                                                     n_breaks = 3))
figure_index$importance_community_all <- save_figure(p_community_importance, "fig_supp_importance_community", 14, 9.3,
                                                     "Fig S15", "Predictor importance for every community metric")

# A metric's contribution of one predictor against the predictor value: all reaches (sample) and sampled reaches
community_response_data <- function(metric, predictor) {
  column <- paste0("shap_", predictor)
  rows <- community_shap[community_shap$metric == metric, c("ProvReachID", column)]
  d <- bind_rows(mutate(rows[rows$ProvReachID %in% response_reaches, ], source = "all reaches"),
                 mutate(rows[rows$ProvReachID %in% sampled_ids, ], source = "sampled reaches"))
  names(d)[names(d) == column] <- "shap"
  d$x <- reach_value(predictor, d$ProvReachID)
  filter(d, !is.na(x), !is.na(shap))
}

# Responses of COMMUNITY_SHOWN to the predictors of the taxon figure (main text): a column per predictor, a row per
# metric. Hexagons: all reaches; lines: the mean contribution of all reaches (solid, black) and of the sampled
# reaches (dashed, grey).
columns <- list()
for (predictor in COMPARE_PREDICTORS) {
  scale_type <- display_scale(predictor)
  d <- list()
  for (metric in COMMUNITY_SHOWN) d[[metric]] <- mutate(community_response_data(metric, predictor), metric = metric)
  d <- bind_rows(d)
  d$metric <- factor(d$metric, levels = COMMUNITY_SHOWN,
                     labels = paste0(metric_name[COMMUNITY_SHOWN], "\n(", metric_unit[COMMUNITY_SHOWN], ")"))
  means <- binned_means(d, c("metric", "source"), scale_type)
  p <- ggplot(filter(d, source == "all reaches"), aes(x, shap)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
    geom_hex(bins = 35, alpha = 0.6) +
    mean_lines(means, "Mean contribution") +
    scale_fill_viridis_c(trans = "log10", guide = "none") +
    facet_grid(metric ~ ., scales = "free_y") +
    x_scale(scale_type) +
    labs(x = x_title(predictor), y = NULL) +
    theme(legend.position = "bottom")
  if (predictor != COMPARE_PREDICTORS[length(COMPARE_PREDICTORS)]) {
    p <- p + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
  }
  columns[[predictor]] <- p
}
p_community <- wrap_plots(columns, nrow = 1, guides = "collect") & theme(legend.position = "bottom")
p_community <- p_community + plot_annotation(
  subtitle = paste("Contribution of the predictor to the community metric (the metric's unit);\nhexagons: all",
                   "reaches; lines: mean of all reaches (solid, black) and of the sampled reaches (dashed, grey)"))
figure_index$response_community <- save_figure(p_community, "fig_response_community", PAGE_WIDTH_IN,
                                               2.2 * length(COMMUNITY_SHOWN), "Fig 6b",
                                               "Responses of community metrics to the predictors of Fig. 6a")

# Responses of every community metric to every landscape predictor (supplement): a page per metric
pages <- list()
for (metric in community_metrics_all) {
  panels <- list()
  for (predictor in LANDSCAPE_PREDICTORS) {
    scale_type <- display_scale(predictor)
    d <- community_response_data(metric, predictor)
    means <- binned_means(d, "source", scale_type)
    panels[[predictor]] <- ggplot(filter(d, source == "all reaches"), aes(x, shap)) +
      geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
      geom_hex(bins = 35, alpha = 0.6) +
      mean_lines(means, NULL) +
      scale_fill_viridis_c(trans = "log10", guide = "none") +
      x_scale(scale_type) +
      labs(x = x_title(predictor), y = NULL) +
      theme(legend.position = "none")
  }
  pages[[metric]] <- wrap_plots(panels, ncol = 4) +
    plot_annotation(title = paste0(metric_name[[metric]], " (", metric_unit[[metric]],
                                   "): contribution of each predictor"),
                    subtitle = paste("Hexagons: all reaches; lines: mean of all reaches (solid, black) and of the",
                                     "sampled reaches (dashed, grey)"))
}
figure_index$responses_community <- save_pages(pages, "fig_supp_responses_community", 20, 26, "Fig S16",
                                               "Responses of every community metric to every landscape predictor")

# The taxa behind the contributions to richness and total density (supplement): per taxon and predictor group, the
# mean signed contribution over all reaches (richness: the taxon's P(present); total density: its expected density)
taxa_parts <- bind_rows(lapply(list.files(path_int("shap", "community_taxa"), pattern = "[.]csv$", full.names = TRUE),
                               read_display)) %>%
  filter(group %in% GROUPS) %>%
  group_by(metric, group, taxon) %>%
  summarise(mean_signed = sum(sum_signed) / sum(reaches), mean_abs = sum(sum_abs) / sum(reaches), .groups = "drop")
taxa_order <- taxa_parts %>%
  group_by(taxon) %>%
  summarise(size = sum(mean_abs), .groups = "drop") %>%
  arrange(size)
taxa_parts$taxon <- factor(taxa_parts$taxon, levels = taxa_order$taxon)
taxa_parts$group <- factor(taxa_parts$group, levels = GROUPS)
taxa_parts$metric <- factor(paste0(metric_name[taxa_parts$metric], " (", metric_unit[taxa_parts$metric], ")"))
p_taxa_parts <- ggplot(taxa_parts, aes(mean_signed, taxon, fill = group)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c(`Habitat (AEC)` = "#1b9e77", `Land cover (OLCC)` = "#d95f02", Survey = "#666666"),
                    name = NULL) +
  facet_wrap(~ metric, scales = "free_x") +
  labs(x = "Mean contribution over all reaches (signed)", y = NULL) +
  theme(legend.position = "bottom")
figure_index$community_taxa <- save_figure(p_taxa_parts, "fig_supp_community_taxa", 10, 6, "Fig S17",
                                           "Taxa that carry the contributions to richness and total density")

write_figure_index(figure_index, "09c")
log_msg("---- step 09c finished: ", length(figure_index), " figures")
