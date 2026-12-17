# Step 09d: maps ----------------------------------------------------------------------------------------------------
# Maps of the model units, with the streams drawn as lines:
#   surveys       the sampled reaches, sized by their number of surveys
#   folds         the reaches held out by each cross-validation fold, for the tuning and evaluation assignments
#   taxa          observed (sampled reaches) next to predicted (all reaches): P(present) and the median density
#                 given presence. Main text: the focal taxa; supplement: every taxon, for the whole area and for the
#                 inset (the north shore of Lake Ontario).
#   community     observed next to predicted community metrics; main text: two metrics; supplement: every metric
#   trust         the expected accuracy at the distance to the nearest sampled reach, and the area of applicability
#   predictors    every landscape predictor and the typical survey of each reach
# The predictions are those of the cross-validation ensemble (step 07): at a sampled reach they come from models
# that did not see it. Predicted density is drawn with opacity = P(present) and left uncoloured where P(present) is
# PRESENCE_THRESHOLD or less (figure_functions.R); reaches outside the area of applicability are thin and grey.
# Densities are per m2.
# Writes: outputs/figures/, rows of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
source(file.path("R", "map_functions.R"))
start_log("09d_figures_maps")
figure_index <- list()

MAP_METRICS <- c("coldwater_density", "sati_density")     # community metrics mapped in the main text
INSET_UNITS <- c("w03", "w04")    # the north shore of Lake Ontario
EXPECTED_AUC_RANGE <- c(0.5, 0.9) # colour ranges of the expected-accuracy maps; values beyond in the end colours
EXPECTED_RHO_RANGE <- c(0.3, 0.7)
FOLD_MAP_COLUMNS <- 3            # maps per row on the pages of the cross-validation folds

model_table <- read_display(path_int("model", "model_table.csv"))
reaches <- read_display(path_int("model", "reach_predictors.csv")) %>% filter(!is.na(LDI_HAiFLS_mean), in_model)
applicability <- read_csv(path_int("predictions", "applicability.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(in_model_units)
observed <- read_display(path_int("evaluation", "observed_reaches.csv"))
observed_community <- read_display(path_int("evaluation", "observed_community.csv"))
taxa <- sort(unique(model_table$taxon))
focal_taxa <- intersect(FOCAL_TAXA, taxa)
sampled_ids <- unique(model_table$ProvReachID)

layers <- read_map_layers(reaches, applicability, sampled_ids)
areas <- list(basin = st_bbox(layers$boundaries))
inset_streams <- layers$streams[layers$streams$work_unit %in% INSET_UNITS, ]
areas$inset <- if (nrow(inset_streams) > 0) st_bbox(inset_streams) else areas$basin
basemaps <- list(basin = basemap_layer(areas$basin), inset = basemap_layer(areas$inset))
writeLines(maptiles::get_credit(BASEMAP), path_out("figures", "basemap_credit.txt"))

# ---- Surveys ------------------------------------------------------------------------------------------------------
sampled_points <- model_table %>%
  distinct(SampleEventID, ProvReachID) %>%
  count(ProvReachID, name = "surveys") %>%
  left_join(select(reaches, ProvReachID, x, y), by = "ProvReachID")
p_surveys <- ggplot() +
  basemaps$basin +
  geom_sf(data = layers$boundaries, fill = NA, colour = "grey30", linewidth = 0.2) +
  geom_point(data = sampled_points, aes(x, y, size = surveys), colour = "#d95f02", alpha = 0.6, stroke = 0) +
  scale_size_area(max_size = 2.5, name = "Surveys per reach") +
  coord_sf(xlim = areas$basin[c("xmin", "xmax")], ylim = areas$basin[c("ymin", "ymax")], expand = FALSE, datum = NA) +
  labs(title = paste0(n_distinct(model_table$SampleEventID), " surveys at ", length(sampled_ids), " reaches, ",
                      min(model_table$year), "–", max(model_table$year))) +
  theme_void(base_size = 8) +
  theme(legend.position = "bottom")
figure_index$surveys <- save_figure(p_surveys, "fig_survey_map", 7, 6, "Fig 1", "Surveys used in the models")

# ---- Cross-validation folds ---------------------------------------------------------------------------------------
# One page per fold assignment in use (the tuning folds, then those of the evaluation), one small map per fold: the
# reaches it holds out in colour, the other sampled reaches in grey. For the watershed folds, the held-out quaternary
# watersheds are shaded.
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE, num_threads = 1)
assignments <- c("fold_reach_1", EVALUATION_SCHEMES)
gdb <- list.files(path_raw("GIS", "OWB", "OWBQUAT"), "[.]gdb$", include.dirs = TRUE, full.names = TRUE)
quaternary <- read_sf(gdb, st_layers(gdb)$name[1]) %>%
  filter(WATERSHED_CODE %in% folds$quaternary) %>%
  st_make_valid() %>%
  st_transform(st_crs(layers$boundaries)) %>%
  st_simplify(dTolerance = 200) %>%
  select(WATERSHED_CODE)
map_ratio <- unname((areas$basin["ymax"] - areas$basin["ymin"]) / (areas$basin["xmax"] - areas$basin["xmin"]))

pages <- list()
for (assignment in assignments) {
  by_watershed <- grepl("quaternary", assignment)
  repeat_number <- sub(".*_", "", assignment)
  use <- if (assignment == "fold_reach_1") "tuning" else "evaluation"
  title <- paste0(if (by_watershed) "Quaternary watersheds" else "Random reaches", ", fold assignment ",
                  repeat_number, " (", use, ")")

  points <- list()
  shaded <- list()
  for (k in sort(unique(folds[[assignment]]))) {
    held_out <- folds[[assignment]] == k
    panel <- paste0("Fold ", k, ": ", sum(held_out), " reaches")
    if (by_watershed) panel <- paste0(panel, ", ", n_distinct(folds$quaternary[held_out]), " watersheds")
    points[[k]] <- tibble(panel = panel, x = folds$x, y = folds$y, held_out = held_out)
    if (by_watershed) {
      shaded[[k]] <- quaternary[quaternary$WATERSHED_CODE %in% folds$quaternary[held_out], ]
      shaded[[k]]$panel <- panel
    }
  }
  points <- bind_rows(points) %>% arrange(held_out)        # held-out reaches drawn on top
  points$panel <- factor(points$panel, levels = unique(points$panel[order(as.integer(sub("Fold ([0-9]+).*", "\\1",
                                                                                          points$panel)))]))

  p <- ggplot() +
    geom_sf(data = layers$boundaries, fill = NA, colour = "grey55", linewidth = 0.2)
  if (by_watershed) {
    shaded <- do.call(rbind, shaded)
    shaded$panel <- factor(shaded$panel, levels = levels(points$panel))
    p <- p + geom_sf(data = shaded, fill = "#d95f02", alpha = 0.3, colour = NA)
  }
  p <- p +
    geom_point(data = points, aes(x, y, colour = held_out, size = held_out), stroke = 0) +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#d95f02"),
                        labels = c(`FALSE` = "other sampled reaches", `TRUE` = "held out"), name = NULL) +
    scale_size_manual(values = c(`FALSE` = 0.4, `TRUE` = 0.8), guide = "none") +
    facet_wrap(~ panel, ncol = FOLD_MAP_COLUMNS) +
    coord_sf(xlim = areas$basin[c("xmin", "xmax")], ylim = areas$basin[c("ymin", "ymax")], expand = FALSE,
             datum = NA) +
    labs(title = title) +
    theme_void(base_size = 8) +
    theme(legend.position = "bottom", strip.text = element_text(size = 7, margin = margin(b = 2)),
          panel.border = element_rect(fill = NA, colour = "grey85"),
          plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(6, 6, 6, 6)) +
    guides(colour = guide_legend(override.aes = list(size = 2)))
  pages[[assignment]] <- p
}
# page height: the rows of maps at the page width, with room for the strips, the title and the legend
map_rows <- ceiling(max(folds[assignments]) / FOLD_MAP_COLUMNS)
page_height <- min(10, map_rows * (8 / FOLD_MAP_COLUMNS * map_ratio + 0.2) + 0.8)
figure_index$cv_folds <- save_pages(pages, "fig_supp_cv_folds", 8, page_height, "Fig S4",
                                    "Cross-validation folds: the reaches held out by each fold, per fold assignment")

# ---- Taxa and community metrics -----------------------------------------------------------------------------------
taxa_predictions <- read_unit_files(path_int("predictions", "ensemble"), "_taxa[.]csv$")
community_predictions <- read_unit_files(path_int("predictions", "ensemble"), "_community[.]csv$")
map_caption <- paste0("Predicted density: opacity = P(present), not coloured where P(present) <= ", PRESENCE_THRESHOLD,
                      "; thin grey: outside the area of applicability.")

# One taxon: observed (left) and predicted (right), P(present) and density given presence in rows
taxon_figure <- function(taxon, area_name) {
  predicted <- taxa_predictions[taxa_predictions$taxon == taxon, ]
  at_reaches <- observed[observed$taxon == taxon, ]
  likely <- predicted$p_present > PRESENCE_THRESHOLD
  density <- ifelse(likely, predicted$density_present_median, NA)
  panels <- c(map_pair(layers, setNames(at_reaches$observed_present, at_reaches$ProvReachID),
                       setNames(predicted$p_present, predicted$ProvReachID), presence_scale, "P(present)",
                       "P(present)", areas[[area_name]], basemaps[[area_name]]),
              map_pair(layers, setNames(at_reaches$observed_density_present, at_reaches$ProvReachID),
                       setNames(density, predicted$ProvReachID), log_scale, "fish/m²", "Density given presence",
                       areas[[area_name]], basemaps[[area_name]],
                       opacity = setNames(predicted$p_present, predicted$ProvReachID)))
  wrap_plots(panels, ncol = 2) +
    plot_annotation(title = taxon, caption = map_caption) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
}

# Observed and predicted panels of some community metrics (the mean over the draws for the share metrics, the median
# for the others). On a log colour scale, zeros (no modelled taxon caught) are left blank.
community_panels <- function(metrics, area_name) {
  panels <- list()
  for (metric in metrics) {
    definition <- community_lookup[community_lookup$metric == metric, ]
    predicted <- community_predictions[community_predictions$metric == metric, ]
    predicted_value <- if (metric %in% COMMUNITY_MEAN_METRICS) predicted$value_mean else predicted$value_q50
    at_reaches <- observed_community[observed_community$metric == metric, ]
    if (definition$scale == "log") {
      at_reaches$observed[at_reaches$observed <= 0] <- NA
      predicted_value[predicted_value <= 0] <- NA
    }
    panels <- c(panels, map_pair(layers, setNames(at_reaches$observed, at_reaches$ProvReachID),
                                 setNames(predicted_value, predicted$ProvReachID),
                                 if (definition$scale == "log") log_scale else linear_scale, definition$unit,
                                 paste0(definition$family, " (", definition$type, ")"), areas[[area_name]],
                                 basemaps[[area_name]]))
  }
  panels
}

# main text: one figure per focal taxon and one of the community metrics, for the whole area
for (k in seq_along(focal_taxa)) {
  name <- paste0("fig_maps_", k, "_", gsub("[^A-Za-z]+", "_", tolower(focal_taxa[k])))
  figure_index[[name]] <- save_figure(taxon_figure(focal_taxa[k], "basin"), name, 8, 7,
                                      paste("Fig", 8 + k),
                                      paste0(focal_taxa[k], ": observed and predicted (CV ensemble)"))
}
p_community <- wrap_plots(community_panels(MAP_METRICS, "basin"), ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
figure_index$maps_community <- save_figure(p_community, "fig_maps_community", 8, 3 * length(MAP_METRICS),
                                           paste("Fig", 9 + length(focal_taxa)),
                                           "Observed and predicted community metrics")

# supplement: every taxon, and every community metric two to a page, for the whole area and for the inset
metric_pairs <- split(community_lookup$metric, ceiling(seq_along(community_lookup$metric) / 2))
for (area_name in names(areas)) {
  pages <- list()
  for (taxon in taxa) pages[[taxon]] <- taxon_figure(taxon, area_name)
  name <- paste0("fig_supp_maps_taxa_", area_name)
  figure_index[[name]] <- save_pages(pages, name, 8, 7, "Fig S18",
                                     paste("Observed and predicted maps of every taxon,", area_name))
  pages <- list()
  for (k in seq_along(metric_pairs)) {
    pages[[k]] <- wrap_plots(community_panels(metric_pairs[[k]], area_name), ncol = 2, guides = "collect") &
      theme(legend.position = "bottom")
  }
  name <- paste0("fig_supp_maps_community_", area_name)
  figure_index[[name]] <- save_pages(pages, name, 8, 6.5, "Fig S18",
                                     paste("Observed and predicted community metrics, every metric,", area_name))
}

# ---- Expected accuracy and area of applicability ------------------------------------------------------------------
auc_scale <- scale_colour_viridis_c(name = "Expected AUC", na.value = "grey85", limits = EXPECTED_AUC_RANGE,
                                    oob = scales::squish)
rho_scale <- scale_colour_viridis_c(name = "Expected ρ", na.value = "grey85", limits = EXPECTED_RHO_RANGE,
                                    oob = scales::squish)
p_expected <- map_panel(layers, setNames(applicability$expected_auc, applicability$ProvReachID), auc_scale,
                        "Expected AUC at the distance to the nearest sampled reach", areas$basin, basemaps$basin) +
  map_panel(layers, setNames(applicability$expected_rho_density, applicability$ProvReachID), rho_scale,
            "Expected ρ of density given presence", areas$basin, basemaps$basin)
figure_index$expected <- save_figure(p_expected, "fig_map_expected_accuracy", 11, 5.5, "Fig S11b",
                                     "Expected accuracy at the distance to the nearest sampled reach")

aoa_scale <- scale_colour_gradient(low = "#e66101", high = "#5e3c99", limits = c(0, 1), breaks = c(0, 1),
                                   labels = c("outside", "inside"), name = NULL, na.value = "grey85")
p_aoa <- map_panel(layers, setNames(as.numeric(applicability$in_aoa), applicability$ProvReachID), aoa_scale,
                   "Area of applicability", areas$basin, basemaps$basin, grey_outside = FALSE)
figure_index$aoa <- save_figure(p_aoa, "fig_supp_aoa", 6, 5.5, "Fig S8", "Area of applicability")

# ---- Predictors ---------------------------------------------------------------------------------------------------
# Four maps to a page: every landscape predictor, then the typical survey of each reach (the sampled area and effort
# that the relative survey predictors refer to). Colour scales: log for catchment area, slope and the typical survey,
# square root for the land-cover shares, linear otherwise.
typical_survey <- read_csv(path_int("model", "reach_typical_survey.csv"), show_col_types = FALSE, num_threads = 1)
panels <- list()
for (predictor in LANDSCAPE_PREDICTORS) {
  shown_as <- display_scale(predictor)
  value <- reaches[[predictor]]
  if (shown_as == "percent") value <- 100 * value
  transform <- switch(shown_as, log = "log10", log1p = "log1p", percent = "sqrt", "identity")
  colour_scale <- scale_colour_viridis_c(name = axis_title(predictor), trans = transform, na.value = "grey85",
                                         labels = plain_number)
  panels[[predictor]] <- map_panel(layers, setNames(value, reaches$ProvReachID), colour_scale, axis_title(predictor),
                                   areas$basin, basemaps$basin, grey_outside = FALSE)
}
area_scale <- scale_colour_viridis_c(name = "m²", trans = "log10", na.value = "grey85", labels = plain_number)
effort_scale <- scale_colour_viridis_c(name = "s/m²", trans = "log10", na.value = "grey85", labels = plain_number)
panels$typical_area <- map_panel(layers, setNames(typical_survey$typical_area_m2, typical_survey$ProvReachID),
                                 area_scale, "Typical survey: sampled area (m²)", areas$basin, basemaps$basin,
                                 grey_outside = FALSE)
panels$typical_effort <- map_panel(layers, setNames(typical_survey$typical_effort_s_per_m2, typical_survey$ProvReachID),
                                   effort_scale, "Typical survey: effort (electrofishing s/m²)", areas$basin,
                                   basemaps$basin, grey_outside = FALSE)
pages <- list()
for (page in split(seq_along(panels), ceiling(seq_along(panels) / 4))) {
  pages[[length(pages) + 1]] <- wrap_plots(panels[page], ncol = 2)
}
figure_index$maps_predictors <- save_pages(pages, "fig_supp_maps_predictors", 8, 10, "Fig S1",
                                           "Maps of every landscape predictor and the typical survey")

write_figure_index(figure_index, "09d")
log_msg("---- step 09d finished: ", length(figure_index), " figures")
