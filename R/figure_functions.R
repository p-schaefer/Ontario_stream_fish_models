# Helper functions shared by steps 09a to 09f and step 10: names and labels, the hexagons of the responses, file
# names with their figure or table number, saving of figures in the journal's formats, and the
# observed-against-predicted panel layout.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
theme_set(theme_bw(base_size = 8) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA)))

# ---- Names and labels ---------------------------------------------------------------------------------------------
# Taxa are named as in the manuscript (lookups/taxon_names.csv: the AFS names list). The data keep the taxon labels
# of the pipeline; read_display() renames the taxon column of a table as it is read, so that figures, tables and
# file names show the manuscript names.
taxon_names <- lookup("taxon_names")
display_taxon <- function(x) ifelse(x %in% taxon_names$taxon, taxon_names$name[match(x, taxon_names$taxon)], x)

read_display <- function(file) {
  d <- read_csv(file, show_col_types = FALSE, num_threads = 1, guess_max = 1e6)
  if ("taxon" %in% names(d)) d$taxon <- display_taxon(d$taxon)
  d
}

# The files of every work unit in a folder, as one table
read_unit_files <- function(folder, pattern) {
  files <- list.files(folder, pattern = pattern, full.names = TRUE)
  out <- list()
  for (file in files) out[[file]] <- read_display(file)
  bind_rows(out)
}

labels <- lookup("labels")
community_lookup <- lookup("vec_metrics")
COMPONENTS <- c("presence", "density")
COMPONENT_LABELS <- c(presence = "Presence\n(logit P)", density = "Density | presence\n(log mean)")
LANDSCAPE_PREDICTORS <- c(names(HABITAT_FIELDS), LAND_COVER_PREDICTORS)
FOCAL_TAXA <- c("Brook Trout", "Creek Chub", "Rainbow Darter", "Rock Bass")      # manuscript names
# The community metric of the management examples (Figs. 5c, 6b and 8): WSATI-WT, % coldwater or % intolerant; the
# main-text community figures show it with two dissimilar metrics
FOCAL_METRIC <- "sati_density"
COMMUNITY_SHOWN <- c(FOCAL_METRIC, "total_richness", "total_density")
EVALUATION_SHOWN <- "fold_reach_2"            # the CV scheme of the main accuracy figures

# Axis and legend labels as plain numbers (0.001, not 1e-03)
plain_number <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)

short_label <- function(name) {
  out <- labels$short_label[match(name, labels$name)]
  ifelse(is.na(out), name, out)
}

# "Urban, HAiFLS (%)"
axis_title <- function(name) {
  i <- match(name, labels$name)
  if (is.na(i)) return(name)
  title <- labels$short_label[i]
  if (!is.na(labels$weighting[i])) title <- paste0(title, ", ", labels$weighting[i])
  if (!is.na(labels$unit[i])) title <- paste0(title, " (", labels$unit[i], ")")
  title
}

# The scale a predictor or output is shown on: linear, log, log1p or percent
display_scale <- function(name) {
  out <- labels$scale[match(name, labels$name)]
  ifelse(is.na(out), "linear", out)
}

# "median (P10–P90)" with 3 significant digits
format_range <- function(x) {
  q <- signif(quantile(x, c(0.5, 0.1, 0.9), na.rm = TRUE, names = FALSE), 3)
  paste0(q[1], " (", q[2], "–", q[3], ")")
}

# ---- Responses ----------------------------------------------------------------------------------------------------
# The mean SHAP lines of the responses (binned_means) and PRESENCE_THRESHOLD are in functions.R, which step 10 shares
# for the curves of the app. In the density panels, the reaches (or surveys) where the taxon is unlikely are grey.
UNLIKELY_COLOUR <- "grey72"

# For stat_summary_hex: the number of rows of a hexagon where the taxon is likely (z = 1); none: NA, drawn grey
count_likely <- function(z) if (any(z == 1, na.rm = TRUE)) sum(z == 1, na.rm = TRUE) else NA_real_

# ---- Sums of SHAP values ------------------------------------------------------------------------------------------
land_cover_labels <- labels[!is.na(labels$weighting) & labels$name %in% LANDSCAPE_PREDICTORS, ]
land_cover_classes <- unique(land_cover_labels$short_label)

# Adds to a SHAP table the sum of the predictors of each group (shap_group_<group>) and of the two weightings of
# each land-cover class (shap_class_<class>). A group spread over many correlated predictors (land cover: 7 classes
# x 2 weightings) shares its credit among them, so the sum shows its weight better than any one of its predictors.
add_shap_sums <- function(shap) {
  predictors <- setdiff(grep("^shap_", names(shap), value = TRUE), c("shap_base", "shap_taxon"))
  group_of <- labels$group[match(sub("^shap_", "", predictors), labels$name)]
  for (group in unique(na.omit(group_of))) {
    shap[[paste0("shap_group_", group)]] <- rowSums(as.matrix(shap[, predictors[group_of %in% group]]))
  }
  for (class in land_cover_classes) {
    columns <- paste0("shap_", land_cover_labels$name[land_cover_labels$short_label == class])
    shap[[paste0("shap_class_", class)]] <- rowSums(as.matrix(shap[, columns]))
  }
  shap
}

# ---- File names and saving ----------------------------------------------------------------------------------------
# File names carry the figure or table number (lookups/figure_numbers.csv, the first pattern that matches), e.g.
# fig_accuracy_density -> Fig03_accuracy_density
figure_numbers <- lookup("figure_numbers")

numbered <- function(name) {
  hits <- which(vapply(figure_numbers$pattern, grepl, logical(1), x = name))
  if (length(hits) == 0) return(name)
  stem <- sub("^(fig|table)_(supp_)?", "", name)
  stem <- sub("^maps_[0-9]+_", "maps_", stem)                            # the focal-taxon index orders the numbers
  stem <- sub("^reach_contributions_[0-9]+_", "reach_contributions_", stem)
  paste0(figure_numbers$number[hits[1]], "_", stem)
}

table_file <- function(name) path_out("tables", paste0(numbered(name), ".csv"))

# Main-text figures are laid out at their printed size, two columns (18.2 cm) wide and at most 23.7 cm high (a wider
# figure is made narrower, its height in proportion), and saved as 600 dpi TIFF with a PNG for viewing.
# Supplementary figures keep their size and are saved as PDF.
PAGE_WIDTH_IN <- 18.2 / 2.54
PAGE_HEIGHT_IN <- 23.7 / 2.54

# A PDF whose pages are images. Maps hold every stream line as a vector (hundreds of MB as PDF), so map pages are
# drawn at 300 dpi first and placed in the PDF as images.
raster_pdf <- function(plots, file, width, height) {
  images <- character(0)
  for (k in seq_along(plots)) {
    images[k] <- tempfile(fileext = ".png")
    ragg::agg_png(images[k], width = width, height = height, units = "in", res = 300, background = "white")
    print(plots[[k]])
    dev.off()
  }
  cairo_pdf(file, width = width, height = height, onefile = TRUE)
  for (image in images) {
    grid::grid.newpage()
    grid::grid.raster(png::readPNG(image))
  }
  dev.off()
  unlink(images)
}

# Saves one figure and returns its row of the figure index. item: "Fig 3" (main text) or "Fig S7" (supplement).
save_figure <- function(plot, name, width, height, item, description, raster = grepl("map|aoa", name)) {
  file <- numbered(name)
  if (grepl("^Fig [0-9]", item)) {
    if (width > PAGE_WIDTH_IN) {
      height <- height * PAGE_WIDTH_IN / width
      width <- PAGE_WIDTH_IN
    }
    height <- min(height, PAGE_HEIGHT_IN)
    ggsave(path_out("figures", paste0(file, ".tiff")), plot, width = width, height = height, dpi = 600, bg = "white",
           device = ragg::agg_tiff, compression = "lzw")
    ggsave(path_out("figures", paste0(file, ".png")), plot, width = width, height = height, dpi = 300, bg = "white",
           device = ragg::agg_png)
  } else if (raster) {
    raster_pdf(list(plot), path_out("figures", paste0(file, ".pdf")), width, height)
  } else {
    ggsave(path_out("figures", paste0(file, ".pdf")), plot, width = width, height = height, device = cairo_pdf,
           bg = "white")
  }
  log_msg("figure: ", file, " (", round(width * 2.54, 1), " x ", round(height * 2.54, 1), " cm)")
  tibble(file = file, item = item, description = description, width_cm = round(width * 2.54, 1),
         height_cm = round(height * 2.54, 1))
}

# Saves several plots as the pages of one PDF and returns its row of the figure index
save_pages <- function(plots, name, width, height, item, description, raster = grepl("map|aoa", name)) {
  file <- numbered(name)
  if (raster) {
    raster_pdf(plots, path_out("figures", paste0(file, ".pdf")), width, height)
  } else {
    cairo_pdf(path_out("figures", paste0(file, ".pdf")), width = width, height = height, onefile = TRUE)
    for (plot in plots) print(plot)
    dev.off()
  }
  log_msg("figure: ", file, " (", length(plots), " pages)")
  tibble(file = file, item = item, description = description)
}

# The figure index (outputs/figure_index.csv) lists every figure with its number and description. Each output
# script replaces its own rows.
write_figure_index <- function(rows, script) {
  file <- path_out("figure_index.csv")
  index <- if (file.exists(file)) read_csv(file, show_col_types = FALSE) else NULL
  if (!is.null(index)) index <- index[index$script != script, ]
  index <- bind_rows(index, mutate(bind_rows(rows), script = script))
  write_csv(arrange(index, file), file)
}

# ---- Observed against predicted -----------------------------------------------------------------------------------
# The layout of every accuracy figure. d: panel, predicted, observed. x = predicted, y = observed, both axes of a
# panel over the same range; the 1:1 line (dashed) and the fitted calibration line (solid, least squares on the
# plotted scale); rho, slope and spread ratio in each panel.
observed_predicted_plot <- function(d, scale, x_title, y_title, ncol = 5, colour = "#1f78b4") {
  if (scale == "log") d <- filter(d, predicted > 0, observed > 0)
  d <- filter(d, is.finite(predicted), is.finite(observed))
  notes <- list()
  for (panel in unique(d$panel)) {
    values <- d[d$panel == panel, ]
    fit <- calibration(values$observed, values$predicted, scale)
    notes[[panel]] <- tibble(panel = panel,
                             text = paste0("ρ = ", round(rank_cor(values$observed, values$predicted), 2),
                                           ", slope = ", round(fit[["slope"]], 2),
                                           "\nspread = ", round(fit[["spread_ratio"]], 2)))
  }
  notes <- bind_rows(notes)
  ranges <- d %>%
    group_by(panel) %>%
    summarise(low = min(c(predicted, observed)), high = max(c(predicted, observed)), .groups = "drop")
  corners <- bind_rows(transmute(ranges, panel, predicted = low, observed = low),
                       transmute(ranges, panel, predicted = high, observed = high))
  plot <- ggplot(d, aes(predicted, observed)) +
    geom_blank(data = corners) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(size = 0.8, alpha = 0.45, colour = colour) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5) +
    geom_label(data = notes, aes(label = text), x = -Inf, y = Inf, hjust = -0.03, vjust = 1.1, size = 2.5,
               fill = alpha("white", 0.75), linewidth = 0, inherit.aes = FALSE) +
    facet_wrap(~ panel, ncol = ncol, scales = "free", labeller = label_wrap_gen(22)) +
    labs(x = x_title, y = y_title)
  if (scale == "log") plot <- plot + scale_x_log10(labels = plain_number) + scale_y_log10(labels = plain_number)
  plot
}
