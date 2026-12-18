# Colours, legends and plots; the text summaries of a reach and the survey planner

# Axis and legend labels as plain numbers (0.001, not 1e-03)
plain_number <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)

short_label <- function(name) labels$short_label[match(name, labels$name)]

# ---- Map colours ---------------------------------------------------------------------------------------------------
# Legend breaks: P(present) in tenths; densities and community metrics at the province-wide quantiles of the
# ensemble predictions (table value_breaks)
layer_breaks <- function(key, layer, values) {
  if (layer == "p_present") return(seq(0, 1, 0.1))
  b <- value_breaks$value[value_breaks$key == key & value_breaks$layer == layer]
  b <- sort(unique(signif(b, 3)))
  if (length(b) < 2) b <- pretty(values, 8)
  b
}

reliability_breaks <- function(layer, values) {
  if (layer == "expected_auc") return(seq(0.5, 0.9, 0.05))     # as the manuscript maps; values beyond: end colours
  if (layer == "expected_rho_density") return(seq(0.3, 0.7, 0.05))
  if (layer == "in_aoa") return(c(-0.5, 0.5, 1.5))
  if (layer == "nearest_sample_km") return(DISTANCE_BREAKS_KM)
  b <- unique(signif(quantile(values, seq(0, 1, 0.1), na.rm = TRUE, names = FALSE), 3))
  if (length(b) < 2) b <- range(values, na.rm = TRUE) + c(-0.5, 0.5)
  b
}

# Colour of each value: the interval of the breaks it falls in (values beyond the breaks take the end colours)
value_colours <- function(values, breaks, palette) {
  interval <- findInterval(values, breaks, all.inside = TRUE)
  out <- palette[interval]
  out[is.na(values)] <- "#bdbdbd"
  out
}

# Colours faded towards the light background in proportion to 1 - opacity (a transparency the WebGL lines can show)
fade_colours <- function(colours, opacity, background = "#f4f4f4") {
  opacity <- pmin(pmax(opacity, 0), 1)
  rgb_colours <- col2rgb(colours)
  rgb_background <- col2rgb(background)[, 1]
  mixed <- rgb_colours * rep(opacity, each = 3) + rgb_background * rep(1 - opacity, each = 3)
  rgb(mixed[1, ], mixed[2, ], mixed[3, ], maxColorValue = 255)
}

# Opacity of a density colour at a P(present): PRESENCE_FADE just above PRESENCE_MIN, 1 at P = 1, rising with
# the square root in between (most reaches have a low P and would all be faint with opacity = P)
presence_opacity <- function(p) {
  PRESENCE_FADE + (1 - PRESENCE_FADE) * sqrt(pmax(p - PRESENCE_MIN, 0) / (1 - PRESENCE_MIN))
}

# Response hexagons where the taxon is unlikely (density at P(present) of PRESENCE_MIN or less) are grey: the number of
# likely rows of a hexagon (z = 1), or the mean of the colour predictor over them; none: NA, drawn grey. For the colour,
# z is UNLIKELY_Z where the taxon is unlikely (ggplot drops rows with a missing z, and with them the grey hexagons).
UNLIKELY_COLOUR <- "grey72"
UNLIKELY_Z <- -1e12
count_likely <- function(z) if (any(z == 1, na.rm = TRUE)) sum(z == 1, na.rm = TRUE) else NA_real_
mean_likely <- function(z) {
  z <- z[z > UNLIKELY_Z]
  if (length(z) == 0) NA_real_ else mean(z)
}

legend_labels <- function(breaks) {
  b <- format(signif(breaks, 3), trim = TRUE, scientific = FALSE)
  one_per_whole_number <- all(breaks == round(breaks)) && all(diff(breaks) == 1)
  if (one_per_whole_number) return(head(b, -1))      # e.g. richness: one class per value
  paste(head(b, -1), "–", tail(b, -1))
}

# ---- Survey popup --------------------------------------------------------------------------------------------------
# One popup per reach with the summary of its surveys (tables reach_surveys and observed): the number of surveys, the
# years they span, and the share of the surveys used in the models that caught each taxon. Named by reach.
survey_popups <- function(d) {
  d <- arrange(d, ProvReachID, desc(observed_present), taxon)
  d$caught <- ifelse(d$observed_present %in% 0 | is.na(d$taxon), NA,
                     paste0(taxon_name(d$taxon), " ", round(100 * d$observed_present), "%"))
  d$missed <- ifelse(d$observed_present %in% 0, taxon_name(d$taxon), NA)
  popups <- d %>%
    group_by(ProvReachID) %>%
    summarise(n = first(surveys), used = first(surveys_used), first_year = first(first_year),
              last_year = first(last_year), observed = any(!is.na(taxon)),
              caught = paste(na.omit(caught), collapse = ", "), missed = paste(na.omit(missed), collapse = ", "),
              .groups = "drop") %>%
    mutate(years = ifelse(first_year == last_year, first_year, paste0(first_year, "–", last_year)),
           html = paste0("<div class='survey-popup'><b>", ProvReachID, "</b>",
                         "<br>", n, ifelse(n == 1, " survey", " surveys"), ", ", years,
                         ifelse(used == n, "", paste0(" (", used, " used in the models)")),
                         ifelse(!observed, "",
                                paste0("<div class='survey'>Share of surveys that caught the taxon: ",
                                       ifelse(caught == "", "none", caught),
                                       ifelse(missed == "", "", paste0("<br><span class='muted'>Not caught: ",
                                                                       missed, "</span>")), "</div>")),
                         "</div>"))
  setNames(popups$html, popups$ProvReachID)
}

# ---- Reach summary and survey planner ----------------------------------------------------------------------------
# Land cover in the summary: the classes in five parts (forest: the three forest classes), with their upstream shares
# (HAiFLS), as in the manuscript's reach figures. A part is "limited" where the reach has less of it than the typical
# survey, and "extensive" where it has more: the mean of the percentile ranks of its nearby (iFLO) and upstream
# (HAiFLS) shares among the surveys the models were fitted to (table cover_reference) is below one half, or not.
LAND_COVER_PARTS <- list(forest = c("BroadleafForest", "ConiferousForest", "MixedForest"), wetland = "Wetland",
                         `open water` = "Water", agriculture = "MixedAgriculture", `urban land` = "UrbanDeveloped")
HUMAN_PARTS <- c("agriculture", "urban land")
# a part as it reads before "cover": "limited forest and wetland cover", "extensive urban cover"
PART_ADJECTIVES <- c(forest = "forest", wetland = "wetland", `open water` = "open-water", agriculture = "agricultural",
                     `urban land` = "urban")

# The share of a part in one weighting, for rows of the predictors table
part_share <- function(rows, part, weighting) {
  rowSums(as.matrix(rows[paste0("nr_", LAND_COVER_PARTS[[part]], "_", weighting, "_prop")]))
}

# How much of each part rows of the predictors table have: "limited" or "extensive", as a [row, part] matrix
# (reference: the table cover_reference)
cover_levels <- function(rows, reference) {
  levels <- matrix("", nrow(rows), length(LAND_COVER_PARTS), dimnames = list(NULL, names(LAND_COVER_PARTS)))
  for (part in names(LAND_COVER_PARTS)) {
    rank <- 0
    for (weighting in c("iFLO", "HAiFLS")) {
      r <- reference[reference$part == part & reference$weighting == weighting, ]
      # the share of the surveys with at most this much of the part (to the percentile)
      rank <- rank + c(0, r$percentile)[findInterval(part_share(rows, part, weighting), r$share) + 1] / 2
    }
    levels[, part] <- ifelse(rank < 0.5, "limited", "extensive")
  }
  levels
}

# The land cover of a reach in the five parts: each part's share, how much that is, and its contribution to presence
# (both weightings)
land_cover_parts <- function(shap_presence, predictors) {
  share <- sapply(names(LAND_COVER_PARTS), part_share, rows = predictors, weighting = "HAiFLS")
  contribution <- sapply(LAND_COVER_PARTS, function(classes) {
    columns <- c(paste0("shap_nr_", classes, "_HAiFLS_prop"), paste0("shap_nr_", classes, "_iFLO_prop"))
    sum(unlist(shap_presence[columns]))
  })
  tibble(part = names(LAND_COVER_PARTS), share = share, contribution = contribution,
         level = cover_levels(predictors, cover_reference)[1, ], human = names(LAND_COVER_PARTS) %in% HUMAN_PARTS)
}

percent <- function(share) ifelse(share < 0.005, "<1%", paste0(round(100 * share), "%"))

# The land cover that lowers a value (direction -1: the chance of a taxon, or a community metric) or raises it
# (direction 1), in words: the one or two parts that move it most, each as limited or extensive cover with its share,
# and the main human land use when it is not one of them, e.g. "limited wetland (5%) and forest (12%) cover in an
# agriculture-dominated (78%) catchment"
land_cover_story <- function(parts, direction = -1) {
  limiting <- parts[direction * parts$contribution > 0, ]
  limiting <- limiting[order(-direction * limiting$contribution), ]
  if (nrow(limiting) == 0) {
    return(list(long = "", named = "", scarce_natural = FALSE, context = "", limited_human = ""))
  }
  limiting <- head(limiting[direction * limiting$contribution >= direction * limiting$contribution[1] / 4, ], 2)
  phrases <- character(0)
  for (level in c("limited", "extensive")) {
    rows <- limiting[limiting$level == level, ]
    if (nrow(rows) == 0) next
    phrases <- c(phrases, paste0(level, " ", paste0(PART_ADJECTIVES[rows$part], " (", percent(rows$share), ")",
                                                   collapse = " and "), " cover"))
  }
  long <- paste(phrases, collapse = " and ")
  human <- parts[parts$human, ]
  main <- human[which.max(human$share), ]
  context <- ""
  if (!main$part %in% limiting$part && main$share >= 0.2) {
    context <- main$part
    use <- if (main$part == "urban land") "urban" else main$part
    if (main$share >= 0.5) {
      long <- paste0(long, " in an ", use, "-dominated (", percent(main$share), ") catchment")
    } else {
      long <- paste0(long, " in a catchment with ", percent(main$share), " ", main$part)
    }
  }
  list(long = long, named = paste(limiting$part, collapse = " and "),
       scarce_natural = all(!limiting$human & limiting$level == "limited"), context = context,
       limited_human = paste(PART_ADJECTIVES[limiting$part[limiting$human & limiting$level == "limited"]],
                             collapse = " and "))
}

# The land cover behind a lowered chance, in plain words; when it is scarce natural cover beside a common human land
# use, what that means: the shares add up to 100%, and the model credits what the catchment lacks. When it is a human
# land use the reach has little of: the model gives such reaches a lower chance, which is a pattern of the surveys
land_cover_sentence <- function(shap_presence, predictors) {
  story <- land_cover_story(land_cover_parts(shap_presence, predictors))
  if (story$long == "") return("")
  text <- paste0(" The land cover behind this: ", story$long, ".")
  if (story$scarce_natural && story$context != "") {
    text <- paste0(text, " Land-cover shares add up to 100%, so more ", story$context, " means less natural cover; ",
                   "the model puts the penalty on the scarce ", story$named, " rather than on the ", story$context,
                   " itself.")
  }
  if (story$limited_human != "") {
    text <- paste0(text, " The model gives reaches with limited ", story$limited_human, " cover a lower chance for ",
                   "this taxon: a pattern of the surveys, not an effect of the missing land use.")
  }
  text
}

# The groups of predictors the summaries in words speak of
SUMMARY_GROUPS <- c("Habitat (AEC)", "Land cover (OLCC)")

# The predictors of a group that a row of SHAP values has
group_members <- function(shap_row, group) {
  members <- shap_predictors[labels$group[match(shap_predictors, labels$name)] %in% group]
  members[paste0("shap_", members) %in% names(shap_row)]
}

# The contribution of a group of predictors in a row of SHAP values
group_sum <- function(shap_row, group) {
  sum(unlist(shap_row[paste0("shap_", group_members(shap_row, group))]), na.rm = TRUE)
}

# A group with the predictor that lowers the value most (direction -1) or raises it most (direction 1), the two
# weightings of a land-cover class together: "habitat (mainly stream temperature)"
group_phrase <- function(shap_row, group, direction) {
  members <- group_members(shap_row, group)
  values <- unlist(shap_row[paste0("shap_", members)])
  names(values) <- short_label(members)
  values <- tapply(values, names(values), sum)
  main <- if (direction < 0) names(values)[which.min(values)] else names(values)[which.max(values)]
  what <- c(`Habitat (AEC)` = "habitat", `Land cover (OLCC)` = "land cover")[[group]]
  paste0(what, " (mainly ", tolower(main), ")")
}

# A plain-language summary of one taxon at one reach, from its prediction, its observations and the SHAP values of
# presence (which predictor groups raise or lower the chance of finding it, and the main class within the group; for
# land cover that lowers it, the land cover behind it). predictors: the reach's row of the predictors table
reach_sentence <- function(tx, prediction, observed, shap_presence, applicability, predictors = NULL) {
  p <- prediction$p_present
  chance <- if (p >= 0.7) "likely to be present" else if (p >= 0.3) "possibly present" else "unlikely to be present"
  text <- paste0(tx, " is ", chance, " here (P(present) ", round(p, 2), ").")
  if (nrow(shap_presence) == 1) {
    group_sums <- sapply(SUMMARY_GROUPS, group_sum, shap_row = shap_presence)
    lowest <- names(which.min(group_sums))
    highest <- names(which.max(group_sums))
    parts <- character(0)
    land_cover_note <- ""
    if (group_sums[[lowest]] < -0.1) {
      if (lowest == "Land cover (OLCC)" && !is.null(predictors) && nrow(predictors) == 1) {
        parts <- c(parts, "land cover lowers its chance most")
        land_cover_note <- land_cover_sentence(shap_presence, predictors)
      } else {
        parts <- c(parts, paste0(group_phrase(shap_presence, lowest, -1), " lowers its chance most"))
      }
    }
    if (group_sums[[highest]] > 0.1) {
      parts <- c(parts, paste0(group_phrase(shap_presence, highest, 1), " raises it most"))
    }
    if (length(parts) > 0) {
      text <- paste0(text, " Compared with an average reach for this taxon, ", paste(parts, collapse = ", while "),
                     ".", land_cover_note)
    }
  }
  if (nrow(observed) == 1) {
    caught <- round(observed$observed_present * observed$surveys)
    text <- paste0(text, " Sampled: caught in ", caught, " of ", observed$surveys,
                   if (observed$surveys == 1) " survey." else " surveys.")
  } else {
    text <- paste0(text, " Not sampled.")
  }
  if (nrow(applicability) == 1 && !isTRUE(applicability$in_aoa)) {
    text <- paste0(text, " Outside the area of applicability: its landscape is unlike any sampled reach, so treat ",
                   "the prediction with caution.")
  }
  text
}

# The name of a community metric in a text: "Total richness", "WSATI-WT"
metric_name <- function(metric) {
  m <- community_metrics[community_metrics$metric == metric, ]
  if (m$family == "Community Total") paste("Total", tolower(m$type)) else m$family
}

# The land cover behind a community metric that land cover lowers (direction -1) or raises (direction 1) at a reach,
# as land_cover_sentence() for a taxon. row: the reach's row of the table community_shap
metric_land_cover_sentence <- function(row, predictors, direction) {
  story <- land_cover_story(land_cover_parts(row, predictors), direction)
  if (story$long == "") return("")
  text <- paste0(" The land cover behind this: ", story$long, ".")
  if (story$scarce_natural && story$context != "") {
    text <- paste0(text, " Land-cover shares add up to 100%, so more ", story$context, " means less natural cover; ",
                   "the model attributes this to the scarce ", story$named, " rather than to the ", story$context,
                   " itself.")
  }
  if (story$limited_human != "") {
    text <- paste0(text, " The model gives reaches with limited ", story$limited_human, " cover a ",
                   if (direction < 0) "lower" else "higher", " value of this metric: a pattern of the surveys, not an ",
                   "effect of the missing land use.")
  }
  text
}

# A plain-language summary of one community metric at one reach, as reach_sentence() for a taxon: the predicted
# value and where it lies among the reaches of the model units (levels: the metric's 10th percentile, median and 90th
# percentile over them, named low, median and high); which predictor groups lower or raise it from the reference
# community, and the land cover behind it when that group is land cover (row: the reach's row of the table
# community_shap; a group is named when it moves the metric by more than LOWERS_SHARE of the range between the two
# percentiles, the rule of the catchment summaries); and the observed value (observed: the reach's row of the table
# observed_community for the metric; sampled: the reach has surveys)
metric_sentence <- function(name, unit, value, levels, row, observed, sampled, applicability, predictors = NULL) {
  if (length(value) != 1 || is.na(value)) return(paste0("No prediction of ", name, " for this reach."))
  digits <- metric_digits(unit)
  standing <- "below the median of"
  if (value >= levels[["median"]]) standing <- "above the median of"
  if (value <= levels[["low"]]) standing <- "among the lowest 10% of"
  if (value >= levels[["high"]]) standing <- "among the highest 10% of"
  text <- paste0(name, " is predicted at ", with_unit(formatC(value, format = "f", digits = digits), unit), " here, ",
                 standing, " the reaches of the model units.")
  if (nrow(row) == 1) {
    group_sums <- sapply(SUMMARY_GROUPS, group_sum, shap_row = row)
    named_from <- LOWERS_SHARE * (levels[["high"]] - levels[["low"]])
    with_story <- !is.null(predictors) && nrow(predictors) == 1
    parts <- character(0)
    land_cover_note <- ""
    for (direction in c(-1, 1)) {
      group <- if (direction < 0) names(which.min(group_sums)) else names(which.max(group_sums))
      if (direction * group_sums[[group]] <= named_from) next
      moves <- if (direction < 0) "lowers it most" else "raises it most"
      if (group == "Land cover (OLCC)" && with_story) {
        parts <- c(parts, paste("land cover", moves))
        land_cover_note <- metric_land_cover_sentence(row, predictors, direction)
      } else {
        parts <- c(parts, paste(group_phrase(row, group, direction), moves))
      }
    }
    if (length(parts) > 0) {
      text <- paste0(text, " Compared with a reach where every taxon is at its average (the reference community), ",
                     paste(parts, collapse = ", while "), ".", land_cover_note)
    }
  }
  if (nrow(observed) == 1) {
    text <- paste0(text, " Sampled: ", with_unit(formatC(observed$observed, format = "f", digits = digits), unit),
                   " observed over ", observed$surveys, if (observed$surveys == 1) " survey." else " surveys.")
  } else if (sampled) {
    text <- paste0(text, " Sampled, but the catch gives no value of this metric.")
  } else {
    text <- paste0(text, " Not sampled.")
  }
  if (nrow(applicability) == 1 && !isTRUE(applicability$in_aoa)) {
    text <- paste0(text, " Outside the area of applicability: its landscape is unlike any sampled reach, so treat ",
                   "the prediction with caution.")
  }
  text
}

# A number of fish with two significant digits, as plain digits ("" for a missing value)
fish_number <- function(x) {
  ifelse(is.na(x), "", format(signif(x, 2), scientific = FALSE, drop0trailing = TRUE, trim = TRUE))
}

# Change of a taxon's logit P(present) or log density at a relative log area or effort (table survey_effects),
# interpolated; beyond the grid the end values
survey_change <- function(tx, variable, relative_log, column) {
  e <- survey_effects[survey_effects$taxon == tx & survey_effects$variable == variable, ]
  approx(e$relative_log, e[[column]], xout = relative_log, rule = 2)$y
}

# Every taxon at a planned survey of the reach (area in m², effort in shock seconds per m²) next to its typical
# survey: the chance of catching it, and the expected number caught, which is the mean of the whole distribution of
# the catch, surveys that catch none included (P(caught) x the mean catch when caught). The expected numbers add up
# over the taxa (last row).
planner_table <- function(reach, area, effort) {
  typical_area <- reach$predictors$typical_area_m2
  typical_effort <- reach$predictors$typical_effort_s_per_m2
  rel_area <- log(area / typical_area)
  rel_effort <- log(effort / typical_effort)
  out <- list()
  for (i in seq_len(nrow(reach$predictions))) {
    r <- reach$predictions[i, ]
    change_p <- survey_change(r$taxon, "area", rel_area, "change_logit_p") +
      survey_change(r$taxon, "effort", rel_effort, "change_logit_p")
    change_density <- survey_change(r$taxon, "area", rel_area, "change_log_density") +
      survey_change(r$taxon, "effort", rel_effort, "change_log_density")
    p_typical <- min(max(r$p_present, 1e-4), 1 - 1e-4)
    p_planned <- plogis(qlogis(p_typical) + change_p)
    mean_when_caught <- r$density_mean / p_typical          # fish per m²: the mean density over all draws / P(present)
    out[[i]] <- tibble(Taxon = taxon_name(r$taxon),
                       p_typical = r$p_present, p_planned = p_planned,
                       expected_typical = r$density_mean * typical_area,
                       expected_planned = p_planned * mean_when_caught * exp(change_density) * area)
  }
  d <- bind_rows(out)
  bind_rows(
    tibble(Taxon = d$Taxon,
           `P(caught), typical survey` = formatC(d$p_typical, format = "f", digits = 2),
           `P(caught), planned survey` = formatC(d$p_planned, format = "f", digits = 2),
           `Expected fish caught, typical` = sapply(d$expected_typical, fish_number),
           `Expected fish caught, planned` = sapply(d$expected_planned, fish_number)),
    tibble(Taxon = "All modelled taxa", `P(caught), typical survey` = "", `P(caught), planned survey` = "",
           `Expected fish caught, typical` = fish_number(sum(d$expected_typical)),
           `Expected fish caught, planned` = fish_number(sum(d$expected_planned))))
}

# ---- Reach contributions -------------------------------------------------------------------------------------------
# SHAP of one reach for one taxon, as the manuscript's reach figures: one row of panels for presence and one for density
# given presence, each with the predictor groups (sum of their predictors) and the habitat and land-cover predictors
# (land cover per class, both weightings summed, or each weighting apart). The bars are drawn on the model scale, on
# which they add up (bottom axis); the top axis is the same back-transformed. They run from the taxon's base value
# (its mean prediction over the training surveys; thin grey dashes) by their contribution; blue dots: the reach's
# model value; solid line: P = 0.5. Density bars are faint where P(present) < 0.5.
# Axis ticks: about nine on the model scale; on the top axis round values, the labels that would overlap left out (a
# single reach can lie anywhere on the scale).
MODEL_BREAKS <- scales::extended_breaks(n = 9)
ROW_TITLES <- c(presence = "Presence: logit P (bottom axis), P(present) (top axis)",
                density = "Density given presence: log mean (bottom axis), fish/m² (top axis)")
ROUND_PROBABILITIES <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98,
                         0.99, 0.995, 0.998, 0.999)

# ---- Side panels of the reach plots --------------------------------------------------------------------------------
# Beside the bars of a reach: the response to each landscape predictor, its mean SHAP over all reaches of the model
# units in bins (table response_curves), from low to high between the 0.5th and the 99.5th percentile of those
# reaches on the predictor's scale (log, log1p, or logit for land-cover shares, with shares below 0.1% at the left
# edge), each curve scaled to its own range; the reach's value as a line. Land cover: both weightings in the row of a
# class, or each in its own row when the weightings are split.
SHARE_FLOOR <- 0.001
SIDE_WIDTHS <- c(66, 34)          # bars : side panel, as in the manuscript figures
WEIGHTING_COLOURS <- c(habitat = "#1b9e77", HAiFLS = "#d95f02", iFLO = "#7570b3")
WEIGHTING_LABELS <- c(HAiFLS = "Land cover upstream (HAiFLS)", iFLO = "Land cover nearby (iFLO)")
SIDE_NOTE <- paste("Side panels: the mean SHAP of each predictor over all reaches of the model units (density: those",
                   "with P(present) above 0.1; above the grey line it raises the value,\nbelow it lowers it), from low",
                   "to high on the predictor's scale (land cover logit), each curve scaled to its own range; line:",
                   "this reach's value.")

# A predictor on the scale of the side panels (shares in %)
to_shown_scale <- function(x, scale_type) {
  if (scale_type == "log") return(log10(x))
  if (scale_type == "log1p") return(log1p(x))
  if (scale_type == "percent") return(qlogis(pmin(pmax(x / 100, SHARE_FLOOR), 1 - SHARE_FLOOR)))
  x
}

# Whether a side panel can be drawn: curves of this taxon or metric and component, and the reach's predictors
has_side_panel <- function(key, component, reach_values) {
  has_response_curves && !is.null(key) && !is.null(reach_values) && nrow(reach_values) > 0 &&
    any(response_curves$key == key & response_curves$component == component)
}

# The side panel of one component. rows: the rows of the bars (block and label, factors as in the bars); key: the
# taxon or the metric; reach_values: the reach's row of the table predictors
side_panel <- function(rows, key, component, reach_values, split_weightings) {
  # the position of each row in its block, 1 at the bottom (where the discrete scale puts it)
  rows$pos <- NA_integer_
  for (b in unique(as.character(rows$block))) {
    in_block <- rows$block == b
    present <- levels(rows$label)[levels(rows$label) %in% rows$label[in_block]]
    rows$pos[in_block] <- match(as.character(rows$label[in_block]), present)
  }
  # the row of each predictor, named as the bars name it, and the reach's value from low (0) to high (1)
  axes <- response_axes
  weighting <- labels$weighting[match(axes$predictor, labels$name)]
  axes$label <- short_label(axes$predictor)
  if (split_weightings) axes$label <- ifelse(is.na(weighting), axes$label, paste0(axes$label, " (", weighting, ")"))
  axes$weighting <- ifelse(is.na(weighting), "habitat", weighting)
  axes <- inner_join(axes, mutate(rows, label = as.character(label)), by = "label")
  axes$position <- NA_real_
  for (i in seq_len(nrow(axes))) {
    value <- reach_values[[axes$predictor[i]]][1]
    if (axes$scale[i] == "percent") value <- 100 * value
    shown <- to_shown_scale(value, axes$scale[i])
    axes$position[i] <- min(1, max(0, (shown - axes$low[i]) / (axes$high[i] - axes$low[i])))
  }
  curves <- inner_join(response_curves[response_curves$key == key & response_curves$component == component, ],
                       select(axes, predictor, block, label, pos, weighting), by = "predictor")
  ggplot() +
    geom_blank(data = rows, aes(x = 0.5, y = label)) +
    geom_segment(data = distinct(axes, block, label, pos), aes(x = 0, xend = 1, y = pos, yend = pos),
                 colour = "grey65", linewidth = 0.3) +
    geom_line(data = curves, aes(position, pos + 0.42 * height, group = predictor, colour = weighting),
              linewidth = 0.6) +
    geom_segment(data = axes[!is.na(axes$position), ],
                 aes(x = position, xend = position, y = pos - 0.46, yend = pos + 0.46, colour = weighting),
                 linewidth = 0.5) +
    scale_colour_manual(values = WEIGHTING_COLOURS, breaks = names(WEIGHTING_LABELS), labels = WEIGHTING_LABELS,
                        name = NULL) +
    scale_x_continuous(limits = c(0, 1), expand = expansion(add = 0.09)) +
    scale_y_discrete(drop = TRUE) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    labs(x = "low  →  high", y = NULL) +
    theme_bw(base_size = 13) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          strip.text.y = element_text(angle = 0), legend.position = "bottom", plot.margin = margin(5.5, 5.5, 5.5, 2))
}

reach_contribution_plot <- function(shap, p_present, split_weightings = FALSE, title = NULL, key = NULL,
                                    reach_values = NULL) {
  top_axes <- list(
    presence = sec_axis(transform = ~ plogis(.), breaks = ROUND_PROBABILITIES, labels = plain_number,
                        guide = guide_axis(check.overlap = TRUE)),
    density = sec_axis(transform = ~ exp(.) / 100, breaks = scales::breaks_log(n = 12), labels = plain_number,
                       guide = guide_axis(check.overlap = TRUE)))
  blocks <- c("Groups", "Habitat", "Land cover")
  rows <- list()
  with_side <- FALSE
  for (comp in c("presence", "density")) {
    s <- shap[shap$component == comp, ]
    if (nrow(s) == 0) next
    s <- s[1, ]
    baseline <- s$shap_base
    values <- unlist(s[paste0("shap_", shap_predictors)])
    names(values) <- shap_predictors
    values <- values[!is.na(values)]
    group <- labels$group[match(names(values), labels$name)]
    group_sums <- tapply(values, group, sum)
    detail <- names(values)[group %in% c("Habitat (AEC)", "Land cover (OLCC)")]
    detail_label <- short_label(detail)
    weightings <- labels$weighting[match(detail, labels$name)]
    if (split_weightings) detail_label <- ifelse(is.na(weightings), detail_label,
                                                 paste0(detail_label, " (", weightings, ")"))
    # in the order of the labels
    detail_values <- tapply(values[detail], factor(detail_label, levels = unique(detail_label)), sum)
    detail_group <- labels$group[match(detail, labels$name)][match(names(detail_values), detail_label)]
    bars <- bind_rows(
      tibble(block = "Groups", label = names(group_sums), group = names(group_sums), shap = as.numeric(group_sums)),
      tibble(block = ifelse(detail_group == "Habitat (AEC)", "Habitat", "Land cover"), label = names(detail_values),
             group = detail_group, shap = as.numeric(detail_values)))
    bars$baseline <- baseline
    bars$opacity <- if (comp == "density" && p_present < 0.5) 0.3 else 1
    bars$label <- factor(bars$label, levels = rev(unique(c(GROUPS, bars$label[bars$block != "Groups"]))))
    bars$block <- factor(bars$block, levels = blocks)
    model_value <- baseline + sum(values)

    p <- ggplot(bars, aes(baseline, label))
    if (comp == "presence") p <- p + geom_vline(xintercept = 0, colour = "grey40")
    p <- p +
      geom_vline(xintercept = baseline, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
      geom_segment(aes(xend = baseline + shap, yend = label, colour = group, alpha = opacity), linewidth = 3.5) +
      geom_vline(xintercept = model_value, linetype = "dotted", colour = "#2166ac", linewidth = 1) +
      scale_colour_manual(values = GROUP_COLOURS, limits = intersect(names(GROUP_COLOURS), bars$group), name = NULL) +
      scale_alpha_identity() +
      scale_y_discrete(drop = TRUE) +
      scale_x_continuous(breaks = MODEL_BREAKS, sec.axis = top_axes[[comp]]) +
      facet_grid(block ~ ., scales = "free_y", space = "free_y") +
      labs(title = ROW_TITLES[[comp]], x = NULL, y = NULL) +
      theme_bw(base_size = 13) +
      theme(legend.position = "bottom", strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank(),
            plot.title = element_text(size = 13, face = "bold"))
    if (comp != "presence") p <- p + guides(colour = "none")
    # the side panel to the right, with the names of the blocks
    if (has_side_panel(key, comp, reach_values)) {
      p <- p + theme(strip.text.y = element_blank(), strip.background.y = element_blank(),
                     plot.margin = margin(5.5, 2, 5.5, 5.5))
      side <- side_panel(distinct(bars, block, label), key, comp, reach_values, split_weightings)
      p <- patchwork::wrap_plots(p, side, widths = SIDE_WIDTHS)
      with_side <- TRUE
    }
    rows[[comp]] <- p
  }
  caption <- paste("Bottom axes: the model value at the reach's typical survey, on the scale on which the bars add up;",
                   "top axes: the same back-transformed.\nBars: contributions from the taxon's base value, its mean",
                   "prediction (grey dashes), faint for density where P(present) < 0.5.\nBlue dots: the reach's model",
                   "value; solid line: P(present) = 0.5.")
  if (with_side) caption <- paste0(caption, "\n", SIDE_NOTE)
  patchwork::wrap_plots(rows, ncol = 1, guides = "collect") +
    patchwork::plot_annotation(title = title, caption = caption,
                               theme = theme(plot.caption = element_text(hjust = 0))) &
    theme(legend.position = "bottom", legend.box = "vertical")
}

# ---- Importance ----------------------------------------------------------------------------------------------------
# As the manuscript figure: (top) the predictor groups, (below) the predictors, land cover per class (both weightings
# summed) with each weighting alone as open triangles; mean |SHAP| (point) and 25th-75th percentile (bar), sampled
# reaches next to all reaches
importance_plot <- function(d, components = COMPONENTS) {
  d <- filter(d, component %in% names(components))
  d$component <- factor(components[d$component], levels = components)
  d$source <- factor(d$source, levels = names(SOURCE_COLOURS))
  d$name <- sub("^(class|group)_", "", d$feature)
  d$label <- ifelse(d$kind == "predictor", short_label(d$name), d$name)
  d$group <- ifelse(d$kind == "group", "Predictor groups",
                    ifelse(d$kind == "class", "Land cover (OLCC)", labels$group[match(d$name, labels$name)]))
  d$weighting <- ifelse(d$kind == "predictor", labels$weighting[match(d$name, labels$name)], NA)
  dodge <- position_dodge(width = 0.7, orientation = "y")

  groups <- filter(d, kind == "group")
  groups$label <- factor(groups$label, levels = rev(GROUPS))
  p_groups <- ggplot(groups, aes(mean_abs, label, colour = source, group = source)) +
    geom_linerange(aes(xmin = q25, xmax = q75), position = dodge, linewidth = 1.3, alpha = 0.45) +
    geom_point(aes(shape = source), size = 2.2, position = dodge) +
    scale_colour_manual(values = SOURCE_COLOURS, name = NULL, guide = "none") +
    scale_shape_manual(values = c(`Sampled reaches` = 16, `All reaches` = 15), guide = "none") +
    expand_limits(x = 0) +
    facet_wrap(~ component, scales = "free_x", nrow = 1) +
    labs(x = NULL, y = NULL, title = "Predictor groups (sum of the SHAP of their predictors)") +
    theme_bw(base_size = 13)

  main <- filter(d, kind == "class" | (kind == "predictor" & is.na(weighting)))
  single <- filter(d, kind == "predictor", !is.na(weighting))
  label_order <- unique(c(feature_order(), unique(main$label)))          # the same order for every taxon
  main$label <- factor(main$label, levels = label_order)
  single$label <- factor(short_label(single$name), levels = label_order)
  main$group <- factor(main$group, levels = GROUPS)
  single$group <- factor(single$group, levels = GROUPS)
  # one row of panels per predictor group, each with its own x scales, stacked; every row keeps the three columns
  rows <- list(p_groups)
  heights <- 1 + length(GROUPS)
  present_groups <- levels(droplevels(main$group))
  for (g in present_groups) {
    top_row <- g == present_groups[1]
    bottom_row <- g == tail(present_groups, 1)
    row_main <- mutate(filter(main, group == g), group = as.character(group))
    row_single <- mutate(filter(single, group == g), group = as.character(group))
    # sampled and all reaches told apart by shape as well as colour; land cover: each weighting as open triangles
    p <- ggplot(row_main, aes(mean_abs, label, colour = source, group = source)) +
      geom_linerange(aes(xmin = q25, xmax = q75), position = dodge, linewidth = 1.3, alpha = 0.45) +
      geom_point(aes(shape = source), size = 2.2, position = dodge)
    if (nrow(row_single) > 0) {
      p <- p + geom_point(data = row_single, aes(shape = weighting), size = 1.8, position = dodge,
                          key_glyph = "point", show.legend = c(colour = FALSE, shape = TRUE))
    }
    p <- p +
      scale_colour_manual(values = SOURCE_COLOURS, name = NULL) +
      scale_shape_manual(values = c(`Sampled reaches` = 16, `All reaches` = 15, HAiFLS = 2, iFLO = 6),
                         breaks = c("HAiFLS", "iFLO"), name = "One land-cover weighting") +
      guides(colour = guide_legend(override.aes = list(shape = c(16, 15)))) +
      expand_limits(x = 0) +
      facet_grid(group ~ component, scales = "free_x", drop = FALSE, labeller = labeller(group = label_wrap_gen(12))) +
      labs(x = if (bottom_row) "|SHAP|: mean (point) and 25th-75th percentile (bar)" else NULL, y = NULL,
           title = if (top_row) "Predictors" else NULL) +
      theme_bw(base_size = 13) +
      theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
    if (!top_row) p <- p + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
    rows[[g]] <- p
    heights <- c(heights, n_distinct(row_main$label) + 1)
  }
  patchwork::wrap_plots(rows, ncol = 1, heights = heights, guides = "collect") &
    theme(legend.position = "bottom")
}

# ---- Response ------------------------------------------------------------------------------------------------------
# SHAP against the predictor value, all reaches next to the sampled reaches (same axes), as hexagons: shaded by the
# number of reaches when the colour predictor is the predictor itself, otherwise by the mean of the colour predictor.
# The line: the mean SHAP in bins (equal-count and equal-width together). Presence: where along x lie the sampled
# reaches where the taxon was caught (strip above the data, blue) and never caught (below, orange). Density: reaches
# where the taxon is unlikely (d$likely FALSE: P(present) of PRESENCE_MIN or less) are grey and left out of the line.
# The selected reach is circled in both panels.
response_plot <- function(d, along, predictor, colour_by, component, reach, y_title = NULL) {
  if (is.null(y_title)) y_title <- paste("SHAP,", COMPONENTS[[component]])
  scale_type <- labels$scale[match(predictor, labels$name)]
  if (scale_type %in% "percent") {
    d$x <- 100 * d$x
    along$x <- 100 * along$x
  }
  if (labels$scale[match(colour_by, labels$name)] %in% "percent") d$colour <- 100 * d$colour
  selected <- d[d$ProvReachID %in% reach, ]
  d <- bind_rows(mutate(d, source = "All reaches"), mutate(filter(d, sampled), source = "Sampled reaches"))
  d$source <- factor(d$source, levels = c("All reaches", "Sampled reaches"))

  p <- ggplot(d, aes(x, shap)) + geom_hline(yintercept = 0, linetype = 2)
  if (colour_by == predictor) {
    p <- p + stat_summary_hex(aes(z = as.numeric(likely)), fun = count_likely, bins = 50, alpha = 0.7, drop = FALSE) +
      scale_fill_viridis_c(trans = "log10", name = "Reaches", labels = plain_number, na.value = UNLIKELY_COLOUR)
  } else {
    colour_title <- paste0("Mean ", names(predictor_choices)[predictor_choices == colour_by])
    colour_unit <- labels$unit[match(colour_by, labels$name)]
    if (!is.na(colour_unit)) colour_title <- paste0(colour_title, " (", colour_unit, ")")
    colour_scale_type <- labels$scale[match(colour_by, labels$name)]
    colour_trans <- "identity"
    if (colour_scale_type %in% "log") colour_trans <- "log10"
    if (colour_scale_type %in% "log1p") colour_trans <- "log1p"
    p <- p + stat_summary_hex(aes(z = ifelse(likely, colour, UNLIKELY_Z)), fun = mean_likely, bins = 50, alpha = 0.8,
                              drop = FALSE) +
      scale_fill_viridis_c(name = colour_title, trans = colour_trans, labels = plain_number, na.value = UNLIKELY_COLOUR,
                           guide = guide_colourbar(barwidth = unit(8, "cm")))
  }

  display_x <- d$x
  if (scale_type %in% "log") display_x <- log10(d$x)
  if (scale_type %in% "log1p") display_x <- log1p(d$x)
  d$display_x <- display_x
  panel_bin <- function(x) {
    breaks <- sort(unique(c(quantile(x, seq(0, 1, length.out = 31), names = FALSE),
                            seq(min(x), max(x), length.out = 31))))
    if (length(breaks) < 2) return(rep(1L, length(x)))
    findInterval(x, breaks, rightmost.closed = TRUE)
  }
  means <- d %>%
    filter(is.finite(display_x), likely) %>%
    group_by(source) %>%
    mutate(bin = panel_bin(display_x)) %>%
    group_by(source, bin) %>%
    summarise(x = median(x), shap = mean(shap), n = n(), .groups = "drop") %>%
    filter(n >= 5)
  p <- p + geom_line(data = means, colour = "black", linewidth = 0.8)
  if (!all(d$likely)) {
    p <- p + labs(caption = paste0("Grey: reaches where the taxon is unlikely (P(present) of ", PRESENCE_MIN,
                                   " or less), left out of the line"))
  }

  if (component == "presence" && nrow(along) > 0) {
    y_range <- range(d$shap, na.rm = TRUE)
    height <- 0.2 * diff(y_range)
    for (is_caught in c(TRUE, FALSE)) {
      x <- along$x[along$caught == is_caught & !is.na(along$x)]
      if (scale_type %in% "log") x <- log10(x[x > 0])
      if (scale_type %in% "log1p") x <- log1p(x)
      if (length(unique(x)) < 2) next
      k <- density(x, n = 256, from = min(x), to = max(x))
      grid <- k$x
      if (scale_type %in% "log") grid <- 10^grid
      if (scale_type %in% "log1p") grid <- expm1(pmax(grid, 0))
      base <- if (is_caught) y_range[2] + 0.05 * diff(y_range) else y_range[1] - 0.05 * diff(y_range)
      size <- height * k$y / max(k$y)
      strip <- tidyr::crossing(tibble(x = grid, ymin = if (is_caught) base else base - size,
                                      ymax = if (is_caught) base + size else base),
                               source = factor(c("All reaches", "Sampled reaches"),
                                               levels = c("All reaches", "Sampled reaches")))
      colour <- if (is_caught) "#2166ac" else "#e66101"     # blue and orange (colour-blind safe)
      p <- p + geom_ribbon(data = strip, aes(x = x, ymin = ymin, ymax = ymax), fill = colour, colour = colour,
                           alpha = 0.35, linewidth = 0.2, inherit.aes = FALSE)
    }
  }

  if (nrow(selected) > 0) {
    circles <- tidyr::crossing(select(selected, x, shap),
                               source = factor(c("All reaches", "Sampled reaches"),
                                               levels = c("All reaches", "Sampled reaches")))
    p <- p + geom_point(data = circles, shape = 21, size = 6, colour = "red", stroke = 1.6, fill = NA)
  }
  if (scale_type %in% "log") p <- p + scale_x_log10(labels = plain_number)
  if (scale_type %in% "log1p") p <- p + scale_x_continuous(trans = "log1p", labels = plain_number)
  unit <- labels$unit[match(predictor, labels$name)]
  x_title <- names(predictor_choices)[predictor_choices == predictor]
  if (!is.na(unit)) x_title <- paste0(x_title, " (", unit, ")")
  p + facet_wrap(~ source, nrow = 1) +
    labs(x = x_title, y = y_title) +
    theme_bw(base_size = 13) +
    theme(legend.position = "bottom")
}

# SHAP of one of the survey predictors at the surveys: hexagons
# of surveys, the mean SHAP in bins, and for presence where along x lie the surveys that caught the taxon (strip above
# the data, blue) and those that did not (below, orange). Density: surveys where the taxon is unlikely (d$likely
# FALSE: P(present) of PRESENCE_MIN or less at the survey's conditions) are grey and left out of the line.
survey_response_plot <- function(d, predictor, component) {
  d <- d[is.finite(d$x) & is.finite(d$shap), ]                 # surveys without the predictor (e.g. no effort)
  if (is.null(d$likely)) d$likely <- TRUE
  p <- ggplot(d, aes(x, shap)) +
    geom_hline(yintercept = 0, linetype = 2) +
    stat_summary_hex(aes(z = as.numeric(likely)), fun = count_likely, bins = 45, alpha = 0.7, drop = FALSE) +
    scale_fill_viridis_c(trans = "log10", name = "Surveys", labels = plain_number, na.value = UNLIKELY_COLOUR)
  likely <- d[d$likely, ]
  if (nrow(likely) > 0) {
    breaks <- sort(unique(c(quantile(likely$x, seq(0, 1, length.out = 31), names = FALSE),
                            seq(min(likely$x), max(likely$x), length.out = 31))))
    likely$bin <- findInterval(likely$x, breaks, rightmost.closed = TRUE)
    means <- likely %>%
      group_by(bin) %>%
      summarise(x = median(x), shap = mean(shap), n = n(), .groups = "drop") %>%
      filter(n >= 5)
    p <- p + geom_line(data = means, colour = "black", linewidth = 0.8)
  }
  if (!all(d$likely)) {
    p <- p + labs(caption = paste0("Grey: surveys where the taxon is unlikely (P(present) of ", PRESENCE_MIN,
                                   " or less at the survey's conditions), left out of the line"))
  }
  if (component == "presence") {
    y_range <- range(d$shap)
    for (is_caught in c(TRUE, FALSE)) {
      x <- d$x[d$present == is_caught]
      if (length(unique(x)) < 2) next
      k <- density(x, n = 256, from = min(x), to = max(x))
      size <- 0.2 * diff(y_range) * k$y / max(k$y)
      base <- if (is_caught) y_range[2] + 0.05 * diff(y_range) else y_range[1] - 0.05 * diff(y_range)
      strip <- tibble(x = k$x, ymin = if (is_caught) base else base - size, ymax = if (is_caught) base + size else base)
      colour <- if (is_caught) "#2166ac" else "#e66101"
      p <- p + geom_ribbon(data = strip, aes(x = x, ymin = ymin, ymax = ymax), fill = colour, colour = colour,
                           alpha = 0.35, linewidth = 0.2, inherit.aes = FALSE)
    }
  }
  unit <- labels$unit[match(predictor, labels$name)]
  x_title <- labels$short_label[match(predictor, labels$name)]
  if (!is.na(unit) && unit != "") x_title <- paste0(x_title, " (", unit, ")")
  p + labs(x = x_title, y = paste("SHAP,", COMPONENTS[[component]]),
           subtitle = "Training surveys of the selected work units, at their own survey conditions") +
    theme_bw(base_size = 13) +
    theme(legend.position = "bottom")
}

# ---- Accuracy ------------------------------------------------------------------------------------------------------
# Observed against predicted (x predicted, y observed), with the 1:1 line (dashed) and the least-squares line
observed_predicted <- function(d, log_scale, x_title, y_title, title) {
  d <- filter(d, is.finite(predicted), is.finite(observed))
  if (log_scale) d <- filter(d, predicted > 0, observed > 0)
  p <- ggplot(d, aes(predicted, observed)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(alpha = 0.45, colour = "#1f78b4") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.7) +
    labs(x = x_title, y = y_title, title = title) +
    theme_bw(base_size = 13)
  if (log_scale) p <- p + scale_x_log10(labels = plain_number) + scale_y_log10(labels = plain_number)
  p
}

accuracy_plot <- function(d, is_metric, metric = NULL) {
  if (is_metric) {
    log_scale <- community_metrics$scale[community_metrics$metric == metric] %in% "log"
    return(observed_predicted(d, log_scale, "Predicted (out of sample)", "Observed", NULL))
  }
  presence <- d %>%
    mutate(bin = cut(p_present, seq(0, 1, 0.1), include.lowest = TRUE)) %>%
    group_by(bin) %>%
    summarise(predicted = mean(p_present), observed = mean(observed_present), reaches = n(), .groups = "drop")
  p1 <- ggplot(presence, aes(predicted, observed)) +
    geom_abline(linetype = 2, colour = "grey50") + geom_line() + geom_point(aes(size = reaches)) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted P(present)", y = "Observed share of surveys present", title = "Presence", size = "Reaches") +
    theme_bw(base_size = 13)
  present <- filter(d, observed_present > 0)
  p2 <- observed_predicted(transmute(present, predicted = density_present_median, observed = observed_density_present),
                           TRUE, "Predicted median (fish/m²)", "Observed median (fish/m²)", "Density given presence")
  patchwork::wrap_plots(p1, p2, nrow = 1)
}

skill_plot <- function() {
  long <- tidyr::pivot_longer(accuracy_curve, c(auc, typical_rho_density), names_to = "measure")
  long$measure <- ifelse(long$measure == "auc", "AUC (median of taxa)", "ρ density given presence (median of taxa)")
  ggplot(long, aes(km, value)) +
    geom_line() + geom_point(aes(size = reaches)) +
    scale_x_log10(labels = plain_number) +
    facet_wrap(~ measure, scales = "free_y") +
    labs(x = "Distance to the nearest training reach (km)", y = NULL, size = "Held-out reaches",
         title = "Accuracy against distance to the nearest survey") +
    theme_bw(base_size = 13)
}

# ---- Community metric at a reach -----------------------------------------------------------------------------------
# The contributions to one community metric at one reach (a row of table community_shap), as the taxon figure: the
# predictor groups, then the habitat predictors and the land-cover classes (both weightings summed, or each weighting
# apart). The bars are drawn in the metric's unit, the scale of the map (bottom axis), on which they add up: they run
# from the baseline (every taxon at its base value, the same at every reach; grey dashes) by their contribution;
# blue dots: the expected value of the metric at the reach. A metric that is mapped on a log scale (log_scale: total
# density) has its log (of fish per 100 m², as the taxon figure) as the top axis.
community_contribution_plot <- function(row, metric_label, split_weightings = FALSE, title = NULL, log_scale = FALSE,
                                        key = NULL, reach_values = NULL) {
  predictors <- intersect(shap_predictors, sub("^shap_", "", names(row)))
  values <- unlist(row[paste0("shap_", predictors)])
  names(values) <- predictors
  values <- values[!is.na(values)]
  group <- labels$group[match(names(values), labels$name)]
  group_sums <- tapply(values, group, sum)
  detail <- names(values)[group %in% c("Habitat (AEC)", "Land cover (OLCC)")]
  detail_label <- short_label(detail)
  weightings <- labels$weighting[match(detail, labels$name)]
  if (split_weightings) detail_label <- ifelse(is.na(weightings), detail_label,
                                               paste0(detail_label, " (", weightings, ")"))
  # in the order of the labels
  detail_values <- tapply(values[detail], factor(detail_label, levels = unique(detail_label)), sum)
  detail_group <- labels$group[match(detail, labels$name)][match(names(detail_values), detail_label)]
  baseline <- row$baseline
  bars <- bind_rows(
    tibble(block = "Groups", label = names(group_sums), group = names(group_sums), shap = as.numeric(group_sums)),
    tibble(block = ifelse(detail_group == "Habitat (AEC)", "Habitat", "Land cover"), label = names(detail_values),
           group = detail_group, shap = as.numeric(detail_values)))
  bars$label <- factor(bars$label, levels = rev(unique(c(GROUPS, bars$label[bars$block != "Groups"]))))
  bars$block <- factor(bars$block, levels = c("Groups", "Habitat", "Land cover"))

  positive <- min(c(baseline, baseline + bars$shap, row$value), na.rm = TRUE) > 0
  x_scale <- if (log_scale && positive) {
    scale_x_continuous(name = metric_label, breaks = MODEL_BREAKS, labels = plain_number,
                       guide = guide_axis(check.overlap = TRUE),
                       sec.axis = sec_axis(transform = ~ log(100 * .), name = "Log of the metric (fish per 100 m²)",
                                           breaks = MODEL_BREAKS, guide = guide_axis(check.overlap = TRUE)))
  } else {
    scale_x_continuous(name = metric_label, breaks = MODEL_BREAKS, labels = plain_number,
                       guide = guide_axis(check.overlap = TRUE))
  }
  caption <- paste("Axis: the metric of the reach's expected community at its typical survey (final model). Bars:",
                   "contributions from the reference community,\nevery taxon at its base value (grey dashes). Blue",
                   "dots: the reach's value.")
  p <- ggplot(bars, aes(baseline, label)) +
    geom_vline(xintercept = baseline, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_segment(aes(xend = baseline + shap, yend = label, colour = group), linewidth = 3.5) +
    geom_vline(xintercept = row$value, linetype = "dotted", colour = "#2166ac", linewidth = 1) +
    x_scale +
    scale_colour_manual(values = GROUP_COLOURS, limits = intersect(names(GROUP_COLOURS), bars$group), name = NULL) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    labs(y = NULL) +
    theme_bw(base_size = 13) +
    theme(legend.position = "bottom", strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank(),
          plot.caption = element_text(hjust = 0))
  if (!has_side_panel(key, "metric", reach_values)) return(p + labs(title = title, caption = caption))

  # the side panel to the right, with the names of the blocks
  p <- p + theme(strip.text.y = element_blank(), strip.background.y = element_blank(),
                 plot.margin = margin(5.5, 2, 5.5, 5.5))
  side <- side_panel(distinct(bars, block, label), key, "metric", reach_values, split_weightings)
  patchwork::wrap_plots(p, side, widths = SIDE_WIDTHS, guides = "collect") +
    patchwork::plot_annotation(title = title, caption = paste0(caption, "\n", SIDE_NOTE),
                               theme = theme(plot.caption = element_text(hjust = 0))) &
    theme(legend.position = "bottom", legend.box = "vertical")
}
