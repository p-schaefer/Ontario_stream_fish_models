# Catchment summaries: for a reach of the model units, everything upstream of it and what the models say about that
# area, as a printable page. Both kinds of summary open with the catchment (outline, watersheds, size, surveys as
# counts, area of applicability, upstream land cover at the outlet reach), and share the maps and the page.
#   For a taxon or a community metric (catchment_summary)
#     Likely or high   a taxon: the reaches where it is likely (P(present) of at least 0.5); a metric: the reaches in
#                      the top 10% of all reaches of the model units, or in the lowest 10% for a metric whose lower
#                      values come first (WSATI-WT: a lower value is a colder community)
#     Land cover       the land cover of the catchment with the AEC thermal class of each reach (a map, when the
#                      land-cover raster is given), and the contribution (SHAP) of land cover to the taxon's presence
#                      or to the metric at each reach: where it lowers or raises it, and the land cover behind that,
#                      in words
#     Sampling         the reaches without a survey used in the models to survey first: one reach per tributary, the
#                      tributaries without any survey first where their reach meets the rule of the first section
#   Hot spots and refugia (priority_summary)
#     Biodiversity     Total richness at each reach; hot spots: the top 10% of all reaches of the model units; the
#                      richness observed at the sampled reaches
#     Cold water       P(present) of Brook Trout and of the sculpins, the two modelled taxa with the lowest optimum
#                      temperatures, and % Cold Water Stenotherm; refugia: either taxon likely (P >= 0.5) or at least
#                      50% Cold Water Stenotherm. Only for a catchment with at least three reaches of the cold AEC
#                      thermal classes
#     Sampling         the reaches without a survey used in the models to survey first, for cold-water refugia (where
#                      that section is shown) and for richness: one reach per tributary, the tributaries without any
#                      survey first where their reach is a likely refuge (or a hot spot)
# No reach is described by a model that has seen its surveys: predictions are those of the cross-validation ensemble,
# and contributions come from the final model at a reach without surveys used in the models and from the fold models
# that held it out at a sampled reach. Surveys appear as counts and summaries per reach, and as whether a taxon was
# ever caught there. The five leading reaches of each list are numbered on its map and in its table.
# Everything is read from the database connection `con`. The app shows the pages in the reach report and on its page
# of hot spots and refugia; step 10 of the pipeline draws the summaries of the manuscript from the same functions. The
# land-cover parts and their wording (LAND_COVER_PARTS, HUMAN_PARTS, PART_ADJECTIVES, part_share, cover_levels) are
# those of the reach summaries.

CATCHMENT_SET <- "ensemble"       # the prediction set of the summaries
COLD_TAXA <- c("Brook (speckled) Trout", "Sculpins")       # the two taxa that mark the cold-water refugia
LIKELY_P <- 0.5                   # a taxon is likely at a reach from this P(present)
LOWEST_FIRST <- "sati_density"    # the metrics whose lowest values come first unless asked otherwise
# no summary for a reach paired with a stream link of another size: the catchment traced from the link and the
# reach's own catchment area differ by more than this factor and by at least this area
DECLINE_FACTOR <- 2
DECLINE_KM2 <- 1
FLAGGED <- 5                      # reaches numbered on each map and in its table
LISTED <- 8                       # rows of each table
HOT_SPOT_QUANTILE <- 0.9          # hot spot: Total richness in the top 10% of the reaches of the model units; the
                                  # same rule marks the top (or lowest) 10% of any metric
REFUGE_P <- 0.5                   # cold-water refuge: a coldwater taxon likely ...
REFUGE_COLDWATER <- 50            # ... or at least this % Cold Water Stenotherm
# the cold-water section is shown where the catchment has at least this many reaches of these AEC thermal classes
COLD_CLASSES <- c("Cold", "Cold-Cool", "Cool")
MIN_COLD_REACHES <- 3
LOWERS_SHARE <- 1 / 5             # land cover "lowers" a taxon: its contribution below minus this share of what
                                  # separates the taxon's base value from P(present) 0.5 (logit scale); a metric:
                                  # below minus this share of the range between its percentiles SPREAD_QUANTILES
SPREAD_QUANTILES <- c(0.1, 0.9)   # over the reaches of the model units
DOMINATED_SHARE <- 0.5            # as land_cover_story(): agriculture or urban land dominates from this upstream share
WATERSHED_SHARE <- 0.05           # a watershed is named when it holds at least this share of the stream length
MAP_CRS <- 3161                   # NAD83 / Ontario MNR Lambert: the maps and their distances (m)
# the land-cover map: the values of the raster (1 to 4) and their fills, the colours of the AEC thermal classes, and
# the most cells drawn (a larger catchment is drawn with coarser cells, each the most frequent cover of its block)
LAND_COVER_FILLS <- c(`Natural cover` = "#cfe8cf", Agriculture = "#f6e3b0", `Urban land` = "#d9d2f0",
                      `Open water` = "#cfe3f5")
THERMAL_COLOURS <- c(Cold = "#08519c", `Cold-Cool` = "#4292c6", Cool = "#807dba", `Cool-Warm` = "#ef6548",
                     Warm = "#b30000")
MAX_COVER_CELLS <- 300000
# the maps of where to trust the predictions: the colours of the area of applicability, and the range of the
# expected AUC that the colour scale spans (as the maps of the app)
AOA_COLOURS <- c(Inside = "#5e3c99", Outside = "#e66101")
# pairs of maps: the least width of their image (inches), that of the land-cover pair, whose three legends share one
# row, and the space between the two maps of that pair (points)
PAIR_LEAST_IN <- 5.4
LAND_COVER_LEAST_IN <- 7
LAND_COVER_GAP <- 30
EXPECTED_AUC_LIMITS <- c(0.5, 0.9)
# the reaches with surveys used in the models on the sampling maps: a colour of neither colour scale, named in the
# maps' title; and the outlet point, see-through
SAMPLED_COLOUR <- "#a6611a"
SAMPLED_LINETYPE <- "solid"
SAMPLED_WORD <- "brown"
OUTLET_FILL <- "#FF000099"

# ---- Small helpers ---------------------------------------------------------------------------------------------------
# every link upstream of `id` (with it), from each link's downstream link
upstream_links <- function(links, id) {
  above <- split(links$link_id, links$downstream_link)
  found <- id
  frontier <- id
  while (length(frontier) > 0) {
    following <- setdiff(unlist(above[frontier], use.names = FALSE), found)
    found <- c(found, following)
    frontier <- following
  }
  found
}

# The rows of a query with its values
fetch_rows <- function(con, sql, ...) {
  if (...length() == 0) return(DBI::dbGetQuery(con, sql))
  DBI::dbGetQuery(con, sql, params = list(...))
}

# WKB geometry column of a query result as geometries in the map projection
map_geometry <- function(blobs) {
  st_transform(st_as_sfc(structure(unclass(blobs), class = "WKB"), crs = 4326), MAP_CRS)
}

# a length; below 1 km with two significant digits, so that a short reach does not read as 0.0 km
in_km <- function(x) {
  if (x > 0 && x < 1) return(paste0(signif(x, 2), " km"))
  paste0(format(round(x, 1), nsmall = 1), " km")
}
in_percent <- function(x) paste0(round(100 * x), "%")
two_digits <- function(x) {
  ifelse(is.na(x), "", trimws(formatC(signif(x, 2), format = "fg", digits = 2, big.mark = ",")))
}
yes_no <- function(x) ifelse(x %in% TRUE, "yes", "no")
reach_count <- function(n) paste0(n, if (n == 1) " reach" else " reaches")
# a value with its unit: "17.3 °C", "2.1 taxa", "45%"
with_unit <- function(x, unit) if (unit == "%") paste0(x, "%") else paste(x, unit)
# the decimals of a community metric's values by its unit
metric_digits <- function(unit) if (unit == "taxa") 2 else if (unit == "%") 0 else if (unit == "°C") 1 else 3

# "none of them is a hot spot", "1 of them is a hot spot", "3 of them are hot spots"
of_them <- function(n, one, many) {
  if (n == 0) return(paste("none of them", one))
  if (n == 1) return(paste("1 of them", one))
  paste(n, "of them", many)
}

# A value with `digits` decimals that never reads as reaching a threshold it does not reach: a value below the
# threshold whose rounding would reach the rounded threshold is shown one step below it; with lowest = TRUE, where
# the rule is "at most the threshold", a value above it is shown one step above ("" for a missing value)
shown_value <- function(x, digits, threshold, lowest = FALSE) {
  shown <- round(x, digits)
  limit <- round(threshold, digits)
  if (lowest) {
    above <- !is.na(x) & x > threshold & shown <= limit
    shown[above] <- limit + 10^-digits
  } else {
    below <- !is.na(x) & x < threshold & shown >= limit
    shown[below] <- limit - 10^-digits
  }
  ifelse(is.na(x), "", formatC(shown, format = "f", digits = digits))
}

# The richness observed at a reach over its surveys used in the models: "3.4 / 6" (the mean number of taxa caught
# per survey / the number of taxa ever caught); "" without such a survey
observed_richness <- function(mean_per_survey, ever) {
  ifelse(is.na(mean_per_survey), "", paste0(sprintf("%.1f", mean_per_survey), " / ", ever))
}

# The sentence on the numbers of a list with n reaches, with its subject: `one` for a list of one reach ("The hot
# spot"), `many` for a list of up to FLAGGED reaches ("The hot spots"), `leading` for a longer list ("hot spots with
# the highest values", after "The 5")
flag_sentence <- function(one, many, leading, n) {
  if (n == 0) return("")
  if (n == 1) return(paste0(" ", one, " is numbered on the map and in the table."))
  if (n <= FLAGGED) return(paste0(" ", many, " are numbered on the map and in the table."))
  paste0(" The ", FLAGGED, " ", leading, " are numbered on the map and in the table.")
}

# the number of a reach on the map of a list ("" beyond the flagged ones)
flag_number <- function(reach, leading) {
  number <- match(reach, head(leading, FLAGGED))
  ifelse(is.na(number), "", as.character(number))
}

# the land-cover stories of a list of reaches with their counts, the most frequent first (at most four, the rest
# counted together)
counted_stories <- function(stories) {
  counts <- sort(table(stories), decreasing = TRUE)
  shown <- head(counts, 4)
  text <- paste0(names(shown), " (", shown, ifelse(shown == 1, " reach)", " reaches)"), collapse = "; ")
  if (length(counts) > 4) text <- paste0(text, "; other combinations (", reach_count(sum(counts) - sum(shown)), ")")
  text
}

# A story (cover_story) that names a natural cover as limited: "limited wetland and forest cover"
LIMITED_NATURAL <- "limited ((?!cover).)*(forest|wetland|open-water)"

# What moves a reach through its land cover, in words: the one or two parts that lower it most (direction -1) or
# raise it most (direction 1; the second only if at least a quarter of the first), each with how much of that cover
# the reach has. contribution: the contributions of the parts at the reach; level: "limited" or "extensive" for each
# part
cover_story <- function(contribution, level, direction) {
  moved <- sort(direction * contribution, decreasing = TRUE)
  moved <- moved[moved > 0]
  if (length(moved) == 0) return(NA_character_)
  moved <- head(moved[moved >= moved[1] / 4], 2)
  parts <- names(LAND_COVER_PARTS)[names(LAND_COVER_PARTS) %in% names(moved)]       # a fixed order, for counting
  phrases <- character(0)
  for (amount in c("limited", "extensive")) {
    of_amount <- parts[level[parts] == amount]
    if (length(of_amount) > 0) {
      phrases <- c(phrases, paste(amount, paste(PART_ADJECTIVES[of_amount], collapse = " and "), "cover"))
    }
  }
  paste(phrases, collapse = " and ")
}

# The land cover of reaches in the five parts under one weighting, as text: "forest 21%, wetland 20%, ..., other 1%".
# rows: rows of the predictors table; several rows give the mean over the reaches weighted by `weights` (their
# stream length), which adds up to 100% as the land cover of one reach does
cover_text <- function(rows, weighting, weights = rep(1, nrow(rows))) {
  shares <- numeric(0)
  for (part in names(LAND_COVER_PARTS)) {
    shares[part] <- weighted.mean(part_share(rows, part, weighting), weights, na.rm = TRUE)
  }
  other <- 1 - sum(shares)
  paste0(paste0(names(shares), " ", in_percent(shares), collapse = ", "),
         if (other > 0.005) paste0(", other ", in_percent(other)) else "")
}

# The watersheds the stream length of the reaches `d` lies in, the largest share first: "Duffins Creek (02HC-08)";
# with shares when there are several; watersheds holding less than WATERSHED_SHARE are left out
watershed_names <- function(d, name, code) {
  label <- ifelse(is.na(name), NA, paste0(name, " (", code, ")"))
  share <- sort(tapply(d$length_km, label, sum) / sum(d$length_km), decreasing = TRUE)
  share <- share[share >= WATERSHED_SHARE]
  if (length(share) == 0) return("not delineated in this layer")
  if (length(share) == 1 && share > 1 - WATERSHED_SHARE) return(names(share))
  paste0(names(share), " ", in_percent(share), collapse = ", ")
}

# A sampling list holds one reach per tributary, so that the surveys are spread over the catchment: the reach without
# a survey used in the models with the highest value on each tributary. The tributaries without any survey whose
# reach meets the list's criterion come first, then the surveyed tributaries whose reach meets it, then the rest; by
# value within each (a list of the lowest values first passes the values negated)
one_per_tributary <- function(d, value, meets) {
  rows <- which(d$surveys == 0 & !is.na(value))
  rows <- rows[order(-value[rows])]
  rows <- rows[!duplicated(d$tributary[rows])]
  group <- ifelse(meets[rows] %in% TRUE, ifelse(d$tributary_surveys[rows] == 0, 1, 2), 3)
  d$ProvReachID[rows[order(group, -value[rows])]]
}

# the stream length of the reaches of `d` where `keep` is TRUE (km)
km_of <- function(d, keep) sum(d$length_km[keep %in% TRUE])

# ---- What the models say at the reaches of a catchment ---------------------------------------------------------------
# P(present) of a taxon at the reaches `ids` (cross-validation ensemble)
ensemble_p <- function(con, unit, taxon, ids) {
  rows <- fetch_rows(con, paste("SELECT ProvReachID, p_present FROM predictions",
                                "WHERE prediction_set = ? AND work_unit = ? AND taxon = ?"), CATCHMENT_SET, unit, taxon)
  rows$p_present[match(ids, rows$ProvReachID)]
}

# a community metric at the reaches `ids` (cross-validation ensemble, the mean of the simulated communities)
ensemble_metric <- function(con, unit, metric, ids) {
  rows <- fetch_rows(con, paste("SELECT ProvReachID, value_mean FROM community",
                                "WHERE prediction_set = ? AND work_unit = ? AND metric = ?"),
                     CATCHMENT_SET, unit, metric)
  rows$value_mean[match(ids, rows$ProvReachID)]
}

# a quantile of a community metric over all reaches of the model units (cross-validation ensemble)
metric_quantile <- function(con, metric, q) {
  fetch_rows(con, paste("SELECT quantile_cont(value_mean, ?) AS threshold FROM community",
                        "WHERE metric = ? AND prediction_set = ?",
                        "AND work_unit IN (SELECT work_unit FROM regions WHERE model_unit)"),
             q, metric, CATCHMENT_SET)$threshold
}

# The contribution of land cover (both weightings) at the reaches `ids`, as a [reach, part] matrix of the five parts:
# to a taxon's presence (logit scale) or to a community metric (its own scale); from the final model at a reach
# without surveys used in the models and from the fold models that held it out at a sampled reach. The base value of
# the taxon's presence (final model) comes with it
land_cover_contributions <- function(con, unit, ids, key, is_metric) {
  if (is_metric) {
    final <- fetch_rows(con, "SELECT * FROM community_shap WHERE metric = ? AND work_unit = ?", key, unit)
    held_out <- fetch_rows(con, "SELECT * FROM community_shap_held_out WHERE metric = ? AND work_unit = ?", key, unit)
  } else {
    final <- fetch_rows(con, "SELECT * FROM shap WHERE taxon = ? AND component = 'presence' AND work_unit = ?",
                        key, unit)
    held_out <- fetch_rows(con, paste("SELECT * FROM shap_held_out WHERE taxon = ? AND component = 'presence'",
                                      "AND work_unit = ?"), key, unit)
  }
  columns <- grep("^shap_nr_", names(final), value = TRUE)
  final[columns] <- lapply(final[columns], as.numeric)
  held_out[columns] <- lapply(held_out[columns], as.numeric)
  rows <- bind_rows(final[!final$ProvReachID %in% held_out$ProvReachID, c("ProvReachID", columns)],
                    held_out[, c("ProvReachID", columns)])
  rows <- rows[match(ids, rows$ProvReachID), ]
  parts <- matrix(NA_real_, length(ids), length(LAND_COVER_PARTS), dimnames = list(NULL, names(LAND_COVER_PARTS)))
  for (part in names(LAND_COVER_PARTS)) {
    part_columns <- c(paste0("shap_nr_", LAND_COVER_PARTS[[part]], "_HAiFLS_prop"),
                      paste0("shap_nr_", LAND_COVER_PARTS[[part]], "_iFLO_prop"))
    parts[, part] <- rowSums(as.matrix(rows[, part_columns]))
  }
  base_value <- if (is_metric) NA_real_ else as.numeric(final$shap_base[1])
  list(parts = parts, base_value = base_value)
}

# ---- The catchment: its reaches, geometry and overview ---------------------------------------------------------------
# NULL for a reach without a catchment in the database (outside the model units, or not on the stream network); a
# list with the one element `declined` (why no summary is made) for a reach paired with a stream link of another
# size. Otherwise the reaches of the catchment `d` (in the order of `ids`) with their habitat, trust and surveys, the
# predictors of the reaches, the geometry of the maps, the overview table, and the names of taxa, metrics and AEC
# values as the summaries write them
catchment_base <- function(con, reach) {
  outlet <- fetch_rows(con, "SELECT * FROM reach_attributes WHERE ProvReachID = ?", reach)
  if (nrow(outlet) != 1 || is.na(outlet$link_id)) return(NULL)
  unit <- outlet$work_unit
  label_table <- DBI::dbReadTable(con, "labels")
  metrics <- DBI::dbReadTable(con, "community_metrics")
  taxa <- DBI::dbReadTable(con, "taxa")
  created <- fetch_rows(con, "SELECT value FROM meta WHERE key = 'created'")$value
  region <- fetch_rows(con, "SELECT name FROM regions WHERE work_unit = ?", unit)$name
  # names: a community metric as in the manuscript's figures ("Total richness" for the community total), a taxon by
  # its manuscript name, an AEC predictor with its source ("Stream temperature (AEC, °C)")
  metric_names <- ifelse(metrics$family == "Community Total", paste("Total", tolower(metrics$type)), metrics$family)
  names(metric_names) <- metrics$metric
  metric_titles <- setNames(paste0(metric_names, " (", metrics$unit, ")"), metrics$metric)
  aec_units <- ifelse(is.na(label_table$unit), "", paste0(", ", label_table$unit))
  aec_titles <- setNames(paste0(label_table$short_label, " (AEC", aec_units, ")"), label_table$name)

  # the catchment: the links upstream of the outlet's link, and the reaches on them
  links <- fetch_rows(con, "SELECT link_id, downstream_link, tributary FROM network_links WHERE work_unit = ?", unit)
  up_links <- upstream_links(links, outlet$link_id)
  d <- fetch_rows(con, "SELECT * FROM reach_attributes WHERE work_unit = ?", unit)
  d <- d[d$link_id %in% up_links, ]
  predictors <- fetch_rows(con, "SELECT * FROM predictors WHERE work_unit = ?", unit)
  # several reaches can follow one link: those of the outlet's link with a larger catchment lie below the outlet
  catchment_km2 <- predictors$hb_UCA[match(d$ProvReachID, predictors$ProvReachID)]
  outlet_km2 <- catchment_km2[d$ProvReachID == reach]
  below_outlet <- d$link_id == outlet$link_id & catchment_km2 > outlet_km2
  d <- d[!below_outlet %in% TRUE, ]
  ids <- d$ProvReachID
  predictors <- predictors[match(ids, predictors$ProvReachID), ]
  d$uca <- predictors$hb_UCA
  d$temperature <- predictors$hb_Temperature
  d$bfi <- predictors$hb_BFI_RCA

  # ---- geometry: the streams with a prediction, the outline and the rest of the network inside the outline ----
  streams <- fetch_rows(con, "SELECT ProvReachID, geometry FROM streams WHERE work_unit = ?", unit)
  streams <- streams[streams$ProvReachID %in% ids, ]
  lines <- st_sf(ProvReachID = streams$ProvReachID, geometry = map_geometry(streams$geometry))
  lines$width <- 0.25 + 0.9 * scales::rescale(log(d$uca[match(lines$ProvReachID, ids)]))
  # the outline: the subbasins of the links together with a narrow band along the streams (the smallest subbasins
  # are not in the table, and a headwater catchment can consist of one of them), without the gaps between subbasins
  subbasin_rows <- fetch_rows(con, "SELECT link_id, geometry FROM subbasins WHERE work_unit = ?", unit)
  subbasin_rows <- subbasin_rows[subbasin_rows$link_id %in% up_links, ]
  subbasins <- st_make_valid(map_geometry(subbasin_rows$geometry))
  subbasins <- subbasins[st_geometry_type(subbasins) %in% c("POLYGON", "MULTIPOLYGON")]
  # the catchment traced from the links must be the reach's own
  traced_km2 <- as.numeric(sum(st_area(subbasins))) / 1e6
  if (!is.na(outlet_km2) && abs(traced_km2 - outlet_km2) >= DECLINE_KM2 &&
      max(traced_km2, outlet_km2) > DECLINE_FACTOR * min(traced_km2, outlet_km2)) {
    return(list(declined = paste0(
      "No catchment summary is made for this reach: the stream link it is paired with drains ", two_digits(traced_km2),
      " km², while the reach's own catchment (AEC) is ", two_digits(outlet_km2), " km², so the catchment traced ",
      "from the link would not be the reach's.")))
  }
  outline <- st_cast(st_union(c(subbasins, st_buffer(st_geometry(lines), 30))), "POLYGON")
  rings <- list()
  for (k in seq_along(outline)) rings[[k]] <- st_polygon(outline[[k]][1])
  outline <- st_union(st_sfc(rings, crs = MAP_CRS))
  other <- map_geometry(fetch_rows(con, "SELECT geometry FROM streams_other WHERE work_unit = ?", unit)$geometry)
  other <- other[lengths(st_intersects(other, st_buffer(outline, -60))) > 0]
  outlet_line <- suppressWarnings(st_cast(st_geometry(lines)[lines$ProvReachID == reach], "LINESTRING"))
  outlet_point <- st_line_sample(outlet_line[which.max(st_length(outlet_line))], sample = 1)

  # trust and surveys (counts, and whether each taxon was ever caught)
  applicability <- fetch_rows(con, paste("SELECT ProvReachID, in_aoa, nearest_sample_km, expected_auc,",
                                         "expected_rho_density FROM applicability WHERE work_unit = ?"), unit)
  applicability <- applicability[match(ids, applicability$ProvReachID), ]
  d$in_aoa <- applicability$in_aoa
  d$nearest_survey_km <- applicability$nearest_sample_km
  d$expected_auc <- as.numeric(applicability$expected_auc)
  d$expected_rho <- as.numeric(applicability$expected_rho_density)
  observed <- fetch_rows(con, paste("SELECT ProvReachID, taxon, surveys, observed_present FROM observed",
                                    "WHERE ProvReachID IN (SELECT ProvReachID FROM reach_attributes",
                                    "WHERE work_unit = ?)"), unit)
  d$surveys <- coalesce(as.numeric(observed$surveys[match(ids, observed$ProvReachID)]), 0)
  d$tributary_surveys <- ave(d$surveys, d$tributary, FUN = sum)
  unsampled <- d$surveys == 0

  # ---- the overview table ----
  total_km <- sum(d$length_km)
  at_outlet <- predictors[ids == reach, ]
  n_surveys <- sum(d$surveys)
  temperature <- if (nrow(d) == 1) {
    paste0(round(d$temperature, 1), " °C")
  } else {
    paste0(round(min(d$temperature, na.rm = TRUE), 1), "–", round(max(d$temperature, na.rm = TRUE), 1),
           " °C (median ", round(median(d$temperature, na.rm = TRUE), 1), " °C)")
  }
  overview <- tibble(
    ` ` = c("Outlet reach", "Quaternary watershed", "Tertiary watershed",
            label_table$label[label_table$name == "hb_UCA"], "Stream reaches upstream",
            "Reaches with surveys used in the models", "Inside the area of applicability",
            "Upstream land cover (HAiFLS) at the outlet reach", "Nearby land cover (iFLO) at the outlet reach"),
    `  ` = c(paste0(reach, " (AEC work unit ", unit, ", ", gsub("_", " ", sub("^w[0-9]+_", "", region)), ")"),
             watershed_names(d, d$quaternary_name, d$quaternary_code),
             watershed_names(d, d$tertiary_name, d$tertiary_code),
             paste0(signif(d$uca[ids == reach], 3), " km²"), paste0(nrow(d), " (", in_km(total_km), ")"),
             paste0(sum(!unsampled), " (", n_surveys, if (n_surveys == 1) " survey)" else " surveys)"),
             paste0(in_percent(km_of(d, d$in_aoa) / total_km), " of the stream length"),
             cover_text(at_outlet, "HAiFLS"), cover_text(at_outlet, "iFLO")),
    Source = c("AEC", "Ontario Watershed Boundaries", "Ontario Watershed Boundaries", "AEC (predictor)",
               "AEC reaches; the catchment from the stream network derived for this study",
               "Flowing Waters Information System (counts only)", "this study",
               rep("Ontario Land Cover Compilation (predictors)", 2)))
  # the land cover of a typical reach of the catchment (a catchment of one reach has only the outlet's)
  if (nrow(d) > 1) {
    overview <- bind_rows(overview, tibble(
      ` ` = c("Upstream land cover (HAiFLS), mean of the reaches by stream length",
              "Nearby land cover (iFLO), mean of the reaches by stream length"),
      `  ` = c(cover_text(predictors, "HAiFLS", d$length_km), cover_text(predictors, "iFLO", d$length_km)),
      Source = rep("Ontario Land Cover Compilation (predictors)", 2)))
  }
  overview <- bind_rows(overview, tibble(` ` = label_table$label[label_table$name == "hb_Temperature"],
                                         `  ` = temperature, Source = "AEC (predictor)"))
  # the main watershed, for the title
  watershed <- overview$`  `[2]
  place <- if (!grepl("^not delineated|%", watershed)) paste0(", ", sub(" [(].*", "", watershed)) else ""

  list(reach = reach, unit = unit, d = d, ids = ids, predictors = predictors, unsampled = unsampled,
       observed = observed, total_km = total_km, outline = outline, lines = lines, other = other,
       outlet_point = outlet_point, overview = overview, created = created, place = place, taxa = taxa,
       metrics = metrics, metric_names = metric_names, metric_titles = metric_titles, aec_titles = aec_titles)
}

# The note under the title. contributions: the summary shows contributions (SHAP); metrics: it shows community
# metrics
catchment_note <- function(created, contributions, metrics) {
  paste0(
    "Fish landscape models of southern Ontario streams, database of ", substr(created, 1, 10), ". Predictions: the ",
    "cross-validation ensemble at each reach's typical survey, so that a sampled reach is predicted by models that ",
    "did not see its surveys. ",
    if (contributions) {
      paste0("Contributions (SHAP): the final model at a reach without surveys used in the models, the fold models ",
             "that held it out at a sampled reach. ")
    },
    "Sampled: with surveys used in the models. ",
    if (metrics) "Community metrics are means over the simulated catches of a reach. ",
    "A screening summary from a statistical model, not a field assessment. AEC: Aquatic Ecosystem Classification ",
    "V3; columns marked AEC are its values. Land cover is described nearby (iFLO: land near the reach weighs most) ",
    "and upstream (HAiFLS: land near streams throughout the catchment weighs most); at the outlet reach the upstream ",
    "land cover is that of the whole catchment, and the mean of the reaches, weighted by their stream length, shows ",
    "what a typical reach of the catchment has. Thin grey lines on the maps: streams without a prediction (through ",
    "lakes and ponds, or not matched to the stream network of this study) and reaches without a value on that map. ",
    "Red point: the outlet reach.")
}

# The sources under the page; contributions: the summary shows contributions (SHAP)
catchment_sources <- function(contributions) {
  paste0(
    "Data: Aquatic Ecosystem Classification V3 (habitat, thermal classes, stream network), Ontario Land Cover ",
    "Compilation (land cover), Ontario Watershed Boundaries, and electrofishing surveys from the Flowing Waters ",
    "Information System, to which conservation authorities, government agencies, municipalities, non-governmental ",
    "organisations and others contribute.",
    if (contributions) " Contributions (SHAP) describe how the model reached its predictions, not proven causes.")
}

# The numbers of the overview of a summary that the counts keep (step 10 writes them for the manuscript): the
# surveys, the catchment area at the outlet reach, and its wetland and urban shares in both weightings
outlet_counts <- function(s, reach) {
  outlet <- s$predictors[s$ids == reach, ]
  c(surveys = sum(s$d$surveys), outlet_km2 = s$d$uca[s$ids == reach],
    outlet_wetland_upstream = unname(part_share(outlet, "wetland", "HAiFLS")),
    outlet_wetland_nearby = unname(part_share(outlet, "wetland", "iFLO")),
    outlet_urban_upstream = unname(part_share(outlet, "urban land", "HAiFLS")),
    outlet_urban_nearby = unname(part_share(outlet, "urban land", "iFLO")))
}

# The land cover behind the reaches where land cover lowers the target, counted by its words ("limited forest
# cover": lowers_limited_forest_cover)
lowered_story_counts <- function(stories) {
  counts <- table(stories)
  if (length(counts) == 0) return(numeric(0))
  setNames(as.numeric(counts), paste0("lowers_", gsub("[^a-z]+", "_", names(counts))))
}

# The numbers of the reaches without a survey used in the models and of the tributaries
sampling_counts <- function(d, unsampled) {
  c(unsampled = sum(unsampled), unsampled_km = km_of(d, unsampled),
    unsampled_share = km_of(d, unsampled) / sum(d$length_km),
    tributaries = length(unique(d$tributary)),
    tributaries_without_survey = length(unique(d$tributary[d$tributary_surveys == 0])))
}

# The text of the sampling section. lists: the sampling lists, each with its purpose ("For richness"), what ranks its
# reaches ("the highest Total richness"), which reaches meet its rule (`meets`, over the reaches of d), the words for
# that rule in a count ("is a hot spot" / "are hot spots") and at one reach ("it is a hot spot" / "it is not a hot
# spot"), and its reaches (`reaches`). meets_clause: where the tributaries without any survey come first ("that reach
# is a hot spot"); best: the reach of a tributary that a list takes ("the best")
sampling_text <- function(d, unsampled, lists, meets_clause, best = "the best") {
  n <- sampling_counts(d, unsampled)
  if (n[["unsampled"]] == 0) {
    return(paste0(if (nrow(d) == 1) "The catchment's one reach has" else "Every reach of this catchment has",
                  " surveys used in the models, so no reach is listed for sampling."))
  }
  opening <- if (nrow(d) == 1) {
    "The catchment's one reach has no survey used in the models"
  } else {
    paste0(n[["unsampled"]], " of the ", reach_count(nrow(d)), " (", in_km(n[["unsampled_km"]]), ", ",
           in_percent(n[["unsampled_share"]]), " of the stream length) ",
           if (n[["unsampled"]] == 1) "has" else "have", " no survey used in the models")
  }
  if (n[["tributaries"]] > 1) {
    opening <- paste0(opening, ", and ", n[["tributaries_without_survey"]], " of the catchment's ", n[["tributaries"]],
                      " tributaries ", if (n[["tributaries_without_survey"]] == 1) "has" else "have", " none")
  }
  if (n[["unsampled"]] == 1) {
    purposes <- character(0)
    statuses <- character(0)
    for (l in lists) {
      purposes <- c(purposes, sub("^For", "for", l$purpose))
      statuses <- c(statuses, if (any(unsampled & l$meets, na.rm = TRUE)) l$yes else l$no)
    }
    ranking <- paste0("It is the reach to survey first",
                      if (length(lists) > 1) paste0(" ", paste(purposes, collapse = " and ")), "; ",
                      paste(statuses, collapse = " and "), ". ")
  } else {
    clauses <- character(0)
    for (k in seq_along(lists)) {
      l <- lists[[k]]
      status <- of_them(sum(unsampled & l$meets, na.rm = TRUE), l$one, l$many)
      clauses[k] <- if (k == 1) {
        paste0(l$purpose, ", the unsampled reaches with ", l$ranked, " come first (", status, ")")
      } else {
        paste0(sub("^For", "for", l$purpose), ", those with ", l$ranked, " (", status, ")")
      }
    }
    ranking <- paste0(paste(clauses, collapse = "; "), ". ")
  }
  spread <- ""
  if (n[["unsampled"]] > 1 && n[["tributaries"]] > 1) {
    spread <- paste0(if (length(lists) > 1) "Each list holds" else "The list holds", " one reach per tributary, ",
                     best, " of its unsampled reaches, so that the surveys are spread over the catchment. ",
                     "Tributaries without any survey used in the models come first where ", meets_clause,
                     ", then the other tributaries. ")
  }
  listed <- integer(0)
  for (l in lists) listed <- c(listed, length(l$reaches))
  numbers <- ""
  if (n[["unsampled"]] == 1) {
    numbers <- if (length(lists) > 1) " The reach is numbered on both maps and in both tables." else
      " The reach is numbered on the map and in the table."
  } else if (length(lists) == 1) {
    numbers <- flag_sentence("The listed reach", "The listed reaches", "leading reaches of the list", listed[1])
  } else if (max(listed) <= FLAGGED && max(listed) > 0) {
    numbers <- " The reaches of each list are numbered on its map and in its table."
  } else if (max(listed) > FLAGGED) {
    numbers <- paste0(" The ", FLAGGED, " leading reaches of each list are numbered on its map and in its table.")
  }
  paste0(opening, ". ", ranking, spread, "Predictions are less certain far from the nearest survey and outside the ",
         "area of applicability, and a survey there also adds most to the next model.", numbers)
}

# The columns of a sampling table that every list has, after its own: the surveys on the reach's tributary, the
# nearest survey, and whether it lies inside the area of applicability
sampling_columns <- function(tbl, rows) {
  tbl$`Surveys on its tributary` <- as.character(rows$tributary_surveys)
  tbl$`Nearest survey (km)` <- two_digits(rows$nearest_survey_km)
  tbl$`Inside the area of applicability` <- yes_no(rows$in_aoa)
  tbl
}

# ---- The summary for a taxon or a community metric -------------------------------------------------------------------
# key: the taxon as table taxa has it ("Brook (speckled) Trout") or the metric as table community_metrics has it
# ("sati_density"); is_metric: whether key is a metric. lowest: for a metric, list its lowest values first (NULL: as
# LOWEST_FIRST says; ignored for a taxon). NULL for a reach without a catchment in the database; a list with the one
# element `declined` for a reach paired with a stream link of another size
catchment_summary <- function(con, reach, key, is_metric, lowest = NULL) {
  if (is_metric && !key %in% DBI::dbGetQuery(con, "SELECT metric FROM community_metrics")$metric) {
    stop("no community metric ", key, " in the database")
  }
  if (!is_metric && !key %in% DBI::dbGetQuery(con, "SELECT taxon FROM taxa")$taxon) {
    stop("no taxon ", key, " in the database")
  }
  s <- catchment_base(con, reach)
  if (is.null(s) || !is.null(s$declined)) return(s)
  d <- s$d
  ids <- s$ids
  unsampled <- s$unsampled
  total_km <- s$total_km

  # the target: its values, its rule, and how its values are written
  if (is_metric) {
    if (is.null(lowest)) lowest <- key %in% LOWEST_FIRST
    metric_row <- s$metrics[s$metrics$metric == key, ]
    target_name <- s$metric_names[[key]]
    unit <- metric_row$unit
    digits <- metric_digits(unit)
    d$target <- ensemble_metric(con, s$unit, key, ids)
    threshold <- metric_quantile(con, key, if (lowest) 1 - HOT_SPOT_QUANTILE else HOT_SPOT_QUANTILE)
    d$meets <- if (lowest) d$target <= threshold else d$target >= threshold
    end_word <- if (lowest) "lowest" else "top"
    share_text <- in_percent(1 - HOT_SPOT_QUANTILE)
    rule_text <- paste0(
      "in the ", end_word, " ", share_text, " of all reaches of the model units for ", target_name, " (",
      with_unit(formatC(threshold, format = "f", digits = digits), unit), " or ", if (lowest) "less" else "more", ")")
    value_title <- s$metric_titles[[key]]
    meets_title <- paste0("In the ", end_word, " ", share_text)
    observed <- fetch_rows(con, paste("SELECT ProvReachID, observed FROM observed_community WHERE metric = ?",
                                      "AND ProvReachID IN (SELECT ProvReachID FROM reach_attributes",
                                      "WHERE work_unit = ?)"), key, s$unit)
    observed_value <- observed$observed[match(ids, observed$ProvReachID)]
    d$observed_text <- ifelse(unsampled, "no survey used in the models",
                              ifelse(is.na(observed_value), "",
                                     formatC(observed_value, format = "f", digits = digits)))
  } else {
    lowest <- FALSE
    target_name <- s$taxa$name[s$taxa$taxon == key]
    digits <- 2
    d$target <- ensemble_p(con, s$unit, key, ids)
    threshold <- LIKELY_P
    d$meets <- d$target >= LIKELY_P
    rule_text <- paste0("likely present (P(present) of at least ", LIKELY_P, ")")
    value_title <- paste0("P(present), ", target_name)
    meets_title <- "Likely present"
    rows <- s$observed[s$observed$taxon == key, ]
    caught <- rows$observed_present[match(ids, rows$ProvReachID)] > 0
    d$observed_text <- ifelse(unsampled, "no survey used in the models",
                              ifelse(caught %in% TRUE, "caught", "not caught"))
  }
  d$value_text <- shown_value(d$target, digits, threshold, lowest)
  ranked <- if (lowest) d$target else -d$target              # the order of the lists: the first value first

  # land cover: its contribution in the five parts (both weightings together), and how much of each part the reaches
  # have
  contributions <- land_cover_contributions(con, s$unit, ids, key, is_metric)
  parts <- contributions$parts
  d$land_cover <- rowSums(parts)
  if (is_metric) {
    spread <- metric_quantile(con, key, SPREAD_QUANTILES[2]) - metric_quantile(con, key, SPREAD_QUANTILES[1])
    land_cover_low <- -LOWERS_SHARE * spread
  } else {
    land_cover_low <- -LOWERS_SHARE * abs(qlogis(LIKELY_P) - contributions$base_value)
  }
  reference <- fetch_rows(con, "SELECT * FROM cover_reference ORDER BY part, weighting, share")
  cover_level <- cover_levels(s$predictors, reference)
  # the main human land use dominates the reach's catchment (upstream shares), as in the reach summaries
  human_share <- pmax(part_share(s$predictors, "agriculture", "HAiFLS"),
                      part_share(s$predictors, "urban land", "HAiFLS"))
  d$human_dominated <- human_share >= DOMINATED_SHARE
  lowered <- which(d$land_cover < land_cover_low)
  raised <- which(d$land_cover > -land_cover_low)
  d$story <- NA_character_
  for (i in lowered) d$story[i] <- cover_story(parts[i, ], cover_level[i, ], -1)
  raising_stories <- character(0)
  for (i in raised) raising_stories <- c(raising_stories, cover_story(parts[i, ], cover_level[i, ], 1))

  # ---- the leading reaches of each list ----
  by_target <- order(ranked)
  leading <- list(target = d$ProvReachID[by_target][d$meets[by_target] %in% TRUE],
                  land_cover = d$ProvReachID[lowered][order(d$land_cover[lowered])],
                  sample_target = one_per_tributary(d, -ranked, d$meets))

  # ---- texts ----
  n_meets <- sum(d$meets, na.rm = TRUE)
  meets_km <- km_of(d, d$meets)
  leading_words <- if (is_metric) paste0("reaches with the ", if (lowest) "lowest" else "highest", " values") else
    "reaches with the highest P(present)"
  if (is_metric) {
    definition <- metric_row$definition
    target_text <- paste0(
      if (n_meets == 0) {
        "No reach of this catchment is "
      } else {
        paste0(reach_count(n_meets), " (", in_km(meets_km), ", ", in_percent(meets_km / total_km),
               " of the stream length) ", if (n_meets == 1) "is " else "are ")
      },
      rule_text, ". ", target_name, " is the ", tolower(substr(definition, 1, 1)), substring(definition, 2), ".",
      if (lowest) " The lowest values come first.",
      if (n_meets > 0) " At the sampled reaches the table gives the value observed in the surveys used in the models.")
  } else {
    target_text <- paste0(
      if (n_meets == 0) {
        paste0("No reach of this catchment has ", target_name, " ", rule_text, ".")
      } else {
        paste0(target_name, " is ", rule_text, " at ", reach_count(n_meets), " (", in_km(meets_km), ", ",
               in_percent(meets_km / total_km), " of the stream length).")
      },
      if (n_meets > 0) " At the sampled reaches the table gives whether the surveys used in the models caught it.")
  }
  target_text <- paste0(target_text, flag_sentence("The reach", "The reaches", leading_words, n_meets))

  # land cover, in the words of the reach summaries, for the target
  subject <- if (is_metric) target_name else paste0(target_name, "'s chance of presence")
  amount <- if (is_metric) with_unit(signif(abs(land_cover_low), 2), unit) else
    paste(signif(abs(land_cover_low), 2), "on the logit scale")
  if (is_metric) {
    amount <- paste0(amount, " (", in_percent(LOWERS_SHARE), " of the range between the ",
                     round(100 * SPREAD_QUANTILES[1]), "th and the ", round(100 * SPREAD_QUANTILES[2]),
                     "th percentile of ", target_name, " over the reaches of the model units)")
  }
  # the human land uses that the stories name as limited where land cover lowers the target
  limited_human <- character(0)
  for (part in HUMAN_PARTS) {
    if (any(grepl(paste0("limited ((?!cover).)*", PART_ADJECTIVES[[part]]), d$story[lowered], perl = TRUE))) {
      limited_human <- c(limited_human, PART_ADJECTIVES[[part]])
    }
  }
  # a limited natural cover named at a reach whose catchment agriculture or urban land dominates
  scarce_natural <- any(grepl(LIMITED_NATURAL, d$story[lowered], perl = TRUE) & d$human_dominated[lowered])
  is_lowered <- seq_len(nrow(d)) %in% lowered
  is_raised <- seq_len(nrow(d)) %in% raised
  land_cover_text <- paste0(
    if (length(lowered) + length(raised) == 0) {
      paste0("Land cover, nearby (iFLO) and upstream (HAiFLS) together, neither lowers ", subject, " by more than ",
             amount, " at any reach of this catchment nor raises it by as much. ")
    } else {
      paste0("Land cover, nearby (iFLO) and upstream (HAiFLS) together, lowers ", subject, " by more than ", amount,
             " along ", in_km(km_of(d, is_lowered)), " (", in_percent(km_of(d, is_lowered) / total_km),
             " of the stream length, ", reach_count(length(lowered)), ") and raises it by as much along ",
             in_km(km_of(d, is_raised)), " (", in_percent(km_of(d, is_raised) / total_km), ", ",
             reach_count(length(raised)), "). ")
    },
    if (length(lowered) > 0) paste0("Where it lowers it, this comes from ", counted_stories(d$story[lowered]), ". "),
    if (length(limited_human) > 0) {
      paste0("The model gives reaches with limited ", paste(limited_human, collapse = " and "), " cover ",
             if (is_metric) paste("a lower", target_name) else paste("a lower chance for", target_name),
             ": a pattern of the surveys, not an effect of the missing land use. ")
    },
    if (length(raised) > 0) paste0("Where it raises it, this comes from ", counted_stories(raising_stories), ". "),
    "A cover is called limited where the reach has less of it, nearby and upstream together, than the typical ",
    "survey, and extensive where it has more.",
    if (scarce_natural) {
      paste0(" Land-cover shares add up to 100%, so where agriculture or urban land dominates, forest and wetland are ",
             "scarce, and the model often ",
             if (is_metric) "ties the lower value to what is missing rather than to" else
               "puts the penalty on what is missing rather than on",
             " the dominant land use.")
    },
    flag_sentence("The reach that land cover lowers", "The reaches that land cover lowers",
                  "reaches that land cover lowers most", length(lowered)))
  # what the two land-cover maps show (added to the text where both are drawn)
  land_cover_map_text <- paste0(
    "The left map shows the land cover of the catchment (Ontario Land Cover Compilation: natural cover, agriculture, ",
    "urban land and open water) with each reach in the colour of its AEC thermal class; the right map shows the ",
    "contribution of land cover at each reach.",
    if (length(lowered) > 0) " The numbered reaches carry the same numbers on both maps.")

  # sampling: one list
  meets_one <- if (is_metric) paste0("is in the ", end_word, " ", share_text) else "is likely present"
  meets_many <- if (is_metric) paste0("are in the ", end_word, " ", share_text) else "are likely present"
  sampling_list <- list(
    key = "sample_target", reaches = leading$sample_target, column = "target", probability = !is_metric,
    legend = if (is_metric) value_title else "P(present)", map_title = paste("For", target_name),
    heading = "", purpose = paste("For", target_name), meets = d$meets,
    ranked = if (is_metric) paste("the", if (lowest) "lowest" else "highest", "values") else "the highest P(present)",
    one = if (is_metric) meets_one else paste(target_name, "is likely"),
    many = if (is_metric) meets_many else paste(target_name, "is likely"),
    yes = if (is_metric) paste("it", meets_one) else paste(target_name, "is likely there"),
    no = if (is_metric) paste0("it is not in the ", end_word, " ", share_text) else
      paste(target_name, "is not likely there"))
  # "1 of them: Brook Trout is likely" reads badly: a taxon is counted with its own words
  if (!is_metric) {
    sampling_list$one <- paste("is a reach where", target_name, "is likely")
    sampling_list$many <- paste("are reaches where", target_name, "is likely")
  }
  meets_clause <- if (is_metric) paste("that reach", meets_one) else paste(target_name, "is likely at that reach")
  sampling <- sampling_text(d, unsampled, list(sampling_list), meets_clause,
                            best = if (lowest) "the lowest" else "the best")

  # ---- tables: one row per listed reach, every column as text ----
  rows <- d[match(head(leading$target, LISTED), ids), ]
  target_table <- tibble(Map = flag_number(rows$ProvReachID, leading$target), Reach = rows$ProvReachID,
                         uca = two_digits(rows$uca), value = rows$value_text,
                         `Thermal class (AEC)` = rows$thermal_class,
                         temperature = sprintf("%.1f", rows$temperature), Observed = rows$observed_text,
                         `Surveys used in the models` = as.character(rows$surveys))
  names(target_table)[c(3, 4, 6)] <- c(s$aec_titles[["hb_UCA"]], value_title, s$aec_titles[["hb_Temperature"]])
  rows <- d[match(head(leading$land_cover, LISTED), ids), ]
  contribution_text <- if (is_metric) {
    paste0(ifelse(rows$land_cover >= 0, "+", ""), two_digits(rows$land_cover))
  } else {
    sprintf("%+.2f", rows$land_cover)
  }
  land_cover_table <- tibble(
    Map = flag_number(rows$ProvReachID, leading$land_cover), Reach = rows$ProvReachID, uca = two_digits(rows$uca),
    value = rows$value_text, `Land cover (OLCC) contribution` = contribution_text,
    `Land cover behind it` = rows$story, Observed = rows$observed_text)
  names(land_cover_table)[3:4] <- c(s$aec_titles[["hb_UCA"]], value_title)
  rows <- d[match(head(leading$sample_target, LISTED), ids), ]
  sample_table <- tibble(Map = flag_number(rows$ProvReachID, leading$sample_target), Reach = rows$ProvReachID,
                         uca = two_digits(rows$uca), value = rows$value_text, meets = yes_no(rows$meets))
  names(sample_table)[3:5] <- c(s$aec_titles[["hb_UCA"]], value_title, meets_title)
  sample_table <- sampling_columns(sample_table, rows)

  heading_word <- if (!is_metric) "is likely" else if (lowest) "is lowest" else "is highest"
  sections <- list(
    target = list(title = paste("Where", target_name, heading_word), text = target_text,
                  tables = if (n_meets > 0) list(target_table) else list(), headings = "", wide = FALSE),
    land_cover = list(title = paste("Land cover and", target_name), text = land_cover_text,
                      map_text = land_cover_map_text,
                      tables = if (length(lowered) > 0) list(land_cover_table) else list(), headings = "",
                      wide = FALSE),
    trust = trust_section(d),
    sampling = list(title = paste("Where to sample next for", target_name), text = sampling,
                    tables = if (length(leading$sample_target) > 0) list(sample_table) else list(), headings = "",
                    wide = FALSE))

  s$d <- d
  s$title <- paste0("Catchment summary for ", target_name, ": upstream of reach ", reach, s$place)
  s$note <- catchment_note(s$created, contributions = TRUE, metrics = is_metric)
  s$sources <- catchment_sources(contributions = TRUE)
  s$sections <- sections
  s$leading <- leading
  s$sampling_lists <- list(sampling_list)
  s$target <- list(key = key, is_metric = is_metric, lowest = lowest, name = target_name,
                   legend = if (is_metric) value_title else "P(present)",
                   map_title = paste0(target_name, " (black outline: ",
                                      if (is_metric) paste(end_word, share_text) else "likely", ")"),
                   contribution_legend = if (is_metric) paste0("Land cover (OLCC) contribution (", unit, ")") else
                     "Land cover (OLCC) contribution to presence (logit)")
  s$counts <- c(reaches = nrow(d), km = total_km, sampled = sum(!unsampled), threshold = threshold,
                meets = n_meets, meets_km = meets_km, meets_share = meets_km / total_km,
                land_cover_threshold = abs(land_cover_low), land_cover_lowers = length(lowered),
                land_cover_lowers_km = km_of(d, is_lowered), land_cover_lowers_share = km_of(d, is_lowered) / total_km,
                land_cover_raises = length(raised), land_cover_raises_km = km_of(d, is_raised),
                land_cover_raises_share = km_of(d, is_raised) / total_km,
                sampling_counts(d, unsampled), unsampled_meets = sum(unsampled & d$meets, na.rm = TRUE),
                sample_listed = length(leading$sample_target), outlet_counts(s, reach),
                lowered_story_counts(d$story[lowered]))
  s
}

# ---- The summary of hot spots and refugia ----------------------------------------------------------------------------
# NULL for a reach without a catchment in the database; a list with the one element `declined` for a reach paired
# with a stream link of another size
priority_summary <- function(con, reach) {
  s <- catchment_base(con, reach)
  if (is.null(s) || !is.null(s$declined)) return(s)
  d <- s$d
  ids <- s$ids
  unsampled <- s$unsampled
  total_km <- s$total_km
  taxa <- s$taxa
  metric_names <- s$metric_names
  metric_titles <- s$metric_titles
  aec_titles <- s$aec_titles
  cold_names <- taxa$name[match(COLD_TAXA, taxa$taxon)]

  # what the models say about each reach (cross-validation ensemble)
  for (k in seq_along(COLD_TAXA)) d[[paste0("p_cold_", k)]] <- ensemble_p(con, s$unit, COLD_TAXA[k], ids)
  d$p_cold_mean <- (d$p_cold_1 + d$p_cold_2) / 2
  for (metric in c("total_richness", "intolerant_richness", "coldwater_density", "sati_density")) {
    d[[metric]] <- ensemble_metric(con, s$unit, metric, ids)
  }
  hot_threshold <- metric_quantile(con, "total_richness", HOT_SPOT_QUANTILE)
  d$hot_spot <- d$total_richness >= hot_threshold
  d$refuge <- d$p_cold_1 >= REFUGE_P | d$p_cold_2 >= REFUGE_P | d$coldwater_density >= REFUGE_COLDWATER
  cold_reaches <- sum(d$thermal_class %in% COLD_CLASSES)
  cold_shown <- cold_reaches >= MIN_COLD_REACHES

  # the surveys: whether a coldwater taxon was ever caught, and the richness observed
  for (k in seq_along(COLD_TAXA)) {
    rows <- s$observed[s$observed$taxon == COLD_TAXA[k], ]
    d[[paste0("caught_cold_", k)]] <- rows$observed_present[match(ids, rows$ProvReachID)] > 0
  }
  richness <- fetch_rows(con, paste("SELECT ProvReachID, richness_modelled_mean, richness_modelled_total,",
                                    "richness_all_mean, richness_all_total FROM reach_surveys WHERE work_unit = ?"),
                         s$unit)
  richness <- richness[match(ids, richness$ProvReachID), ]
  d$observed_modelled <- observed_richness(ifelse(unsampled, NA, richness$richness_modelled_mean),
                                           richness$richness_modelled_total)
  d$observed_all <- observed_richness(ifelse(unsampled, NA, richness$richness_all_mean), richness$richness_all_total)

  # ---- the leading reaches of each list ----
  by_richness <- order(-d$total_richness)
  by_cold <- order(-d$p_cold_mean)
  leading <- list(hot = d$ProvReachID[by_richness][d$hot_spot[by_richness] %in% TRUE],
                  cold = d$ProvReachID[by_cold][d$refuge[by_cold] %in% TRUE],
                  sample_cold = one_per_tributary(d, d$p_cold_mean, d$refuge),
                  sample_richness = one_per_tributary(d, d$total_richness, d$hot_spot))
  if (!cold_shown) leading$sample_cold <- character(0)

  # ---- texts ----
  n_hot <- sum(d$hot_spot, na.rm = TRUE)
  hot_text <- paste0(
    if (n_hot == 0) {
      "No reach of this catchment is a biodiversity hot spot"
    } else {
      paste0(reach_count(n_hot), " (", in_km(km_of(d, d$hot_spot)),
             if (n_hot == 1) ") is a biodiversity hot spot" else ") are biodiversity hot spots")
    },
    ": a reach whose ", metric_names[["total_richness"]], " (", sprintf("%.2f", hot_threshold), " or more of the ",
    nrow(taxa), " modelled taxa) is in the top ", round(100 * (1 - HOT_SPOT_QUANTILE)), "% of all reaches of the ",
    "model units. ", metric_names[["total_richness"]], " is the expected number of the modelled taxa at the reach's ",
    "typical survey. It counts the ", nrow(taxa), " taxa that were modelled: rare taxa and species at risk are not ",
    "among them.",
    if (n_hot > 0) {
      paste0(" At the sampled reaches the table gives the richness observed in the surveys used in the models, as ",
             "the mean number of taxa caught per survey / the number of taxa ever caught: of the modelled taxa, and ",
             "of all taxa of the catch.")
    } else {
      ""
    },
    flag_sentence("The hot spot", "The hot spots", "hot spots with the highest values", n_hot))
  n_refuge <- sum(d$refuge, na.rm = TRUE)
  refuge_rule <- paste0(cold_names[1], " or ", cold_names[2], " likely present (P ≥ ", REFUGE_P, "), or ",
                        metric_names[["coldwater_density"]], " of at least ", REFUGE_COLDWATER, "%")
  classes <- table(factor(coalesce(d$thermal_class, "no class"), levels = c(names(THERMAL_COLOURS), "no class")))
  classes <- classes[classes > 0]
  cold_text <- paste0(
    if (n_refuge == 0) {
      paste0("No reach of this catchment is a likely cold-water refuge (", refuge_rule, "). ")
    } else {
      paste0(reach_count(n_refuge), " (", in_km(km_of(d, d$refuge)), ", ", in_percent(km_of(d, d$refuge) / total_km),
             " of the stream length) ", if (n_refuge == 1) "is a likely cold-water refuge: " else
               "are likely cold-water refugia: ", refuge_rule, ". ", cold_names[1], " is likely along ",
             in_km(km_of(d, d$p_cold_1 >= REFUGE_P)), " and ", cold_names[2], " along ",
             in_km(km_of(d, d$p_cold_2 >= REFUGE_P)), ". ")
    },
    if (setequal(taxa$taxon[order(taxa$opt_temp)][1:2], COLD_TAXA)) {
      "These two are the modelled taxa with the lowest optimum temperatures. "
    },
    "The lower maps show ", metric_names[["coldwater_density"]], " and ", metric_names[["sati_density"]],
    " (the density-weighted mean optimum temperature of the taxa: a lower value is a colder community). ",
    "Thermal classes (AEC) of the catchment's reaches: ", paste0(names(classes), " ", classes, collapse = ", "), ".",
    flag_sentence("The refuge", "The refugia", "refugia with the highest mean P(present) of the two taxa", n_refuge))

  # sampling: for cold-water refugia (where that section is shown) and for richness
  richness_name <- metric_names[["total_richness"]]
  sampling_lists <- list()
  if (cold_shown) {
    sampling_lists$cold <- list(
      key = "sample_cold", reaches = leading$sample_cold, column = "p_cold_mean", probability = TRUE,
      legend = paste("Mean P(present) of", cold_names[1], "and sculpins"), map_title = "For cold-water refugia",
      heading = "For cold-water refugia (left map)", purpose = "For cold-water refugia", meets = d$refuge,
      ranked = paste0("the highest mean P(present) of ", cold_names[1], " and ", cold_names[2]),
      one = "is a likely refuge", many = "are likely refugia", yes = "it is a likely refuge",
      no = "it is not a likely refuge")
  }
  sampling_lists$richness <- list(
    key = "sample_richness", reaches = leading$sample_richness, column = "total_richness", probability = FALSE,
    legend = metric_titles[["total_richness"]], map_title = paste("For", tolower(richness_name)),
    heading = paste0("For ", tolower(richness_name), " (right map)"), purpose = "For richness", meets = d$hot_spot,
    ranked = paste("the highest", richness_name), one = "is a hot spot", many = "are hot spots",
    yes = "it is a hot spot", no = "it is not a hot spot")
  meets_clause <- if (cold_shown) "that reach is a likely refuge (or a hot spot)" else "that reach is a hot spot"
  sampling <- sampling_text(d, unsampled, sampling_lists, meets_clause)

  # ---- tables: one row per listed reach, every column as text ----
  rows <- d[match(head(leading$hot, LISTED), ids), ]
  hot_table <- tibble(Map = flag_number(rows$ProvReachID, leading$hot), Reach = rows$ProvReachID,
                      uca = two_digits(rows$uca), richness = shown_value(rows$total_richness, 2, hot_threshold),
                      intolerant = sprintf("%.2f", rows$intolerant_richness),
                      coldwater = shown_value(rows$coldwater_density, 0, REFUGE_COLDWATER),
                      `Observed, modelled taxa (mean per survey / ever caught)` = rows$observed_modelled,
                      `Observed, all taxa (mean per survey / ever caught)` = rows$observed_all,
                      `Surveys used in the models` = as.character(rows$surveys))
  names(hot_table)[3:6] <- c(aec_titles[["hb_UCA"]], metric_titles[["total_richness"]],
                             metric_titles[["intolerant_richness"]], metric_titles[["coldwater_density"]])
  rows <- d[match(head(leading$cold, LISTED), ids), ]
  refuge_table <- tibble(
    Map = flag_number(rows$ProvReachID, leading$cold), Reach = rows$ProvReachID,
    p_1 = shown_value(rows$p_cold_1, 2, REFUGE_P), p_2 = shown_value(rows$p_cold_2, 2, REFUGE_P),
    coldwater = shown_value(rows$coldwater_density, 0, REFUGE_COLDWATER),
    sati = as.character(round(rows$sati_density, 1)), temperature = as.character(round(rows$temperature, 1)),
    bfi = as.character(round(rows$bfi, 2)), `Thermal class (AEC)` = rows$thermal_class,
    Observed = ifelse(rows$surveys == 0, "no survey used in the models",
                      ifelse(rows$caught_cold_1 %in% TRUE & rows$caught_cold_2 %in% TRUE, "both caught",
                             ifelse(rows$caught_cold_1 %in% TRUE, paste(cold_names[1], "caught"),
                                    ifelse(rows$caught_cold_2 %in% TRUE, paste(cold_names[2], "caught"),
                                           "neither caught")))))
  names(refuge_table)[3:8] <- c(paste0("P(present), ", cold_names), metric_titles[["coldwater_density"]],
                                metric_titles[["sati_density"]], aec_titles[["hb_Temperature"]],
                                aec_titles[["hb_BFI_RCA"]])
  rows <- d[match(head(leading$sample_cold, LISTED), ids), ]
  sample_cold_table <- tibble(
    Map = flag_number(rows$ProvReachID, leading$sample_cold), Reach = rows$ProvReachID, uca = two_digits(rows$uca),
    p_1 = shown_value(rows$p_cold_1, 2, REFUGE_P), p_2 = shown_value(rows$p_cold_2, 2, REFUGE_P),
    coldwater = shown_value(rows$coldwater_density, 0, REFUGE_COLDWATER),
    temperature = as.character(round(rows$temperature, 1)),
    `Thermal class (AEC)` = rows$thermal_class, `Likely refuge` = yes_no(rows$refuge))
  names(sample_cold_table)[3:7] <- c(aec_titles[["hb_UCA"]], paste0("P(present), ", cold_names),
                                     metric_titles[["coldwater_density"]], aec_titles[["hb_Temperature"]])
  sample_cold_table <- sampling_columns(sample_cold_table, rows)
  rows <- d[match(head(leading$sample_richness, LISTED), ids), ]
  sample_richness_table <- tibble(
    Map = flag_number(rows$ProvReachID, leading$sample_richness), Reach = rows$ProvReachID, uca = two_digits(rows$uca),
    richness = shown_value(rows$total_richness, 2, hot_threshold),
    intolerant = sprintf("%.2f", rows$intolerant_richness), `Hot spot` = yes_no(rows$hot_spot))
  names(sample_richness_table)[3:5] <- c(aec_titles[["hb_UCA"]], metric_titles[["total_richness"]],
                                         metric_titles[["intolerant_richness"]])
  sample_richness_table <- sampling_columns(sample_richness_table, rows)
  # the sampling lists that have reaches, with a heading each when there are two
  sampling_tables <- list()
  sampling_headings <- character(0)
  if (length(leading$sample_cold) > 0) {
    sampling_tables <- c(sampling_tables, list(sample_cold_table))
    sampling_headings <- c(sampling_headings, sampling_lists$cold$heading)
  }
  if (length(leading$sample_richness) > 0) {
    sampling_tables <- c(sampling_tables, list(sample_richness_table))
    sampling_headings <- c(sampling_headings, sampling_lists$richness$heading)
  }
  if (length(sampling_tables) < 2) sampling_headings <- rep("", length(sampling_tables))

  sections <- list(
    hot = list(title = "Biodiversity hot spots", text = hot_text,
               tables = if (n_hot > 0) list(hot_table) else list(), headings = "", wide = FALSE),
    cold = list(title = "Cold-water refugia", text = cold_text,
                tables = if (n_refuge > 0) list(refuge_table) else list(), headings = "", wide = TRUE),
    trust = trust_section(d),
    sampling = list(title = "Where to sample next", text = sampling, tables = sampling_tables,
                    headings = sampling_headings, wide = cold_shown))
  if (!cold_shown) sections$cold <- NULL

  s$d <- d
  s$title <- paste0("Catchment summary of hot spots and refugia: upstream of reach ", reach, s$place)
  s$note <- catchment_note(s$created, contributions = FALSE, metrics = TRUE)
  s$sources <- catchment_sources(contributions = FALSE)
  s$sections <- sections
  s$leading <- leading
  s$sampling_lists <- unname(sampling_lists)
  s$cold_shown <- cold_shown
  s$names <- list(cold = cold_names, richness = richness_name, richness_title = metric_titles[["total_richness"]],
                  coldwater = metric_names[["coldwater_density"]],
                  coldwater_title = metric_titles[["coldwater_density"]], sati = metric_names[["sati_density"]],
                  sati_title = metric_titles[["sati_density"]])
  # the colours of the WSATI-WT map: the same in every catchment, from the 1st to the 99th percentile of the reaches
  # of the model units
  s$sati_limits <- c(metric_quantile(con, "sati_density", 0.01), metric_quantile(con, "sati_density", 0.99))
  class_counts <- setNames(as.numeric(classes), paste0("thermal_class_", names(classes)))
  s$counts <- c(reaches = nrow(d), km = total_km, sampled = sum(!unsampled), modelled_taxa = nrow(taxa),
                hot_spot_threshold = hot_threshold, hot_spots = n_hot, hot_spot_km = km_of(d, d$hot_spot),
                cold_reaches = cold_reaches, refugia = n_refuge, refugia_km = km_of(d, d$refuge),
                refugia_share = km_of(d, d$refuge) / total_km, cold_1_likely_km = km_of(d, d$p_cold_1 >= REFUGE_P),
                cold_2_likely_km = km_of(d, d$p_cold_2 >= REFUGE_P), class_counts, sampling_counts(d, unsampled),
                unsampled_hot_spots = sum(unsampled & d$hot_spot, na.rm = TRUE),
                unsampled_refugia = sum(unsampled & d$refuge, na.rm = TRUE),
                sample_cold_listed = length(leading$sample_cold),
                sample_richness_listed = length(leading$sample_richness))
  s
}

# ---- Maps ------------------------------------------------------------------------------------------------------------
# Where the numbers of the flagged reaches go: beside the middle of each reach, on the side away from the middle of
# the catchment, and pushed apart where two would overlap or one would cover the outlet point
flag_positions <- function(s, flagged, area) {
  flagged <- head(flagged, FLAGGED)
  if (length(flagged) == 0) return(NULL)
  span <- max(area[["xmax"]] - area[["xmin"]], area[["ymax"]] - area[["ymin"]])
  clearance <- 0.075 * span
  at <- match(flagged, s$lines$ProvReachID)
  anchor <- st_coordinates(suppressWarnings(st_point_on_surface(st_geometry(s$lines)[at])))
  centre <- st_coordinates(suppressWarnings(st_centroid(s$outline)))[1, ]
  outlet <- st_coordinates(s$outlet_point)[1, 1:2]
  away <- sweep(anchor, 2, centre)
  away <- away / pmax(sqrt(rowSums(away^2)), 1)
  label <- anchor + 0.065 * span * away
  # the numbers stay this far inside the map, and the direction from the outlet point into the map
  low <- c(area[["xmin"]], area[["ymin"]]) + 0.03 * span
  high <- c(area[["xmax"]], area[["ymax"]]) - 0.03 * span
  inward <- (low + high) / 2 - outlet
  inward <- inward / max(sqrt(sum(inward^2)), 1)
  for (pass in 1:60) {
    for (i in seq_len(nrow(label))) {
      for (j in seq_len(nrow(label))) {
        if (i >= j) next
        gap <- label[j, ] - label[i, ]
        distance <- sqrt(sum(gap^2))
        if (distance >= clearance) next
        gap <- if (distance == 0) c(1, 0) else gap / distance
        label[i, ] <- label[i, ] - (clearance - distance) / 2 * gap
        label[j, ] <- label[j, ] + (clearance - distance) / 2 * gap
      }
      # the outlet point stays free: a number too close to it moves straight away from it, or to the inner side of
      # the outlet where the edge of the map leaves no room for that
      gap <- label[i, ] - outlet
      distance <- sqrt(sum(gap^2))
      if (distance < clearance) {
        gap <- if (distance == 0) c(0, 1) else gap / distance
        moved <- outlet + clearance * gap
        if (any(moved < low) || any(moved > high)) moved <- outlet + clearance * inward
        label[i, ] <- moved
      }
    }
  }
  label[, 1] <- pmin(pmax(label[, 1], low[1]), high[1])
  label[, 2] <- pmin(pmax(label[, 2], low[2]), high[2])
  data.frame(number = seq_along(flagged), x = anchor[, 1], y = anchor[, 2], label_x = label[, 1], label_y = label[, 2])
}

# The plot layers of the numbers of the flagged reaches (none without flagged reaches): a leader line from the reach
# to a white disc with the number
flag_layers <- function(s, flagged, area) {
  flags <- flag_positions(s, flagged, area)
  if (is.null(flags)) return(list())
  list(geom_segment(data = flags, aes(x = x, y = y, xend = label_x, yend = label_y), linewidth = 0.3),
       geom_point(data = flags, aes(x = x, y = y), size = 0.7),
       geom_point(data = flags, aes(x = label_x, y = label_y), shape = 21, fill = "white", colour = "black",
                  size = 4.2, stroke = 0.5),
       geom_text(data = flags, aes(x = label_x, y = label_y, label = number), size = 2.9, fontface = "bold"))
}

# A map of a value per reach of the catchment (in the order of s$ids). highlight: reaches outlined in black; sampled:
# reaches drawn as sampled reaches (SAMPLED_COLOUR, a colour of neither colour scale); flagged: reaches numbered, in
# this order; min_width: the least line width of a reach with a value (maps where few, small reaches carry the
# message); base: plot layers under the map (a basemap). The outlet point is drawn last, see-through, so that it
# hides nothing
catchment_map <- function(s, value, colour_scale, title, highlight = NULL, sampled = NULL, flagged = NULL,
                          min_width = 0, base = NULL) {
  area <- st_bbox(st_buffer(s$outline, 800))
  m <- s$lines
  m$value <- value[match(m$ProvReachID, s$ids)]
  m$width[!is.na(m$value)] <- pmax(m$width[!is.na(m$value)], min_width)
  p <- ggplot() +
    base +
    geom_sf(data = st_sf(geometry = s$outline), fill = alpha("white", 0.35), colour = "grey25", linewidth = 0.4) +
    geom_sf(data = st_sf(geometry = s$other), colour = "grey70", linewidth = 0.25) +
    geom_sf(data = m[is.na(m$value), ], colour = "grey70", linewidth = 0.25)
  if (!is.null(sampled)) {
    p <- p + geom_sf(data = m[m$ProvReachID %in% sampled, ], colour = SAMPLED_COLOUR, linetype = SAMPLED_LINETYPE,
                     aes(linewidth = width))
  }
  if (!is.null(highlight)) {
    p <- p + geom_sf(data = m[m$ProvReachID %in% highlight, ], colour = "black", aes(linewidth = width + 1.1))
  }
  p +
    geom_sf(data = m[!is.na(m$value), ], aes(colour = value, linewidth = width)) +
    flag_layers(s, flagged, area) +
    geom_sf(data = st_sf(geometry = s$outlet_point), shape = 21, fill = OUTLET_FILL, colour = "black", size = 2.2) +
    colour_scale +
    scale_linewidth_identity() +
    coord_sf(xlim = area[c("xmin", "xmax")], ylim = area[c("ymin", "ymax")], expand = FALSE, datum = NA) +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 9) +
    theme(legend.position = "bottom", legend.title.position = "top", legend.key.width = unit(1.4, "cm"),
          legend.key.height = unit(0.25, "cm"), legend.margin = margin(2, 16, 2, 16),
          plot.title = element_text(size = 9, face = "bold"),
          plot.background = element_rect(fill = "white", colour = NA))
}

# The land cover of the catchment from the raster `file` (values 1 to 4, in the map projection), with the reaches in
# the colours of their AEC thermal class over a white casing, the flagged reaches numbered, and the outlet point.
# NULL without the file or where it does not cover the catchment. Drawn without a basemap, whose colours would share
# the fill scale
land_cover_map <- function(s, file, flagged = NULL) {
  if (is.null(file) || !file.exists(file)) return(NULL)
  cover <- terra::rast(file)
  outline <- terra::project(terra::vect(st_sf(geometry = s$outline)), terra::crs(cover))
  if (is.null(terra::intersect(terra::ext(cover), terra::ext(outline)))) return(NULL)
  cover <- terra::crop(cover, outline, mask = TRUE)
  if (terra::ncell(cover) > MAX_COVER_CELLS) {
    cover <- terra::aggregate(cover, fact = ceiling(sqrt(terra::ncell(cover) / MAX_COVER_CELLS)), fun = "modal",
                              na.rm = TRUE)
  }
  cells <- terra::as.data.frame(cover, xy = TRUE, na.rm = TRUE)
  if (nrow(cells) == 0) return(NULL)
  cells$cover <- factor(names(LAND_COVER_FILLS)[cells[[3]]], levels = names(LAND_COVER_FILLS))
  area <- st_bbox(st_buffer(s$outline, 800))
  m <- s$lines
  m$class <- factor(s$d$thermal_class[match(m$ProvReachID, s$ids)], levels = names(THERMAL_COLOURS))
  m$width <- pmax(m$width, 0.45)
  ggplot() +
    geom_raster(data = cells, aes(x, y, fill = cover)) +
    geom_sf(data = st_sf(geometry = s$outline), fill = NA, colour = "grey25", linewidth = 0.4) +
    geom_sf(data = st_sf(geometry = s$other), colour = "grey60", linewidth = 0.25) +
    geom_sf(data = m, colour = "white", aes(linewidth = width + 0.8)) +
    geom_sf(data = m, aes(colour = class, linewidth = width)) +
    flag_layers(s, flagged, area) +
    geom_sf(data = st_sf(geometry = s$outlet_point), shape = 21, fill = OUTLET_FILL, colour = "black", size = 2.2) +
    scale_fill_manual(values = LAND_COVER_FILLS, drop = FALSE, name = "Land cover (OLCC)") +
    scale_colour_manual(values = THERMAL_COLOURS, na.value = "grey45", name = "Thermal class (AEC)") +
    scale_linewidth_identity() +
    guides(fill = guide_legend(nrow = 2, order = 1), colour = guide_legend(nrow = 2, order = 2)) +
    coord_sf(xlim = area[c("xmin", "xmax")], ylim = area[c("ymin", "ymax")], expand = FALSE, datum = NA) +
    labs(title = "Land cover", x = NULL, y = NULL) +
    theme_void(base_size = 9) +
    theme(legend.position = "bottom", legend.title.position = "top", legend.key.width = unit(0.5, "cm"),
          legend.key.height = unit(0.3, "cm"), legend.margin = margin(2, 8, 2, 8),
          plot.title = element_text(size = 9, face = "bold"),
          plot.background = element_rect(fill = "white", colour = NA))
}

# the colour scale of a map: a probability (P(present), from 0 to 1) or another value
reach_scale <- function(name, probability) {
  if (probability) {
    return(scale_colour_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = name))
  }
  scale_colour_viridis_c(name = name)
}

# two maps side by side, under one title (none with title NULL), with `gap` points of space between them, their
# legends together below: one above the other, or (legends "horizontal") beside each other, with keys `key_cm` wide
# (a colour bar is five keys long), so that all fit under a narrow pair
side_by_side <- function(left, right, title, legends = "vertical", gap = 0, key_cm = 1) {
  left <- left + theme(plot.margin = margin(0, gap / 2, 0, 0))
  right <- right + theme(plot.margin = margin(0, 0, 0, gap / 2))
  pair <- patchwork::wrap_plots(left, right, guides = "collect") +
    patchwork::plot_annotation(title = title, theme = theme(plot.title = element_text(size = 9, face = "bold"))) &
    theme(legend.position = "bottom", legend.box = legends)
  if (legends == "horizontal") {
    pair <- pair & theme(legend.key.width = unit(key_cm, "cm"), legend.box.just = "top")
  }
  pair
}

# A value or, where the reaches differ, its range with the median: "0.81" or "0.77–0.86 (median 0.81)"
spread_text <- function(x, digits = 2) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("not available")
  low <- formatC(min(x), format = "f", digits = digits)
  high <- formatC(max(x), format = "f", digits = digits)
  if (low == high) return(low)
  paste0(low, "–", high, " (median ", formatC(median(x), format = "f", digits = digits), ")")
}

# The section on where to trust the predictions of the reaches `d` of a catchment: the area of applicability and the
# accuracy expected at each reach's distance to the nearest sampled reach
trust_section <- function(d) {
  inside <- d$in_aoa %in% TRUE
  total_km <- sum(d$length_km)
  text <- paste0(
    sum(inside), " of the ", reach_count(nrow(d)), " (", in_percent(km_of(d, inside) / total_km),
    " of the stream length) ", if (sum(inside) == 1) "lies" else "lie", " inside the area of applicability: ",
    "habitat and land cover there resemble those of the sampled reaches, so the models are not extrapolating. ",
    "The expected accuracy of a reach is the cross-validated accuracy of the models at its distance to the nearest ",
    "sampled reach, here ", spread_text(d$nearest_survey_km, 1), " km: an AUC of presence of ",
    spread_text(d$expected_auc), " and a Spearman correlation of density given presence of ",
    spread_text(d$expected_rho), ". Predictions outside the area of applicability or far from any survey deserve ",
    "more caution, and a survey there adds most to the next model.")
  list(title = "Where to trust the predictions", text = text, tables = list(), headings = "", wide = FALSE)
}

# four maps in two rows of two, under one title, their legends beside each other below, each colour bar shortened
# so that three fit under a narrow grid
two_by_two <- function(maps, title) {
  patchwork::wrap_plots(maps, ncol = 2, guides = "collect") +
    patchwork::plot_annotation(title = title, theme = theme(plot.title = element_text(size = 9, face = "bold"))) &
    theme(legend.position = "bottom", legend.box = "horizontal", legend.key.width = unit(0.7, "cm"))
}

# the number of maps side by side in a map of catchment_maps() (two in a pair or a grid), and its rows of maps (two
# in a grid of four)
maps_in_row <- function(map) if (inherits(map, "patchwork")) 2 else 1
map_rows <- function(map) if (inherits(map, "patchwork") && length(map$patches$plots) > 1) 2 else 1

# The maps of a summary, named as its sections (a section without a map has none). land_cover: the land-cover
# raster; without it (or where it does not cover the catchment) the land-cover section has one map
catchment_maps <- function(s, base = NULL, land_cover = NULL) {
  d <- s$d
  maps <- list()
  if (!is.null(s$sections$hot)) {
    maps$hot <- catchment_map(s, d$total_richness, reach_scale(s$names$richness_title, FALSE),
                              paste0(s$names$richness, " (black outline: hot spots)"),
                              d$ProvReachID[d$hot_spot %in% TRUE], flagged = s$leading$hot, base = base)
  }
  if (!is.null(s$sections$cold)) {
    refugia <- d$ProvReachID[d$refuge %in% TRUE]
    # the two taxa above; below, the share of coldwater taxa and the community's mean optimum temperature (blue,
    # colder)
    coldwater_scale <- scale_colour_viridis_c(option = "mako", direction = -1, limits = c(0, 100),
                                              name = s$names$coldwater_title)
    temperature_scale <- scale_colour_distiller(palette = "RdYlBu", direction = -1, limits = s$sati_limits,
                                                oob = scales::squish, name = s$names$sati_title)
    maps$cold <- two_by_two(list(
      catchment_map(s, d$p_cold_1, reach_scale("P(present)", TRUE), s$names$cold[1], refugia,
                    flagged = s$leading$cold, base = base),
      catchment_map(s, d$p_cold_2, reach_scale("P(present)", TRUE), s$names$cold[2], refugia,
                    flagged = s$leading$cold, base = base),
      catchment_map(s, d$coldwater_density, coldwater_scale, s$names$coldwater, refugia, flagged = s$leading$cold,
                    base = base),
      catchment_map(s, d$sati_density, temperature_scale, s$names$sati, refugia, flagged = s$leading$cold,
                    base = base)),
      "Cold-water refugia (black outline: likely refugia)")
  }
  if (!is.null(s$sections$trust)) {
    inside <- factor(ifelse(is.na(d$in_aoa), NA, ifelse(d$in_aoa, "Inside", "Outside")), levels = names(AOA_COLOURS))
    accuracy_scale <- scale_colour_viridis_c(limits = EXPECTED_AUC_LIMITS, oob = scales::squish,
                                             name = "Expected AUC of presence")
    maps$trust <- side_by_side(
      catchment_map(s, inside, scale_colour_manual(values = AOA_COLOURS, drop = FALSE, name = NULL),
                    "Area of applicability", base = base),
      catchment_map(s, d$expected_auc, accuracy_scale, "Expected accuracy", base = base),
      NULL, legends = "horizontal")
  }
  if (!is.null(s$sections$target)) {
    maps$target <- catchment_map(s, d$target, reach_scale(s$target$legend, !s$target$is_metric), s$target$map_title,
                                 d$ProvReachID[d$meets %in% TRUE], flagged = s$leading$target, base = base)
  }
  if (!is.null(s$sections$land_cover)) {
    # a taxon: red where land cover lowers its chance, blue where it raises it; a metric: purple where land cover
    # lowers it, orange where it raises it, without saying which is better
    low <- if (s$target$is_metric) "#5e3c99" else "#b2182b"
    high <- if (s$target$is_metric) "#e66101" else "#2166ac"
    cover <- land_cover_map(s, land_cover, s$leading$land_cover)
    # beside the land-cover map the three legends share one row: the name of the contribution on two lines
    legend <- s$target$contribution_legend
    if (!is.null(cover)) legend <- sub(" contribution", "\ncontribution", legend)
    contribution_scale <- scale_colour_gradient2(low = low, mid = "grey85", high = high, name = legend)
    maps$land_cover <- catchment_map(s, d$land_cover, contribution_scale, "Land-cover contribution",
                                     flagged = s$leading$land_cover, base = base)
    if (!is.null(cover)) {
      maps$land_cover <- side_by_side(cover, maps$land_cover, NULL, legends = "horizontal", gap = LAND_COVER_GAP,
                                      key_cm = 0.7)
    }
  }
  if (any(s$unsampled) && length(s$sampling_lists) > 0) {
    sampled <- d$ProvReachID[!s$unsampled]
    title <- paste0("Unsampled reaches to survey first (", SAMPLED_WORD, ": with surveys used in the models)")
    sampling_maps <- list()
    for (l in s$sampling_lists) {
      sampling_maps <- c(sampling_maps, list(catchment_map(
        s, ifelse(s$unsampled, d[[l$column]], NA), reach_scale(l$legend, l$probability), l$map_title,
        sampled = sampled, flagged = s$leading[[l$key]], min_width = 0.7, base = base)))
    }
    if (length(sampling_maps) == 2) {
      maps$sampling <- side_by_side(sampling_maps[[1]], sampling_maps[[2]], title, legends = "horizontal")
    } else {
      maps$sampling <- sampling_maps[[1]] +
        labs(title = paste0(title, ":\n", sub("^For", "for", s$sampling_lists[[1]]$map_title)))
    }
  }
  maps[intersect(names(s$sections), names(maps))]
}

# The size of a map (inches): one map 4.6 wide; two side by side as wide as two maps of the catchment's shape, and at
# least `least` wide (the room of their legends); a grid of four as wide and nearly twice as high
map_size <- function(s, map, least = PAIR_LEAST_IN) {
  if (maps_in_row(map) == 1) return(c(width = 4.6, height = 4.6))
  area <- st_bbox(st_buffer(s$outline, 800))
  aspect <- as.numeric((area[["xmax"]] - area[["xmin"]]) / (area[["ymax"]] - area[["ymin"]]))
  c(width = min(9.2, max(least, 8.4 * aspect + 0.3)), height = if (map_rows(map) == 2) 9.2 else 5)
}

# The text of a section, first what its maps show where a pair of maps has its own words (the land-cover map)
section_text <- function(section, map) {
  if (!is.null(map) && maps_in_row(map) == 2 && !is.null(section$map_text)) {
    return(paste(section$map_text, section$text))
  }
  section$text
}

# ---- The page (HTML): shown in the app and saved as a printable file -------------------------------------------------
escaped <- function(x) htmltools::htmlEscape(x)

html_table <- function(tbl) {
  html <- paste0("<table><tr>", paste0("<th>", escaped(names(tbl)), "</th>", collapse = ""), "</tr>")
  for (i in seq_len(nrow(tbl))) {
    cells <- as.character(unlist(tbl[i, ]))
    cells[is.na(cells)] <- ""
    html <- paste0(html, "<tr>", paste0("<td>", escaped(cells), "</td>", collapse = ""), "</tr>")
  }
  paste0(html, "</table>")
}

CATCHMENT_CSS <- "
.catchment { font-family: 'Segoe UI', Arial, sans-serif; font-size: 10.5pt; color: #222; max-width: 960px;
             margin: 0 auto; padding: 16px; }
.catchment h1 { font-size: 17pt; margin-bottom: 2px; }
.catchment h2 { font-size: 13pt; margin-top: 18px; border-bottom: 1px solid #bbb; }
.catchment .remark { color: #555; font-size: 9pt; }
.catchment .beside { display: flex; gap: 14px; align-items: flex-start; flex-wrap: wrap; }
.catchment .beside img { width: 440px; max-width: 100%; } .catchment .beside .words { flex: 1; min-width: 280px; }
.catchment .wide img { max-width: 100%; } .catchment .scroll { overflow-x: auto; }
.catchment table { border-collapse: collapse; font-size: 9pt; margin-top: 6px; }
.catchment th, .catchment td { border-bottom: 1px solid #ddd; padding: 3px 6px; text-align: left;
                               vertical-align: top; }
.catchment th { background: #f2f2f2; } .catchment td:first-child { font-weight: bold; }
.catchment td:last-child { white-space: nowrap; }
@media print { .catchment { max-width: none; } .catchment .part { page-break-inside: avoid; } }
"

# The body of the page; the maps are drawn as PNG images inside it. A section with a pair of maps spans the page
catchment_body <- function(s, maps) {
  html <- paste0("<div class='catchment'><h1>", escaped(s$title), "</h1><p class='remark'>", escaped(s$note), "</p>",
                 html_table(s$overview))
  for (name in names(s$sections)) {
    section <- s$sections[[name]]
    image <- ""
    if (!is.null(maps[[name]])) {
      file <- tempfile(fileext = ".png")
      size <- map_size(s, maps[[name]], if (name == "land_cover") LAND_COVER_LEAST_IN else PAIR_LEAST_IN)
      ggsave(file, maps[[name]], width = size[["width"]], height = size[["height"]], dpi = 150, bg = "white")
      image <- paste0("<img src='", base64enc::dataURI(file = file, mime = "image/png"), "'>")
      unlink(file)
    }
    tables <- ""
    for (k in seq_along(section$tables)) {
      if (section$headings[k] != "") tables <- paste0(tables, "<p><b>", escaped(section$headings[k]), "</b></p>")
      tables <- paste0(tables, "<div class='scroll'>", html_table(section$tables[[k]]), "</div>")
    }
    heading <- paste0("<h2>", escaped(section$title), "</h2>")
    text <- escaped(section_text(section, maps[[name]]))
    wide <- section$wide || (!is.null(maps[[name]]) && maps_in_row(maps[[name]]) == 2)
    html <- paste0(html, if (wide) {
      paste0("<div class='part wide'>", heading, image, "<p>", text, "</p>", tables, "</div>")
    } else {
      paste0("<div class='part'>", heading, "<div class='beside'>", image, "<div class='words'><p>", text,
             "</p></div></div>", tables, "</div>")
    })
  }
  paste0(html, "<p class='remark'>", escaped(s$sources), "</p></div>")
}

# The page as a file of its own
catchment_page <- function(s, body) {
  paste0("<!DOCTYPE html><html><head><meta charset='utf-8'><title>", escaped(s$title), "</title><style>",
         CATCHMENT_CSS, "</style></head><body>", body, "</body></html>")
}

# ---- The summary as printed pages (plots) ----------------------------------------------------------------------------
LINE_CM <- 0.095 * 1.12           # the height of a line of text, per unit of text size (mm), with a little air
PAGE_MARGIN_CM <- 0.7             # around the content of a page
MAP_EXTRA_CM <- 2.6               # the title and the legend of a map
LAND_COVER_EXTRA_CM <- 0.2        # the taller legends of the land-cover pair (two rows of keys)
# characters that fit across a page 18.2 cm wide with these margins: body text and tables; small text
PAGE_CHARS <- c(body = 138, small = 160)

# A table as a plot: the cells wrapped to the width of their column, rows as tall as their tallest cell. Returns the
# plot and its height (cm). width: the characters that fit across the page at this text size
table_plot <- function(tbl, width = PAGE_CHARS[["body"]], size = 2.2) {
  longest <- numeric(length(tbl))
  for (j in seq_along(tbl)) {
    tbl[[j]] <- ifelse(is.na(tbl[[j]]), "", as.character(tbl[[j]]))
    longest[j] <- max(nchar(c(tbl[[j]], strsplit(names(tbl)[j], " ")[[1]])))
  }
  share <- pmin(pmax(longest, 4), 40) + 3
  columns <- floor(width * share / max(sum(share), width))                 # characters of each column
  cells <- list()
  for (j in seq_along(tbl)) {
    text <- c(names(tbl)[j], tbl[[j]])
    for (k in seq_along(text)) text[k] <- paste(strwrap(text[k], max(columns[j] - 1, 3)), collapse = "\n")
    cells[[j]] <- tibble(column = j, row = seq_along(text) - 1, text = text)
  }
  cells <- bind_rows(cells)
  cells$lines <- pmax(lengths(strsplit(cells$text, "\n")), 1)
  heights <- as.numeric(tapply(cells$lines, cells$row, max)) + 0.5
  top <- c(0, cumsum(heights))[seq_along(heights)]
  cells$x <- c(0, cumsum(columns))[cells$column]
  cells$y <- -top[cells$row + 1] - 0.25
  cells$face <- ifelse(cells$row == 0 | cells$column == 1, "bold", "plain")
  rules <- tibble(y = -cumsum(heights))
  plot <- ggplot(cells) +
    annotate("rect", xmin = 0, xmax = sum(columns), ymin = -heights[1], ymax = 0, fill = "grey93") +
    geom_segment(data = rules, aes(x = 0, xend = sum(columns), y = y, yend = y), colour = "grey80", linewidth = 0.2) +
    geom_text(aes(x, y, label = text, fontface = face), hjust = 0, vjust = 1, size = size, lineheight = 0.95) +
    scale_x_continuous(limits = c(0, width), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-sum(heights), 0), expand = c(0, 0)) +
    theme_void()
  list(plot = plot, cm = sum(heights) * size * LINE_CM)
}

# A paragraph as a plot, wrapped to the page, with its height (cm)
text_plot <- function(text, width = PAGE_CHARS[["body"]], size = 2.5, face = "plain", colour = "black") {
  lines <- strwrap(text, width)
  plot <- ggplot() +
    annotate("text", x = 0, y = 0, label = paste(lines, collapse = "\n"), hjust = 0, vjust = 1, size = size,
             lineheight = 0.95, fontface = face, colour = colour) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1, 0), expand = c(0, 0)) +
    theme_void()
  list(plot = plot, cm = (length(lines) + 0.8) * size * LINE_CM)
}

# The pages: the overview with the first section, then one section per page (title, map, text, tables). The texts
# and tables are as tall as their lines. The map is as tall as the catchment's shape makes it at the width of the
# page (two maps side by side: at half that width), or as tall as the page leaves room for; what is left of the page
# stays empty. page_cm: the width and height of a page
catchment_pages <- function(s, maps, page_cm = c(width = 18.2, height = 23.7)) {
  area <- st_bbox(st_buffer(s$outline, 800))
  aspect <- as.numeric((area[["xmax"]] - area[["xmin"]]) / (area[["ymax"]] - area[["ymin"]]))
  inside <- page_cm - 2 * PAGE_MARGIN_CM                     # the width and height inside the margins
  gap <- text_plot("", size = 2.5)                           # a little air between two pieces
  pages <- list()
  for (name in names(s$sections)) {
    section <- s$sections[[name]]
    above <- list(text_plot(section$title, 100, size = 3.4, face = "bold"))
    if (name == names(s$sections)[1]) {
      above <- c(list(text_plot(s$title, 80, size = 4, face = "bold"),
                      text_plot(s$note, PAGE_CHARS[["small"]], size = 2.1, colour = "grey30"), table_plot(s$overview),
                      gap), above)
    }
    below <- list(text_plot(section_text(section, maps[[name]])))
    for (k in seq_along(section$tables)) {
      if (section$headings[k] != "") below <- c(below, list(gap, text_plot(section$headings[k], face = "bold")))
      below <- c(below, list(table_plot(section$tables[[k]])))
    }
    if (name == tail(names(s$sections), 1)) {
      below <- c(below, list(gap, text_plot(s$sources, PAGE_CHARS[["small"]], size = 2.1, colour = "grey30")))
    }
    pieces <- c(above, below)
    if (!is.null(maps[[name]])) {
      used <- 0
      for (piece in pieces) used <- used + piece$cm
      extra <- MAP_EXTRA_CM
      if (name == "land_cover" && maps_in_row(maps[[name]]) == 2) extra <- extra + LAND_COVER_EXTRA_CM
      map_cm <- min(map_rows(maps[[name]]) * inside[["width"]] / maps_in_row(maps[[name]]) / aspect + extra,
                    inside[["height"]] - used - 0.3)
      pieces <- c(above, list(list(plot = patchwork::wrap_elements(full = maps[[name]]), cm = map_cm)), below)
    }
    plots <- list()
    heights <- list()
    for (k in seq_along(pieces)) {
      plots[[k]] <- pieces[[k]]$plot
      heights[[k]] <- grid::unit(pieces[[k]]$cm, "cm")
    }
    # the rest of the page stays empty
    plots <- c(plots, list(patchwork::plot_spacer()))
    heights <- c(heights, list(grid::unit(1, "null")))
    pages[[name]] <- patchwork::wrap_plots(plots, ncol = 1, heights = do.call(grid::unit.c, heights)) +
      patchwork::plot_annotation(theme = theme(plot.margin = margin(PAGE_MARGIN_CM, PAGE_MARGIN_CM, PAGE_MARGIN_CM,
                                                                    PAGE_MARGIN_CM, "cm")))
  }
  pages
}
