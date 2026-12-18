# Database queries. Values come in as query parameters; column names are checked against fixed lists first.

# "?, ?, ?" for an IN clause of n values
placeholders <- function(n) paste(rep("?", n), collapse = ", ")

check_column <- function(column, allowed) {
  if (!column %in% allowed) stop("unknown column: ", column)
  column
}

# WKB geometry column of a query result as an sf object (WGS84)
as_sf <- function(d) {
  geometry <- st_as_sfc(structure(unclass(d$geometry), class = "WKB"), crs = 4326)
  st_sf(select(d, -geometry), geometry = geometry)
}

# Stream lines of the selected work units, as LINESTRINGs
get_streams <- function(units) {
  sql <- paste0("SELECT ProvReachID, work_unit, uca_km2, geometry FROM streams WHERE work_unit IN (",
                placeholders(length(units)), ")")
  streams <- as_sf(DBI::dbGetQuery(con, sql, params = as.list(units)))
  suppressWarnings(st_cast(streams, "LINESTRING"))
}

# The lines of the network without predictions in the selected work units (through lakes, ponds and reservoirs, or
# real channels without predictors), as LINESTRINGs; NULL when the database has none
get_other_streams <- function(units) {
  if (!DBI::dbExistsTable(con, "streams_other")) return(NULL)
  sql <- paste0("SELECT ProvReachID, kind, geometry FROM streams_other WHERE work_unit IN (",
                placeholders(length(units)), ")")
  d <- DBI::dbGetQuery(con, sql, params = as.list(units))
  if (nrow(d) == 0) return(NULL)
  suppressWarnings(st_cast(as_sf(d), "LINESTRING"))
}

get_unit_outlines <- function() as_sf(DBI::dbReadTable(con, "unit_outlines"))

# The work unit of a reach (NULL if the reach is not in the database)
find_reach <- function(reach) {
  d <- DBI::dbGetQuery(con, "SELECT work_unit FROM streams WHERE ProvReachID = ? LIMIT 1", params = list(reach))
  if (nrow(d) == 0) NULL else d$work_unit
}

# One value per reach: a prediction of a taxon, or the median or mean of a community metric
get_layer <- function(key, layer, prediction_set, units, is_metric) {
  if (is_metric) {
    column <- check_column(layer, c("value_q50", "value_mean"))
    sql <- paste0("SELECT ProvReachID, ", column, " AS value FROM community WHERE metric = ? AND prediction_set = ? ",
                  "AND work_unit IN (", placeholders(length(units)), ")")
  } else {
    column <- check_column(layer, TAXON_LAYERS)
    sql <- paste0("SELECT ProvReachID, ", column, " AS value FROM predictions WHERE taxon = ? AND prediction_set = ? ",
                  "AND work_unit IN (", placeholders(length(units)), ")")
  }
  DBI::dbGetQuery(con, sql, params = c(list(key, prediction_set), as.list(units)))
}

# How far to trust the predictions: expected AUC and the area of applicability (per reach), or the spread of the
# predicted density given presence (75th over 25th percentile, per reach and taxon)
get_reliability <- function(layer, tx, prediction_set, units) {
  if (layer == "density_spread") {
    sql <- paste0("SELECT ProvReachID, density_present_q75 / density_present_q25 AS value FROM predictions ",
                  "WHERE taxon = ? AND prediction_set = ? AND work_unit IN (", placeholders(length(units)), ")")
    return(DBI::dbGetQuery(con, sql, params = c(list(tx, prediction_set), as.list(units))))
  }
  column <- check_column(layer, c("expected_auc", "expected_rho_density", "in_aoa", "nearest_sample_km"))
  sql <- paste0("SELECT ProvReachID, CAST(", column, " AS DOUBLE) AS value FROM applicability WHERE work_unit IN (",
                placeholders(length(units)), ")")
  DBI::dbGetQuery(con, sql, params = as.list(units))
}

# Observed reach values of a taxon (or community metric) for the layer
get_observed <- function(key, layer, is_metric) {
  if (is_metric) {
    return(DBI::dbGetQuery(con, "SELECT ProvReachID, observed AS value FROM observed_community WHERE metric = ?",
                           params = list(key)))
  }
  column <- check_column(OBSERVED_COLUMNS[[layer]], OBSERVED_COLUMNS)
  DBI::dbGetQuery(con, paste0("SELECT ProvReachID, ", column, " AS value, surveys FROM observed WHERE taxon = ?"),
                  params = list(key))
}

# The surveys of the reaches in the selected work units as a summary per reach: their number, the years they span,
# and the observed share of surveys present of each taxon (one row per taxon)
get_surveys <- function(units) {
  sql <- paste0("SELECT r.ProvReachID, r.surveys, r.surveys_used, r.first_year, r.last_year, o.taxon, ",
                "o.observed_present FROM reach_surveys r LEFT JOIN observed o USING (ProvReachID) ",
                "WHERE r.work_unit IN (", placeholders(length(units)), ")")
  DBI::dbGetQuery(con, sql, params = as.list(units))
}

get_applicability <- function(units) {
  sql <- paste0("SELECT * FROM applicability WHERE work_unit IN (", placeholders(length(units)), ")")
  DBI::dbGetQuery(con, sql, params = as.list(units))
}

get_predictor <- function(predictor, units) {
  column <- check_column(predictor, predictor_names)
  sql <- paste0("SELECT ProvReachID, ", column, " AS value FROM predictors WHERE work_unit IN (",
                placeholders(length(units)), ")")
  DBI::dbGetQuery(con, sql, params = as.list(units))
}

# Everything about one reach: predictions of every taxon (one prediction set), observations, predictors and the
# typical survey, applicability, and the SHAP values of one taxon (final model)
get_reach <- function(reach, tx, prediction_set) {
  list(
    predictions = DBI::dbGetQuery(con, paste0(
      "SELECT taxon, p_present, density_mean, density_present_mean, density_present_q25, density_present_median, ",
      "density_present_q75 FROM predictions ",
      "WHERE ProvReachID = ? AND prediction_set = ? ORDER BY taxon"), params = list(reach, prediction_set)),
    observed = DBI::dbGetQuery(con, "SELECT * FROM observed WHERE ProvReachID = ?", params = list(reach)),
    predictors = DBI::dbGetQuery(con, "SELECT * FROM predictors WHERE ProvReachID = ?", params = list(reach)),
    applicability = DBI::dbGetQuery(con, "SELECT * FROM applicability WHERE ProvReachID = ?", params = list(reach)),
    shap = DBI::dbGetQuery(con, "SELECT * FROM shap WHERE taxon = ? AND ProvReachID = ?", params = list(tx, reach)),
    community = if (has_community_shap) {
      DBI::dbGetQuery(con, "SELECT * FROM community_shap WHERE ProvReachID = ?", params = list(reach))
    },
    community_values = DBI::dbGetQuery(con, paste(
      "SELECT metric, value_mean FROM community WHERE ProvReachID = ? AND prediction_set = ?"),
      params = list(reach, prediction_set)),
    observed_community = DBI::dbGetQuery(con, "SELECT * FROM observed_community WHERE ProvReachID = ?",
                                         params = list(reach)))
}

# SQL expressions of the signed SHAP of every feature: each predictor, each land-cover class (its two weightings
# summed) and each predictor group (its predictors summed); `predictors`: those the table has
shap_features <- function(predictors = shap_predictors) {
  columns <- paste0("shap_", predictors)
  features <- tibble(feature = predictors, expression = columns, kind = "predictor")
  for (class in unique(land_cover$short_label)) {
    in_class <- intersect(land_cover$name[land_cover$short_label == class], predictors)
    if (length(in_class) == 0) next
    members <- paste0("shap_", in_class)
    features <- bind_rows(features, tibble(feature = paste0("class_", class),
                                           expression = paste0("(", paste(members, collapse = " + "), ")"),
                                           kind = "class"))
  }
  for (group in GROUPS) {
    in_group <- predictors[labels$group[match(predictors, labels$name)] %in% group]
    if (length(in_group) == 0) next                        # a group the model has no predictor of
    members <- paste0("coalesce(shap_", in_group, ", 0)")
    features <- bind_rows(features, tibble(feature = paste0("group_", group),
                                           expression = paste0("(", paste(members, collapse = " + "), ")"),
                                           kind = "group"))
  }
  features
}

# Mean |SHAP| and its 25th and 75th percentiles per component and feature, for a taxon over the selected work units:
# all reaches, and the sampled reaches (those with observations). For a community metric (is_metric): the
# contributions to the metric (table community_shap), as the one component "metric"
get_importance <- function(key, units, is_metric = FALSE) {
  table <- if (is_metric) "community_shap" else "shap"
  features <- shap_features(intersect(shap_predictors, sub("^shap_", "", DBI::dbListFields(con, table))))
  summaries <- character(0)
  for (i in seq_len(nrow(features))) {
    e <- paste0("abs(", features$expression[i], ")")
    summaries <- c(summaries, paste0("avg(", e, ") AS m", i), paste0("quantile_cont(", e, ", 0.25) AS l", i),
                   paste0("quantile_cont(", e, ", 0.75) AS h", i))
  }
  rows <- paste0("SELECT *, ", if (is_metric) "'metric' AS component, " else "",
                 "ProvReachID IN (SELECT ProvReachID FROM observed) AS sampled FROM ", table, " WHERE ",
                 if (is_metric) "metric" else "taxon", " = ? AND work_unit IN (", placeholders(length(units)), ")")
  sql <- paste0("WITH r AS (", rows, ") ",
                "SELECT component, 'All reaches' AS source, ", paste(summaries, collapse = ", "),
                " FROM r GROUP BY component UNION ALL ",
                "SELECT component, 'Sampled reaches' AS source, ", paste(summaries, collapse = ", "),
                " FROM r WHERE sampled GROUP BY component")
  wide <- DBI::dbGetQuery(con, sql, params = c(list(key), as.list(units)))
  out <- list()
  for (i in seq_len(nrow(features))) {
    out[[i]] <- tibble(component = wide$component, source = wide$source, feature = features$feature[i],
                       kind = features$kind[i], mean_abs = wide[[paste0("m", i)]], q25 = wide[[paste0("l", i)]],
                       q75 = wide[[paste0("h", i)]])
  }
  bind_rows(out) %>% filter(!is.na(mean_abs), mean_abs > 0)
}

# SHAP of one predictor (and the value of a second predictor for the colour) for a taxon and component; `sampled`
# marks the reaches with surveys. For a community metric (is_metric): the predictor's contribution to the metric.
# `likely`: the reach counts in the line and is coloured. For the density of a taxon, only where P(present) is above
# PRESENCE_MIN (from the reach's presence SHAP: base value + contributions), as on the density maps
get_response <- function(key, predictor, colour_by, component, units, is_metric = FALSE) {
  x <- check_column(predictor, predictor_names)
  colour <- check_column(colour_by, predictor_names)
  with_presence <- !is_metric && component == "density"
  presence_logit <- paste0("q.shap_base + ", paste0("q.shap_", shap_predictors, collapse = " + "))
  sql <- paste0("SELECT s.ProvReachID, s.shap_", x, " AS shap, p.", x, " AS x, p.", colour, " AS colour, ",
                "s.ProvReachID IN (SELECT ProvReachID FROM observed) AS sampled",
                if (with_presence) paste0(", ", presence_logit, " AS presence_logit"), " ",
                "FROM ", if (is_metric) "community_shap" else "shap", " s ",
                "JOIN predictors p ON p.ProvReachID = s.ProvReachID ",
                if (with_presence) paste("JOIN shap q ON q.ProvReachID = s.ProvReachID AND q.taxon = s.taxon",
                                         "AND q.component = 'presence' "),
                "WHERE ", if (is_metric) "s.metric = ?" else "s.taxon = ? AND s.component = ?",
                " AND s.work_unit IN (", placeholders(length(units)), ")")
  d <- DBI::dbGetQuery(con, sql, params = c(if (is_metric) list(key) else list(key, component), as.list(units)))
  d$likely <- if (with_presence) plogis(d$presence_logit) > PRESENCE_MIN else rep(TRUE, nrow(d))
  d
}

# SHAP of one of the survey predictors at the surveys of the
# selected work units, with its value and whether the survey caught the taxon. `likely`: the survey counts in the line
# and is coloured; for density, only where P(present) at the survey's own conditions is above PRESENCE_MIN (when the
# database has that P)
get_survey_response <- function(tx, predictor, component, units) {
  x <- check_column(predictor, names(OTHER_PREDICTORS))
  with_presence <- component == "density" && "p_present" %in% DBI::dbListFields(con, "survey_shap")
  sql <- paste0("SELECT shap_", x, " AS shap, ", x, " AS x, present", if (with_presence) ", p_present",
                " FROM survey_shap WHERE taxon = ? AND component = ? ",
                "AND work_unit IN (", placeholders(length(units)), ")")
  d <- DBI::dbGetQuery(con, sql, params = c(list(tx, component), as.list(units)))
  d$likely <- if (with_presence) !is.na(d$p_present) & d$p_present > PRESENCE_MIN else rep(TRUE, nrow(d))
  d
}

# The order of the predictors in the importance plots: by their mean |SHAP| over every taxon and reach (the largest of
# the three components), the same for every taxon; computed once
feature_order_cache <- new.env()
feature_order <- function() {
  if (!is.null(feature_order_cache$order)) return(feature_order_cache$order)
  features <- shap_features()
  features <- features[features$kind != "group" & !features$feature %in% land_cover$name, ]   # classes, not weightings
  averages <- paste0("avg(abs(", features$expression, ")) AS m", seq_len(nrow(features)), collapse = ", ")
  wide <- DBI::dbGetQuery(con, paste0("SELECT component, ", averages, " FROM shap GROUP BY component"))
  size <- sapply(seq_len(nrow(features)), function(i) max(wide[[paste0("m", i)]], na.rm = TRUE))
  name <- sub("^class_", "", features$feature)
  label <- ifelse(features$kind == "predictor", labels$short_label[match(name, labels$name)], name)
  feature_order_cache$order <- unique(label[order(size)])
  feature_order_cache$order
}

# The predictor value of the sampled reaches of the selected work units, and whether the taxon was caught there
get_observed_along <- function(tx, predictor, units) {
  x <- check_column(predictor, predictor_names)
  sql <- paste0("SELECT o.observed_present > 0 AS caught, p.", x, " AS x FROM observed o ",
                "JOIN predictors p ON p.ProvReachID = o.ProvReachID WHERE o.taxon = ? AND p.work_unit IN (",
                placeholders(length(units)), ")")
  DBI::dbGetQuery(con, sql, params = c(list(tx), as.list(units)))
}

# Out-of-sample predictions of the sampled reaches (at their own surveys or at their typical survey) with the
# observed values
get_oos <- function(key, version, is_metric) {
  version <- check_column(version, c("own", "typical"))
  if (is_metric) {
    sql <- paste0("SELECT o.ProvReachID, o.predicted, b.observed FROM oos_", version, "_community o ",
                  "JOIN observed_community b ON b.ProvReachID = o.ProvReachID AND b.metric = o.metric ",
                  "WHERE o.metric = ?")
  } else {
    sql <- paste0("SELECT o.ProvReachID, o.p_present, o.density_present_median, ",
                  "b.observed_present, b.observed_density_present FROM oos_", version, " o ",
                  "JOIN observed b ON b.ProvReachID = o.ProvReachID AND b.taxon = o.taxon WHERE o.taxon = ?")
  }
  DBI::dbGetQuery(con, sql, params = list(key))
}

get_cv_metrics <- function(tx) {
  DBI::dbGetQuery(con, "SELECT * FROM cv_measures WHERE taxon IN (?, 'median of taxa', 'all taxa')",
                  params = list(tx))
}

# The predictions shown on the map, for download: every reach of the selected work units
get_download <- function(key, prediction_set, units, is_metric) {
  table <- if (is_metric) "community" else "predictions"
  filter_column <- if (is_metric) "metric" else "taxon"
  sql <- paste0("SELECT * FROM ", table, " WHERE ", filter_column, " = ? AND prediction_set = ? AND work_unit IN (",
                placeholders(length(units)), ") ORDER BY work_unit, ProvReachID")
  DBI::dbGetQuery(con, sql, params = c(list(key, prediction_set), as.list(units)))
}
