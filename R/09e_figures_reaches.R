# Step 09e: reach contributions -------------------------------------------------------------------------------------
# Examples of the predictor contributions at single reaches, chosen for the decisions the maps can support: one taxon
# (Brook Trout, a coldwater species) and the community metric of the management examples (FOCAL_METRIC), each in
# one area with four reaches:
#   A  restoration candidate   surveyed and on the poor side of the cut at every survey (the taxon never caught; the
#                              metric's observed value), on the poor side out of sample as well, habitat favourable
#                              (a positive contribution) and land cover the most negative group: the poor value can
#                              be traced to land cover. Surveyed at least twice; of
#                              these, the reach where both are largest (the largest product of the habitat
#                              contribution and the land-cover penalty)
#   B  natural limit          on the poor side, land cover favourable and habitat the most negative group;
#                              preferably surveyed like A: restoring land cover would do little here. The reach
#                              where both are largest (the product, as for A)
#   C  confirmed stronghold    surveyed at least three times and on the good side in most surveys, on the good side
#                              out of sample as well; the highest prediction
#   D  survey candidate        never surveyed, inside the area of applicability and within 5 km of a surveyed reach;
#                              the highest prediction
# The cut: P(present) = 0.5 for the taxon; for a metric, its median over the reaches of the model units, with the
# metric's good side (a lower WSATI-WT is a colder community; higher shares of coldwater and of intolerant taxa). The
# conditions of a reach are relaxed in turn, the last first, when no reach of the area meets them all; how many were
# relaxed for each reach is in the log of this step and in the examples file.
# The contributions that choose the reaches come from models that have not seen the reach (step 08: the final model
# at a reach without surveys used in the models, the fold models that held it out at a sampled reach). The bars show
# the final model, which has seen the surveys of a sampled reach: A and B are taken only where its habitat and
# land-cover groups have the signs of the contributions the reach was chosen on, so that the figure shows what the
# reach stands for.
# Under the map every reach has the same two lines (where it is and its land cover; its prediction and observations).
# For the taxon a last line says where the manuscript has more about A: the land cover behind its prediction and the
# contributions it was chosen on (both in the log of this step), and the candidates table when A is among its rows.
# Contributions shown (the bars): SHAP of the final model (step 08) for the taxon, presence and density given
# presence, from the taxon's base value; Shapley values of the metric of the expected community (step 08, part 4) for
# a metric, from the reference community (every taxon at its base value). All at the typical survey in the SHAP year.
# Beside the bars of each reach, a side panel: the response to each landscape predictor (its mean contribution over
# all reaches of the model units in bins of the predictor, as in the response figures; for density given presence,
# over the reaches with P(present) above PRESENCE_THRESHOLD), from low to high on the predictor's scale, each curve
# scaled to its own range, with the reach's value as a line.
# Out-of-sample values: the evaluation partition of the main accuracy figures (step 06).
# Writes: outputs/figures/ (one figure per taxon or metric), outputs/tables/ (the best candidates of each kind over
#   the model units; reach_examples.csv, the reaches of the figures), rows of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
source(file.path("R", "map_functions.R"))
start_log("09e_figures_reaches")
figure_index <- list()

REACH_TAXON <- "Brook Trout"                    # manuscript name
GOOD_SIDE <- c(sati_density = -1, coldwater_density = 1, intolerant_density = 1)   # +1: higher values are better
REACH_METRICS <- GOOD_SIDE[FOCAL_METRIC]
# The area: the rectangle around the sampled reaches of the quaternary watersheds near 02HG-01 (Lake Scugog - Scugog
# River), with every reach inside it. It holds many reaches surveyed repeatedly, from cold headwaters with Brook
# Trout to the streams of farmed and urban catchments
AREA_CENTRE <- "02HG-01"
AREA_KM <- 20                     # the watersheds whose sampled reaches centre within this distance of the centre's
MIN_SURVEYS <- 3                  # C: surveys behind a confirmed stronghold
MIN_SURVEYS_POOR <- 2             # A and B: surveys behind an observed poor side
NEAR_KM <- 5                      # D: at most this far from a surveyed reach
N_CANDIDATES <- 20                # candidates of each kind in the table
# the last line under the map: where the manuscript says more about A (this section, and the candidates table)
A_DETAILS_SECTION <- "Reach contributions (Results)"
MAP_MARGIN_M <- 2000
LABEL_OFFSET <- 0.045             # a reach's letter stands this far beside its point (share of the map's width)
GROUP_COLOURS <- c(`Habitat (AEC)` = "#1b9e77", `Land cover (OLCC)` = "#d95f02", Survey = "#666666")
BLOCKS <- c(`Habitat (AEC)` = "Habitat", `Land cover (OLCC)` = "Land cover", Survey = "Survey")
KINDS <- c(A = "restoration candidate: land cover limits", B = "natural limit: habitat limits",
           C = "confirmed stronghold", D = "survey candidate: not surveyed")
KINDS_SHORT <- c(A = "restoration\ncandidate", B = "natural\nlimit", C = "confirmed\nstronghold",
                 D = "survey\ncandidate")
# The side panels: 34% of the width of a reach, the bars 66%, with a narrow gap
SIDE_WIDTH <- 34 / 66
SIDE_TRIM <- c(0.005, 0.995)      # a predictor runs between these quantiles of the reaches of the model units
SIDE_HALF_ROW <- 0.42             # the largest mean contribution of a curve: this far from its centre line (rows)
SIDE_EXPAND <- 0.09               # space at both ends of a curve, so that a value at the edge stands clear
GAP_PT <- 9                       # between the reaches
INNER_GAP_PT <- 1.5               # between the bars of a reach and its side panel, on each side
WEIGHTING_COLOURS <- c(habitat = "#1b9e77", HAiFLS = "#d95f02", iFLO = "#7570b3")
WEIGHTING_LABELS <- c(HAiFLS = "Land cover upstream (HAiFLS)", iFLO = "Land cover nearby (iFLO)")

model_table <- read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1)
taxa <- sort(unique(model_table$taxon))
taxon_code <- taxa[display_taxon(taxa) == REACH_TAXON]
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1) %>%
  filter(!is.na(LDI_HAiFLS_mean), in_model)
applicability <- read_csv(path_int("predictions", "applicability.csv"), show_col_types = FALSE, num_threads = 1)
observed <- read_csv(path_int("evaluation", "observed_reaches.csv"), show_col_types = FALSE)
observed_community <- read_csv(path_int("evaluation", "observed_community.csv"), show_col_types = FALSE)
oos <- read_csv(path_int("evaluation", paste0("oos_", EVALUATION_SHOWN, "_typical.csv")), show_col_types = FALSE)
oos_community <- read_csv(path_int("evaluation", paste0("oos_", EVALUATION_SHOWN, "_typical_community.csv")),
                          show_col_types = FALSE)
folds <- read_csv(path_int("model", "folds.csv"), show_col_types = FALSE)
sampled_ids <- unique(model_table$ProvReachID)
# The contributions at the sampled reaches from the fold models that held them out (step 08): the taxon's presence,
# and the metrics
held_out <- read_csv(path_int("shap", "held_out", "taxa.csv.gz"), show_col_types = FALSE, num_threads = 1)
held_out <- add_shap_sums(held_out[held_out$taxon == taxon_code & held_out$component == "presence", ])
held_out_community <- read_csv(path_int("shap", "held_out", "community.csv.gz"), show_col_types = FALSE,
                               num_threads = 1)
held_out_community <- add_shap_sums(held_out_community[held_out_community$metric %in% names(REACH_METRICS), ])
# "limited" or "extensive" land cover: against the surveys the models were fitted to (one row per survey)
survey_reach <- distinct(model_table, SampleEventID, ProvReachID)$ProvReachID
land_cover_reference <- cover_reference(reaches[match(survey_reach, reaches$ProvReachID), ])
layers <- read_map_layers(reaches, applicability, sampled_ids)
# the test windows lie elsewhere: there, the area is around the most sampled watershed of the windows
if (pub_test) AREA_CENTRE <- names(which.max(table(folds$quaternary)))

# The SHAP of the taxon and of the metrics at every reach of the model units, with the group and class sums
taxon_shap <- list()
metric_shap <- list()
for (unit in unique(reaches$work_unit)) {
  shap <- read_csv(path_int("shap", "all", paste0(unit, ".csv.gz")), show_col_types = FALSE, num_threads = 1)
  taxon_shap[[unit]] <- shap[shap$taxon == taxon_code & shap$ProvReachID %in% reaches$ProvReachID, ]
  community <- read_csv(path_int("shap", "community", paste0(unit, ".csv.gz")), show_col_types = FALSE,
                        num_threads = 1)
  metric_shap[[unit]] <- community[community$metric %in% names(REACH_METRICS) &
                                     community$ProvReachID %in% reaches$ProvReachID, ]
}
taxon_shap <- add_shap_sums(bind_rows(taxon_shap))
metric_shap <- add_shap_sums(bind_rows(metric_shap))
predictor_columns <- setdiff(grep("^shap_", names(taxon_shap), value = TRUE), "shap_base")
predictor_columns <- predictor_columns[!grepl("^shap_(class|group)_", predictor_columns)]
# the bars start from the taxon's base value (its mean prediction), or for a metric from the reference community
# (every taxon at its base value): the same at every reach
taxon_shap$start <- taxon_shap$shap_base
taxon_shap$model_value <- taxon_shap$shap_base + rowSums(as.matrix(taxon_shap[, predictor_columns]))
metric_shap$start <- metric_shap$baseline
metric_shap$model_value <- metric_shap$value

# ---- The area -----------------------------------------------------------------------------------------------------
centres <- folds %>%
  group_by(quaternary) %>%
  summarise(x = mean(x), y = mean(y), .groups = "drop")
centre <- centres[centres$quaternary == AREA_CENTRE, ]
if (nrow(centre) == 0) stop("no sampled reaches in watershed ", AREA_CENTRE)
watersheds <- centres$quaternary[sqrt((centres$x - centre$x)^2 + (centres$y - centre$y)^2) <= 1000 * AREA_KM]
area_sampled <- folds[folds$quaternary %in% watersheds, ]
area_box <- st_bbox(c(xmin = min(area_sampled$x) - MAP_MARGIN_M, ymin = min(area_sampled$y) - MAP_MARGIN_M,
                      xmax = max(area_sampled$x) + MAP_MARGIN_M, ymax = max(area_sampled$y) + MAP_MARGIN_M),
                    crs = st_crs(layers$streams))
in_area <- reaches$x >= area_box[["xmin"]] & reaches$x <= area_box[["xmax"]] &
  reaches$y >= area_box[["ymin"]] & reaches$y <= area_box[["ymax"]]
area_reaches <- reaches$ProvReachID[in_area]
area_streams <- suppressWarnings(st_crop(layers$streams[layers$streams$ProvReachID %in% area_reaches, ], area_box))
area_base <- basemap_layer(area_box)
area_points <- folds[folds$ProvReachID %in% area_reaches, ]
log_msg(length(watersheds), " quaternary watersheds, ", length(area_reaches), " reaches, ", nrow(area_points),
        " of them surveyed")

# The reach of `rows` that meets the most conditions (logical vectors in order of priority; the last is dropped
# first), the one with the smallest `order_by` (a reach without a value comes after those that have one); with the
# number of conditions dropped
pick <- function(rows, conditions, order_by) {
  for (kept in rev(seq_len(length(conditions) + 1) - 1)) {
    meets <- rep(TRUE, nrow(rows))
    for (condition in conditions[seq_len(kept)]) meets <- meets & condition %in% TRUE
    if (any(meets)) {
      return(tibble(ProvReachID = rows$ProvReachID[meets][order(order_by[meets])[1]],
                    relaxed = length(conditions) - kept))
    }
  }
  tibble(ProvReachID = NA_character_, relaxed = length(conditions))
}

# The land cover of a reach in the five parts (the parts and their wording: functions.R): each part's upstream share
# (HAiFLS), whether the reach has limited or extensive cover of it, and its contribution (both weightings summed),
# oriented so that + is better (side: +1, or -1 for a metric whose lower values are better)
land_cover_parts <- function(shap_row, reach_row, side = 1) {
  contribution <- sapply(LAND_COVER_PARTS, function(classes) {
    columns <- c(paste0("shap_nr_", classes, "_HAiFLS_prop"), paste0("shap_nr_", classes, "_iFLO_prop"))
    side * sum(unlist(shap_row[columns]))
  })
  tibble(part = names(LAND_COVER_PARTS), share = sapply(names(LAND_COVER_PARTS), part_share, rows = reach_row,
                                                        weighting = "HAiFLS"),
         level = cover_levels(reach_row, land_cover_reference)[1, ], contribution = contribution,
         human = names(LAND_COVER_PARTS) %in% HUMAN_PARTS)
}

percent <- function(share) ifelse(share < 0.005, "<1%", paste0(round(100 * share), "%"))
# A value as the texts show it, with the same number of digits at every reach: a probability with two decimals (one
# below 0.5 never reads 0.5), a metric with three significant digits and its unit; a catchment area with two
# significant digits
shown_value <- function(v, is_probability, unit_label) {
  if (is_probability) {
    rounded <- if (v < 0.5) min(round(v, 2), 0.49) else round(v, 2)
    return(paste0("P(present) ", sprintf("%.2f", rounded)))
  }
  paste(sub("\\.$", "", formatC(signif(v, 3), digits = 3, format = "fg", flag = "#")), unit_label)
}
shown_area <- function(km2) format(signif(km2, 2), nsmall = if (km2 < 10) 1 else 0)

# The land cover that lowers a reach, in words: the one or two parts that lower it most (the second only if at least
# a quarter of the first), each as limited or extensive cover with its upstream share, and the main human land use
# when it is not one of them: "limited wetland (5%) and forest (12%) cover in an agriculture-dominated (78%)
# catchment". Empty when no part lowers the reach.
land_cover_story <- function(parts) {
  limiting <- parts[parts$contribution < 0, ]
  limiting <- limiting[order(limiting$contribution), ]
  if (nrow(limiting) == 0) return("")
  limiting <- head(limiting[limiting$contribution <= limiting$contribution[1] / 4, ], 2)
  story <- character(0)
  for (level in c("limited", "extensive")) {
    rows <- limiting[limiting$level == level, ]
    if (nrow(rows) == 0) next
    named <- paste0(PART_ADJECTIVES[rows$part], " (", percent(rows$share), ")", collapse = " and ")
    story <- c(story, paste(level, named, "cover"))
  }
  story <- paste(story, collapse = " and ")
  # the model gives reaches with little of a human land use a lower value: a pattern of the surveys
  if (any(limiting$human & limiting$level == "limited")) {
    story <- paste(story, "(the limited human land use: a pattern of the surveys, not an effect of what is missing)")
  }
  human <- parts[parts$human, ]
  main <- human[which.max(human$share), ]
  if (!main$part %in% limiting$part) {
    use <- if (main$part == "urban land") "urban" else main$part
    if (main$share >= 0.5) {
      story <- paste0(story, " in an ", use, "-dominated (", percent(main$share), ") catchment")
    } else if (main$share >= 0.2) {
      story <- paste0(story, " in a catchment with ", percent(main$share), " ", main$part)
    }
  }
  story
}

# The land cover of a reach as shares of the parts (open water only where there is some)
land_cover_text <- function(parts) {
  shown <- parts[parts$part != "open water" | parts$share >= 0.01, ]
  paste0(shown$part, " ", percent(shown$share), collapse = ", ")
}

# ---- One table per target: a row per reach of the model units, on the target's good side ---------------------------
# score: the model value (logit P for the taxon, the metric itself), cut and contributions oriented so that higher
# is better; value: the value shown (P(present), the metric)
targets <- list()
presence <- taxon_shap[taxon_shap$component == "presence", ]
# the reaches where the taxon is likely enough to be present for its density response (as in the response figures)
likely_reaches <- presence$ProvReachID[plogis(presence$model_value) > PRESENCE_THRESHOLD]
taxon_observed <- observed[observed$taxon == taxon_code, ]
taxon_oos <- oos[oos$taxon == taxon_code, ]
# The group contributions of the rows of a SHAP table from models that have not seen the reach: the table's own (the
# final model) at a reach without surveys used in the models, the held-out mean at a sampled reach
unseen_groups <- function(shap_rows, held_out_rows) {
  at_held_out <- match(shap_rows$ProvReachID, held_out_rows$ProvReachID)
  groups <- list()
  for (group in names(BLOCKS)) {
    column <- paste0("shap_group_", group)
    groups[[group]] <- ifelse(is.na(at_held_out), shap_rows[[column]], held_out_rows[[column]][at_held_out])
  }
  groups
}
unseen <- unseen_groups(presence, held_out)
targets[[REACH_TAXON]] <- tibble(
  ProvReachID = presence$ProvReachID, score = presence$model_value, value = plogis(presence$model_value),
  habitat = unseen[["Habitat (AEC)"]], land_cover = unseen[["Land cover (OLCC)"]], survey = unseen[["Survey"]],
  oos_score = qlogis(pmin(pmax(taxon_oos$p_present[match(presence$ProvReachID, taxon_oos$ProvReachID)], 1e-4),
                          1 - 1e-4)),
  surveys = taxon_observed$surveys[match(presence$ProvReachID, taxon_observed$ProvReachID)],
  observed_value = taxon_observed$observed_present[match(presence$ProvReachID, taxon_observed$ProvReachID)]) %>%
  mutate(cut = 0, observed_poor = observed_value == 0, observed_good = observed_value >= 0.5,
         # the groups as the bars show them (the final model)
         shown_habitat = presence[["shap_group_Habitat (AEC)"]],
         shown_land_cover = presence[["shap_group_Land cover (OLCC)"]])
for (metric in names(REACH_METRICS)) {
  side <- REACH_METRICS[[metric]]
  rows <- metric_shap[metric_shap$metric == metric, ]
  metric_observed <- observed_community[observed_community$metric == metric, ]
  metric_oos <- oos_community[oos_community$metric == metric, ]
  cut <- side * median(rows$value, na.rm = TRUE)
  observed_score <- side * metric_observed$observed[match(rows$ProvReachID, metric_observed$ProvReachID)]
  unseen <- unseen_groups(rows, held_out_community[held_out_community$metric == metric, ])
  targets[[metric]] <- tibble(
    ProvReachID = rows$ProvReachID, score = side * rows$value, value = rows$value,
    habitat = side * unseen[["Habitat (AEC)"]], land_cover = side * unseen[["Land cover (OLCC)"]],
    survey = side * unseen[["Survey"]],
    oos_score = side * metric_oos$predicted[match(rows$ProvReachID, metric_oos$ProvReachID)],
    surveys = metric_observed$surveys[match(rows$ProvReachID, metric_observed$ProvReachID)],
    observed_value = metric_observed$observed[match(rows$ProvReachID, metric_observed$ProvReachID)],
    cut = cut, observed_poor = observed_score < cut, observed_good = observed_score >= cut) %>%
    # the groups as the bars show them (the final model)
    mutate(shown_habitat = side * rows[["shap_group_Habitat (AEC)"]],
           shown_land_cover = side * rows[["shap_group_Land cover (OLCC)"]])
}
for (name in names(targets)) {
  targets[[name]] <- targets[[name]] %>%
    left_join(select(reaches, ProvReachID, work_unit, x, y, hb_UCA, hb_Temperature, nr_UrbanDeveloped_HAiFLS_prop,
                     nr_MixedAgriculture_HAiFLS_prop), by = "ProvReachID") %>%
    left_join(select(applicability, ProvReachID, in_aoa, nearest_sample_km), by = "ProvReachID") %>%
    mutate(sampled = ProvReachID %in% sampled_ids, surveys = coalesce(surveys, 0L))
}

# ---- The conditions of each kind ------------------------------------------------------------------------------------
# For the reaches `t` of a target: the conditions in order of priority, and the ordering
kind_conditions <- function(t, kind) {
  poor <- t$score < t$cut
  good <- t$score >= t$cut
  if (kind == "A") {
    # habitat positive and land cover negative: the product is negative, most negative where both are large
    return(list(conditions = list(t$sampled & t$observed_poor, poor, t$habitat > 0,
                                  t$land_cover < 0 & t$land_cover < t$survey,
                                  t$shown_habitat > 0 & t$shown_land_cover < 0, t$surveys >= MIN_SURVEYS_POOR,
                                  t$oos_score < t$cut),
                order_by = t$habitat * t$land_cover))
  }
  if (kind == "B") {
    # land cover positive and habitat negative: the product is negative, most negative where both are large
    return(list(conditions = list(poor, t$land_cover > 0, t$habitat < 0 & t$habitat < t$survey,
                                  t$shown_habitat < 0 & t$shown_land_cover > 0,
                                  t$sampled & t$observed_poor, t$surveys >= MIN_SURVEYS_POOR, t$oos_score < t$cut),
                order_by = t$habitat * t$land_cover))
  }
  if (kind == "C") {
    return(list(conditions = list(t$sampled & t$observed_good, good, t$surveys >= MIN_SURVEYS, t$oos_score >= t$cut),
                order_by = -t$score))
  }
  list(conditions = list(!t$sampled, good, t$in_aoa, t$nearest_sample_km <= NEAR_KM), order_by = -t$score)
}

# ---- Candidates over the model units: every condition met ----------------------------------------------------------
# the targets by the names the manuscript uses
target_names <- setNames(names(targets), names(targets))
for (metric in names(REACH_METRICS)) {
  target_names[[metric]] <- community_lookup$family[community_lookup$metric == metric]
}
candidates <- list()
for (name in names(targets)) {
  t <- targets[[name]]
  meeting <- character(0)
  for (kind in names(KINDS)) {
    k <- kind_conditions(t, kind)
    meets <- rep(TRUE, nrow(t))
    for (condition in k$conditions) meets <- meets & condition %in% TRUE
    meeting <- c(meeting, paste(kind, sum(meets)))
    best <- t[meets, ][order(k$order_by[meets]), ] %>% head(N_CANDIDATES)
    candidates[[paste(name, kind)]] <- best %>%
      mutate(target = target_names[[name]], kind = paste(kind, KINDS[[kind]]), rank = row_number(), .before = 1)
  }
  log_msg(target_names[[name]], ": reaches of the model units that meet every condition of a kind: ",
          paste(meeting, collapse = ", "), " (the table holds the first ", N_CANDIDATES, " of each)")
}
candidates <- bind_rows(candidates) %>%
  transmute(target, kind, rank, ProvReachID, work_unit, catchment_km2 = signif(hb_UCA, 3),
            temperature_c = round(hb_Temperature, 1), urban_pct = round(100 * nr_UrbanDeveloped_HAiFLS_prop),
            agriculture_pct = round(100 * nr_MixedAgriculture_HAiFLS_prop), predicted = signif(value, 3),
            surveys, observed = signif(observed_value, 3), habitat = signif(habitat, 3),
            land_cover = signif(land_cover, 3), survey = signif(survey, 3),
            nearest_survey_km = round(nearest_sample_km, 1), in_aoa)
write_csv(candidates, table_file("table_reach_candidates"))
log_msg("candidates: ", paste(names(table(candidates$target)), table(candidates$target), collapse = ", "))

# ---- One figure per target ----------------------------------------------------------------------------------------
habitat_columns <- paste0("shap_", names(HABITAT_FIELDS))
class_columns <- paste0("shap_class_", land_cover_classes)
group_columns <- paste0("shap_group_", names(BLOCKS))
# the rows of each block, top to bottom, with their position in the block (1 at the bottom, as the discrete scale
# places them); and the landscape predictor of each side-panel row (land cover: both weightings in the row of a class)
block_labels <- list(Groups = names(BLOCKS), Habitat = short_label(names(HABITAT_FIELDS)),
                     `Land cover` = land_cover_classes)
label_levels <- rev(unlist(block_labels, use.names = FALSE))
row_positions <- list()
for (block in names(block_labels)) {
  labels_in_block <- block_labels[[block]]
  row_positions[[block]] <- tibble(block = block, label = labels_in_block, pos = rev(seq_along(labels_in_block)))
}
row_positions <- bind_rows(row_positions)
side_predictors <- bind_rows(
  tibble(predictor = names(HABITAT_FIELDS), block = "Habitat", label = short_label(names(HABITAT_FIELDS)),
         weighting = "habitat"),
  tibble(predictor = land_cover_labels$name, block = "Land cover", label = land_cover_labels$short_label,
         weighting = land_cover_labels$weighting)) %>%
  left_join(row_positions, by = c("block", "label"))
row_positions$label <- factor(row_positions$label, levels = label_levels)
row_positions$block <- factor(row_positions$block, levels = names(block_labels))
side_predictors$block <- factor(side_predictors$block, levels = names(block_labels))
side_centres <- distinct(side_predictors, block, label, pos)

examples <- list()
for (name in names(targets)) {
  is_taxon <- name == REACH_TAXON
  t <- targets[[name]]
  area_t <- t[t$ProvReachID %in% area_reaches, ]
  unit_label <- if (is_taxon) "" else community_lookup$unit[community_lookup$metric == name]
  title <- target_names[[name]]

  # the four reaches, each in turn excluded from the later ones
  chosen <- list()
  for (kind in names(KINDS)) {
    k <- kind_conditions(area_t, kind)
    taken <- area_t$ProvReachID %in% unlist(lapply(chosen, function(x) x$ProvReachID))
    rows <- area_t[!taken, ]
    chosen[[kind]] <- pick(rows, lapply(k$conditions, function(x) x[!taken]), k$order_by[!taken])
  }
  chosen <- bind_rows(chosen) %>%
    mutate(letter = names(KINDS), why = KINDS, title = paste0(letter, "  ", KINDS_SHORT)) %>%
    filter(!is.na(ProvReachID)) %>%
    left_join(t, by = "ProvReachID")
  # the land cover of each reach in parts, with its contributions to what the reaches were chosen on (presence; the
  # metric); for the text of the manuscript, the log names the land cover that lowers A most
  side <- if (is_taxon) 1 else REACH_METRICS[[name]]
  reach_parts <- list()
  for (i in seq_len(nrow(chosen))) {
    shap_row <- if (is_taxon) {
      taxon_shap[taxon_shap$ProvReachID == chosen$ProvReachID[i] & taxon_shap$component == "presence", ]
    } else {
      metric_shap[metric_shap$ProvReachID == chosen$ProvReachID[i] & metric_shap$metric == name, ]
    }
    reach_parts[[i]] <- land_cover_parts(shap_row, reaches[reaches$ProvReachID == chosen$ProvReachID[i], ], side)
  }
  a_story <- ""
  is_a <- which(chosen$letter == "A")
  if (length(is_a) == 1) a_story <- land_cover_story(reach_parts[[is_a]])
  log_msg(name, ": ", paste0(chosen$letter, " ", chosen$ProvReachID, " (", chosen$relaxed, " relaxed)",
                             collapse = ", "), "; A: ", a_story)
  examples[[name]] <- tibble(target = target_names[[name]], letter = chosen$letter, kind = chosen$why,
                             ProvReachID = chosen$ProvReachID, relaxed = chosen$relaxed)

  # A of the taxon, for the text of the manuscript: the contributions it was chosen on
  if (is_taxon && length(is_a) == 1) {
    log_msg(name, ": A, from the models that have not seen its surveys: habitat ",
            sprintf("%+.2f", chosen$habitat[is_a]), ", land cover ", sprintf("%+.2f", chosen$land_cover[is_a]),
            " (logit)")
  }

  # the text under the map: the same two lines for every reach
  captions <- character(0)
  for (i in seq_len(nrow(chosen))) {
    r <- chosen[i, ]
    text <- paste0(r$letter, "  ", r$why, ": reach ", r$ProvReachID, ", ", shown_area(r$hb_UCA),
                   " km², ", sprintf("%.1f", r$hb_Temperature), " °C; ", land_cover_text(reach_parts[[i]]),
                   "\n     Predicted ", shown_value(r$value, is_taxon, unit_label), ".")
    if (r$sampled) {
      oos_value <- if (is_taxon) plogis(r$oos_score) else r$oos_score * REACH_METRICS[[name]]
      text <- paste0(text, " Out of sample ", shown_value(oos_value, is_taxon, unit_label), ".")
      observed_text <- if (is_taxon) {
        if (r$observed_value == 0) "never caught" else paste0("caught in ", round(100 * r$observed_value), "%")
      } else {
        shown_value(r$observed_value, FALSE, unit_label)
      }
      text <- paste0(text, " Observed: ", observed_text, " (", r$surveys,
                     if (r$surveys == 1) " survey)." else " surveys).")
    } else {
      text <- paste0(text, " Not surveyed; ", round(r$nearest_sample_km, 1), " km from the nearest surveyed reach, ",
                     if (isTRUE(r$in_aoa)) "inside" else "outside", " the area of applicability.")
    }
    captions[i] <- text
  }
  # and, for the taxon, where more is said about A: the section, and the candidates table when A is among its rows
  if (is_taxon && "A" %in% chosen$letter) {
    pointer <- paste0("More on A (its land cover): ", A_DETAILS_SECTION)
    listed <- candidates$ProvReachID[candidates$target == title & substr(candidates$kind, 1, 1) == "A"]
    if (chosen$ProvReachID[chosen$letter == "A"] %in% listed) {
      table_number <- figure_numbers$number[figure_numbers$pattern == "^table_reach_candidates$"]
      pointer <- paste0(pointer, " and ", sub("^Table", "Table ", table_number))
    }
    captions <- c(captions, paste0(pointer, "."))
  }

  # the bars of each reach: the groups, the habitat predictors and the land-cover classes (both weightings summed)
  shap_rows <- if (is_taxon) taxon_shap else metric_shap[metric_shap$metric == name, ]
  components <- if (is_taxon) COMPONENTS else "metric"
  bars <- list()
  totals <- list()
  for (i in seq_len(nrow(chosen))) {
    for (component in components) {
      row <- shap_rows[shap_rows$ProvReachID == chosen$ProvReachID[i], ]
      if (is_taxon) row <- row[row$component == component, ]
      bars[[paste(i, component)]] <- bind_rows(
        tibble(block = "Groups", label = names(BLOCKS), group = names(BLOCKS), shap = unlist(row[group_columns])),
        tibble(block = "Habitat", label = short_label(names(HABITAT_FIELDS)), group = "Habitat (AEC)",
               shap = unlist(row[habitat_columns])),
        tibble(block = "Land cover", label = land_cover_classes, group = "Land cover (OLCC)",
               shap = unlist(row[class_columns]))) %>%
        mutate(reach = chosen$title[i], component = component, start = row$start, value = chosen$value[i])
      totals[[paste(i, component)]] <- tibble(reach = chosen$title[i], component = component, start = row$start,
                                              model_value = row$model_value)
    }
  }
  # every row is kept (a contribution of 0 as an empty row), so that the bars and the side panels share their rows
  bars <- bind_rows(bars)
  bars$shap[is.na(bars$shap)] <- 0
  totals <- bind_rows(totals)
  # density bars are faint where the taxon is unlikely to be present (P(present) < 0.5): they matter less there
  bars$opacity <- ifelse(bars$component == "density" & bars$value < 0.5, 0.3, 1)
  bars$label <- factor(bars$label, levels = label_levels)
  bars$block <- factor(bars$block, levels = names(block_labels))
  bars$reach <- factor(bars$reach, levels = chosen$title)
  totals$reach <- factor(totals$reach, levels = chosen$title)

  # the side panels: the response to each landscape predictor, its mean contribution over all reaches of the model
  # units in bins of the predictor (as in the response figures; density over the likely reaches), from low (0) to
  # high (1) between the SIDE_TRIM quantiles of the reaches on the predictor's scale, each curve scaled to its own
  # range; and the reaches' values
  curves <- list()
  marks <- list()
  for (i in seq_len(nrow(side_predictors))) {
    predictor <- side_predictors$predictor[i]
    scale_type <- display_scale(predictor)
    to_shown <- if (scale_type == "percent") 100 else 1
    shown_values <- to_shown_scale(to_shown * reaches[[predictor]], scale_type)
    limits <- quantile(shown_values[is.finite(shown_values)], SIDE_TRIM, names = FALSE)
    for (component in components) {
      component_shap <- if (is_taxon) shap_rows[shap_rows$component == component, ] else shap_rows
      if (is_taxon && component == "density") {
        component_shap <- component_shap[component_shap$ProvReachID %in% likely_reaches, ]
      }
      d <- tibble(component = component,
                  x = to_shown * reaches[[predictor]][match(component_shap$ProvReachID, reaches$ProvReachID)],
                  shap = component_shap[[paste0("shap_", predictor)]])
      means <- binned_means(filter(d, !is.na(x), !is.na(shap)), "component", scale_type)
      means$position <- (to_shown_scale(means$x, scale_type) - limits[1]) / diff(limits)
      means <- means[means$position >= 0 & means$position <= 1, ]
      if (nrow(means) == 0) next
      curve <- side_predictors[rep(i, nrow(means)), ]
      curve$component <- component
      curve$position <- means$position
      curve$height <- SIDE_HALF_ROW * means$shap / max(abs(means$shap), 1e-12)
      curves[[paste(i, component)]] <- curve
    }
    value <- to_shown_scale(to_shown * reaches[[predictor]][match(chosen$ProvReachID, reaches$ProvReachID)],
                            scale_type)
    mark <- side_predictors[rep(i, nrow(chosen)), ]
    mark$reach <- chosen$title
    mark$position <- pmin(1, pmax(0, (value - limits[1]) / diff(limits)))
    marks[[i]] <- mark
  }
  curves <- bind_rows(curves)
  marks <- bind_rows(marks)

  # one row of plots per component: for each reach its bars and, beside them, its side panel. The solid line is the
  # cut (P(present) = 0.5; the metric's median). Taxon: bottom axes the model scale, top axes the same
  # back-transformed. The bars of the reaches share their axis.
  metric_cut <- REACH_METRICS[name] * t$cut[1]
  row_titles <- c(presence = "Presence: logit P (bottom axes), P(present) (top axes)",
                  density = "Density given presence: log mean (bottom axes), fish/m² (top axes)",
                  metric = paste0(title, " (", unit_label, ")"))
  top_axes <- list(
    presence = sec_axis(transform = ~ plogis(.), breaks = c(0.05, 0.5, 0.95), labels = plain_number),
    density = sec_axis(transform = ~ exp(.) / 100, breaks = scales::breaks_log(n = 4), labels = plain_number),
    metric = waiver())
  plot_rows <- list()
  for (component in components) {
    component_bars <- bars[bars$component == component, ]
    component_totals <- totals[totals$component == component, ]
    x_range <- range(c(component_bars$start, component_bars$start + component_bars$shap,
                       component_totals$model_value, if (component == "presence") 0,
                       if (component == "metric") metric_cut))
    with_strips <- component == components[1]
    pieces <- list()
    for (i in seq_len(nrow(chosen))) {
      is_first <- i == 1
      is_last <- i == nrow(chosen)
      reach_bars <- component_bars[component_bars$reach == chosen$title[i], ]
      reach_total <- component_totals[component_totals$reach == chosen$title[i], ]
      p <- ggplot(reach_bars, aes(start, label))
      if (component == "presence") p <- p + geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4)
      if (component == "metric") p <- p + geom_vline(xintercept = metric_cut, colour = "grey40", linewidth = 0.4)
      p <- p +
        geom_vline(data = reach_total, aes(xintercept = start), linetype = "dashed", colour = "grey50",
                   linewidth = 0.25) +
        geom_segment(aes(xend = start + shap, yend = label, colour = group, alpha = opacity), linewidth = 1.8,
                     lineend = "butt") +
        geom_vline(data = reach_total, aes(xintercept = model_value), linetype = "dotted", colour = "#2166ac",
                   linewidth = 0.9) +
        scale_alpha_identity() +
        scale_colour_manual(values = GROUP_COLOURS, name = NULL) +
        scale_x_continuous(limits = x_range, sec.axis = top_axes[[component]]) +
        scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
        facet_grid(block ~ reach, scales = "free_y", space = "free_y") +
        labs(title = if (is_first) row_titles[[component]] else NULL, x = NULL, y = NULL) +
        theme(legend.position = "bottom", panel.grid.major.y = element_blank(), strip.text.y = element_blank(),
              strip.background.y = element_blank(), plot.title = element_text(size = 8, face = "bold"),
              plot.title.position = "plot", strip.placement = "outside",
              plot.margin = margin(5.5, INNER_GAP_PT, 5.5, if (is_first) 5.5 else GAP_PT))
      if (!is_first) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
      if (!with_strips) p <- p + theme(strip.text.x = element_blank(), strip.background.x = element_blank())

      # the side panel, under a blank strip as tall as the reach's title
      blank_title <- paste(rep(" ", length(strsplit(chosen$title[i], "\n")[[1]])), collapse = "\n")
      side_rows <- mutate(row_positions, top = blank_title)
      side_lines <- mutate(side_centres, top = blank_title)
      side_curves <- mutate(curves[curves$component == component, ], top = blank_title)
      side_marks <- mutate(marks[marks$reach == chosen$title[i], ], top = blank_title)
      p_side <- ggplot() +
        geom_blank(data = side_rows, aes(x = 0.5, y = label)) +
        geom_segment(data = side_lines, aes(x = 0, xend = 1, y = pos, yend = pos), colour = "grey65",
                     linewidth = 0.25) +
        geom_line(data = side_curves, aes(position, pos + height, group = predictor, colour = weighting),
                  linewidth = 0.45) +
        geom_segment(data = side_marks, aes(x = position, xend = position, y = pos - SIDE_HALF_ROW - 0.04,
                                            yend = pos + SIDE_HALF_ROW + 0.04, colour = weighting),
                     linewidth = 0.35) +
        scale_colour_manual(values = WEIGHTING_COLOURS, breaks = names(WEIGHTING_LABELS), labels = WEIGHTING_LABELS,
                            name = NULL) +
        scale_x_continuous(limits = c(0, 1), expand = expansion(add = SIDE_EXPAND)) +
        scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
        facet_grid(block ~ top, scales = "free_y", space = "free_y") +
        labs(x = "low  →  high", y = NULL) +
        theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
              axis.title.x = element_text(size = 6.5, colour = "grey30"), strip.text.y = element_text(angle = 0),
              strip.placement = "outside", legend.position = "bottom",
              plot.margin = margin(5.5, if (is_last) 5.5 else 0, 5.5, INNER_GAP_PT))
      if (!is_last) p_side <- p_side + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
      if (!with_strips) {
        p_side <- p_side + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
      }
      pieces <- c(pieces, list(p, p_side))
    }
    plot_rows[[component]] <- wrap_plots(pieces, nrow = 1, widths = rep(c(1, SIDE_WIDTH), nrow(chosen)))
  }
  p_bars <- wrap_plots(plot_rows, ncol = 1, guides = "collect") &
    theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))

  # the map: the value shown at every reach of the area, the surveyed reaches as points, the chosen reaches with
  # their letters beside them (towards the middle of the map where a reach lies near its right or its upper or lower
  # edge)
  area_streams$value <- t$value[match(area_streams$ProvReachID, t$ProvReachID)]
  offset <- LABEL_OFFSET * (area_box[["xmax"]] - area_box[["xmin"]])
  chosen$label_x <- chosen$x + ifelse(chosen$x > area_box[["xmax"]] - 2 * offset, -offset, offset)
  chosen$label_y <- pmin(pmax(chosen$y, area_box[["ymin"]] + offset), area_box[["ymax"]] - offset)
  colour_scale <- if (is_taxon) {
    scale_colour_viridis_c(limits = c(0, 1), name = "P(present), final model", na.value = "grey85")
  } else {
    scale_colour_viridis_c(name = paste0(title, " (", unit_label, "), final model"), na.value = "grey85",
                           direction = REACH_METRICS[[name]])
  }
  p_map <- ggplot() +
    area_base +
    geom_sf(data = area_streams, aes(colour = value, linewidth = width)) +
    geom_point(data = area_points, aes(x, y), shape = 21, size = 0.7, fill = "white", colour = "black",
               stroke = 0.2) +
    geom_point(data = chosen, aes(x, y), shape = 21, size = 1.6, fill = "red", colour = "black", stroke = 0.3) +
    geom_label(data = chosen, aes(label_x, label_y, label = letter), size = 3.4, fontface = "bold",
               fill = alpha("white", 0.75), label.padding = unit(0.15, "lines")) +
    colour_scale +
    scale_linewidth_identity() +
    coord_sf(xlim = area_box[c("xmin", "xmax")], ylim = area_box[c("ymin", "ymax")], expand = FALSE, datum = NA) +
    labs(title = title, caption = paste(captions, collapse = "\n")) +
    theme_void(base_size = 8) +
    theme(legend.position = "bottom", legend.title.position = "top", legend.key.width = unit(0.9, "cm"),
          legend.key.height = unit(0.25, "cm"), plot.caption = element_text(hjust = 0, size = 7),
          plot.background = element_rect(fill = "white", colour = NA))

  # a full page: the map on top, the reaches below
  scale_note <- if (is_taxon) {
    "Bottom axes: model value at the reach's typical survey; top axes: the same back-transformed."
  } else {
    "Axis: the metric of the reach's expected community at its typical survey."
  }
  p <- p_map / p_bars + plot_layout(heights = c(1, if (is_taxon) 2.2 else 1.3)) +
    plot_annotation(caption = paste0(scale_note, "\nBars: contributions from ",
                                     if (is_taxon) "the taxon's base value, its mean prediction" else
                                       "the reference community, every taxon at its base value",
                                     " (thin grey dashes)",
                                     if (is_taxon) ", faint for density where P(present) < 0.5" else "",
                                     ".\nBlue dots: the reach's model value; solid line: ",
                                     if (is_taxon) "50% probability of occurrence." else "the median over reaches.",
                                     "\nSide panels: the mean contribution of each predictor over all reaches of ",
                                     "the model units",
                                     if (is_taxon) paste0(" (density: those with P(present) above ",
                                                          PRESENCE_THRESHOLD, ")") else "",
                                     ",\nfrom low to high on the predictor's scale (catchment area log, slope log1p, ",
                                     "land cover logit), each curve scaled to its own range;\nabove the grey line it ",
                                     "raises the ", if (is_taxon) "prediction" else "metric", ", below it lowers it; ",
                                     "line: the reach's value."))
  if (is_taxon) {
    figure <- paste0("fig_reach_contributions_taxon_", gsub("[^a-z]+", "_", tolower(name)))
    item <- "Fig 7"
  } else {
    figure <- paste0("fig_reach_contributions_metric_", name)
    item <- "Fig 8"
  }
  page_height <- PAGE_HEIGHT_IN * (if (is_taxon) 1 else 0.75)
  figure_index[[figure]] <- save_figure(p, figure, PAGE_WIDTH_IN, page_height, item,
                                        paste(title, "predictor contributions at four example reaches, with their map"))
}

write_csv(bind_rows(examples), path_out("tables", "reach_examples.csv"))
write_figure_index(figure_index, "09e")
log_msg("---- step 09e finished: ", length(figure_index), " figures")
