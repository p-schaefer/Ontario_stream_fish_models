# Help text of every page: what is shown, how it was made, how to read it, and its caveats. Each page shows its text
# in a collapsed "How to read this page" panel.

help_panel <- function(...) {
  accordion(open = FALSE, accordion_panel("How to read this page", icon = icon("circle-question"), ...))
}

help_map <- help_panel(
  p(strong("What is shown."), "Every stream reach of the selected work units, coloured by the chosen layer for the",
    "chosen taxon or community metric. Predictions are for the reach's", em("typical survey"), ": the sampled area",
    "and effort usual for a stream of its size and setting, on a mid-summer day, averaged over 2021–2025."),
  p(strong("Density."), "The density layers are means over the simulated surveys of the reach",
    "(the quantities the SHAP values of the reach report add up to). Density given presence",
    "describes the fish where the taxon is found. It is drawn fainter where the taxon is less likely (from half",
    "strength just above the threshold to full strength where it is certain) and not at all where P(present) is",
    PRESENCE_MIN, "or less."),
  p(strong("Prediction set."), "The choice in the sidebar sets the predictions of this map and of the reach report.",
    "The cross-validation ensemble predicts every sampled reach with models fitted without it, as an unsampled reach",
    "is predicted, so a surveyed reach does not look better than it would without its surveys; it is the set shown",
    "when the app opens. The final model uses all surveys; it is the model behind the SHAP values."),
  p(strong("Observed values."), "Sampled reaches are marked by points on the same colour scale: the share of",
    "surveys that caught the taxon, or the median of the surveys that caught it."),
  p(strong("Reliability layers (Layer menu)."), "Area of applicability: whether the reach's landscape resembles the",
    "sampled reaches. Expected AUC of presence and expected ρ of density: the accuracy expected at the reach's",
    "distance to the nearest survey, from cross-validation. Uncertainty of density: the ratio of the 75th to the 25th",
    "percentile of the predicted density."),
  p(strong("Grey lines."), "Thin grey lines complete the stream network where there are no predictions: where it",
    "runs through lakes, ponds and reservoirs, and at a few reaches without predictors."),
  p(strong("Use."), "For a reach's report, turn on \"Reach report on click\" and click the reach (the switch is off",
    "at first, so that moving the map does not open reports). Search for a reach ID in the sidebar or for a place",
    "(magnifier on the map). The work units are picked on an overview map with the button at the right of the top",
    "bar, where \"Share this view\" gives a link to the app as it is. Download the predictions of the selected work",
    "units below the map.")
)

help_reach <- help_panel(
  p(strong("Summary."), "A plain-language reading of the presence prediction: which groups of predictors raise or",
    "lower the chance of finding the taxon compared with an average reach for it. It describes the model's",
    "reasoning, not proven causes. When land cover lowers the chance most, the summary names the land cover behind",
    "it, with its share of the catchment (forest: the three forest classes together). Land-cover shares add up to",
    "100%, so a catchment dominated by agriculture or urban land is also one with limited forest or wetland cover;",
    "the model often credits what the catchment lacks rather than its main land use, as the bars show. A cover is",
    "called limited where the reach has less of it, nearby (iFLO) and upstream (HAiFLS) together, than the typical",
    "survey the models were fitted to, and extensive where it has more. With a community metric selected, the",
    "summary is that of the metric: its predicted value, where that lies among the reaches of the model units, the",
    "groups of predictors that lower or raise it compared with a reach where every taxon is at its average (the",
    "reference community of the bars), the land cover behind it, and the value observed in the surveys."),
  p(strong("Contributions (SHAP)."), "Each bar starts at the taxon's baseline (grey dashed line: what the model",
    "expects for this taxon before looking at the reach) and shows how much a predictor moves the reach's value. The",
    "blue dotted line is the reach's value; the solid line in the presence panel is P = 0.5. A taxon can be absent",
    "because nothing lifts a low baseline, or because some predictors push it down. Groups at the top sum their",
    "predictors; habitat and land-cover predictors are shown one by one. Density bars are faint where the taxon is",
    "unlikely present. The bottom axis is the model's scale, on which the bars add up; the top axis is the same",
    "back-transformed, as in the manuscript's reach figures. Contributions come from the final model at the reach's",
    "typical survey in one year, and the blue line and the faint density bars follow that model. The summary above",
    "shows the selected prediction set (the cross-validation ensemble when the app opens), which can differ, most at",
    "sampled reaches. There the final model has seen the surveys and leans towards what they caught: higher where the",
    "taxon was caught, lower where it was not. The tab Catchment summary describes a sampled reach by the",
    "cross-validation models that held it out.",
    "Presence is on the recalibrated logit scale (see About): the contributions are the model's, multiplied by the",
    "taxon's calibration slope, so they still add up to the probability shown."),
  p(strong("Side panels."), "Beside the bars, for each habitat and land-cover predictor: how the model responds to it",
    "over all reaches of the model units (its mean contribution in bins of the predictor; above the grey line it",
    "raises the value, below it lowers it), from low to high on the predictor's scale, each curve scaled to its own",
    "range (the bars give the sizes). Land-cover shares are on a logit scale, which spreads out the low shares most",
    "reaches have. The thin line marks this reach's value, so that a bar can be read with the value behind it: a",
    "positive bar with the line where the curve is high. Land cover shows both weightings in the row of a class",
    "(orange: upstream, HAiFLS; purple: nearby, iFLO)."),
  p(strong("Survey planner."), "For a planned survey of the given area and effort, next to the reach's typical",
    "survey: the chance of catching each taxon, and the expected number of fish caught, which counts the surveys",
    "that catch none (the chance of catching the taxon times the mean catch when it is caught) and adds up over the",
    "taxa. The planner adds the model's average",
    "effect of a larger or smaller area and effort to the reach's prediction: an approximation, best within about",
    "a quarter to four times the typical values.")
)

help_catchment <- help_panel(
  p(strong("What is shown."), "Everything upstream of this reach for the taxon or community metric selected in the",
    "sidebar: it follows the sidebar. The catchment and its watersheds; where the taxon is likely (P(present) of at",
    "least 0.5) or where the metric is in the top 10% of all reaches of the model units (in the lowest 10% when the",
    "lowest values are listed first, as WSATI-WT is unless you choose otherwise); the land cover of the catchment with",
    "the thermal class of each reach and how land cover acts on the taxon or metric; and which reaches without a",
    "survey used in the models to survey first for it. The five leading reaches of each list are numbered on its map",
    "and in its table. The outline of the catchment is drawn on the map behind this report."),
  p(strong("Which models."), "The summary always uses the cross-validation ensemble, whatever prediction set is",
    "selected above the map, so that a sampled reach is described as an unsampled reach is. Contributions come from",
    "the final model at a reach without surveys used in the models and from the fold models that held it out at a",
    "sampled reach."),
  p(strong("Use."), "The button saves the summary as one HTML file that prints as a report. Summaries are available",
    "for the reaches of the work units the models were trained on. \"Hot spots and refugia upstream of this reach\"",
    "opens the summary of biodiversity hot spots and cold-water refugia for the same catchment.")
)

help_trust <- help_panel(
  p(strong("What is shown."), "Where the predictions can be trusted, for the selected work units. The area of",
    "applicability holds the reaches whose habitat and land cover resemble those of the sampled reaches; outside it",
    "the models extrapolate. The expected accuracy of a reach is the cross-validated accuracy of the models at its",
    "distance to the nearest sampled reach: the AUC of presence and the Spearman correlation (ρ) of density given",
    "presence, medians over the taxa. Reaches farther from a survey than any that could be evaluated take the",
    "accuracy of the last distance class; their own accuracy is unknown."),
  p(strong("Use."), "Choose a layer above the map. These layers do not depend on the taxon or metric. Every",
    "catchment summary has a section with the same two maps for its catchment.")
)

help_hot_spots <- help_panel(
  p(strong("What is shown."), "Everything upstream of a reach as one printable page: the catchment and its",
    "watersheds, biodiversity hot spots (Total richness in the top 10% of all reaches of the model units, with the",
    "richness observed at the sampled reaches), cold-water refugia (where the catchment has at least three reaches of",
    "the AEC thermal classes Cold, Cold-Cool or Cool), and which reaches without a survey used in the models to",
    "survey first for them. It uses the cross-validation ensemble, so that a sampled reach is described as an",
    "unsampled reach is."),
  p(strong("Use."), "Click a stream on the map: everything upstream of the nearest reach is summarised, and the",
    "catchment is outlined on the map. The reach can also be typed by its ID, and the report of a reach on the page",
    "Taxa and metrics has a button that opens this page for it. Summaries are available for the reaches of",
    "the work units the models were trained on; the button above the summary saves it as one HTML file that prints",
    "as a report.")
)

help_predictor_map <- help_panel(
  p("Any landscape predictor of the models for the reaches of the selected work units. Land-cover shares come in",
    "two weightings: upstream (HAiFLS: land near streams throughout the catchment weighs most, by its flow length",
    "to the stream and the flow it gathers) and nearby (iFLO: land near the reach weighs most, by its flow length to",
    "the reach outlet).")
)

help_accuracy <- help_panel(
  p(strong("What is shown."), "Out-of-sample predictions of the sampled reaches (random-reach cross-validation)",
    "against their observed values: x is predicted, y observed; dashed line 1:1, solid line the least-squares fit.",
    "A slope near 1 means the predictions are calibrated: a reach predicted higher is observed higher by the same",
    "amount on average. Calibrated predictions spread less than the observations, because they cannot anticipate",
    "the variation they do not explain; a slope above 1 means predictions too compressed."),
  p(strong("Own surveys or typical survey."), "Own surveys: each reach predicted at the area, effort, day and year",
    "of its own surveys, the fairest comparison with what was observed. Typical survey: as on the map."),
  p(strong("Metrics."), "AUC (discrimination of presence), the calibration slope of presence, the negative",
    "log-likelihood of density, and Spearman's ρ of reach medians, with 95% intervals from resampling",
    "reaches. The median of taxa summarises the taxa; values pooled over all taxa mostly reflect differences",
    "between taxa."),
  p(strong("Distance."), "How accuracy falls with the distance from a reach to the nearest survey; the map's",
    "expected AUC comes from this curve.")
)

help_importance <- help_panel(
  p(strong("What is shown."), "How much each predictor moves the predictions of the selected taxon (mean absolute",
    "SHAP value, with the 25th–75th percentile over reaches), for presence (logit scale) and density given presence",
    "(log scale), at the sampled reaches and at all reaches of the selected work units."),
  p(strong("Groups."), "The top panel sums the SHAP values of each group of predictors. Land cover is spread over",
    "seven classes in two weightings that share the credit, so the group shows its weight better than any one",
    "class. A small mean can hide large effects at some reaches: see the reach report."),
  p(strong("Caveats."), "SHAP values describe the model, not causes; correlated predictors share credit."),
  p(strong("Community metrics."), "With \"Community metric\" selected in the sidebar, the same views show the",
    "contributions of the predictors to that metric at each reach, in the metric's unit. They are Shapley values of",
    "the metric of the expected community (richness as the sum of the taxa's chances of presence; densities as",
    "expected densities), built from the taxa's SHAP values.")
)

help_response <- help_panel(
  p(strong("What is shown."), "The SHAP value of one predictor against its value: how the predictor moves the",
    "prediction across its range, for all reaches next to the sampled reaches. The black line is the mean SHAP",
    "value along the predictor; the red circle is the reach selected on the map."),
  p(strong("Observations."), "In the presence panels, the strips show where along the predictor the sampled reaches",
    "lie where the taxon was caught (top, blue) and never caught (bottom, orange)."),
  p(strong("Density."), "Density given presence matters only where the taxon can be present: reaches where its",
    "probability of presence is", PRESENCE_MIN, "or less are grey and left out of the line, as on the density maps.",
    "There the model has few or no catches of the taxon to learn from."),
  p(strong("Survey predictors."), "The survey predictors (sampled area and effort relative to the",
    "reach's typical survey, year, day) are not properties of a reach: they are shown at",
    "the surveys, at each survey's own conditions."),
  p(strong("Colour."), "Shading counts the reaches, or shows the mean of a second predictor (colour by), which",
    "reveals interactions. When the colour is the predictor itself, it follows the predictor as you change it."),
  p(strong("Reading the scale."), "SHAP values are relative to the model's average prediction; +0.5 on the logit",
    "scale of presence raises the odds about 1.6 times, +0.5 on the log scale raises density about 1.6",
    "times."),
  p(strong("Community metrics."), "With \"Community metric\" selected in the sidebar, the same views show the",
    "contributions of the predictors to that metric at each reach, in the metric's unit. They are Shapley values of",
    "the metric of the expected community (richness as the sum of the taxa's chances of presence; densities as",
    "expected densities), built from the taxa's SHAP values.")
)
