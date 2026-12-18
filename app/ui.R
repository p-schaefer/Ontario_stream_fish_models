# Layout: the page "Taxa and metrics" holds the views of the selected taxon or community metric (map, accuracy,
# importance, response) beside the sidebar that drives them all, and that holds the options of the map while the
# map is open; the predictor map, the hot spots and refugia, and About are pages of their own. The work units and
# the share link sit at the right end of the top bar. A function of the request, so that a shared link restores
# the view (bookmarking in the URL).

sidebar_controls <- sidebar(
  width = 330,
  radioButtons("what", NULL, c(Taxon = "taxon", `Community metric` = "metric"), inline = TRUE),
  conditionalPanel("input.what == 'taxon'",
                   selectInput("taxon", "Taxon", taxon_choices, selected = "Brook (speckled) Trout")),
  conditionalPanel("input.what == 'metric'",
                   selectInput("metric", "Community metric", metric_choices),
                   radioButtons("metric_summary", "Summary of the simulated communities",
                                c(Mean = "value_mean", Median = "value_q50"), inline = TRUE),
                   helpText("Community metrics are computed from the modelled taxa only.")),
  # the options of the map, shown while the map is open: the layer, the prediction set and what is drawn. The layer
  # dropdown opens on the page body, so that the sidebar cannot cut it off
  conditionalPanel(
    "input.view == 'Map'",
    hr(),
    conditionalPanel("input.what == 'taxon'",
                     selectizeInput("layer", "Map layer",
                                    list(Predictions = TAXON_LAYERS, Reliability = RELIABILITY_LAYERS),
                                    width = "100%", options = list(dropdownParent = "body"))),
    radioButtons("prediction_set", "Predictions (the map and the reach report)", PREDICTION_SETS),
    strong("Shown on the map"),
    checkboxInput("grey_outside", "Grey outside the area of applicability", value = TRUE),
    checkboxInput("show_observed", "Observed reach values", value = TRUE),
    if (has_surveys) checkboxInput("show_surveys", "Surveyed reaches (click a point for a summary)", value = TRUE)
  ),
  hr(),
  div(
    class = "d-flex gap-2 align-items-end",
    textInput("reach_search", "Find a reach (ID)", placeholder = "e.g. R4.1416", width = "100%"),
    actionButton("reach_go", "Go", class = "mb-3")
  ),
  helpText("The taxon or metric drives all four views; a found reach opens on the map with its report.")
)

fish_map_tab <- nav_panel(
  "Map",
  help_map,
  # survey popups: the summary of the reach's surveys
  tags$style(HTML(".survey-popup { font-size: 12px; line-height: 1.4; }
                   .survey-popup .survey { border-top: 1px solid #ddd; margin-top: 6px; padding-top: 6px; }
                   .survey-popup .muted { color: #666; }
                   .map-controls .form-group, .map-controls .shiny-input-container { margin-bottom: 0; width: auto; }
                   .map-controls .checkbox { margin: 0; }")),
  # Above the map: what a click on a reach does. The other options of the map are in the sidebar.
  div(class = "d-flex flex-wrap align-items-center column-gap-4 row-gap-1 map-controls",
      bslib::input_switch("reach_on_click", "Reach report on click", value = FALSE)),
  card(full_screen = TRUE, leafgl::leafglOutput("map", height = "74vh")),
  div(class = "mt-2",
      downloadButton("download_predictions", "Download the predictions of these work units (CSV)"),
      helpText("For a reach's report, turn on \"Reach report on click\" above the map and click the reach, or search",
               "for its ID in the sidebar. The work units are chosen with the button at the right of the top bar."))
)

predictor_map_tab <- nav_panel(
  "Predictor map",
  help_predictor_map,
  selectizeInput("map_predictor", "Predictor", predictor_choices, options = list(dropdownParent = "body")),
  card(full_screen = TRUE, leafgl::leafglOutput("predictor_map", height = "75vh"))
)

trust_tab <- nav_panel(
  "Where to trust",
  value = "trust",
  help_trust,
  radioButtons("trust_layer", NULL, TRUST_LAYERS, inline = TRUE),
  card(full_screen = TRUE, leafgl::leafglOutput("trust_map", height = "72vh"))
)

hot_spots_tab <- nav_panel(
  "Hot spots and refugia",
  value = "hot_spots",
  help_hot_spots,
  card(full_screen = TRUE, leafgl::leafglOutput("hot_map", height = "55vh")),
  div(
    class = "d-flex gap-2 align-items-end mt-2",
    textInput("hot_reach", "Outlet reach (click a stream on the map, or type an ID)", placeholder = "e.g. R4.1416",
              width = "420px"),
    actionButton("hot_go", "Summarise everything upstream", class = "mb-3")
  ),
  uiOutput("hot_spots")
)

accuracy_tab <- nav_panel(
  "Predictive accuracy",
  help_accuracy,
  radioButtons("accuracy_version", NULL, c(`At each reach's own surveys` = "own",
                                           `At the typical survey (as the map)` = "typical"), inline = TRUE),
  plotOutput("accuracy", height = "520px", width = "100%"),
  h5("Cross-validation metrics (estimate and 95% interval)"),
  tableOutput("metrics"),
  plotOutput("skill", height = "420px", width = "100%")
)

importance_tab <- nav_panel(
  "Predictor importance",
  help_importance,
  plotOutput("importance", height = "900px", width = "100%"),
  downloadButton("download_importance", "Download the figure (PNG)")
)

response_tab <- nav_panel(
  "Predictor response",
  help_response,
  layout_columns(
    col_widths = c(4, 4, 4),
    selectInput("response_predictor", "Predictor",
                list(`Landscape predictors (all reaches and sampled reaches)` = predictor_choices,
                     `Survey predictors (at the surveys)` = other_choices)),
    selectInput("response_colour", "Colour by", predictor_choices),
    conditionalPanel("input.what == 'taxon'",           # a community metric has one component: the metric itself
                     selectInput("response_component", "Component", setNames(names(COMPONENTS), COMPONENTS)))
  ),
  plotOutput("response", height = "620px", width = "100%"),
  downloadButton("download_response", "Download the figure (PNG)")
)

about_tab <- nav_panel(
  "About",
  h3("Fish landscape models for southern Ontario streams"),
  p("Predicted presence and density of", nrow(taxa), "stream fish taxa, and community metrics, for every AEC V3",
    "reach of the work units shown. The models were trained on Ontario Stream Assessment Protocol electrofishing",
    "surveys of the Flowing Waters Information System (FWIS) in",
    length(strsplit(meta$value[meta$key == "model_units"], ", ")[[1]]),
    "work units of southern Ontario; the other units are predicted for exploration only (see the area of",
    "applicability)."),
  p(strong("Model."), "A zero-adjusted Gamma model of density per 100 m² (the probability of catching a taxon and",
    "its density given that it is caught), fitted with",
    "LightGBMLSS (DART boosting). Predictors: Aquatic Ecosystem Classification habitat variables (stream",
    "temperature, growing degree days, slope, baseflow index, catchment area), land cover (OLCC v2) in two",
    "hydrological weightings, nearby (iFLO: land near the reach weighs most) and upstream (HAiFLS: land near streams",
    "throughout the catchment weighs most), computed with ihydro,",
    "and the survey (year, day, and the sampled area and effort relative to the reach's typical survey).",
    "The probability of presence is recalibrated per taxon (a logistic regression of out-of-sample presences on",
    "the model's logit), because the model's own probabilities were too cautious; every probability, map and",
    "contribution shown here includes it."),
  p(strong("Typical survey."), "Sampled area and effort grow with stream size. A reach is predicted at the area and",
    "effort usual for a stream of its size and setting (linear models of log area and log effort on the reach's",
    "predictors), on the standard day, averaged over",
    paste0(sub(", .*, ", "–", meta$value[meta$key == "standard_years"]), ".")),
  p(strong("Predictions."), "Summaries of simulated catches per reach (joint draws of all taxa); community metrics",
    "come from the same simulations. Cross-validation ensemble: sampled reaches predicted by the fold models that",
    "did not see them; final model: all surveys."),
  p(strong("Reliability."), "Area of applicability: reaches whose landscape differs from every sampled reach more",
    "than sampled reaches differ from each other (Meyer and Pebesma 2021). Expected accuracy: cross-validated",
    "accuracy at the reach's distance to the nearest survey."),
  p(strong("Reach report."), "A click on a reach (with \"Reach report on click\" on) or a search opens its report:",
    "a summary in words, the contributions of the predictors, the predictions of every taxon, the Survey planner",
    "(the chance of catching each taxon at a planned survey area and effort), and the Catchment summary of the taxon",
    "or community metric selected in the sidebar: everything upstream of the reach as one printable page, with where",
    "the taxon is likely or the metric is high (or low), the land cover of the catchment and how it acts on the",
    "taxon or metric, and the reaches to survey first for it."),
  p(strong("Hot spots and refugia."), "The same kind of printable page for everything upstream of a reach, with",
    "biodiversity hot spots, cold-water refugia and the reaches to survey first for them. Both catchment summaries",
    "always use models that have not seen the surveys of the reaches they describe."),
  p(strong("Work units."), "The button at the right of the top bar picks the work units on a map",
    paste0("(up to ", MAX_REGIONS, "); they drive the two maps and the importance and response views."),
    "\"Share this view\" beside it gives a link that opens the app as it is, with the selected reach and work units."),
  p(strong("Place search."), "The place search on the map sends the typed text from your browser to OpenStreetMap",
    "Nominatim."),
  h5("Model and data versions"),
  tableOutput("meta"),
  tags$ul(
    tags$li(tags$a(href = "https://github.com/p-schaefer/Ontario_stream_fish_models", "Code", target = "_blank")),
    tags$li(tags$a(href = "https://doi.org/10.5281/zenodo.25349152", "Archive of the code, data and results (Zenodo)",
                   target = "_blank")),
    tags$li(tags$a(href = "https://github.com/StatMixedML/LightGBMLSS", "LightGBMLSS", target = "_blank")),
    tags$li(tags$a(href = "https://github.com/p-schaefer/ihydro", "ihydro", target = "_blank")),
    tags$li(tags$a(href = paste0("https://geohub.lio.gov.on.ca/maps/mnrf::",
                                 "aquatic-ecosystem-classification-aec-for-ontario/about"),
                   "Aquatic Ecosystem Classification for Ontario", target = "_blank")))
)

# Password managers offer to fill the app's dropdowns and text boxes (none of them is a login field). Every input,
# including those the dropdowns create later, is marked to be ignored by Bitwarden, 1Password and LastPass.
ignore_password_managers <- tags$script(HTML("
  (function() {
    function mark(root) {
      if (!root.querySelectorAll) return;
      var fields = Array.prototype.slice.call(root.querySelectorAll('input, select, textarea'));
      if (root.matches && root.matches('input, select, textarea')) fields.push(root);
      fields.forEach(function(el) {
        el.setAttribute('data-bwignore', 'true');
        el.setAttribute('data-1p-ignore', 'true');
        el.setAttribute('data-lpignore', 'true');
        if (el.tagName !== 'SELECT' && el.type !== 'checkbox' && el.type !== 'radio') {
          el.setAttribute('autocomplete', 'off');
        }
      });
    }
    document.addEventListener('DOMContentLoaded', function() {
      mark(document);
      new MutationObserver(function(changes) {
        changes.forEach(function(change) { change.addedNodes.forEach(mark); });
      }).observe(document.body, { childList: true, subtree: true });
    });
  })();"))

function(request) {
  page_navbar(
    title = "Fish landscape models",
    id = "tab",
    fillable = FALSE,                 # pages scroll at their natural height instead of squeezing the plots
    theme = bs_theme(version = 5, bootswatch = "flatly"),
    header = tags$head(ignore_password_managers),
    nav_panel(
      "Taxa and metrics",
      layout_sidebar(
        sidebar = sidebar_controls,
        fillable = FALSE,
        border = FALSE,
        navset_underline(id = "view", fish_map_tab, accuracy_tab, importance_tab, response_tab)
      )
    ),
    predictor_map_tab,
    trust_tab,
    hot_spots_tab,
    about_tab,
    nav_spacer(),
    nav_item(actionButton("pick_units", paste0("Work units (", length(first_region), " selected)"),
                          icon = icon("map"), class = "btn-sm btn-light",
                          title = "Pick work units on a map")),
    nav_item(bookmarkButton("Share this view", icon = icon("link"), class = "btn-sm btn-light",
                            title = "A link that opens the app with these settings, the selected reach and work units"))
  )
}
