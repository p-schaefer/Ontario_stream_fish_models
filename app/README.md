# Fish landscape model explorer

A Shiny app that reads the database built by `R/10_release.R` (`outputs/release/explorer.duckdb`). It holds no
model: every value comes from the database, and the app only colours, sums and ranks them.

## Run
From the publication folder:

```
Rscript -e "shiny::runApp('app')"
```

Set `EXPLORER_DB` to use another database file, e.g. that of the test windows:
`EXPLORER_DB=../data/test/outputs/release/explorer.duckdb`.

## Layout
- **Taxa and metrics:** a sidebar with the taxon or community metric (with the summary of the simulated communities
  for a metric) and the reach search ("Find a reach (ID)"), which drive the four views beside it: Map, Predictive
  accuracy, Predictor importance and Predictor response.
- **Predictor map**, **Where to trust**, **Hot spots and refugia** and **About:** pages of their own, without the
  sidebar.
- **Top bar, right:** "Work units" opens an overview map to pick the work units (up to 8); the button says how many
  are selected, and the dialog lists them. Clicking units changes the selection in the dialog only, and the data
  are loaded when it is applied; a reach search adds the reach's work unit. "Share this view" gives a link that opens
  the app with these settings, the selected reach and the work units.

## Views
- **Map:** the selected work units coloured by a taxon's P(present), mean density given presence or mean density
  (means over the simulation draws, the quantities the SHAP values add up to), or by a community metric. The
  prediction set (the cross-validation ensemble at the start, or the final model) is chosen in the sidebar, with
  the layer and what the map shows; it sets this map and the reach report. Reaches outside the area of applicability can be greyed.
  Observed reach values are shown as outlined points on the same colour scale. Thin grey lines complete the network
  where there are no predictions (through lakes, ponds and reservoirs, and reaches without predictors; table
  `streams_other`).
- **Surveys of a reach:** every surveyed reach is a small white point; a click on it (or on its observed-value
  point) shows a summary of its surveys: their number (and how many are used in the models), the years they span,
  and the share of the surveys that caught each taxon (tables `reach_surveys` and `observed`). The database holds no
  individual survey records.
- **Reach report:** with the switch "Reach report on click" on, click a reach for its area of applicability, its
  distance to the nearest sampled reach, the expected AUC, a summary in words, and these tabs:
  - **Why here? (contributions):** the SHAP values of the selected taxon, with the response to each predictor beside
    them. Land cover is shown in its two weightings, nearby (iFLO) and upstream (HAiFLS), together or apart.
  - **All taxa:** the predictions of every taxon with the observed share of surveys present.
  - **Survey planner:** the chance of catching each taxon and the expected number of fish caught at a planned survey
    area and effort, next to the reach's typical survey (table `survey_effects`).
  - **Catchment summary:** everything upstream of the reach as one printable page for the taxon or community metric
    selected in the sidebar: the catchment and its watersheds, where the taxon is likely (P(present) of at least
    0.5) or the metric is in the top 10% of all reaches of the model units (for a metric, the reader chooses whether
    the highest or the lowest values come first; WSATI-WT starts with the lowest), the land cover of the catchment
    with the AEC thermal class of each reach and how land cover, nearby (iFLO) and upstream (HAiFLS), acts on the
    taxon or metric, where to trust the predictions (the area of applicability beside the expected accuracy), and
    the reaches to survey first for it. A button opens the page Hot spots and refugia for the same reach.
- **Where to trust:** a map of the selected work units with four layers: the area of applicability, the expected AUC
  of presence, the expected ρ of density given presence, and the distance to the nearest sampled reach (table
  `applicability`). These layers do not depend on the taxon or metric.
- **Hot spots and refugia:** the summary of everything upstream of a reach, chosen by a click on the map of the page
  or by its ID, as one printable page: biodiversity hot spots (with the richness observed at the sampled reaches),
  cold-water refugia (where the catchment has at least three reaches of the cold AEC thermal classes; four maps:
  Brook Trout, Mottled and Slimy sculpins, % Cold Water Stenotherm and WSATI-WT), where to trust the predictions,
  and the reaches to survey first for them.
- Both catchment summaries are described by models that have not seen the surveys of their reaches: they always use
  the cross-validation ensemble, and the contributions of the fold models that held a sampled reach out. They are
  made for the reaches of the model units (tables `network_links`, `subbasins`, `reach_attributes`, `shap_held_out`,
  `community_shap_held_out`, `observed_community`, `reach_surveys`); the land-cover map needs the raster
  `land_cover.tif` beside the database.
- **Predictor map:** any landscape predictor.
- **Predictive accuracy:** out-of-sample predictions against the observed reach values, the cross-validated
  measures of the taxon, and accuracy against the distance to the nearest sampled reach.
- **Predictor importance** and **predictor response:** mean |SHAP|, and SHAP against the predictor value (all
  stream reaches next to the sampled reaches), for the selected taxon and work units, with the selected reach
  circled. Hexagons are shaded by the number of reaches, or by the mean of a second (colour-by) predictor. The
  survey predictors are shown at the surveys.
- **About:** a summary of the methods, the area of applicability, and the model and data versions (table `meta`).

## Files
- `global.R`: database connection (read-only, shared by all sessions) and lookup tables.
- `ui.R`, `server.R`: layout and server.
- `R/data.R`: the database queries (values as query parameters).
- `R/plots.R`: colours, legends and plots, the text summaries of a reach and the survey planner.
- `R/catchment.R`: the two catchment summaries (also used by step 10 for the summaries of the manuscript).
- `R/help.R`: the help texts of the views.
