# Landscape models of stream fish in southern Ontario

The pipeline behind the manuscript: from public spatial data and the electrofishing surveys of the Flowing Waters
Information System (FWIS) to the model, its evaluation, the predictions for every stream reach, the figures and
tables, and the database of the explorer app. This folder is archived on Zenodo, without the survey records:
https://doi.org/10.5281/zenodo.25349152.

One model predicts the density of 14 fish taxa at a survey: a zero-adjusted Gamma distribution (the probability of
catching the taxon, and its density where it is caught), fitted with LightGBMLSS (DART boosting) to all taxa at
once. Its predictors are the taxon, five habitat attributes of the Aquatic Ecosystem Classification (AEC V3), the
shares of seven land-cover classes in the catchment under two weightings, and four survey predictors (year, day of
year, and the sampled area and effort relative to what is typical for the reach).

## Setup

- R 4.6.2 or later, and conda (for the Python environment of the model steps).
- `Rscript setup.R` installs the R packages of `renv.lock` into a private library, the WhiteboxTools binary, and
  the conda environment of `environment.yml`.
- The fish data need FWIS credentials: `FWIS_username` and `FWIS_password` in `.Renviron`. They are only used when
  `data/raw/fwis/` holds no extract.
- `config.yml` holds the settings of the machine (cores, memory) and of the run (work units, seed). The settings of
  the methods are constants at the top of the script that uses them.

## Running

Everything is run from this folder.

```
Rscript run.R                 # all steps, in order
Rscript run.R 02 03           # selected steps
Rscript run.R S01             # a supporting analysis
```

Each step skips the work it has already finished (markers in `data/interim/done/`), so a run can be stopped and
started again. Deleting a marker redoes its task.

- `PUB_TEST=1` runs every step on two small windows (8 km squares) into `data/test/`, in about half an hour. Use
  it to check the installation and any change to the code.
- `PUB_DRAFT=1` runs a quick version of steps 06 to 10 into `data/draft/` for draft figures: fewer
  cross-validation schemes, draws and bootstrap resamples. It reads the outputs of steps 01 to 05 of the full run.

A full run takes several days, most of it the tuning (step 05: up to three days for the search, then about half a
day for the number of rounds).

## Steps

| Step | Script | What it does | Writes (under `data/interim/` unless noted) |
|---|---|---|---|
| 01 | `R/01_inputs.R` | Downloads the spatial inputs; finds the elevation packages of each work unit | `data/raw/GIS/`, `lookups/work_units.csv` |
| 02 | `R/02_landscape.R` | Per work unit: stream network (ihydro), land cover, catchment attributes of every link, pairing of AEC reaches with links | `ihydro/`, `attributes/`, `pairing/` |
| 03 | `R/03_fish.R` | FWIS extract; surveys and their exclusions; taxa; density per survey and taxon (with the mass data, which are not modelled) | `data/raw/fwis/`, `fish/` |
| 04 | `R/04_model_data.R` | Reach predictors; the model table; the typical survey; cross-validation folds | `model/` |
| 05 | `R/05_tune.R` | Tuning: the search, then the number of boosting rounds | `tuning/` |
| 06 | `R/06_evaluate.R` | Cross-validation by random reaches and by watersheds; measures of accuracy; the final model | `evaluation/`, `models/` |
| 07 | `R/07_predict.R` | Predictions for every reach (CV ensemble and final model); area of applicability; expected accuracy | `predictions/` |
| 08 | `R/08_shap.R` | SHAP values of the final model per taxon (from each taxon's own trees, `R/taxon_trees.py`), and of the community metrics; part 5: at every sampled reach, the SHAP values of every taxon from the fold models of the ensemble that held the reach out (their mean), and of the community metrics built from them | `shap/` |
| 09a | `R/09a_tables.R` | Tables as CSV: one value per cell, codes as the pipeline names them, values not rounded | `outputs/tables/` |
| 09b | `R/09b_figures_accuracy.R` | Accuracy figures | `outputs/figures/` |
| 09c | `R/09c_figures_shap.R` | Predictor importance and response figures | `outputs/figures/` |
| 09d | `R/09d_figures_maps.R` | Maps | `outputs/figures/` |
| 09e | `R/09e_figures_reaches.R` | Predictor contributions at example reaches, and candidate reaches | `outputs/figures/`, `outputs/tables/` |
| 09f | `R/09f_numbers.R` | The numbers quoted in the text, each as computed and as the text prints it. It also reads the summaries of the supporting analyses S02, S04, S06 and S07 and the catchment summary counts of step 10; their numbers are left out (and named in the log) until those have run, so run it again after them | `outputs/ms_numbers.csv` |
| 09g | `R/09g_tables_journal.R` | The tables as the journal asks for them: an Excel workbook for the main-text tables and one for the supplementary tables (a sheet per table: number and short title, header, body, Note and footnotes), and the same tables in one Markdown file for reading. Headers, number formats, the columns shown and their order, the names printed for codes, and the Notes are set by `lookups/journal_tables.csv`, `journal_columns.csv` and `journal_terms.csv` | `outputs/tables/journal/` |
| 10 | `R/10_release.R` | The app database (DuckDB, and its tables as Parquet; among them the SHAP values of the final model and, at the sampled reaches, those of the fold models that held them out), the data dictionary, the two catchment summaries of the manuscript for the example catchment, for Brook Trout and of hot spots and refugia (drawn from the database with the app's functions; they need the basemap tiles, from the network or from `data/raw/basemap`), and the checksums, written last. A small land-cover raster of the model units (`land_cover.tif`) for the catchment maps of the app is written once. The step stops if the app and the pipeline word land cover differently | `outputs/release/`, `outputs/figures/` |

`R/functions.R` holds the settings and the helper functions shared by the steps; `R/figure_functions.R` and
`R/map_functions.R` those of the steps that draw figures and maps (09a to 09g, and step 10 for the catchment summaries).

## Supporting analyses

They run only when named (`Rscript run.R S01`), read the outputs of the steps and change none of them. Each writes
to `data/interim/support/<name>/` and a summary to `outputs/support/`. Three of them also draw a figure of the
supplement and save it, numbered, in `outputs/figures/` with its rows of `outputs/figure_index.csv`, like the
figures of the steps: S03 (Fig. S2), S04 (Fig. S7) and S06 (Fig. S19).

| Script | Question | Needs |
|---|---|---|
| `S01_survey_predictors.R` | Which survey predictors does the model need? | steps 04, 05 |
| `S02_tree_shape.R` | What do the limits on the tree shape in the tuning change in accuracy and in the attribution to predictors? | steps 04, 05 |
| `S03_predictor_correlations.R` | How correlated are the landscape predictors? | step 04 |
| `S04_full_community.R` | Do the community metrics of the modelled taxa match those of the full catch? | step 03 |
| `S05_benchmark.R` | How much does the model gain over ordinary regressions per taxon? | steps 04, 06 |
| `S06_survey_area_effort.R` | How do the sampled area and the effort of a survey relate to the catch, and how do the surveys compare with what is typical for their reach? | steps 04, 07 |
| `S07_temperature_step.R` | Which surveys make the step of density given presence at the warm end of stream temperature (Creek Chub, Rainbow Darter), and is it still there when the model is fitted without them? | steps 04, 06, 08 |

## Public release

The FWIS data terms allow summaries and metadata of the surveys to be shared, but not individual surveys with enough
detail to trace their source. The FWIS extract (`data/raw/fwis/`) and the tables with one row per survey in
`data/interim/` therefore stay on the machine that runs the pipeline. The database of step 10 holds the surveys as
summaries per reach (table `reach_surveys`: number of surveys and the years they span; table `observed`: the share
of surveys that caught each taxon), and step 10 stops if any of its tables has the survey identifier. One table has
a row per survey without the survey's or the reach's identifier (`survey_shap`: the year, the day of the year, the
relative area and effort, the work unit, and whether the taxon was caught). Two scripts build what is published;
they run only when called, after step 10 has finished (E01 stops without its checksums), and E01 leaves out the
compiled Python files and the logs that are not those of a step or a supporting analysis:

```
Rscript R/export/E01_zenodo.R
Rscript R/export/E02_connect_cloud.R
```

| Script | What it builds | Writes (under `data/interim/export/`) |
|---|---|---|
| `E01_zenodo.R` | The archive: one zip of this folder without the FWIS extract, the tables with one row per survey (every table with the column `SampleEventID`), the cached basemap tiles and the done markers | `zenodo/` |
| `E02_connect_cloud.R` | The app as a folder to publish on Posit Connect Cloud with the package rsconnect: the app with the database of step 10 beside it, and the list of the R packages it needs (`manifest.json`) | `connect_cloud/` |

The archive holds no done markers, so a run from it starts at step 01; step 03 needs FWIS credentials (see Setup).

## Folders

```
config.yml  run.R  setup.R  environment.yml  renv.lock
R/            the steps, the shared functions, the supporting analyses (R/support/) and the exports (R/export/)
lookups/      taxa and their traits, land-cover classes, labels, figure numbers, community metric definitions,
              column descriptions of the released tables, the layout of the journal tables (journal_*.csv)
app/          the explorer app (reads outputs/release/explorer.duckdb only)
data/raw/     downloads: AEC V3, OIH elevation, land cover, watershed boundaries, the FWIS extract (not shared)
data/interim/ the outputs of the steps; export/ holds the archive and the folder of the app
outputs/      figures, tables (CSV; journal/: the workbooks and the Markdown file of the journal tables),
              ms_numbers.csv, figure_index.csv, support/ (summaries of the supporting analyses), release/
              (database, its tables as Parquet, data dictionary, checksums)
```

## Data sources

- Aquatic Ecosystem Classification V3 (reaches and their habitat attributes), Ontario Integrated Hydrology data
  (30 m hydrologically enforced elevation), Ontario Land Cover Compilation v2 and Ontario Watershed Boundaries:
  Land Information Ontario, downloaded by step 01.
- Fish surveys: Ontario Stream Assessment Protocol electrofishing surveys in the Flowing Waters Information System
  (FWIS), downloaded by step 03. FWIS is a shared database of stream surveys to which conservation authorities,
  government agencies, municipalities, non-governmental organizations and others contribute their data.

## Licence

- Code: MIT (`LICENSE`).
- Derived data, model outputs, figures and tables: Creative Commons Attribution 4.0 International (CC BY 4.0).
- The downloads of step 01 in `data/raw/GIS/` keep the licence of their source, Land Information Ontario.

## The app

A hosted copy runs at https://01a28630-35ba-f70c-8b53-10b15d81c85f.share.connect.posit.cloud/. To run it from this folder:

```
Rscript -e "shiny::runApp('app')"
```

See `app/README.md`.
