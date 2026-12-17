# Export 2: the app as a Hugging Face Space -------------------------------------------------------------------------
# A folder to upload as a Docker Space: the app, the database of step 10 (summaries only, no FWIS survey records) with
# the land-cover raster of the catchment summaries beside it, a Dockerfile and the Space's README. The container runs
# R with the packages of the app on port 7860, the port Spaces expect. The packages come from a dated snapshot, so
# that a later rebuild of the Space installs the same versions, and the build stops if the container cannot load
# them or open the database. Upload, once the Space exists on huggingface.co (Docker, blank template):
#   hf upload <user>/<space> data/interim/export/huggingface . --repo-type space
# Files over 10 MB (the database) go to the Space's large file storage; the upload handles this.
# The script stops if the database has the survey identifier.
# Reads outputs/release/ (step 10) and app/. Writes export/huggingface/ under data/interim/: Dockerfile, README.md,
#   explorer.duckdb, land_cover.tif, app/
# Run from this folder after step 10: Rscript R/export/E02_huggingface.R

if (!exists("cfg")) source(file.path("R", "functions.R"))
if (pub_draft) stop("the exports are built from the full run (or the test windows), not from draft mode")
start_log("E02_huggingface")
library(DBI)

R_IMAGE <- "rocker/geospatial:4.6.2"            # R with sf, terra, dplyr and ggplot2
# the package repository of the image (Linux binaries) at the date whose versions the app was run with
PACKAGE_SNAPSHOT <- "https://p3m.dev/cran/__linux__/resolute/2026-12-15"
# installed where the image lacks them (terra: the land-cover map of the catchment summaries)
APP_PACKAGES <- c("base64enc", "bslib", "DBI", "duckdb", "hexbin", "htmltools", "leafgl", "leaflet", "leaflet.extras",
                  "patchwork", "scales", "shiny", "terra", "tidyr", "viridisLite")
IMAGE_PACKAGES <- c("dplyr", "ggplot2", "sf")   # used by the app and already in the image
SPACE_TITLE <- "Stream fish of southern Ontario"

db_file <- path_out("release", "explorer.duckdb")
if (!file.exists(db_file)) stop("database not found: ", db_file, " (run step 10)")
land_cover_file <- path_out("release", "land_cover.tif")
if (!file.exists(land_cover_file)) stop("land-cover raster not found: ", land_cover_file, " (run step 10)")
con <- dbConnect(duckdb::duckdb(), db_file, read_only = TRUE)
with_identifier <- dbGetQuery(con, paste("SELECT table_name FROM information_schema.columns",
                                         "WHERE column_name = 'SampleEventID'"))
dbDisconnect(con, shutdown = TRUE)
if (nrow(with_identifier) > 0) {
  stop("the database has survey records (", paste(with_identifier$table_name, collapse = ", "),
       "): rebuild it with step 10")
}

space_dir <- path_int("export", "huggingface")
unlink(space_dir, recursive = TRUE)
dir.create(file.path(space_dir, "app"), recursive = TRUE)

# The app (without its README, which describes running it from this folder), the database and the land-cover raster
# beside it (the app looks for land_cover.tif in the folder of the database)
app_files <- setdiff(list.files(file.path(pub_dir, "app"), recursive = TRUE), "README.md")
for (f in app_files) {
  dir.create(dirname(file.path(space_dir, "app", f)), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(pub_dir, "app", f), file.path(space_dir, "app", f))
}
file.copy(db_file, file.path(space_dir, "explorer.duckdb"))
file.copy(land_cover_file, file.path(space_dir, "land_cover.tif"))

# Dockerfile: user 1000 (rstudio in the rocker images) is the user Spaces run the container as. The last RUN is the
# check of the build: every package of the app loads, and the database opens and has its table of versions.
build_check <- paste0(
  "for (p in c(", paste0("'", c(APP_PACKAGES, IMAGE_PACKAGES), "'", collapse = ", "), ")) ",
  "library(p, character.only = TRUE); ",
  "con <- DBI::dbConnect(duckdb::duckdb(), Sys.getenv('EXPLORER_DB'), read_only = TRUE); ",
  "stopifnot(DBI::dbExistsTable(con, 'meta')); DBI::dbDisconnect(con, shutdown = TRUE)")
writeLines(c(
  paste("FROM", R_IMAGE),
  paste("RUN install2.r --error --skipinstalled --repos", PACKAGE_SNAPSHOT, paste(APP_PACKAGES, collapse = " ")),
  "COPY --chown=1000 app /home/rstudio/app",
  "COPY --chown=1000 explorer.duckdb /home/rstudio/explorer.duckdb",
  "COPY --chown=1000 land_cover.tif /home/rstudio/land_cover.tif",
  "ENV EXPLORER_DB=/home/rstudio/explorer.duckdb",
  "USER 1000",
  paste0("RUN R --quiet -e \"", build_check, "\""),
  "WORKDIR /home/rstudio/app",
  "EXPOSE 7860",
  "CMD [\"R\", \"--quiet\", \"-e\", \"shiny::runApp('.', host = '0.0.0.0', port = 7860)\"]"),
  file.path(space_dir, "Dockerfile"))

# README.md: the Space settings (front matter), then the text of the Space's page
meta <- jsonlite::read_json(path_out("release", "meta.json"))
writeLines(c(
  "---",
  paste("title:", SPACE_TITLE),
  "sdk: docker",
  "app_port: 7860",
  "pinned: false",
  "---",
  "",
  paste("#", SPACE_TITLE),
  "",
  "Explorer of landscape models of 14 stream fish taxa in southern Ontario: predicted presence and density for every",
  "stream reach of the Aquatic Ecosystem Classification (AEC V3), community metrics, the contributions of habitat and",
  "land cover (SHAP), the accuracy of the predictions and where to trust them, and summaries of whole catchments.",
  "",
  "## Data",
  "",
  paste0("Fish survey data were obtained from the Flowing Waters Information System (FWIS; extract of ",
         meta$fwis_extract, ", surveys ", meta$fish_years, "). FWIS is a shared database of stream surveys to which"),
  "conservation authorities, government agencies, municipalities, non-governmental organizations and others",
  "contribute their data. The app shows summaries of the surveys only (per reach: the number of surveys, the years",
  "they span and the share of surveys that caught each taxon), no individual survey records.",
  "",
  "Habitat attributes: Aquatic Ecosystem Classification V3; elevation: Ontario Integrated Hydrology data; land cover:",
  "Ontario Land Cover Compilation v2; watershed boundaries: Ontario Watershed Boundaries (all from Land Information",
  "Ontario). Basemap tiles are loaded from their providers and credited on the map."),
  file.path(space_dir, "README.md"))

files <- list.files(space_dir, recursive = TRUE)
log_msg("Space folder: ", length(files), " files, ", round(sum(file.size(file.path(space_dir, files))) / 1e6), " MB")
log_msg("---- E02 finished: ", space_dir)
