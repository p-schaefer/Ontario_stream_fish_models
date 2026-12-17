# Export 2: the app as a folder to publish on Posit Connect Cloud --------------------------------------------------
# One folder with the app, the database of step 10 (summaries only, no FWIS survey records) and the land-cover raster
# of the catchment summaries beside it, and manifest.json, the list of the R packages the app needs (with the
# versions installed here). The app finds the database beside it. Publish from R, once per machine after
# rsconnect::connectCloudUser() (it opens the browser to authorize):
#   rsconnect::deployApp(appDir = "data/interim/export/connect_cloud", appName = "<name>")
# deployApp() writes the record of where the app was published into the folder (rsconnect/). This script keeps that
# record when it builds the folder again, so that the next deployApp() updates the same app at the same address.
# The folder must stay under the upload limit of the plan (1 GiB on the free plan).
# The script stops if the database has the survey identifier, or if the folder is over the limit.
# Reads outputs/release/ (step 10) and app/. Writes export/connect_cloud/ under data/interim/: the files of the app,
#   explorer.duckdb, land_cover.tif, manifest.json
# Needs the package rsconnect. Run from this folder after step 10: Rscript R/export/E02_connect_cloud.R

if (!exists("cfg")) source(file.path("R", "functions.R"))
if (pub_draft) stop("the exports are built from the full run (or the test windows), not from draft mode")
start_log("E02_connect_cloud")
library(DBI)

UPLOAD_LIMIT_BYTES <- 1024^3                    # the free plan's limit of one upload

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

app_dir <- path_int("export", "connect_cloud")
dir.create(app_dir, recursive = TRUE, showWarnings = FALSE)
built_before <- list.files(app_dir, all.files = TRUE, no.. = TRUE)
unlink(file.path(app_dir, setdiff(built_before, "rsconnect")), recursive = TRUE)

# The app (without its README, which describes running it from this folder), with the database and the land-cover
# raster beside it
app_files <- setdiff(list.files(file.path(pub_dir, "app"), recursive = TRUE), "README.md")
for (f in app_files) {
  dir.create(dirname(file.path(app_dir, f)), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(pub_dir, "app", f), file.path(app_dir, f))
}
file.copy(db_file, file.path(app_dir, "explorer.duckdb"))
file.copy(land_cover_file, file.path(app_dir, "land_cover.tif"))

# manifest.json: the packages found in the code of the app, at the versions of this library
rsconnect::writeManifest(appDir = app_dir, quiet = TRUE)
manifest <- jsonlite::read_json(file.path(app_dir, "manifest.json"))
log_msg("manifest: R ", manifest$platform, ", ", length(manifest$packages), " packages")

files <- list.files(app_dir, recursive = TRUE)
files <- files[!startsWith(files, "rsconnect/")]
folder_bytes <- sum(file.size(file.path(app_dir, files)))
log_msg("app folder: ", length(files), " files, ", round(folder_bytes / 1e6), " MB")
if (folder_bytes > UPLOAD_LIMIT_BYTES) stop("the app folder is over the upload limit of ", UPLOAD_LIMIT_BYTES, " bytes")
log_msg("---- E02 finished: ", app_dir)
