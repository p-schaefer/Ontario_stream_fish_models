# Export 1: Zenodo archive ------------------------------------------------------------------------------------------
# One zip file of this folder for the data repository, without the FWIS survey records. The FWIS data terms allow
# summaries and metadata to be shared, but not individual surveys with enough detail to trace their source.
# Archived: the code, the lookups, the package sources, the outputs (with the database of step 10, which holds
# summaries only), the downloads of step 01 and the outputs of the steps in data/interim/. Left out:
#   - the FWIS extract, and every table with one row per survey (those with the column SampleEventID): the surveys
#     and their catch (step 03), the model table (step 04), the out-of-sample values per survey (step 06), the SHAP
#     values per survey (step 08) and the per-survey files of the supporting analyses;
#   - the cached basemap tiles (the tile provider's terms do not allow redistribution) and the done markers (a rerun
#     from the archive starts at step 01 and needs an FWIS extract of its own);
#   - the compiled Python file in R/ (it holds the path of the machine that made it), and of the log folder every
#     file that is not the log of a step or of a supporting analysis (the logs of the exports among them: this
#     script is still writing its own).
# The script stops if step 10 has not run to its end (it writes its checksums last), or if its database or its
# Parquet files have the survey identifier.
# Writes export/zenodo/ under data/interim/: <ARCHIVE_NAME>.zip, and archive_files.csv (path, bytes and md5 of every
#   archived file; also inside the zip)
# Run from this folder after step 10: Rscript R/export/E01_zenodo.R

if (!exists("cfg")) source(file.path("R", "functions.R"))
if (pub_draft) stop("the exports are built from the full run (or the test windows), not from draft mode")
start_log("E01_zenodo")
library(DBI)

ARCHIVE_NAME <- "stream_fish_landscape_models"
ZIP_COMPRESSION <- 6                             # 1 (fast) to 9 (small)
SURVEY_IDENTIFIER <- "SampleEventID"             # a table with this column has one row per survey: left out

relative <- function(path) sub(paste0("^", pub_dir, "/"), "", path)
int <- relative(interim_dir)                     # data/interim (data/test for the test windows)
out <- relative(outputs_dir)                     # outputs (data/test/outputs)

ARCHIVED <- c("README.md", "LICENSE", "config.yml", "run.R", "setup.R", "environment.yml", "renv.lock",
              "R", "app", "lookups", "software", out, "data/raw", int)
LEFT_OUT <- c("data/raw/fwis",                   # the FWIS extract
              "data/raw/basemap",                # cached basemap tiles
              "R/__pycache__",                   # compiled Python
              file.path(int, c("done", "export")))
# The logs that are archived: one per step and per supporting analysis, named after its script
scripts <- c(list.files(file.path(pub_dir, "R"), pattern = "^[0-9]{2}[a-z]?_.*[.]R$"),
             list.files(file.path(pub_dir, "R", "support"), pattern = "^S[0-9]{2}_.*[.]R$"))
step_logs <- file.path(int, "logs", sub("[.]R$", ".log", scripts))

zip_dir <- path_int("export", "zenodo")
unlink(zip_dir, recursive = TRUE)
dir.create(zip_dir, recursive = TRUE)
zip_file <- file.path(zip_dir, paste0(ARCHIVE_NAME, ".zip"))

# ---- 1. The database of step 10 ------------------------------------------------------------------------------------
db_file <- path_out("release", "explorer.duckdb")
if (!file.exists(db_file)) stop("database not found: ", relative(db_file), " (run step 10)")
# step 10 writes its checksums last: without them it has not run to its end
if (!file.exists(path_out("release", "checksums.csv"))) stop("step 10 has not finished (no checksums): run it again")
con <- dbConnect(duckdb::duckdb(), db_file, read_only = TRUE)
with_identifier <- dbGetQuery(con, paste0("SELECT table_name FROM information_schema.columns WHERE column_name = '",
                                          SURVEY_IDENTIFIER, "'"))
dbDisconnect(con, shutdown = TRUE)
parquet_schema <- readLines(path_out("release", "parquet", "schema.sql"))
if (nrow(with_identifier) > 0 || any(grepl(SURVEY_IDENTIFIER, parquet_schema, fixed = TRUE))) {
  stop("the database of step 10 has survey records (", paste(with_identifier$table_name, collapse = ", "),
       "): rebuild it with step 10")
}

# ---- 2. Files ------------------------------------------------------------------------------------------------------
files <- character(0)
for (item in ARCHIVED) {
  path <- file.path(pub_dir, item)
  if (dir.exists(path)) {
    files <- c(files, file.path(item, list.files(path, recursive = TRUE, all.files = TRUE)))
  } else if (file.exists(path)) {
    files <- c(files, item)
  }
}
files <- unique(files)
left_out <- rep(FALSE, length(files))
for (item in LEFT_OUT) left_out <- left_out | files == item | startsWith(files, paste0(item, "/"))
left_out <- left_out | (startsWith(files, paste0(int, "/logs/")) & !files %in% step_logs)
if (pub_test) left_out <- left_out | startsWith(files, "data/raw/")     # test windows: no shared downloads
files <- files[!left_out]

# Every table is opened, and those with the survey identifier in their header are left out
tabular <- files[grepl("[.](csv|csv[.]gz|tsv)$", files)]
per_survey <- character(0)
for (f in tabular) {
  header <- readLines(gzfile(file.path(pub_dir, f)), n = 1, warn = FALSE)
  if (length(header) == 1 && grepl(SURVEY_IDENTIFIER, header, fixed = TRUE)) per_survey <- c(per_survey, f)
}
files <- setdiff(files, per_survey)
log_msg("files: ", length(files), " archived; left out: ", sum(left_out), " in the left-out folders and among the ",
        "logs, and ", length(per_survey), " tables with one row per survey: ", paste(per_survey, collapse = ", "))

# ---- 3. Zip --------------------------------------------------------------------------------------------------------
# The file list with checksums, then the zip with the file list in it
listed <- tibble(path = files, bytes = file.size(file.path(pub_dir, files)),
                 md5 = unname(tools::md5sum(file.path(pub_dir, files))))
write_csv(listed, file.path(zip_dir, "archive_files.csv"))

started <- Sys.time()
zip::zip(zip_file, files = files, root = pub_dir, mode = "mirror", compression_level = ZIP_COMPRESSION)
zip::zip_append(zip_file, files = "archive_files.csv", root = zip_dir, mode = "mirror")
log_msg("zip: ", nrow(listed), " files, ", round(sum(listed$bytes) / 1e9, 2), " GB in, ",
        round(file.size(zip_file) / 1e9, 2), " GB zipped, ",
        round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " min")

# The zip against the file list
in_zip <- zip::zip_list(zip_file)$filename
in_zip <- in_zip[!grepl("/$", in_zip)]
if (!setequal(in_zip, c(listed$path, "archive_files.csv"))) stop("the zip does not hold the listed files")
log_msg("---- E01 finished: ", relative(zip_file))
