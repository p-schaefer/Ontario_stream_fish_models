# Step 01: inputs ---------------------------------------------------------------------------------------------------
# Downloads every spatial input that is not yet in data/raw/ (Land Information Ontario packages):
#   AEC V3 packages 01-06                                -> GIS/AEC_V3/  (unzipped next to the zips)
#   OIH data packages SW, SE, NE, NC                     -> GIS/         (30 m hydro-enforced DEM, read from the zip)
#   Ontario Land Cover Compilation v2                    -> GIS/
#   Ontario Watershed Boundaries, quaternary (CV blocks, watershed names) and tertiary (watershed names) -> GIS/OWB/
# Then records which OIH packages cover each work unit.
# Writes (data/interim/): manifest_inputs.csv, lookups/work_units.csv
# The FWIS fish data are downloaded in step 03.

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("01_inputs")

# ---- Downloads ----------------------------------------------------------------------------------------------------
lio <- "https://ws.gisetl.lrc.gov.on.ca/fmedatadownload/Packages/"
downloads <- tibble::tribble(
  ~folder,      ~file,                                                          ~url_dir,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package01_LakeErie.zip",               lio,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package02_LakeOntario.zip",            lio,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package03_OttawaStLawrenceRivers.zip", lio,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package04_LakeHuronSouth.zip",         lio,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package05_LakeHuronNorth.zip",         lio,
  "GIS/AEC_V3", "AEC_V3_GeoHub_Rev0_GPKG_Package06_LakeSuperior.zip",           lio,
  "GIS",        "OIH-Data-Package-SW.zip",                                      lio,
  "GIS",        "OIH-Data-Package-SE.zip",                                      lio,
  "GIS",        "OIH-Data-Package-NE.zip",                                      lio,
  "GIS",        "OIH-Data-Package-NC.zip",                                      lio,
  "GIS",        "OntarioLandCoverComp-v2.zip",                                  lio,
  "GIS/OWB",    "OWBQUAT.zip",                                                  paste0(lio, "fgdb/"),
  "GIS/OWB",    "OWBTERT.zip",                                                  paste0(lio, "fgdb/"))

options(timeout = 3600)
for (i in seq_len(nrow(downloads))) {
  file <- downloads$file[i]
  zip <- path_raw(downloads$folder[i], file)

  if (!file.exists(zip) || file.size(zip) == 0) {
    dir.create(dirname(zip), recursive = TRUE, showWarnings = FALSE)
    log_msg("downloading ", file)
    curl::curl_download(paste0(downloads$url_dir[i], file), zip, mode = "wb")
    # the server can return an HTML error page with HTTP 200, so check that the file is a zip archive
    if (!identical(readBin(zip, "raw", 2), as.raw(c(0x50, 0x4b)))) {
      file.remove(zip)
      stop("not a zip archive: ", file)
    }
  }

  # the AEC V3 GeoPackages and the two OWB geodatabases are read unzipped
  unzipped <- file.path(dirname(zip), sub("[.]zip$", "", file))
  if (grepl("GPKG_Package|^OWB", file) && !dir.exists(unzipped)) {
    log_msg("unzipping ", file)
    unzip(zip, exdir = unzipped)
  }
}

zips <- path_raw(downloads$folder, downloads$file)
manifest <- tibble(file = file.path(downloads$folder, downloads$file),
                   url = paste0(downloads$url_dir, downloads$file),
                   bytes = file.size(zips),
                   modified = format(file.mtime(zips)),
                   md5 = unname(tools::md5sum(zips)))
write_csv(manifest, path_int("manifest_inputs.csv"))
log_msg("inputs present: ", nrow(manifest), " files, ", round(sum(manifest$bytes) / 2^30, 1), " GB")

# ---- OIH packages of each work unit -------------------------------------------------------------------------------
# The share of each work unit's area with DEM cells, per OIH package. A unit uses every package that covers at least
# 0.1% of it, ordered by coverage so that the main package comes last. The part of a unit without DEM cells is Great
# Lakes and shoreline area.
units_file <- path_int("lookups", "work_units.csv")
if (!file.exists(units_file)) {
  units <- aec_work_units() %>%
    select(-gpkg) %>%
    mutate(model_unit = work_unit %in% unlist(cfg$model_units))
  coverage <- matrix(NA_real_, nrow(units), length(OIH_CODES), dimnames = list(NULL, paste0("cov_", OIH_CODES)))
  units$oih_packages <- NA_character_

  for (i in seq_len(nrow(units))) {
    covered <- oih_coverage(aec_layers(units$work_unit[i])$boundary)
    coverage[i, ] <- round(covered, 4)
    used <- sort(covered[covered >= 0.001])
    units$oih_packages[i] <- paste(names(used), collapse = "+")
  }

  units <- bind_cols(units, as_tibble(coverage))
  units$dem_coverage <- rowSums(coverage)
  write_csv(units, units_file)
}

units <- read_csv(units_file, show_col_types = FALSE)
log_msg(nrow(units), " AEC V3 work units, ", sum(units$model_unit), " of them model units. OIH packages: ",
        paste(units$work_unit, units$oih_packages, collapse = ", "))
log_msg("---- step 01 finished")
