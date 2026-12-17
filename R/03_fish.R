# Step 03: fish data ------------------------------------------------------------------------------------------------
#   1. FWIS extract   the fish tables of the Flowing Waters Information System, in data/raw/fwis/<date>/ with a
#                     manifest (table, rows, columns, md5). An extract that is already there is used; without one,
#                     the tables are downloaded (credentials FWIS_username and FWIS_password in .Renviron).
#   2. Surveys        OSAP electrofishing surveys, snapped to the nearest AEC V3 real channel, with the exclusions
#                     listed in the attrition table (coordinates, area, years, distance to the channel, waterbodies,
#                     lake and shoreline points, duplicates). Only single-pass data are used: a multi-pass survey
#                     contributes its first pass.
#   3. Catch          species codes merged into taxa (lookups/taxa.csv); the density per 100 m2 of every survey and
#                     taxon. A taxon is modelled if it is present in at least 10% of the surveys used. Codes above
#                     species level that fit no taxon (mixed bulk records) are dropped.
#   4. Mass           the biomass per 100 m2 and the mean mass per fish of every survey and taxon, from the catch
#                     summary and from the weighed fish. Mass is not modelled; it is joined to the catch table for
#                     anyone who wants to use it.
#   5. Observed       the median density per reach and taxon (for the app)
# Reads the AEC V3 reaches (step 01), so it can run alongside step 02.
# Writes (data/interim/fish/): surveys.csv, attrition.csv, taxa.csv, reach_richness.csv (the richness of the whole
#   catch per reach), catch.csv, observed.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("03_fish")

FWIS_URL <- "https://www.comap.ca/fwis/wideR.php"
# table = the column its download is split by, one request per year (the server fails on a whole large table);
# NA: the whole table at once
FWIS_TABLES <- c(tblFishSummaryOfTotalCatches = "SEYear",          # catch per survey, pass and species
                 tblFishSE = "SampleEventDate",                    # survey details, one row per pass
                 tblFishInd = "SampleEventDate",                   # individually weighed and measured fish
                 tblFishBulk = "SampleEventDate",                  # fish weighed together, with their count
                 lkpSpeciesHabitatRequirement = NA)                # optimum temperature of each species
YEARS <- c(1995, 2025)            # survey years used
SNAP_MAX_M <- 250                 # surveys farther than this from an AEC V3 real channel are excluded
LAKE_CHANNEL_MIN_M <- 50          # a likely lake or shoreline survey: the real channel farther than this ...
LAKE_VIRTUAL_MAX_M <- 25          # ... and a virtual connector or shoreline closer than this (and than the channel)
EFFORT_RANGE_S_M2 <- c(2, 60)     # shock seconds per m2 outside this range are implausible and set to missing
MIN_PRESENCE <- 0.10              # a taxon is modelled if present in at least this share of the surveys used
NOT_MODELLED <- "Cyprinidae"      # not a taxon: minnow species that are often recorded together

# ---- 1. FWIS extract ----------------------------------------------------------------------------------------------
# A small client for the FWIS data API. The credentials are never printed, logged or written to a file.
fwis_post <- function(body, encode = "json") {
  response <- httr::POST(FWIS_URL, body = body, encode = encode, httr::timeout(3600))
  text <- httr::content(response, "text", encoding = "UTF-8")
  if (httr::http_error(response) || !jsonlite::validate(text)) {
    stop("FWIS: HTTP ", httr::status_code(response), ", no valid JSON returned")
  }
  out <- jsonlite::fromJSON(text)
  if (is.list(out) && "error" %in% names(out)) stop("FWIS: ", paste(unlist(out$error), collapse = " "))
  out
}

fwis_login <- function() {
  # R started from a shell that sets HOME reads only ~/.Renviron, so the R user folders are read as well
  if (Sys.getenv("FWIS_username") == "") {
    user_files <- c(file.path(Sys.getenv("R_USER"), ".Renviron"),
                    file.path(Sys.getenv("USERPROFILE"), "Documents", ".Renviron"))
    for (file in user_files[file.exists(user_files)]) readRenviron(file)
  }
  user <- Sys.getenv("FWIS_username")
  password <- Sys.getenv("FWIS_password")
  if (user == "" || password == "") stop("FWIS credentials missing: set FWIS_username and FWIS_password in .Renviron")
  invisible(fwis_post(list(Username = user, Password = password, cls_logon_submit = 1), encode = "form"))
}

# The selected columns of a table, all as text. Binary columns come base64-encoded and are written as hex ("0x...").
fwis_select <- function(table, columns, where = NULL) {
  d <- fwis_post(list(table = table, action = "select", colsSelected = as.list(columns), colsWhere = where,
                      logical = "AND", geoConstraint = 0))
  if (!is.data.frame(d) || nrow(d) == 0) return(NULL)
  # the first row flags the binary columns with a 1
  flags <- suppressWarnings(as.numeric(unlist(d[1, ])))
  binary <- names(d)[flags %in% 1]
  d <- d[-1, , drop = FALSE]
  for (col in binary) {
    for (i in which(!is.na(d[[col]]))) {
      bytes <- as.character(base64enc::base64decode(d[[col]][i]))
      d[[col]][i] <- paste0("0x", paste(bytes, collapse = ""))
    }
  }
  as_tibble(d) %>% mutate(across(everything(), as.character))
}

# Every column of a table (as listed in tblDataAPI). With `by` (a year or date column) the download is split into
# one request per year, and the row count of a query of `by` alone checks that the pieces add up to the table.
fwis_table <- function(table, by = NA) {
  api <- fwis_post(list(table = "tblDataAPI", action = "select", colsSelected = list("tbldColName"),
                        colsWhere = list(tbldUserTblName = c("=", table)), orderbyCols = list("tbldOrdering"),
                        logical = "AND", geoConstraint = 0))
  columns <- gsub("Â", "", api$tbldColName[-1])
  if (is.na(by)) return(fwis_select(table, columns))

  years <- substr(fwis_select(table, by)[[by]], 1, 4)
  if (!all(grepl("^[0-9]{4}$", years))) stop("FWIS ", table, ": rows without a year in ", by)
  pieces <- list()
  for (year in sort(unique(years))) {
    condition <- if (grepl("Year$", by)) c("=", year) else c("like", paste0(year, "%"))
    pieces[[year]] <- fwis_select(table, columns, where = setNames(list(condition), by))
  }
  d <- bind_rows(pieces)
  if (nrow(d) != length(years)) stop("FWIS ", table, ": ", nrow(d), " rows downloaded, ", length(years), " in the table")
  d
}

extracts <- sort(list.dirs(path_raw("fwis"), recursive = FALSE))
if (length(extracts) == 0) {
  fwis_dir <- path_raw("fwis", format(Sys.Date()))
  dir.create(fwis_dir, recursive = TRUE)
  log_msg("FWIS extract into ", fwis_dir)
  fwis_login()
  manifest <- list()
  for (table in names(FWIS_TABLES)) {
    d <- fwis_table(table, by = FWIS_TABLES[[table]])
    csv <- file.path(fwis_dir, paste0(table, ".csv"))
    write_csv(d, csv, na = "")
    log_msg(table, ": ", nrow(d), " rows, ", ncol(d), " columns")
    manifest[[table]] <- tibble(table = table, split_by = FWIS_TABLES[[table]], rows = nrow(d), columns = ncol(d),
                                downloaded = format(Sys.time()), md5 = unname(tools::md5sum(csv)))
  }
  write_csv(bind_rows(manifest), file.path(fwis_dir, "manifest_fwis.csv"))
} else {
  fwis_dir <- extracts[length(extracts)]          # the latest extract
}
log_msg("FWIS extract: ", basename(fwis_dir))

read_fwis <- function(table) {
  read_csv(file.path(fwis_dir, paste0(table, ".csv")), show_col_types = FALSE, guess_max = 1e6)
}

# ---- 2. Surveys ---------------------------------------------------------------------------------------------------
summary_catch <- read_fwis("tblFishSummaryOfTotalCatches") %>%
  filter(OSAPSE == 1, SampleEventType == "(Electro) Fish Sampling")

# Single-pass data only: multi-pass surveys contribute their first pass (the lowest run recorded)
passes <- summary_catch %>%
  group_by(SampleEventID) %>%
  summarise(first_run = min(Run), passes = n_distinct(Run))

# Effort of the first pass: shock seconds (one row per pass); zero and negative codes are missing
effort <- read_fwis("tblFishSE") %>%
  transmute(SampleEventID, first_run = RunNumber, shock_seconds = suppressWarnings(as.numeric(ShockDuration))) %>%
  distinct(SampleEventID, first_run, .keep_all = TRUE) %>%
  mutate(shock_seconds = if_else(shock_seconds > 0, shock_seconds, NA_real_))

surveys <- summary_catch %>%
  distinct(SampleEventID, .keep_all = TRUE) %>%
  transmute(SampleEventID, site = SiteCode, stream = StreamName, date = as.Date(SampleDate), year = SEYear,
            lat = Latitude, lon = Longitude, usable_area_m2 = UsableArea) %>%
  left_join(passes, by = "SampleEventID") %>%
  left_join(effort, by = c("SampleEventID", "first_run"))

# Implausible effort (very high at tiny sites and very low at very large ones, likely errors in the recorded area or
# time) is set to missing; the survey keeps its catch and area
effort_s_m2 <- surveys$shock_seconds / surveys$usable_area_m2
surveys$effort_implausible <- !is.na(effort_s_m2) &
  (effort_s_m2 < EFFORT_RANGE_S_M2[1] | effort_s_m2 > EFFORT_RANGE_S_M2[2])
surveys$shock_seconds[surveys$effort_implausible] <- NA

# For each survey inside a model unit: the nearest AEC V3 real channel, the distance to the nearest virtual connector
# or shoreline, and whether the survey lies inside an AEC waterbody
located <- filter(surveys, !is.na(lat), !is.na(lon))
points <- st_as_sf(located, coords = c("lon", "lat"), crs = 4326)
units <- model_units()
snapped <- list()
for (i in seq_len(nrow(units))) {
  wu <- units$work_unit[i]
  aec <- aec_layers(wu)
  p <- st_transform(points, st_crs(aec$reaches))
  p <- p[lengths(st_intersects(p, aec$boundary)) > 0, ]
  if (nrow(p) == 0) next

  reaches <- st_zm(aec$reaches)
  channels <- filter(reaches, Network_Line_Type == "Real Channel")
  virtual <- filter(reaches, Network_Line_Type %in% c("Shoreline Virtual Connector", "Virtual Connector"))
  waterbodies <- st_make_valid(read_sf(units$gpkg[i], paste0(wu, "_Waterbody")))

  nearest <- st_nearest_feature(p, channels)
  nearest_virtual <- st_nearest_feature(p, virtual)
  snapped[[wu]] <- tibble(
    SampleEventID = p$SampleEventID,
    work_unit = wu,
    ProvReachID = channels$ProvReachID[nearest],
    channel_m = as.numeric(st_distance(p, channels[nearest, ], by_element = TRUE)),
    virtual_m = as.numeric(st_distance(p, virtual[nearest_virtual, ], by_element = TRUE)),
    in_waterbody = lengths(st_intersects(p, waterbodies)) > 0
  )
  log_msg(wu, ": ", nrow(p), " surveys snapped")
}
snapped <- bind_rows(snapped) %>%
  arrange(channel_m) %>%
  distinct(SampleEventID, .keep_all = TRUE)       # a point on a shared unit boundary keeps the nearer channel

surveys <- surveys %>%
  left_join(snapped, by = "SampleEventID") %>%
  mutate(likely_lake = virtual_m < LAKE_VIRTUAL_MAX_M & virtual_m < channel_m & channel_m > LAKE_CHANNEL_MIN_M) %>%
  arrange(site, date, SampleEventID)

# Each survey gets the first exclusion that applies; the attrition table counts them in this order
outside_years <- paste0("outside ", YEARS[1], "-", YEARS[2])
far_from_channel <- paste0("more than ", SNAP_MAX_M, " m from a real channel")
surveys <- surveys %>% mutate(exclusion = case_when(
  is.na(lat) | is.na(lon)                       ~ "no coordinates",
  is.na(usable_area_m2) | usable_area_m2 <= 0   ~ "no usable area",
  first_run > 1                                 ~ "first pass not recorded",
  !between(year, YEARS[1], YEARS[2])            ~ outside_years,
  is.na(ProvReachID)                            ~ "outside the study area",
  channel_m > SNAP_MAX_M                        ~ far_from_channel,
  in_waterbody                                  ~ "inside an AEC waterbody",
  likely_lake                                   ~ "likely lake or shoreline",
  TRUE                                          ~ NA_character_))

# The same survey entered twice (e.g. under two projects): the same date and the same location within about 10 m.
# Site codes alone are not unique (some projects reuse codes such as "001" across streams). The first is kept.
remaining <- which(is.na(surveys$exclusion))
key <- paste(surveys$date, round(surveys$lat, 4), round(surveys$lon, 4))[remaining]
surveys$exclusion[remaining[duplicated(key)]] <- "duplicate (same date and location)"

exclusion_steps <- c("no coordinates", "no usable area", "first pass not recorded", outside_years,
                     "outside the study area", far_from_channel, "inside an AEC waterbody",
                     "likely lake or shoreline", "duplicate (same date and location)")
excluded <- table(factor(surveys$exclusion, levels = exclusion_steps))
attrition <- tibble(step = c("OSAP electrofishing surveys", paste("excluded:", exclusion_steps), "surveys used"),
                    surveys = c(nrow(surveys), as.integer(excluded), sum(is.na(surveys$exclusion))))
write_csv(surveys, path_int("fish", "surveys.csv"))
write_csv(attrition, path_int("fish", "attrition.csv"))
used <- filter(surveys, is.na(exclusion))
log_msg(nrow(used), " of ", nrow(surveys), " surveys used, at ", n_distinct(used$ProvReachID), " reaches; ",
        sum(used$passes > 1), " multi-pass surveys reduced to their first pass; ",
        sum(used$effort_implausible), " with implausible effort set to missing")

# ---- 3. Catch per survey and taxon --------------------------------------------------------------------------------
taxa_lookup <- lookup("taxa")
catch_rows <- summary_catch %>%
  inner_join(select(used, SampleEventID, first_run), by = "SampleEventID") %>%
  filter(Run == first_run, !is.na(SpeciesCode)) %>%                        # no species code: a survey without catch
  left_join(select(taxa_lookup, code, taxon), by = c("SpeciesCode" = "code"))
unknown <- filter(catch_rows, is.na(taxon))
if (nrow(unknown) > 0) {
  log_msg("species codes not in lookups/taxa.csv (rows dropped): ",
          paste(unique(paste(unknown$SpeciesCode, unknown$CommonName)), collapse = ", "))
}
catch_rows <- filter(catch_rows, !is.na(taxon))

# The rows of one survey and taxon add up (several species of a taxon, life stages). The biomass is missing when any
# of the rows has no weight.
catch <- catch_rows %>%
  group_by(SampleEventID, taxon) %>%
  summarise(n_fish = sum(NumberOfFish),
            density_100m2 = sum(NumberOfFishPer100m2),
            biomass_g_100m2 = if (anyNA(TotalWeightPer100m2)) NA_real_ else sum(TotalWeightPer100m2),
            .groups = "drop") %>%
  filter(density_100m2 > 0)

# Taxa: the share of the surveys used in which each was caught. The traits of a taxon come from its most often
# recorded species, the optimum temperature from the FWIS habitat table.
members <- count(catch_rows, taxon, code = SpeciesCode, name = "records")
species_codes <- members %>%
  group_by(taxon) %>%
  summarise(species_codes = paste(sort(code), collapse = "+"))
dominant <- members %>%
  group_by(taxon) %>%
  slice_max(records, n = 1, with_ties = FALSE) %>%
  ungroup()
optimum <- read_fwis("lkpSpeciesHabitatRequirement") %>%
  select(code = FWISFishCode, opt_temp = OPT_TEMP) %>%
  filter(!is.na(opt_temp)) %>%
  distinct(code, .keep_all = TRUE)

taxa <- catch %>%
  count(taxon, name = "surveys_present") %>%
  mutate(presence = surveys_present / nrow(used),
         modelled = presence >= MIN_PRESENCE & !taxon %in% NOT_MODELLED) %>%
  left_join(species_codes, by = "taxon") %>%
  left_join(select(dominant, taxon, code), by = "taxon") %>%
  left_join(select(taxa_lookup, -taxon), by = "code") %>%
  left_join(optimum, by = "code") %>%
  rename(traits_from_code = code) %>%
  arrange(desc(presence))
write_csv(taxa, path_int("fish", "taxa.csv"))
modelled <- taxa$taxon[taxa$modelled]
log_msg(length(modelled), " taxa modelled (present in >= ", 100 * MIN_PRESENCE, "% of surveys): ",
        paste(modelled, collapse = ", "))

# The richness of the catch at each reach, over the surveys used: the mean number of taxa per survey and the number
# of taxa ever caught there, for the modelled taxa and for all taxa of the catch
caught <- catch %>%
  left_join(select(used, SampleEventID, ProvReachID), by = "SampleEventID") %>%
  mutate(is_modelled = taxon %in% modelled)
taxa_per_survey <- caught %>%
  group_by(SampleEventID) %>%
  summarise(taxa_modelled = sum(is_modelled), taxa_all = n(), .groups = "drop")
taxa_ever <- caught %>%
  group_by(ProvReachID) %>%
  summarise(richness_modelled_total = n_distinct(taxon[is_modelled]), richness_all_total = n_distinct(taxon),
            .groups = "drop")
reach_richness <- used %>%
  select(ProvReachID, SampleEventID) %>%
  left_join(taxa_per_survey, by = "SampleEventID") %>%
  group_by(ProvReachID) %>%
  summarise(richness_modelled_mean = mean(coalesce(taxa_modelled, 0L)),
            richness_all_mean = mean(coalesce(taxa_all, 0L)), .groups = "drop") %>%
  left_join(taxa_ever, by = "ProvReachID") %>%
  mutate(richness_modelled_total = coalesce(richness_modelled_total, 0L),
         richness_all_total = coalesce(richness_all_total, 0L))
write_csv(reach_richness, path_int("fish", "reach_richness.csv"))

# Every survey used x every modelled taxon, with zeros where the taxon was not caught
catch <- tidyr::expand_grid(SampleEventID = used$SampleEventID, taxon = modelled) %>%
  left_join(catch, by = c("SampleEventID", "taxon")) %>%
  mutate(present = !is.na(n_fish),
         n_fish = coalesce(n_fish, 0),
         density_100m2 = coalesce(density_100m2, 0),
         biomass_g_100m2 = if_else(present, biomass_g_100m2, 0)) %>%
  left_join(select(used, SampleEventID, ProvReachID, work_unit, year), by = "SampleEventID")

# ---- 4. Mass per fish (not modelled) ------------------------------------------------------------------------------
# Three versions of the mean mass per fish (g) of a survey and taxon: from the catch summary (biomass / density),
# from the individually weighed fish, and from all weighed fish (individual and bulk). share_weighed is the share of
# the catch that was weighed. Surveys flagged for an imprecise scale are marked; no mass is removed or corrected.
taxon_of_code <- select(taxa_lookup, FWISFishCode = code, taxon)
imprecise <- read_fwis("tblFishSE") %>%
  group_by(SampleEventID) %>%
  summarise(imprecise_scale = any(ImpreciseWeighScale == 1, na.rm = TRUE))

individual <- read_fwis("tblFishInd") %>%
  inner_join(select(used, SampleEventID, first_run), by = "SampleEventID") %>%
  filter(RunNumber == first_run, !is.na(Weight), Weight > 0) %>%
  inner_join(taxon_of_code, by = "FWISFishCode") %>%
  group_by(SampleEventID, taxon) %>%
  summarise(n_weighed = n(), weight_weighed_g = sum(Weight), .groups = "drop")

bulk <- read_fwis("tblFishBulk") %>%
  inner_join(select(used, SampleEventID, first_run), by = "SampleEventID") %>%
  filter(RunNumber == first_run, !is.na(BulkWeight), BulkWeight > 0, FishCount > 0) %>%
  inner_join(taxon_of_code, by = "FWISFishCode") %>%
  group_by(SampleEventID, taxon) %>%
  summarise(n_bulk = sum(FishCount), weight_bulk_g = sum(BulkWeight), .groups = "drop")

catch <- catch %>%
  left_join(individual, by = c("SampleEventID", "taxon")) %>%
  left_join(bulk, by = c("SampleEventID", "taxon")) %>%
  left_join(imprecise, by = "SampleEventID") %>%
  mutate(n_weighed = coalesce(n_weighed, 0L),
         n_bulk = coalesce(n_bulk, 0),
         weight_all_g = coalesce(weight_weighed_g, 0) + coalesce(weight_bulk_g, 0),
         imprecise_scale = coalesce(imprecise_scale, FALSE),
         mass_summary_g = if_else(present, biomass_g_100m2 / density_100m2, NA_real_),
         mass_individual_g = if_else(n_weighed > 0, weight_weighed_g / n_weighed, NA_real_),
         mass_all_weighed_g = if_else(n_weighed + n_bulk > 0, weight_all_g / (n_weighed + n_bulk), NA_real_),
         share_weighed = if_else(present, pmin(1, (n_weighed + n_bulk) / n_fish), NA_real_)) %>%
  select(-weight_all_g)
write_csv(catch, path_int("fish", "catch.csv"))
log_msg("mass per fish for ", sum(!is.na(catch$mass_summary_g)), " of ", sum(catch$present),
        " survey x taxon catches (not modelled)")

# ---- 5. Observed values per reach ---------------------------------------------------------------------------------
observed <- catch %>%
  group_by(ProvReachID, taxon) %>%
  summarise(surveys = n(), median_density_100m2 = median(density_100m2), .groups = "drop")
write_csv(observed, path_int("fish", "observed.csv"))
log_msg("---- step 03 finished: ", nrow(catch), " survey x taxon rows")
