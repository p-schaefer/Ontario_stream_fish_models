# Step 02: landscape ------------------------------------------------------------------------------------------------
# For each AEC V3 work unit of the models (config model_units), then those that are only predicted:
#   1. hydrology   the stream network from the unit's OIH 30 m hydro-enforced DEM and the AEC V3 lines (ihydro): the
#                  lines are burned in and give the stream heads, depressions are breached, and everything else is
#                  left at ihydro's defaults. The DEM is cut to the work unit, and no-data cells enclosed by
#                  elevations are set to the lowest elevation around them. Links run from confluence to confluence,
#                  and are also split where an AEC reach ends between confluences, so that such a reach has a link,
#                  and a catchment, of its own.
#   2. land cover  OLCC v2 on the unit's DEM grid: a 1/NA layer per land-cover class (nr_*) and the land disturbance
#                  index LDI (class weights x 100, lookups/landcover.csv)
#   3. attributes  the class shares and the LDI mean of every link's catchment, unweighted (lumped) and under four
#                  distance weightings. A class absent from the unit has no column.
#   4. pairing     each AEC V3 real-channel reach paired with an ihydro link, with a quality class (pair_reaches)
# Several work units run at once on R workers (config compute). Each part writes a done marker, so a rerun continues
# where it stopped; deleting attributes_<unit>.done, say, redoes the attributes of that unit.
# Writes (data/interim/): ihydro/<unit>.gpkg, ihydro/<unit>_loi.gpkg, attributes/<unit>.csv, pairing/<unit>.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
start_log("02_landscape")

# The AEC lines given to ihydro: the channels, and the connectors that carry them through waterbodies and along shores
BURN_LINE_TYPES <- c("Real Channel", "Shoreline Virtual Connector", "Virtual Connector")
# Links are not split closer than this many cells to a confluence of the AEC lines or of the derived streams
SPLIT_MIN_CELLS <- 3
# The models use the HAiFLS and iFLO shares; the other weightings are kept for comparison
WEIGHTINGS <- c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO")
LDI_STATS <- c("mean", "sd")
# Inverse-distance weight of a cell at flow-path distance x (m): (x / 1000 + 1)^-1
INV_DISTANCE_PER_M <- 0.001
# Share of the machine's memory for one attribute run (ihydro needs more than 0.1; several units run at once)
MEMORY_SHARE <- 0.15

process_unit <- function(unit) {
  library(ihydro)
  wu <- unit$work_unit
  files <- unit_files(unit$name)
  verbose <- !pub_worker
  whitebox::wbt_max_procs(wbt_threads)

  # 1. Stream network ---------------------------------------------------------------------------------------------
  if (!is_done("hydrology", wu)) {
    started <- Sys.time()
    temp <- tempfile("pub_")
    dir.create(temp)
    unlink(files$hydrology)

    aec <- aec_layers(wu)
    region <- unit_region(wu, aec)
    burn <- aec$reaches %>%
      filter(Network_Line_Type %in% BURN_LINE_TYPES) %>%
      st_zm() %>%
      st_filter(region)

    dem <- oih_dem(unit$oih_packages)
    dem <- crop(dem, vect(st_transform(region, crs(dem))), mask = TRUE)
    nodata_before <- global(dem, "isNA")[1, 1]
    dem <- fill_enclosed_nodata(dem)
    cells_filled <- nodata_before - global(dem, "isNA")[1, 1]
    writeRaster(dem, file.path(temp, "dem.tif"))
    log_msg(wu, ": DEM ", nrow(dem), " x ", ncol(dem), " cells (OIH ", unit$oih_packages, "), ", cells_filled,
            " enclosed no-data cells filled, ", nrow(burn), " AEC lines burned")

    # flow directions and streams from the DEM and the AEC lines
    flowdir <- process_flowdir(
      dem = file.path(temp, "dem.tif"),
      output_filename = files$hydrology,
      burn_streams = st_transform(burn, crs(dem)),
      stream_heads = "burn_streams",
      depression_corr = "breach",
      temp_dir = temp,
      verbose = verbose
    )

    # the split points, chosen once the streams are known: the reach ends between confluences
    min_distance <- SPLIT_MIN_CELLS * res(dem)[1]
    splits <- reach_end_splits(st_transform(st_zm(aec$reaches), crs(dem)), min_distance)
    splits <- st_filter(splits, st_transform(region, crs(dem)))
    splits <- splits[far_from(splits, derived_confluences(files$hydrology), min_distance), ]
    log_msg(wu, ": links split at ", nrow(splits), " reach ends between confluences")

    # links, their catchments and the flow paths between them
    generate_vectors(flowdir, points = splits, site_id_col = "split_reach", snap_distance = 2 * res(dem)[1],
                     break_on_noSnap = FALSE, temp_dir = temp, verbose = verbose)
    trace_flowpaths(flowdir, temp_dir = temp, verbose = verbose)

    unlink(temp, recursive = TRUE)
    mark_done("hydrology", wu, started, oih = unit$oih_packages, ihydro = as.character(packageVersion("ihydro")),
              ihydro_built = packageDescription("ihydro")$Built)
  }

  # 2. Land cover -------------------------------------------------------------------------------------------------
  if (!is_done("loi", wu)) {
    started <- Sys.time()
    temp <- tempfile("pub_")
    dir.create(temp)
    unlink(files$loi)

    classes <- lookup("landcover")
    dem <- read_ihydro(as.ihydro(files$hydrology), "dem_final")
    olcc <- olcc_raster()
    dem_box <- project(as.polygons(ext(dem), crs = crs(dem)), crs(olcc))
    land_cover <- project(crop(olcc, dem_box, snap = "out"), dem, method = "near")
    land_cover <- mask(land_cover, dem)

    class_names <- sort(unique(classes$narrow))
    class_number <- match(classes$narrow, class_names)
    layers <- classify(land_cover, cbind(classes$code, class_number), others = NA)
    layers <- segregate(layers, other = NA)
    names(layers) <- paste0("nr_", class_names[as.integer(names(layers))])
    ldi <- classify(land_cover, cbind(classes$code, 100 * classes$ldi), others = NA)
    names(ldi) <- "LDI"

    writeRaster(layers, file.path(temp, "nr.tif"))
    writeRaster(ldi, file.path(temp, "LDI.tif"))
    log_msg(wu, ": land-cover classes ", paste(names(layers), collapse = ", "))

    process_loi(
      input = as.ihydro(files$hydrology),
      num_inputs = list(LDI = file.path(temp, "LDI.tif")),
      cat_inputs = list(nr = file.path(temp, "nr.tif")),
      output_filename = files$loi,
      temp_dir = temp,
      verbose = verbose
    )
    unlink(temp, recursive = TRUE)
    mark_done("loi", wu, started)
  }

  # 3. Link attributes --------------------------------------------------------------------------------------------
  if (!is_done("attributes", wu)) {
    started <- Sys.time()
    temp <- tempfile("pub_")
    dir.create(temp)
    unlink(files$attributes)

    # ihydro rebuilds the inverse-distance function from its text, so the number is written into it
    inv_distance <- eval(bquote(function(x) (x * .(INV_DISTANCE_PER_M) + 1)^-1))
    fasttrib_points(
      input = as.ihydro(files$hydrology),
      out_filename = files$attributes,
      loi_file = files$loi,
      weighting_scheme = WEIGHTINGS,
      loi_numeric_stats = LDI_STATS,
      inv_function = inv_distance,
      mem_fraction = MEMORY_SHARE,
      temp_dir = temp,
      verbose = verbose
    )
    unlink(temp, recursive = TRUE)
    mark_done("attributes", wu, started)
  }

  # 4. Pairing of AEC reaches and links ---------------------------------------------------------------------------
  if (!is_done("pairing", wu)) {
    started <- Sys.time()
    pairs <- pair_reaches(aec_layers(wu)$reaches, files$hydrology)
    if (pub_test) pairs <- filter(pairs, !is.na(link_id))     # reaches outside the test window
    write_csv(pairs, files$pairing)
    log_msg(wu, ": ", nrow(pairs), " real-channel reaches: ",
            paste(names(table(pairs$class)), table(pairs$class), collapse = ", "))
    mark_done("pairing", wu, started)
  }

  wu
}

# An error in one work unit is logged and the others carry on; the step stops at the end if any failed
run_unit <- function(unit) {
  tryCatch(process_unit(unit), error = function(e) {
    log_msg(unit$work_unit, ": ERROR ", conditionMessage(e))
    paste(unit$work_unit, conditionMessage(e))
  })
}

# ---- Run the work units -------------------------------------------------------------------------------------------
# a unit is finished when all four of its parts are
units <- landscape_units()
finished <- rep(TRUE, nrow(units))
for (i in seq_len(nrow(units))) {
  for (task in c("hydrology", "loi", "attributes", "pairing")) {
    if (!is_done(task, units$work_unit[i])) finished[i] <- FALSE
  }
}
units <- units[!finished, ]
n_workers <- min(cfg$compute$workers, nrow(units))
wbt_threads <- max(1, cfg$compute$cores %/% max(1, n_workers))        # WhiteboxTools threads per work unit
log_msg(nrow(units), " work units to do on ", n_workers, " workers: ", paste(units$work_unit, collapse = ", "),
        " | ihydro ", as.character(packageVersion("ihydro")))

unit_list <- split(units, seq_len(nrow(units)))
if (n_workers > 1) {
  # each worker is an R session of its own: it reads functions.R and gets what this script defines
  cl <- parallel::makeCluster(n_workers)
  parallel::clusterCall(cl, function(dir, test, log) {
    setwd(dir)
    Sys.setenv(PUB_TEST = test, PUB_WORKER = "1")
    source(file.path("R", "functions.R"))
    log_file <<- log
    NULL
  }, pub_dir, Sys.getenv("PUB_TEST"), log_file)
  parallel::clusterExport(cl, c("process_unit", "run_unit", "wbt_threads", "BURN_LINE_TYPES", "SPLIT_MIN_CELLS",
                                "WEIGHTINGS", "LDI_STATS", "INV_DISTANCE_PER_M", "MEMORY_SHARE"))
  results <- parallel::parLapplyLB(cl, unit_list, run_unit, chunk.size = 1)
  parallel::stopCluster(cl)
} else {
  results <- lapply(unit_list, run_unit)
}

failed <- unlist(results)[!unlist(results) %in% units$work_unit]
if (length(failed) > 0) stop(length(failed), " work unit(s) failed: ", paste(failed, collapse = " | "))
log_msg("---- step 02 finished")
