# Helper functions for the maps (steps 09 and 10): the stream lines of the model units, the basemap, and one map
# panel of a value per reach.

STREAM_WIDTH <- c(0.17, 0.6)      # line width, smallest to largest catchment (0.17 mm = 0.36 pt, the journal's minimum)
SIMPLIFY_M <- 25                  # the stream lines are simplified to this tolerance
BASEMAP <- "Esri.WorldGrayCanvas" # maptiles provider; the tiles are cached in data/raw/basemap

# The stream lines (real channels with predictions) and the outlines of the model units, simplified. Each line
# carries its width (by catchment area), whether it lies inside the area of applicability and whether it was sampled.
read_map_layers <- function(reaches, applicability, sampled_ids) {
  units <- aec_work_units()
  boundary_list <- list()
  line_list <- list()
  for (unit in sort(unique(reaches$work_unit))) {
    gpkg <- units$gpkg[units$work_unit == unit]
    boundary <- read_sf(gpkg, paste0(unit, "_Workunit_Boundary_SimpleGeometry"))
    boundary_list[[unit]] <- st_sf(work_unit = unit, geometry = st_simplify(st_geometry(boundary), dTolerance = 200))
    lines <- read_sf(gpkg, paste0(unit, "_Reach_SimpleGeometry_GeoHub"))
    lines <- lines[lines$Network_Line_Type == "Real Channel" & lines$ProvReachID %in% reaches$ProvReachID, ]
    line_list[[unit]] <- st_sf(ProvReachID = lines$ProvReachID, work_unit = unit,
                               geometry = st_simplify(st_geometry(lines), dTolerance = SIMPLIFY_M))
  }
  streams <- do.call(rbind, line_list)
  catchment <- reaches$hb_UCA[match(streams$ProvReachID, reaches$ProvReachID)]
  streams$width <- STREAM_WIDTH[1] + diff(STREAM_WIDTH) * scales::rescale(log(catchment))
  streams$in_aoa <- applicability$in_aoa[match(streams$ProvReachID, applicability$ProvReachID)]
  streams$sampled <- streams$ProvReachID %in% sampled_ids
  streams <- streams[order(catchment), ]                      # large rivers are drawn last
  list(streams = streams, boundaries = do.call(rbind, boundary_list))
}

# The basemap tiles of an area as plot layers
basemap_layer <- function(area) {
  tiles <- maptiles::get_tiles(st_as_sfc(area), provider = BASEMAP, crop = TRUE, cachedir = path_raw("basemap"))
  d <- as.data.frame(tiles, xy = TRUE)
  d$fill <- rgb(d[[3]], d[[4]], d[[5]], maxColorValue = 255)
  list(geom_raster(data = d, aes(x, y, fill = fill)), scale_fill_identity())
}

# One map of a value per reach (a vector named by ProvReachID), drawn as stream lines coloured by the value.
#   observed = TRUE     only the sampled reaches are coloured; the rest of the network is thin and light
#   observed = FALSE    every reach is coloured; with grey_outside, reaches outside the area of applicability are
#                       thin and grey
#   opacity             optional, per reach (named by ProvReachID); reaches without one are opaque
map_panel <- function(layers, value, colour_scale, title, area, base, observed = FALSE, opacity = NULL,
                      grey_outside = TRUE) {
  d <- layers$streams
  d$value <- value[match(d$ProvReachID, names(value))]
  d$opacity <- 1
  if (!is.null(opacity)) d$opacity <- coalesce(opacity[match(d$ProvReachID, names(opacity))], 1)
  d$opacity[is.na(d$value)] <- 1
  if (observed) {
    coloured <- d$sampled & !is.na(d$value)
    plain <- geom_sf(data = d[!coloured, ], colour = "grey88", linewidth = 0.17)
  } else {
    coloured <- if (grey_outside) d$in_aoa %in% TRUE else rep(TRUE, nrow(d))
    plain <- geom_sf(data = d[!coloured, ], colour = "grey55", linewidth = 0.17)
  }
  ggplot() +
    base +
    geom_sf(data = layers$boundaries, fill = NA, colour = "grey55", linewidth = 0.2) +
    plain +
    geom_sf(data = d[coloured, ], aes(colour = value, linewidth = width, alpha = opacity)) +
    colour_scale +
    scale_linewidth_identity() +
    scale_alpha_identity() +
    coord_sf(xlim = area[c("xmin", "xmax")], ylim = area[c("ymin", "ymax")], expand = FALSE, datum = NA) +
    labs(title = title) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 7),
          legend.position = "bottom", legend.title.position = "top", legend.key.height = unit(0.25, "cm"),
          legend.key.width = unit(0.9, "cm"), plot.background = element_rect(fill = "white", colour = NA))
}

# Colour scales of the maps
presence_scale <- function(name, limits) scale_colour_viridis_c(limits = c(0, 1), name = name, na.value = "grey85")
log_scale <- function(name, limits) {
  scale_colour_viridis_c(option = "magma", direction = -1, end = 0.85, trans = "log10", name = name, limits = limits,
                         na.value = "grey85", labels = plain_number)
}
linear_scale <- function(name, limits) scale_colour_viridis_c(name = name, limits = limits, na.value = "grey85")

# A pair of panels, observed and predicted, on one colour scale (its limits from both)
map_pair <- function(layers, observed_value, predicted_value, scale_function, legend, title, area, base,
                     opacity = NULL) {
  limits <- range(c(observed_value, predicted_value), na.rm = TRUE)
  colour_scale <- scale_function(legend, limits)
  list(map_panel(layers, observed_value, colour_scale, paste0(title, ": observed"), area, base, observed = TRUE),
       map_panel(layers, predicted_value, colour_scale, paste0(title, ": predicted"), area, base, opacity = opacity))
}
