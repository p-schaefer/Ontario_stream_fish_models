# Server: reads what each view needs from the database; it computes only colours, legends, plot summaries and the
# survey planner

BASEMAPS <- c(`Esri grey canvas` = "Esri.WorldGrayCanvas", `Esri imagery` = "Esri.WorldImagery",
              OpenStreetMap = "OpenStreetMap")              # tile services that need no API key
HOT_MAP_STREAMS <- "#2b6f8a"      # the streams of the map on which an outlet reach is chosen

# An empty map with the basemaps and a place search, centred on the streams
base_map <- function(streams) {
  box <- st_bbox(streams)
  m <- leaflet(options = leafletOptions(zoomSnap = 0.25))
  for (i in seq_along(BASEMAPS)) m <- addProviderTiles(m, BASEMAPS[[i]], group = names(BASEMAPS)[i])
  m %>%
    addLayersControl(baseGroups = names(BASEMAPS), position = "topleft") %>%
    leaflet.extras::addSearchOSM(options = leaflet.extras::searchOptions(autoCollapse = TRUE, minLength = 3,
                                                                         zoom = 12, position = "topright")) %>%
    fitBounds(box[["xmin"]], box[["ymin"]], box[["xmax"]], box[["ymax"]])
}

# Streams drawn in the given colours, with a legend. The layer group carries the map's name: leafgl clears a group on
# every map of the page, so maps sharing a group name would wipe each other's streams.
draw_streams <- function(map_id, streams, colours, legend_colours, legend_text, title) {
  lines <- streams
  lines$colour <- colours
  group <- paste0("streams_", map_id)
  leafletProxy(map_id) %>%
    leafgl::clearGlGroup(group) %>%
    removeControl("legend") %>%
    leafgl::addGlPolylines(data = lines, color = lines$colour, weight = 0.6, opacity = 0.9, group = group) %>%
    addLegend("bottomright", colors = legend_colours, labels = legend_text, title = title, opacity = 1,
              layerId = "legend")
}

# The rest of the network, which has no predictions (through waterbodies, or without predictors), as thin grey lines,
# so that the streams are drawn without gaps
draw_other_streams <- function(map_id, lines) {
  group <- paste0("other_", map_id)
  proxy <- leafletProxy(map_id) %>% leafgl::clearGlGroup(group)
  if (is.null(lines)) return(invisible())
  leafgl::addGlPolylines(proxy, data = lines, color = "#9a9a9a", weight = 0.5, opacity = 0.8, group = group)
}

# A catchment summary with the body of its page, the maps drawn with the land-cover map where the raster lies beside
# the database; the summary itself where there is none (NULL: no catchment in the database for the reach) or it is
# declined (the sentence that says why no summary is made)
summary_page <- function(summary) {
  if (is.null(summary) || !is.null(summary$declined)) return(summary)
  maps <- catchment_maps(summary, land_cover = LAND_COVER_FILE)
  list(summary = summary, body = catchment_body(summary, maps))
}

# The page of a summary in the app with its download button, or why there is none
summary_ui <- function(built, download_id) {
  validate(need(!is.null(built), "Catchment summaries are available for the reaches of the model units."))
  validate(need(is.null(built$declined), built$declined))
  tagList(downloadButton(download_id, "Download this summary (HTML, prints as a report)"),
          tags$style(HTML(CATCHMENT_CSS)), HTML(built$body))
}

# whether the catchment summary of a community metric lists its lowest values first unless the reader chooses
lowest_first <- function(metric) metric %in% LOWEST_FIRST

function(input, output, session) {
  # the work units of the maps: app state without an input of their own, set by the picker and by a reach search,
  # and kept in the share link
  selected_units <- reactiveVal(first_region)
  units <- reactive({
    req(length(selected_units()) > 0)
    selected_units()
  })
  is_metric <- reactive(input$what == "metric")
  key <- reactive(if (is_metric()) input$metric else input$taxon)
  layer <- reactive(if (is_metric()) input$metric_summary else input$layer)
  streams <- reactive(get_streams(units()))
  other_streams <- reactive(get_other_streams(units()))
  applicability <- reactive(get_applicability(units()))
  selected_reach <- reactiveVal(NULL)
  pending_reach <- reactiveVal(NULL)          # a searched or bookmarked reach, opened once its streams are loaded

  # ---- Share links (bookmarks in the URL) --------------------------------------------------------------------------
  # the map widgets' own inputs (zoom, bounds, clicks) appear once the maps are drawn, so the list is kept up to date
  observe({
    widget_inputs <- grep("^(map|predictor_map|trust_map|hot_map|overview)_", names(reactiveValuesToList(input)),
                          value = TRUE)
    setBookmarkExclude(c("reach_go", "reach_search", "pick_units", "pick_apply", "plan_area", "plan_effort",
                         "split_weightings", "catchment_direction", "open_hot_spots", "hot_go", "hot_reach",
                         widget_inputs))
  })
  onBookmark(function(state) {
    state$values$reach <- selected_reach()
    state$values$units <- selected_units()
    state$values$hot_spot_reach <- hot_spot_reach()
  })
  onRestore(function(state) {
    restored <- intersect(unlist(state$values$units), regions$work_unit)
    if (length(restored) > 0) selected_units(head(restored, MAX_REGIONS))
    if (!is.null(state$values$hot_spot_reach)) {
      hot_spot_reach(state$values$hot_spot_reach)
      updateTextInput(session, "hot_reach", value = state$values$hot_spot_reach)
    }
  })
  onRestored(function(state) if (!is.null(state$values$reach)) pending_reach(state$values$reach))

  # ---- Colours of the map layer ------------------------------------------------------------------------------------
  # values, colours and legend of a layer for one taxon (or the community metric)
  layer_colours <- function(tx, layer_name) {
    s <- streams()
    if (is_metric()) {
      d <- get_layer(key(), layer_name, input$prediction_set, units(), TRUE)
      values <- d$value[match(s$ProvReachID, d$ProvReachID)]
      breaks <- layer_breaks(key(), layer_name, values)
      palette <- viridisLite::viridis(length(breaks) - 1)
      return(list(colours = value_colours(values, breaks, palette), legend = palette,
                  text = legend_labels(breaks), title = names(metric_choices)[metric_choices == key()]))
    }
    if (layer_name %in% RELIABILITY_LAYERS) {
      d <- get_reliability(layer_name, tx, input$prediction_set, units())
      values <- d$value[match(s$ProvReachID, d$ProvReachID)]
      breaks <- reliability_breaks(layer_name, values)
      palette <- if (layer_name == "in_aoa") c("#e66101", "#5e3c99") else viridisLite::viridis(length(breaks) - 1)
      text <- if (layer_name == "in_aoa") c("Outside", "Inside") else legend_labels(breaks)
      return(list(colours = value_colours(values, breaks, palette), legend = palette, text = text,
                  title = names(RELIABILITY_LAYERS)[RELIABILITY_LAYERS == layer_name]))
    }
    d <- get_layer(tx, layer_name, input$prediction_set, units(), FALSE)
    values <- d$value[match(s$ProvReachID, d$ProvReachID)]
    breaks <- layer_breaks(tx, layer_name, values)
    palette <- viridisLite::viridis(length(breaks) - 1)
    colours <- value_colours(values, breaks, palette)
    title <- names(TAXON_LAYERS)[TAXON_LAYERS == layer_name]
    # given presence: fainter where the taxon is less likely (presence_opacity), not drawn at or below PRESENCE_MIN
    if (layer_name %in% GIVEN_PRESENCE_LAYERS) {
      p <- get_layer(tx, "p_present", input$prediction_set, units(), FALSE)
      p <- p$value[match(s$ProvReachID, p$ProvReachID)]
      colours <- fade_colours(colours, presence_opacity(coalesce(p, 0)))
      colours[!(p > PRESENCE_MIN) %in% TRUE] <- "#e3e3e3"
      title <- paste0(title, "<br><small>fainter where P(present) is lower</small>")
    }
    list(colours = colours, legend = palette, text = legend_labels(breaks), title = title)
  }

  # grey outside the area of applicability (unless the area of applicability is the layer)
  grey_outside <- function(colours, layer_name) {
    if (!input$grey_outside || identical(layer_name, "in_aoa")) return(colours)
    a <- applicability()
    inside <- a$in_aoa[match(streams()$ProvReachID, a$ProvReachID)]
    colours[!(inside %in% TRUE)] <- "#d9d9d9"
    colours
  }

  # the summary of each reach's surveys as one popup (named by reach); NULL when the database has no surveys or they
  # are hidden
  survey_popup_html <- reactive({
    req(has_surveys)
    survey_popups(get_surveys(units()))
  })
  reach_popups <- function(reaches) {
    if (!has_surveys || !isTRUE(input$show_surveys)) return(NULL)
    unname(survey_popup_html()[reaches])
  }
  # points do not pass their clicks on to the map, so a click on a point opens its popup, not the reach report
  POINT_OPTIONS <- pathOptions(bubblingMouseEvents = FALSE)
  POPUP_OPTIONS <- popupOptions(maxHeight = 320, maxWidth = 380)

  # every surveyed reach as a small white point; a click opens the summary of its surveys
  draw_surveys <- function(map_id) {
    proxy <- leafletProxy(map_id) %>% clearGroup("surveys")
    if (!has_surveys || !isTRUE(input$show_surveys)) return(invisible())
    s <- streams()
    popups <- survey_popup_html()
    reaches <- intersect(names(popups), s$ProvReachID)
    if (length(reaches) == 0) return(invisible())
    points <- suppressWarnings(st_point_on_surface(s[match(reaches, s$ProvReachID), ]))
    addCircleMarkers(proxy, data = points, radius = 3, weight = 1, color = "#333333", fillColor = "#ffffff",
                     fillOpacity = 1, group = "surveys", options = POINT_OPTIONS,
                     popup = unname(popups[reaches]), popupOptions = POPUP_OPTIONS,
                     label = paste0(reaches, ": surveys (click)"))
  }

  # observed values of the sampled reaches as points on the same colour scale (drawn over the survey points, with
  # the same popup)
  draw_observed <- function(map_id, tx, layer_name) {
    proxy <- leafletProxy(map_id) %>% clearGroup("observed")
    if (!input$show_observed || layer_name %in% RELIABILITY_LAYERS) return(invisible())
    s <- streams()
    observed_key <- if (is_metric()) key() else tx
    o <- get_observed(observed_key, layer_name, is_metric())
    o <- o[o$ProvReachID %in% s$ProvReachID & !is.na(o$value), ]
    if (nrow(o) == 0) return(invisible())
    breaks <- layer_breaks(observed_key, layer_name, o$value)
    palette <- viridisLite::viridis(length(breaks) - 1)
    points <- suppressWarnings(st_point_on_surface(s[match(o$ProvReachID, s$ProvReachID), ]))
    addCircleMarkers(proxy, data = points, radius = 4, weight = 1, color = "black", fillOpacity = 1,
                     fillColor = value_colours(o$value, breaks, palette), group = "observed",
                     options = POINT_OPTIONS, popup = reach_popups(o$ProvReachID), popupOptions = POPUP_OPTIONS,
                     label = paste0(o$ProvReachID, ": observed ", signif(o$value, 3)))
  }

  # ---- Map of the selected taxon or community metric ---------------------------------------------------------------
  output$map <- renderLeaflet(base_map(streams()))

  observe({
    req(input$map_zoom)
    draw_other_streams("map", other_streams())
  })

  observe({
    req(input$map_zoom)                     # the map is on the page
    l <- layer_colours(input$taxon, layer())
    draw_streams("map", streams(), grey_outside(l$colours, layer()), l$legend, l$text, l$title)
    draw_surveys("map")
    draw_observed("map", input$taxon, layer())
  })

  # ---- Selecting a reach: a click, a search or a shared link -----------------------------------------------------
  select_reach <- function(reach) {
    s <- streams()
    selected_reach(reach)
    line <- s[s$ProvReachID == reach, ]
    leafletProxy("map") %>%
      clearGroup("selected") %>%
      clearGroup("catchment") %>%
      addPolylines(data = line, color = "red", weight = 4, opacity = 1, group = "selected")
    showModal(reach_modal(reach))
  }

  # a click on a stream opens its report only when the switch is on, so that panning the map does not open one
  observeEvent(input$map_glify_click, {
    req(isTRUE(input$reach_on_click))
    s <- streams()
    click <- st_sfc(st_point(c(input$map_glify_click$lng, input$map_glify_click$lat)), crs = 4326)
    select_reach(s$ProvReachID[st_nearest_feature(click, s)])
  })

  observeEvent(input$reach_go, {
    reach <- trimws(input$reach_search)
    unit <- find_reach(reach)
    if (is.null(unit)) {
      showNotification(paste0("No reach ", reach, " in the database"), type = "warning")
      return()
    }
    if (!unit %in% selected_units()) selected_units(tail(c(selected_units(), unit), MAX_REGIONS))
    nav_select("view", "Map")                 # the reach opens on the map
    pending_reach(reach)
  })

  observe({
    reach <- pending_reach()
    req(reach, input$map_zoom)
    s <- streams()
    req(reach %in% s$ProvReachID)
    box <- st_bbox(s[s$ProvReachID == reach, ])
    leafletProxy("map") %>% flyToBounds(box[["xmin"]], box[["ymin"]], box[["xmax"]], box[["ymax"]],
                                        options = list(maxZoom = 14))
    pending_reach(NULL)
    select_reach(reach)
  })

  # ---- Reach report (pop-up, can be expanded to full screen) -------------------------------------------------------
  reach_data <- reactive({
    req(selected_reach())
    get_reach(selected_reach(), input$taxon, input$prediction_set)
  })

  reach_modal <- function(reach) {
    tabs <- list(
      nav_panel("Why here? (contributions)",
                bslib::input_switch("split_weightings", "Show the two land-cover weightings apart", value = FALSE),
                plotOutput("reach_plot", height = "auto", fill = FALSE),
                downloadButton("download_reach", "Download the figure (PNG)")),
      nav_panel("All taxa", tableOutput("reach_predictions")),
      nav_panel("Survey planner", uiOutput("planner_inputs"), tableOutput("planner")))
    # the tab of the catchment, when the database has its tables
    if (has_catchments) {
      tabs <- c(tabs, list(nav_panel(
        "Catchment summary", help_catchment,
        div(class = "d-flex flex-wrap align-items-center column-gap-4 map-controls",
            conditionalPanel("input.what == 'metric'",
                             radioButtons("catchment_direction", "List first the reaches with",
                                          c(`the highest values` = "highest", `the lowest values` = "lowest"),
                                          selected = if (isolate(catchment_lowest()) %in% TRUE) "lowest" else
                                            "highest", inline = TRUE)),
            actionButton("open_hot_spots", "Hot spots and refugia upstream of this reach", icon = icon("water"),
                         class = "btn-sm mb-2")),
        uiOutput("catchment"))))
    }
    modalDialog(
      title = paste0("Reach ", reach),
      size = "xl", easyClose = TRUE, footer = modalButton("Close"),
      help_reach,
      uiOutput("reach_summary"),
      do.call(navset_card_tab, c(list(full_screen = TRUE), tabs))
    )
  }

  # ---- Catchment summary of the selected reach -------------------------------------------------------------------
  # The summary of everything upstream of the selected reach for the taxon or metric of the sidebar, built when its
  # tab is opened. A metric lists its highest or lowest values first as the reader chooses; the choice holds for the
  # metric it was made for, and another metric starts at its own default. Built summaries are kept, so that going
  # back to one does not build it again
  direction_choice <- reactiveVal(NULL)
  observeEvent(input$catchment_direction, {
    direction_choice(list(metric = isolate(input$metric), lowest = input$catchment_direction == "lowest"))
  }, ignoreInit = TRUE)
  observeEvent(input$metric, {
    updateRadioButtons(session, "catchment_direction",
                       selected = if (lowest_first(input$metric)) "lowest" else "highest")
  }, ignoreInit = TRUE)
  catchment_lowest <- reactive({
    if (!is_metric()) return(NA)
    choice <- direction_choice()
    if (!is.null(choice) && identical(choice$metric, input$metric)) return(choice$lowest)
    lowest_first(input$metric)
  })
  catchment <- reactive({
    req(selected_reach())
    lowest <- if (is_metric()) catchment_lowest() else NULL
    withProgress(message = "Building the catchment summary", {
      summary_page(catchment_summary(con, selected_reach(), key(), is_metric(), lowest))
    })
  }) %>% bindCache(selected_reach(), key(), is_metric(), catchment_lowest())
  output$catchment <- renderUI({
    built <- catchment()
    page <- summary_ui(built, "download_catchment")
    # the outline of the catchment on the map behind the report
    leafletProxy("map") %>%
      clearGroup("catchment") %>%
      addPolygons(data = st_transform(built$summary$outline, 4326), fill = FALSE, color = "#222222", weight = 2,
                  group = "catchment")
    page
  })
  output$download_catchment <- downloadHandler(
    filename = function() paste0("catchment_", selected_reach(), "_", gsub("[^A-Za-z0-9]+", "_", key()), ".html"),
    content = function(file) writeLines(catchment_page(catchment()$summary, catchment()$body), file, useBytes = TRUE)
  )
  # the hot spots and refugia upstream of the report's reach, on their own page
  observeEvent(input$open_hot_spots, {
    removeModal()
    updateTextInput(session, "hot_reach", value = selected_reach())
    hot_spot_reach(selected_reach())
    nav_select("tab", "hot_spots")
  })

  # ---- Hot spots and refugia upstream of a reach clicked on the map or typed ---------------------------------------
  hot_spot_reach <- reactiveVal(NULL)       # the outlet reach of the summary on the page
  observeEvent(input$hot_go, hot_spot_reach(trimws(input$hot_reach)))

  # the map to choose the outlet reach on: the streams of the selected work units
  output$hot_map <- renderLeaflet(base_map(streams()))
  observe({
    req(input$hot_map_zoom)
    draw_other_streams("hot_map", other_streams())
    leafletProxy("hot_map") %>%
      leafgl::clearGlGroup("streams_hot_map") %>%
      leafgl::addGlPolylines(data = streams(), color = HOT_MAP_STREAMS, weight = 0.7, opacity = 0.9,
                             group = "streams_hot_map")
  })
  # a click on a stream takes the nearest reach as the outlet
  observeEvent(input$hot_map_glify_click, {
    s <- streams()
    click <- st_sfc(st_point(c(input$hot_map_glify_click$lng, input$hot_map_glify_click$lat)), crs = 4326)
    reach <- s$ProvReachID[st_nearest_feature(click, s)]
    updateTextInput(session, "hot_reach", value = reach)
    hot_spot_reach(reach)
  })
  # the outlet reach in red and, once its summary is built, the outline of the summarised catchment
  observe({
    req(input$hot_map_zoom)
    reach <- hot_spot_reach()
    proxy <- leafletProxy("hot_map") %>% clearGroup("hot_selected")
    s <- streams()
    if (is.null(reach) || !reach %in% s$ProvReachID) return()
    proxy <- addPolylines(proxy, data = s[s$ProvReachID == reach, ], color = "red", weight = 4, opacity = 1,
                          group = "hot_selected")
    summary <- hot_spot_page()$summary
    if (is.null(summary) || !is.null(summary$declined)) return()
    outline <- st_transform(st_sf(geometry = summary$outline), 4326)
    box <- st_bbox(outline)
    proxy %>%
      addPolygons(data = outline, color = "#222222", weight = 2, fill = FALSE, group = "hot_selected") %>%
      flyToBounds(box[["xmin"]], box[["ymin"]], box[["xmax"]], box[["ymax"]])
  })
  hot_spot_page <- reactive({
    withProgress(message = "Building the summary of hot spots and refugia", {
      summary_page(priority_summary(con, hot_spot_reach()))
    })
  }) %>% bindCache(hot_spot_reach())
  output$hot_spots <- renderUI({
    reach <- hot_spot_reach()
    req(reach)
    validate(need(!is.null(find_reach(reach)), paste0("No reach ", reach, " in the database.")))
    summary_ui(hot_spot_page(), "download_hot_spots")
  })
  output$download_hot_spots <- downloadHandler(
    filename = function() paste0("hot_spots_", hot_spot_reach(), ".html"),
    content = function(file) {
      writeLines(catchment_page(hot_spot_page()$summary, hot_spot_page()$body), file, useBytes = TRUE)
    }
  )

  # the 10th percentile, the median and the 90th percentile of the selected metric over the reaches of the model
  # units: where a reach's value lies, in its summary in words
  metric_levels <- reactive({
    c(low = metric_quantile(con, input$metric, SPREAD_QUANTILES[1]), median = metric_quantile(con, input$metric, 0.5),
      high = metric_quantile(con, input$metric, SPREAD_QUANTILES[2]))
  }) %>% bindCache(input$metric)

  # the summary in words of the selected taxon or community metric at the reach
  reach_words <- reactive({
    r <- reach_data()
    if (!is_metric()) {
      prediction <- r$predictions[r$predictions$taxon == input$taxon, ]
      observed <- r$observed[r$observed$taxon == input$taxon, ]
      shap_presence <- r$shap[r$shap$component == "presence", ]
      return(reach_sentence(taxon_name(input$taxon), prediction, observed, shap_presence, r$applicability,
                            r$predictors))
    }
    m <- community_metrics[community_metrics$metric == input$metric, ]
    value <- r$community_values$value_mean[r$community_values$metric == input$metric]
    observed <- r$observed_community[r$observed_community$metric == input$metric, ]
    # the contributions to the metric; none (no rows) where the database has no SHAP values of the metrics
    row <- r$community_values[0, ]
    if (has_community_shap) row <- r$community[r$community$metric == input$metric, ]
    metric_sentence(metric_name(input$metric), m$unit, value, metric_levels(), row, observed,
                    nrow(r$observed_community) > 0, r$applicability, r$predictors)
  })

  output$reach_summary <- renderUI({
    r <- reach_data()
    a <- r$applicability
    tagList(
      p(strong(reach_words())),
      p(class = "text-muted",
        a$work_unit, " · inside the area of applicability: ", if (isTRUE(a$in_aoa)) "yes" else "no",
        " · nearest survey ", round(a$nearest_sample_km, 1), " km · expected AUC ", round(a$expected_auc, 2),
        " · catchment ", signif(r$predictors$hb_UCA, 2), " km², stream temperature ",
        round(r$predictors$hb_Temperature, 1), " °C")
    )
  })

  # the community metric with its type and unit, e.g. "WSATI-WT (density, °C)"
  metric_label <- function(metric) {
    m <- community_metrics[community_metrics$metric == metric, ]
    paste0(m$family, " (", tolower(m$type), ", ", m$unit, ")")
  }

  reach_figure <- reactive({
    r <- reach_data()
    if (is_metric() && has_community_shap) {               # a community metric: the contributions to the metric
      row <- r$community[r$community$metric == input$metric, ]
      validate(need(nrow(row) > 0, "No SHAP values of this metric for this reach"))
      log_scale <- community_metrics$scale[community_metrics$metric == input$metric] %in% "log"
      return(community_contribution_plot(row[1, ], metric_label(input$metric), isTRUE(input$split_weightings),
                                         title = paste0(metric_label(input$metric), ", reach ", selected_reach()),
                                         log_scale = log_scale, key = input$metric, reach_values = r$predictors))
    }
    validate(need(nrow(r$shap) > 0, "No SHAP values for this reach"))
    # the density bars fade with the final model's P(present), the model of the bars (base + all contributions)
    presence_row <- r$shap[r$shap$component == "presence", grep("^shap_", names(r$shap))]
    p_final <- plogis(sum(unlist(presence_row), na.rm = TRUE))
    reach_contribution_plot(r$shap, p_final, isTRUE(input$split_weightings),
                            title = paste0(taxon_name(input$taxon), ", reach ", selected_reach()), key = input$taxon,
                            reach_values = r$predictors)
  })
  # the height of the figure in pixels: a taxon has two rows of bars (presence and density), with more bars where the
  # land-cover weightings are shown apart; a metric has one row
  reach_plot_height <- function() {
    if (is_metric() && has_community_shap) return(720)
    if (isTRUE(input$split_weightings)) 1350 else 1000
  }
  output$reach_plot <- renderPlot(reach_figure(), height = reach_plot_height)

  output$reach_predictions <- renderTable({
    r <- reach_data()
    observed <- r$observed
    tibble(Taxon = taxon_name(r$predictions$taxon),
           `P(present)` = round(r$predictions$p_present, 2),
           `Density | present (fish/m², median [IQR])` = paste0(signif(r$predictions$density_present_median, 2), " [",
                                                               signif(r$predictions$density_present_q25, 2), "–",
                                                               signif(r$predictions$density_present_q75, 2), "]"),
           `Observed share of surveys present` = round(observed$observed_present[match(r$predictions$taxon,
                                                                                       observed$taxon)], 2))
  })

  output$planner_inputs <- renderUI({
    r <- reach_data()
    tagList(
      p("The reach's typical survey: ", round(r$predictors$typical_area_m2), " m² at ",
        signif(r$predictors$typical_effort_s_per_m2, 2), " shock seconds per m². Enter a planned survey:"),
      layout_columns(
        col_widths = c(6, 6),
        numericInput("plan_area", "Sampled area (m²)", value = round(r$predictors$typical_area_m2), min = 10),
        numericInput("plan_effort", "Effort (shock seconds per m²)",
                     value = signif(r$predictors$typical_effort_s_per_m2, 2), min = 0.5, step = 0.5)
      )
    )
  })

  output$planner <- renderTable({
    req(input$plan_area > 0, input$plan_effort > 0)
    planner_table(reach_data(), input$plan_area, input$plan_effort)
  })

  output$download_reach <- downloadHandler(
    filename = function() paste0("reach_", selected_reach(), "_", gsub("[^A-Za-z]+", "_", input$taxon), ".png"),
    content = function(file) ggsave(file, reach_figure(), width = 17, height = reach_plot_height() / 72, dpi = 150)
  )

  # ---- Work units on an overview map ---------------------------------------------------------------------------
  outlines <- get_unit_outlines()
  outline_colour <- function(selected) {
    ifelse(outlines$work_unit %in% selected, "#d95f02",
           ifelse(outlines$work_unit %in% regions$work_unit[regions$model_unit], "#1f78b4", "#9e9e9e"))
  }

  # The dialog keeps its own selection: clicking units only recolours the overview, and the map data are loaded once,
  # when the selection is applied
  picked_units <- reactiveVal(NULL)
  observeEvent(input$pick_units, {
    picked_units(selected_units())
    showModal(modalDialog(
      title = "Pick work units on a map",
      p(class = "text-muted", "Click work units to add or remove them. Orange: selected; blue: units the models were",
        "trained on; grey: other units (predicted for exploration only).", paste0("Up to ", MAX_REGIONS, " units."),
        "Nothing is loaded until you press \"Show these work units\"."),
      p(textOutput("picked_names", inline = TRUE)),
      leafletOutput("overview", height = "60vh"),
      size = "l", easyClose = TRUE,
      footer = tagList(modalButton("Cancel"),
                       actionButton("pick_apply", "Show these work units", class = "btn-primary"))))
  })
  output$picked_names <- renderText({
    picked <- picked_units()
    paste0(length(picked), " selected: ", paste(names(region_choices)[match(picked, region_choices)], collapse = ", "))
  })
  # the button in the top bar says how many units are selected
  observe({
    updateActionButton(session, "pick_units", label = paste0("Work units (", length(selected_units()), " selected)"))
  })

  output$overview <- renderLeaflet({
    input$pick_units                        # drawn again each time the dialog opens, with the current selection
    leaflet(outlines) %>%
      addProviderTiles(BASEMAPS[[1]]) %>%
      addPolygons(layerId = ~work_unit, weight = 1, color = "black", fillOpacity = 0.4,
                  fillColor = outline_colour(isolate(picked_units())),
                  label = names(region_choices)[match(outlines$work_unit, region_choices)])
  })

  observeEvent(input$overview_shape_click, {
    unit <- input$overview_shape_click$id
    current <- picked_units()
    selected <- if (unit %in% current) setdiff(current, unit) else tail(c(current, unit), MAX_REGIONS)
    if (length(selected) == 0) return()
    picked_units(selected)
  })

  observeEvent(picked_units(), {
    leafletProxy("overview") %>%
      clearShapes() %>%
      addPolygons(data = outlines, layerId = ~work_unit, weight = 1, color = "black", fillOpacity = 0.4,
                  fillColor = outline_colour(picked_units()),
                  label = names(region_choices)[match(outlines$work_unit, region_choices)])
  })

  observeEvent(input$pick_apply, {
    selected_units(picked_units())
    removeModal()
  })

  # ---- Downloads ---------------------------------------------------------------------------------------------------
  output$download_predictions <- downloadHandler(
    filename = function() paste0("predictions_", gsub("[^A-Za-z0-9]+", "_", key()), "_", input$prediction_set, "_",
                                 paste(units(), collapse = "-"), ".csv"),
    content = function(file) {
      write.csv(get_download(key(), input$prediction_set, units(), is_metric()), file, row.names = FALSE)
    }
  )

  # ---- Where to trust the predictions: the area of applicability and the expected accuracy -----------------------
  output$trust_map <- renderLeaflet(base_map(streams()))
  observe({
    req(input$trust_map_zoom)
    draw_other_streams("trust_map", other_streams())
  })
  observe({
    req(input$trust_map_zoom, input$trust_layer)
    s <- streams()
    layer_name <- input$trust_layer
    d <- get_reliability(layer_name, NULL, NULL, units())
    values <- d$value[match(s$ProvReachID, d$ProvReachID)]
    breaks <- reliability_breaks(layer_name, values)
    palette <- if (layer_name == "in_aoa") c("#e66101", "#5e3c99") else viridisLite::viridis(length(breaks) - 1)
    if (layer_name == "nearest_sample_km") palette <- rev(palette)        # near a survey: the bright end
    text <- if (layer_name == "in_aoa") c("Outside", "Inside") else if (layer_name == "nearest_sample_km")
      DISTANCE_LABELS else legend_labels(breaks)
    draw_streams("trust_map", s, value_colours(values, breaks, palette), palette, text,
                 names(TRUST_LAYERS)[TRUST_LAYERS == layer_name])
  })

  # ---- Predictor map ------------------------------------------------------------------------------------------
  output$predictor_map <- renderLeaflet(base_map(streams()))

  observe({
    req(input$predictor_map_zoom)
    draw_other_streams("predictor_map", other_streams())
  })

  observe({
    req(input$predictor_map_zoom)
    s <- streams()
    d <- get_predictor(input$map_predictor, units())
    values <- d$value[match(s$ProvReachID, d$ProvReachID)]
    breaks <- unique(signif(quantile(values, seq(0, 1, 0.1), na.rm = TRUE, names = FALSE), 3))
    if (length(breaks) < 2) breaks <- range(values, na.rm = TRUE) + c(-0.5, 0.5)
    palette <- viridisLite::viridis(length(breaks) - 1)
    title <- names(predictor_choices)[predictor_choices == input$map_predictor]
    draw_streams("predictor_map", s, value_colours(values, breaks, palette), palette, legend_labels(breaks), title)
  })

  # ---- Accuracy -------------------------------------------------------------------------------------------------
  output$accuracy <- renderPlot({
    accuracy_plot(get_oos(key(), input$accuracy_version, is_metric()), is_metric(), key())
  })

  output$metrics <- renderTable({
    validate(need(!is_metric(), "Metrics are reported per taxon"))
    m <- get_cv_metrics(input$taxon)
    version <- input$accuracy_version
    columns <- c(AUC = "auc", `Presence calibration slope` = "presence_slope", `Density NLL` = "density_nll")
    columns[["ρ density given presence"]] <- paste0(version, "_rho_density")
    columns[["Slope density given presence"]] <- paste0(version, "_slope_density")
    estimate <- filter(m, statistic == "estimate", taxon != "all taxa")
    low <- filter(m, statistic == "ci_low", taxon != "all taxa")
    high <- filter(m, statistic == "ci_high", taxon != "all taxa")
    out <- tibble(`CV scheme` = estimate$scheme, Taxa = estimate$taxon)
    for (name in names(columns)) {
      column <- columns[[name]]
      out[[name]] <- paste0(round(estimate[[column]], 2), " (", round(low[[column]], 2), "–",
                            round(high[[column]], 2), ")")
    }
    out
  })

  output$skill <- renderPlot(skill_plot())

  # ---- Importance and response ----------------------------------------------------------------------------------
  importance_figure <- reactive({
    if (is_metric()) {                                     # a community metric: the contributions to the metric
      validate(need(has_community_shap, "SHAP of the community metrics are not in this database: select a taxon"))
      d <- get_importance(input$metric, units(), is_metric = TRUE)
      validate(need(nrow(d) > 0, "No SHAP values for these work units"))
      return(importance_plot(d, c(metric = paste("Contribution to", metric_label(input$metric)))) +
               patchwork::plot_annotation(title = metric_label(input$metric)))
    }
    d <- get_importance(input$taxon, units())
    validate(need(nrow(d) > 0, "No SHAP values for these work units"))
    importance_plot(d) + patchwork::plot_annotation(title = taxon_name(input$taxon))
  })
  output$importance <- renderPlot(importance_figure())
  output$download_importance <- downloadHandler(
    filename = function() paste0("importance_", gsub("[^A-Za-z]+", "_", key()), ".png"),
    content = function(file) ggsave(file, importance_figure(), width = 12, height = 12, dpi = 150)
  )

  # the colour follows the predictor while they are the same
  previous_predictor <- reactiveVal(NULL)
  observeEvent(input$response_predictor, {
    previous <- previous_predictor()
    landscape_predictor <- input$response_predictor %in% predictor_choices
    if (landscape_predictor && (is.null(previous) || identical(input$response_colour, previous))) {
      updateSelectInput(session, "response_colour", selected = input$response_predictor)
    }
    previous_predictor(input$response_predictor)
  })

  response_figure <- reactive({
    if (is_metric()) {                                     # a community metric: the predictor's contribution to it
      validate(need(has_community_shap, "SHAP of the community metrics are not in this database: select a taxon"),
               need(input$response_predictor %in% predictor_choices,
                    "For a community metric, choose a landscape predictor"))
      d <- get_response(input$metric, input$response_predictor, input$response_colour, "metric", units(),
                        is_metric = TRUE)
      validate(need(nrow(d) > 0, "No SHAP values for this selection"))
      return(response_plot(d, tibble(caught = logical(0), x = numeric(0)), input$response_predictor,
                           input$response_colour, "metric", selected_reach(),
                           y_title = paste("Contribution to", metric_label(input$metric))) +
               ggtitle(metric_label(input$metric)))
    }
    # the other predictors: their SHAP at the training surveys
    if (input$response_predictor %in% names(OTHER_PREDICTORS)) {
      validate(need(has_survey_shap, "SHAP at the training surveys are not in this database"),
               need(input$response_component %in% OTHER_PREDICTORS[[input$response_predictor]],
                    paste("This predictor enters:",
                          paste(OTHER_PREDICTORS[[input$response_predictor]], collapse = ", "))))
      d <- get_survey_response(input$taxon, input$response_predictor, input$response_component, units())
      validate(need(nrow(d) > 0, "No training surveys in these work units"))
      return(survey_response_plot(d, input$response_predictor, input$response_component) +
               ggtitle(taxon_name(input$taxon)))
    }
    d <- get_response(input$taxon, input$response_predictor, input$response_colour, input$response_component,
                      units())
    validate(need(nrow(d) > 0, "No SHAP values for this selection"))
    along <- get_observed_along(input$taxon, input$response_predictor, units())
    response_plot(d, along, input$response_predictor, input$response_colour, input$response_component,
                  selected_reach()) + ggtitle(taxon_name(input$taxon))
  })
  output$response <- renderPlot(response_figure())
  output$download_response <- downloadHandler(
    filename = function() paste0("response_", gsub("[^A-Za-z]+", "_", key()), "_", input$response_predictor,
                                 ".png"),
    content = function(file) ggsave(file, response_figure(), width = 12, height = 7, dpi = 150)
  )

  output$meta <- renderTable(meta)
}
