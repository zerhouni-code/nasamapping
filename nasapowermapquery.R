# Initial ----------------------------------------------------------------------
lapply(c("shiny", "leaflet", "httr2", "jsonlite"), library, character.only=T)

# Local ------------------------------------------------------------------------

# Function to get a single parameter's daily point data
# over a specified range of dates
get_daily_parameter <- function(lat,lon,startdate,enddate,param) {
  resp <- httr2::request("https://power.larc.nasa.gov/api/temporal/daily/point") |>
    httr2::req_url_query(
      # select parameter
      # parameter options : T2M,ALLSKY_SFC_SW_DWN, RH2M,
      # WS2M, T2MDEW, T2M_MAX, PS, T2MWET, WS50M
      parameters = param,
      community  = "RE", # Renewable Energy
      # location
      longitude  = round(lon, 4),
      latitude   = round(lat, 4),
      # date range
      start      = format(startdate, "%Y%m%d"),
      end        = format(enddate, "%Y%m%d"),
      # select format
      format     = "JSON"
    ) |>
    httr2::req_user_agent("shiny-power-demo") |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_perform()
  # convert json response into an R list
  response_body <- jsonlite::fromJSON(
    httr2::resp_body_string(resp)
  )
  parameter_values <- base::unlist(response_body$properties$parameter[[param]])
  # build data frame of requested parameter
  parameter_output <- base::data.frame(
    date = base::as.Date(names(vals), format = paste(param,".","%Y%m%d")),
    value = base::as.numeric(parameter_values)
  )
  # assign -999 representing missing values as NA
  parameter_output$value[parameter_output$value == -999] <- NA
  return(parameter_output)
}


parameter_choices <- c(
  "Temperature at 2 m (°C)"        = "T2M",
  "Precipitation (mm/day)"         = "PRECTOTCORR",
  "Wind speed at 10 m (m/s)"       = "WS10M",
  "Solar irradiance (kWh/m²/day)"  = "ALLSKY_SFC_SW_DWN",
  "Relative humidity at 2 m (%)"   = "RH2M"
)

# UI ---------------------------------------------------------------------------

ui <- fluidPage(
  titlePanel("NASA Power Weather Query"),
  shiny::sidebarLayout(
    sidebarPanel(
      #Input -> param
      selectInput(inputId = "param",label = "Parameter", parameter_choices),
      #Input -> dates
      dateRangeInput(inputId = "dates",
                     label =  "Date Range",
                     start = Sys.Date() - 372,
                     end = Sys.Date()-7,
                     max = Sys.Date()),
      helpText("Click on the map to retrieve the selected attribute."),
      #UI Element -> loc
      shiny::verbatimTextOutput(outputId = "loc")
    ),
    shiny::mainPanel(
      #UI Element -> map
      leaflet::leafletOutput(outputId = "map", height = 800)
    )
  )
)

# Server -----------------------------------------------------------------------

server <- function(input, output, session) {
  # Rendering -> map
  output$map <- leaflet::renderLeaflet({
    leaflet::leaflet() |>
      leaflet::addTiles() |>
      setView(lng = 0, lat = 0, zoom = 4)
  })

  clicked <- shiny::reactiveVal(value = NULL)

  shiny::observeEvent(eventExpr = input$map_click,
                      handlerExpr = {
                        clicked(input$map_click[c("lat", "lng")])
                        }
                      )
  # Server side clicking reactive and call to get_daily_parameter function
  power_data <- reactive({
    req(clicked(), input$dates)
    pt <- clicked()
    withProgress(message = "Querying NASA POWER...", {
      tryCatch(
        get_daily_parameter(pt$lat, pt$lng,
                        input$dates[1], input$dates[2],
                        input$param),
        error = function(e) {
          showNotification(paste("POWER request failed:", conditionMessage(e)),
                           type = "error")
          NULL
        }
      )
    })
  })

  observe({
    df <- power_data()
    pt <- clicked()
    req(df, pt)
    label <- names(parameter_choices)[parameter_choices == input$param]
    popup <- sprintf("<b>%s</b><br>Mean: %.2f<br>Min: %.2f<br>Max: %.2f",
                     label,
                     mean(df$value, na.r = T),
    min(df$value, na.rm = T),
    max(df$value, na.rm = T))

    leafletProxy("map") |>
      clearMarkers() |>
      clearPopups() |>
      addMarkers(lng = pt$lng, lat = pt$lat) |>
      addPopups(lng = pt$lng, lat = pt$lat, popup = popup)
  })
  # Rendering -> loc
  output$loc <- renderText({
    pt <- clicked()
    if (is.null(pt)) "No location selected" else
      sprintf("Lat: %.3f\nLon: %.3f", pt$lat, pt$lng)
  })
}

# App Call----------------------------------------------------------------------
shiny::shinyApp(ui, server)
