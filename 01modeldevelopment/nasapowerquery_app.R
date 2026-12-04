library(shiny)
library(leaflet)
library(httr2)
library(jsonlite)

# ---- Functions ---------------------------------------------------------------


get_power_daily <- function(lat, lon, start, end, param = "T2M") {
  resp <- request("https://power.larc.nasa.gov/api/temporal/daily/point") |>
    req_url_query(
      parameters = param,
      community  = "RE",
      longitude  = round(lon, 4),
      latitude   = round(lat, 4),
      start      = format(start, "%Y%m%d"),
      end        = format(end, "%Y%m%d"),
      format     = "JSON"
    ) |>
    req_user_agent("shiny-power-demo") |>
    req_retry(max_tries = 3) |>
    req_perform()

  body <- fromJSON(resp_body_string(resp))
  vals <- unlist(body$properties$parameter[[param]])

  out <- data.frame(
    date  = as.Date(names(vals), format = "%Y%m%d"),
    value = as.numeric(vals)
  )
  out$value[out$value == -999] <- NA   # POWER's fill value for missing data
  out
}

param_choices <- c(
  "Temperature at 2 m (°C)"        = "T2M",
  "Precipitation (mm/day)"         = "PRECTOTCORR",
  "Wind speed at 10 m (m/s)"       = "WS10M",
  "Solar irradiance (kWh/m²/day)"  = "ALLSKY_SFC_SW_DWN",
  "Relative humidity at 2 m (%)"   = "RH2M"
)

# ---- UI ----------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("NASA POWER weather explorer"),
  sidebarLayout(
    sidebarPanel(
      selectInput("param", "Parameter", param_choices),
      dateRangeInput("dates", "Date range",
                     start = Sys.Date() - 90, end = Sys.Date() - 7,
                     max = Sys.Date()),
      helpText("Click anywhere on the map to fetch data for that location."),
      verbatimTextOutput("loc")
    ),
    mainPanel(
      leafletOutput("map", height = 400),
      plotOutput("ts", height = 300)
    )
  )
)

# ---- Server ------------------------------------------------------------------
server <- function(input, output, session) {

  output$map <- renderLeaflet({
    leaflet() |>
      addTiles() |>
      setView(lng = -98, lat = 39, zoom = 4)
  })

  clicked <- reactiveVal(NULL)

  observeEvent(input$map_click, {
    clicked(input$map_click[c("lat", "lng")])
  })

  power_data <- reactive({
    req(clicked(), input$dates)
    pt <- clicked()
    withProgress(message = "Querying NASA POWER...", {
      tryCatch(
        get_power_daily(pt$lat, pt$lng, input$dates[1], input$dates[2], input$param),
        error = function(e) {
          showNotification(paste("POWER request failed:", conditionMessage(e)),
                           type = "error")
          NULL
        }
      )
    })
  })

  # Marker with a summary popup
  observe({
    df <- power_data()
    pt <- clicked()
    req(df, pt)
    label <- names(param_choices)[param_choices == input$param]
    popup <- sprintf("<b>%s</b><br>Mean: %.2f<br>Min: %.2f<br>Max: %.2f",
                     label,
                     mean(df$value, na.rm = TRUE),
                     min(df$value, na.rm = TRUE),
                     max(df$value, na.rm = TRUE))
    leafletProxy("map") |>
      clearMarkers() |>
      clearPopups() |>
      addMarkers(lng = pt$lng, lat = pt$lat) |>
      addPopups(lng = pt$lng, lat = pt$lat, popup = popup)
  })

  output$loc <- renderText({
    pt <- clicked()
    if (is.null(pt)) "No location selected" else
      sprintf("Lat: %.3f\nLon: %.3f", pt$lat, pt$lng)
  })

  output$ts <- renderPlot({
    df <- power_data()
    req(df)
    label <- names(param_choices)[param_choices == input$param]
    plot(df$date, df$value, type = "l", lwd = 2,
         xlab = "Date", ylab = label, main = label)
  })
}

# App Call----------------------------------------------------------------------
shinyApp(ui, server)
