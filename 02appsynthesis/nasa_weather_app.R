# ==========================================================================
# NASA weather tools (Shiny app)
#
#   Tab 1  Daily weather (NASA POWER): point data for one day (all parameters) or a date range
#          (one parameter), from the NASA POWER API
#   Tab 2  Rain forecast (STEPS):
#            1. click the map to choose the CENTER of the region
#            2. the app downloads the newest NASA IMERG satellite rain frames for it
#            3. pysteps (STEPS, the published ensemble nowcast method) forecasts
#               the chance of rain for the next 3 hours
#            4. the probability map is drawn on the leaflet map; press play to animate
#
# Sections:
#   1. Packages and settings
#   2. POWER helper (tab 1)
#   3. Region and NASA frames (tab 2)
#   4. Python / STEPS (tab 2)
#   5. UI
#   6. Server: POWER tab
#   7. Server: rain forecast tab
#   8. App call
#
# Method references: STEPS = Bowler, Pierce & Seed (2006);
# pysteps = Pulkkinen et al. (2019), Geoscientific Model Development 12, 4185.
# ==========================================================================


# 1. Packages and settings ----

# Codebook:
# n_hist        = recent frames STEPS looks at to find the motion (3 = the last hour)
# n_leads       = frames ahead to forecast (6 x 30 min = 3 hours)
# step_min      = minutes between IMERG frames
# n_members     = ensemble size (chance of rain = share of members with rain)
# wet_thr       = mm/hr at or above which a cell counts as raining
# min_wet_cells = fewer wet cells than this at the last frame -> nothing to move -> 0% everywhere
# n_workers     = CPU cores STEPS may use
# cache_dir     = folder for downloaded frames, the Python script and temporary files
# py_exe        = full path to the Python that has pysteps (NULL = search for it)
# Any package that is missing is installed automatically.

pkgs <- c("shiny", "bslib", "leaflet", "httr2", "jsonlite", "terra")
missing_pkgs <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)
invisible(lapply(pkgs, library, character.only = TRUE))

n_hist        <- 3
n_leads       <- 6
step_min      <- 30
n_members     <- 20
wet_thr       <- 0.1
min_wet_cells <- 10
n_workers     <- {
  cores <- parallel::detectCores()
  if (is.na(cores)) 2 else max(1, min(4, cores - 1))
}
cache_dir     <- "nowcast_cache"
py_exe        <- NULL

dir.create(cache_dir, showWarnings = FALSE)
cookie_file <- file.path(cache_dir, "nasa_cookies.txt")


# 2. POWER helper (tab 1) ----

# Returns one parameter's daily values at a point (lat, lon) for a range of dates,
# from the NASA POWER daily point API (data frame with columns date and value)
get_daily_parameter <- function(lat, lon, startdate, enddate, param) {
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
  # convert the JSON response into an R list
  response_body <- jsonlite::fromJSON(
    httr2::resp_body_string(resp)
  )
  parameter_values <- base::unlist(response_body$properties$parameter[[param]])
  # build data frame of requested parameter
  # POWER names each value with its date as "YYYYMMDD" (e.g. "20240101")
  parameter_output <- base::data.frame(
    date = base::as.Date(names(parameter_values), format = "%Y%m%d"),
    value = base::as.numeric(parameter_values)
  )
  # POWER marks missing values as -999; these become NA
  parameter_output$value[parameter_output$value == -999] <- NA
  return(parameter_output)
}


# Returns every parameter in parameter_choices for a single day at a point, using one POWER API request
# (data frame with columns parameter and value; missing values are NA)
get_day_all <- function(lat, lon, day) {
  params <- unname(parameter_choices)
  resp <- httr2::request("https://power.larc.nasa.gov/api/temporal/daily/point") |>
    httr2::req_url_query(
      parameters = paste(params, collapse = ","),
      community  = "RE",
      longitude  = round(lon, 4),
      latitude   = round(lat, 4),
      start      = format(day, "%Y%m%d"),
      end        = format(day, "%Y%m%d"),
      format     = "JSON"
    ) |>
    httr2::req_user_agent("shiny-power-demo") |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_perform()
  body <- jsonlite::fromJSON(httr2::resp_body_string(resp))
  vals <- vapply(params, \(p) {
    v <- as.numeric(base::unlist(body$properties$parameter[[p]]))[1]
    if (length(v) == 0 || is.na(v) || v == -999) NA_real_ else v
  }, numeric(1))
  data.frame(parameter = names(parameter_choices), value = unname(vals))
}


parameter_choices <- c(
  "Temperature at 2 m (°C)"        = "T2M",
  "Precipitation (mm/day)"         = "PRECTOTCORR",
  "Wind speed at 10 m (m/s)"       = "WS10M",
  "Solar irradiance (kWh/m²/day)"  = "ALLSKY_SFC_SW_DWN",
  "Relative humidity at 2 m (%)"   = "RH2M"
)


# 3. Region and NASA frames (tab 2) ----

# Codebook:
# region_bbox() = box around the clicked center: half_deg degrees north-south, and the same
#   distance in km east-west (degrees of longitude shrink away from the equator, so the width in degrees is divided
#   by cos(latitude)). Edges are snapped outward to IMERG's 0.1 degree grid.
# bbox_problem() = returns a message if the box cannot be forecast (poles, date line), else NULL
# cmr_granules() = ask NASA's catalogue (CMR) which IMERG "Early" half-hourly files exist
#   between two times; short_name GPM_3IMERGHHE; sort_key "-start_date" = newest first
# entry_url() = the https .HDF5 download link inside one catalogue entry
# frame_time() = start time of a frame, read from its file name ("...IMERG.20261001-S000000-E...")
# fetch_frame() = download one global file, keep only "//Grid/precipitation" cropped to the box,
#   save it as a small GeoTIFF in cache_dir (skipped if already cached for this box)
# get_run_frames() = work out the forecast start ("origin" = start time of the newest input frame),
#   download the n_hist input frames, and any frames after the origin that NASA already has
#   (these show what really happened; they exist only when replaying a past time)

region_bbox <- function(lat, lon, half_deg) {
  half_lon <- min(half_deg / cos(lat * pi / 180), 40)
  bb <- c(xmin = lon - half_lon, xmax = lon + half_lon,
          ymin = lat - half_deg, ymax = lat + half_deg)
  bb[c("xmin", "ymin")] <- floor(bb[c("xmin", "ymin")] * 10) / 10
  bb[c("xmax", "ymax")] <- ceiling(bb[c("xmax", "ymax")] * 10) / 10
  round(bb, 1)
}

bbox_problem <- function(bb) {
  if (bb[["ymin"]] < -60 || bb[["ymax"]] > 60) {
    return("The region reaches beyond 60 degrees latitude, where IMERG rain estimates are not reliable. Pick a center nearer the equator or a smaller region.")
  }
  if (bb[["xmin"]] < -180 || bb[["xmax"]] > 180) {
    return("The region crosses the date line (180 degrees). Pick a center farther from it or a smaller region.")
  }
  NULL
}

cmr_granules <- function(start, end, newest_first = FALSE, limit = 100) {
  iso <- \(t) format(t, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  resp <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
    req_url_query(short_name = "GPM_3IMERGHHE",
                  temporal   = paste(iso(start), iso(end), sep = ","),
                  sort_key   = if (newest_first) "-start_date" else "start_date",
                  page_size  = limit) |>
    req_retry(max_tries = 3) |>
    req_perform() |>
    resp_body_json()
  resp$feed$entry
}

entry_url <- function(entry) {
  links <- vapply(entry$links, \(l) if (is.null(l$href)) NA_character_ else l$href, character(1))
  grep("^https.*\\.HDF5$", links, value = TRUE)[1]
}

frame_time <- function(x) {
  as.POSIXct(sub(".*IMERG\\.([0-9]{8})-S([0-9]{6}).*", "\\1\\2", basename(x)),
             format = "%Y%m%d%H%M%S", tz = "UTC")
}

fetch_frame <- function(url, bb) {
  key <- sprintf("%.1f_%.1f_%.1f_%.1f", bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]])
  dir <- file.path(cache_dir, "frames", key)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(dir, sub("\\.HDF5$", ".tif", basename(url)))
  if (file.exists(out)) return(out)

  tmp <- tempfile(fileext = ".HDF5")
  on.exit(unlink(tmp), add = TRUE)
  request(url) |>
    req_options(netrc = 1L) |>
    req_cookie_preserve(cookie_file) |>
    req_retry(max_tries = 3) |>
    req_perform(path = tmp)
  r <- crop(rast(tmp, subds = "//Grid/precipitation"),
            ext(bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]]))
  part <- paste0(out, ".part")                    # write under a temporary name, then rename,
  writeRaster(r, part, filetype = "GTiff", overwrite = TRUE)   # so a half-written file is never cached
  file.rename(part, out)
  out
}

get_run_frames <- function(bb, origin = NULL, progress = \(detail) NULL) {
  step_s <- step_min * 60

  if (is.null(origin)) {                                   # newest frame NASA has right now
    progress("Finding the newest satellite frame")
    ents <- cmr_granules(Sys.time() - 24 * 3600, Sys.time(), newest_first = TRUE, limit = 12)
    if (length(ents) == 0) stop("NASA lists no IMERG frames for the last 24 hours right now.")
    origin <- max(frame_time(vapply(ents, entry_url, character(1))), na.rm = TRUE)
  }

  t_in  <- origin - step_s * ((n_hist - 1):0)              # frames STEPS sees
  t_out <- origin + step_s * seq_len(n_leads)              # frames being forecast
  ents  <- cmr_granules(min(t_in), max(t_out) + step_s - 1, limit = 100)
  urls  <- vapply(ents, entry_url, character(1))
  have  <- \(tt) urls[match(as.numeric(tt), as.numeric(frame_time(urls)))]   # NA = NASA has no such frame

  in_urls <- have(t_in)
  if (anyNA(in_urls)) {
    stop("NASA is missing some of the input frames before ",
         format(origin, "%b %d %H:%M", tz = "UTC"), " UTC. Try a different time.")
  }
  in_files <- character(length(in_urls))
  for (i in seq_along(in_urls)) {
    progress(sprintf("Downloading input frame %d of %d", i, length(in_urls)))
    in_files[i] <- fetch_frame(in_urls[i], bb)
  }

  out_urls <- have(t_out)
  obs <- vector("list", n_leads)
  for (k in seq_len(n_leads)) {
    if (is.na(out_urls[k])) next
    progress(sprintf("Downloading observed frame %d of %d", k, n_leads))
    obs[[k]] <- rast(fetch_frame(out_urls[k], bb))
  }

  list(input = rast(in_files), obs = obs, origin = origin, t_in = t_in, t_out = t_out, bbox = bb)
}


# 4. Python / STEPS (tab 2) ----

# Codebook:
# STEPS is written in Python. R starts it as a separate program and passes files back and forth
#   (so an Apple Silicon R never has to load the Intel-built conda environment).
# steps_run.py = the Python script, written into cache_dir each time the app starts
# find_pysteps_python() = search order: py_exe above, the PYSTEPS_PYTHON environment variable,
#   then the usual conda locations
# run_steps_once() = write the n_hist input frames to a raw file, run STEPS for the newest frame,
#   read the chance-of-rain maps back. Result: a list of n_leads rasters with values 0 to 1.
# km_px = side of a (square) pixel in km: STEPS wants one number, so the geometric mean of the
#   cell height and the (latitude-shrunk) cell width

py_source <- r"---(
import sys
import inspect
from datetime import datetime
from importlib.metadata import version

import numpy as np
from pysteps import motion, nowcasts
from pysteps.utils import transformation

# ---- arguments (passed in by the R script) ----
in_file, out_file = sys.argv[1], sys.argv[2]
n_frames, ny, nx = (int(v) for v in sys.argv[3:6])
origins   = [int(v) for v in sys.argv[6].split(",")]   # 0-based frame index of each forecast origin
n_leads   = int(sys.argv[7])
n_ens     = int(sys.argv[8])
n_hist    = int(sys.argv[9])
km_px     = float(sys.argv[10])
step_min  = int(sys.argv[11])
thr       = float(sys.argv[12])
min_wet   = int(sys.argv[13])
n_workers = int(sys.argv[14])

ps_version = version("pysteps")
ps_major   = int(ps_version.split(".")[0])
print("pysteps", ps_version, flush=True)

thr_db   = 10.0 * np.log10(thr)     # the rain threshold on the dB scale STEPS works in
zero_db  = -15.0                    # value given to "no rain" pixels on the dB scale

steps = nowcasts.get_method("steps")
oflow = motion.get_method("LK")
steps_args = inspect.signature(steps).parameters
thr_key    = "precip_thr" if "precip_thr" in steps_args else "R_thr"


def ensemble_db_v1(R):
    """pysteps 1.x: plain arrays. Returns (members, leads, rows, cols) in dB."""
    meta = {"unit": "mm/h", "transform": None, "accutime": step_min,
            "threshold": thr, "zerovalue": 0.0}
    R_db, meta_db = transformation.dB_transform(R, meta, threshold=thr, zerovalue=zero_db)
    R_db[~np.isfinite(R_db)] = zero_db
    V = oflow(R_db)
    kw = {thr_key: thr_db}
    return steps(R_db, V, n_leads, n_ens_members=n_ens, n_cascade_levels=6,
                 kmperpixel=km_px, timestep=step_min, noise_method="nonparametric",
                 vel_pert_method="bps", mask_method="incremental",
                 seed=SEED, num_workers=n_workers, **kw)


def ensemble_db_v2(R):
    """pysteps 2.x: labeled xarray datasets. Returns (members, leads, rows, cols) in dB."""
    from pysteps.xarray_helpers import convert_input_to_xarray_dataset
    meta = {"unit": "mm/h", "threshold": thr, "zerovalue": 0.0, "accutime": step_min,
            "x1": 0.0, "x2": nx * km_px * 1000.0, "y1": 0.0, "y2": ny * km_px * 1000.0,
            "xpixelsize": km_px * 1000.0, "ypixelsize": km_px * 1000.0,
            "yorigin": "upper", "cartesian_unit": "m", "institution": "local",
            "projection": "+proj=stere +lat_0=90 +lon_0=0 +lat_ts=60 +x_0=0 +y_0=0 +ellps=WGS84"}
    ds = convert_input_to_xarray_dataset(R, None, meta, startdate=datetime(2000, 1, 1),
                                         timestep=step_min * 60)
    ds = transformation.dB_transform(ds, threshold=thr, zerovalue=zero_db)
    ds = oflow(ds)
    kw = {thr_key: thr_db}
    fc = steps(ds, n_leads, n_ens_members=n_ens, n_cascade_levels=6,
               kmperpixel=km_px, timestep=step_min, noise_method="nonparametric",
               vel_pert_method="bps", mask_method="incremental",
               seed=SEED, num_workers=n_workers, **kw)
    return fc[fc.attrs["precip_var"]].transpose("ens_number", "time", "y", "x").values


run_ensemble = ensemble_db_v2 if ps_major >= 2 else ensemble_db_v1

# ---- read frames (raw float32, layout: frame, row, column) ----
R_all = np.fromfile(in_file, dtype="float32").reshape(n_frames, ny, nx).astype("float64")
R_all[~np.isfinite(R_all)] = 0.0
R_all[R_all < 0] = 0.0

out = np.full((len(origins), n_leads, ny, nx), np.nan, dtype="float32")
n_dry, failed = 0, []

for k, t in enumerate(origins):
    R = R_all[t - n_hist + 1: t + 1]
    if (R[-1] >= thr).sum() < min_wet:
        out[k] = 0.0            # (almost) no rain to extrapolate: probability of rain is 0
        n_dry += 1
        continue
    SEED = 100 + k
    try:
        ens_db = run_ensemble(R)
        # share of members at or above the rain threshold; NaN (no information) counts as dry
        out[k] = (ens_db >= thr_db).mean(axis=0)
    except Exception as e:      # keep going; this origin stays NaN and R leaves it out of the scores
        failed.append(t)
        print(f"origin {t} failed: {type(e).__name__}: {e}", flush=True)
    if (k + 1) % 10 == 0:
        print(f"origin {k + 1} of {len(origins)}", flush=True)

out.tofile(out_file)
print(f"done; {n_dry} dry origins, {len(failed)} failed", flush=True)
)---"
py_script <- file.path(cache_dir, "steps_run.py")
writeLines(py_source, py_script)

find_pysteps_python <- function() {
  if (!is.null(py_exe)) return(py_exe)
  from_env <- Sys.getenv("PYSTEPS_PYTHON")
  usual <- Sys.glob(path.expand(c(
    "/opt/homebrew/Caskroom/miniforge/base/envs/pysteps/bin/python",
    "/usr/local/Caskroom/miniforge/base/envs/pysteps/bin/python",
    "~/miniforge3/envs/pysteps/bin/python",
    "~/miniconda3/envs/pysteps/bin/python",
    "~/anaconda3/envs/pysteps/bin/python",
    "~/.conda/envs/pysteps/bin/python",
    "/opt/miniconda3/envs/pysteps/bin/python")))
  cands <- c(from_env, usual)
  cands <- cands[nzchar(cands) & file.exists(cands)]
  if (length(cands) == 0) {
    stop("Could not find the pysteps Python. In Terminal run:  conda activate pysteps  and then  ",
         "python -c \"import sys; print(sys.executable)\"  and paste that path into py_exe at the top of this file.")
  }
  cands[1]
}

run_steps_once <- function(frames) {
  x <- frames$input
  n_row <- nrow(x); n_col <- ncol(x)
  rain <- values(x)
  rain[is.na(rain)] <- 0

  lat_mid <- mean(c(frames$bbox[["ymin"]], frames$bbox[["ymax"]]))
  km_px   <- sqrt((res(x)[2] * 111.2) * (res(x)[1] * 111.3 * cos(lat_mid * pi / 180)))

  work <- tempfile("steps_", tmpdir = cache_dir)
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  frames_file <- file.path(work, "frames.f32")
  out_file    <- file.path(work, "probs.f32")
  log_file    <- file.path(work, "log.txt")
  writeBin(as.vector(rain), frames_file, size = 4)

  status <- system2(find_pysteps_python(),
    args = c("-I", shQuote(py_script), shQuote(frames_file), shQuote(out_file),
             n_hist, n_row, n_col, n_hist - 1, n_leads, n_members, n_hist,
             format(km_px, digits = 8), step_min, wet_thr, min_wet_cells, n_workers),
    stdout = log_file, stderr = log_file)
  if (status != 0 || !file.exists(out_file)) {
    stop("STEPS failed. Last lines of its log:\n", paste(tail(readLines(log_file), 6), collapse = "\n"))
  }

  n_expected <- n_leads * n_row * n_col
  if (file.size(out_file) != 4 * n_expected) stop("STEPS wrote a file of the wrong size.")
  p <- readBin(out_file, what = "numeric", n = n_expected, size = 4)
  p <- array(p, dim = c(n_col, n_row, n_leads))              # [column, row, lead]
  if (anyNA(p)) stop("STEPS could not forecast this time (its log: ", log_file, ").")

  template <- x[[1]]
  lapply(seq_len(n_leads), \(l) setValues(template, as.vector(p[, , l])))
}


# 5. UI ----

# small helper: a link that opens in a new browser tab
ext_link <- function(url, label) tags$a(href = url, target = "_blank", rel = "noopener", label)

ui <- page_navbar(
  title = "NASA Weather Tools",
  id = "main_tabs", selected = "home",
  fillable = FALSE,
  theme = bs_theme(
    version = 5, preset = "shiny", primary = "#2171b5",
    base_font = font_collection("system-ui", "-apple-system", "Segoe UI", "Roboto", "Helvetica Neue", "sans-serif")
  ),
  header = tags$head(tags$style(HTML("
    .slider-animate-container { text-align: left; margin-top: 6px; }
    .slider-animate-container .slider-animate-button {
      display: block; width: 100%; padding: 8px 12px; font-size: 16px; font-weight: 600;
      color: #fff; background-color: #2171b5; border: none; border-radius: 6px; opacity: 1; text-decoration: none;
    }
    .slider-animate-container .slider-animate-button:hover { background-color: #08519c; }
    .slider-animate-container .slider-animate-button .play-btn { color: #fff; }
  
    .navbar { box-shadow: 0 1px 6px rgba(0,0,0,.12); }
    .card { border: none; border-radius: 12px; box-shadow: 0 2px 10px rgba(16,42,67,.10); }
    .bslib-sidebar-layout > .sidebar { background: #f7f9fc; }
    pre.shiny-text-output { background: #eef3f9; border: none; border-radius: 8px; font-size: 12px; }
    .home-hero { padding: 28px 0 8px; }
    .home-hero h2 { font-weight: 700; }
    .home-hero p { font-size: 1.05rem; color: #4a5b6c; max-width: 760px; }
    .btn { border-radius: 8px; }
"))),

    nav_panel("Home", value = "home",
      div(style = "max-width: 1000px; margin: 0 auto;",
        div(class = "home-hero",
          h2("About this project"),
          p("Below you can explore the data available from the NASA power API, or you can view a weather forecast developed using NASA's IMERG API.  All mapping data is provided by OpenStreetMap. Additional details are available in the references page regarding the resources used.")
        ),
        h4(style = "margin: 18px 0 12px;", "What would you like to look at?"),
        layout_columns(col_widths = c(6, 6),
          card(card_body(
            h4("Daily weather at a spot"),
            p("Pick a point on the map and a date range, and see NASA POWER daily values for that location",
              "(temperature, rainfall, wind and more)."),
            actionButton("go_power", "Open spot data", class = "btn-primary")
          )),
          card(card_body(
            h4("Rain forecast for a region"),
            p("Pick the center of a region and get a 3-hour rain probability map from NASA satellite rain data",
              "(STEPS forecast). Replay an earlier time to compare the forecast with what really fell."),
            actionButton("go_steps", "Open rain forecast", class = "btn-primary")
          ))
        )
      )
    ),

    nav_panel("Daily weather (POWER)", value = "power",
      layout_sidebar(
        sidebar = sidebar(width = 340,
          radioButtons("power_mode", "What do you want?",
                       c("All values for one day" = "day",
                         "A range of dates for one parameter" = "range")),
          conditionalPanel("input.power_mode == 'day'",
            #Input -> day
            dateInput(inputId = "day", label = "Day",
                      value = Sys.Date() - 7, max = Sys.Date() - 3)
          ),
          conditionalPanel("input.power_mode == 'range'",
            #Input -> param
            selectInput(inputId = "param", label = "Parameter", parameter_choices),
            #Input -> dates
            dateRangeInput(inputId = "dates",
                           label =  "Date Range",
                           start = Sys.Date() - 372,
                           end = Sys.Date() - 7,
                           max = Sys.Date() - 3)
          ),
          helpText("Click on the map to retrieve the data for that spot."),
          #UI Element -> power_latency
          helpText(textOutput(outputId = "power_latency")),
          #UI Element -> loc
          shiny::verbatimTextOutput(outputId = "loc")
        ),
        card(full_screen = TRUE,
          #UI Element -> map
          leaflet::leafletOutput(outputId = "map", height = "72vh")
        )
      )
    ),

    nav_panel("Rain forecast (STEPS)", value = "steps",
      layout_sidebar(
        sidebar = sidebar(width = 340,
          helpText("Click the map to choose the CENTER of the region to forecast."),
          shiny::verbatimTextOutput(outputId = "fc_loc"),
          sliderInput("half_deg", "Region size (half-height, degrees)",
                      min = 4, max = 12, value = 8, step = 1),
          checkboxInput("replay", "Replay an earlier time (also shows what really happened)", FALSE),
          conditionalPanel("input.replay",
            dateInput("replay_date", "Forecast from: date (UTC)",
                      value = Sys.Date() - 3, max = Sys.Date()),
            selectInput("replay_time", "Time (UTC)",
                        choices = sprintf("%02d:%02d", rep(0:23, each = 2), c(0, 30)),
                        selected = "12:00")
          ),
          actionButton("run_fc", "Run forecast", class = "btn-primary"),
          hr(),
          sliderInput("lead_min", "Minutes after the newest satellite frame",
                      min = step_min, max = n_leads * step_min, value = step_min, step = step_min,
                      animate = animationOptions(interval = 1200, loop = TRUE,
                                                     playButton  = tags$span(class = "play-btn", icon("play"), " Play animation"),
                                                     pauseButton = tags$span(class = "play-btn", icon("pause"), " Pause"))),
          checkboxInput("show_obs", "Side-by-side with observed rain (replay only)", TRUE),
          hr(),
          shiny::verbatimTextOutput(outputId = "fc_info")
        ),
        card(full_screen = TRUE,
          # Two map panes side by side. The right pane (observed rain) is only shown in replay mode.
          # The small script below links the two maps so panning/zooming one moves the other.
          tags$script(HTML("
            (function() {
              var linked = false;
              function link() {
                if (linked) return;
                var a = HTMLWidgets.find('#fc_map'), b = HTMLWidgets.find('#obs_map');
                if (!a || !b || !a.getMap() || !b.getMap()) return;
                var A = a.getMap(), B = b.getMap(), busy = false;
                function sync(src, dst) {
                  src.on('move', function() {
                    if (busy || dst.getSize().x === 0) return;
                    busy = true;
                    dst.setView(src.getCenter(), src.getZoom(), {animate: false});
                    busy = false;
                  });
                }
                sync(A, B); sync(B, A); linked = true;
              }
              setInterval(link, 500);
              Shiny.addCustomMessageHandler('fc_two', function(on) {
                document.getElementById('obs_wrap').style.display = on ? 'block' : 'none';
                setTimeout(function() {
                  window.dispatchEvent(new Event('resize'));
                  var a = HTMLWidgets.find('#fc_map'), b = HTMLWidgets.find('#obs_map');
                  if (on && a && b && a.getMap() && b.getMap()) {
                    b.getMap().invalidateSize();
                    b.getMap().setView(a.getMap().getCenter(), a.getMap().getZoom(), {animate: false});
                  }
                }, 150);
              });
            })();
          ")),
          div(style = "display:flex; gap:8px;",
            div(style = "flex:1; min-width:0;", leaflet::leafletOutput(outputId = "fc_map", height = "72vh")),
            div(id = "obs_wrap", style = "flex:1; min-width:0; display:none;",
                leaflet::leafletOutput(outputId = "obs_map", height = "72vh"))
          )
        )
      )
    ),

    nav_panel("References", value = "refs",
      div(style = "max-width: 900px; margin: 24px auto;",
        h3("Data and software used"),
        h4("OpenStreetMap (map background)"),
        tags$ul(
          tags$li(ext_link("https://www.openstreetmap.org/copyright", "OpenStreetMap copyright and license"),
                  " - map data \u00a9 OpenStreetMap contributors, available under the Open Database License.")
        ),
        h4("NASA POWER (Daily weather tab)"),
        tags$ul(
          tags$li(ext_link("https://power.larc.nasa.gov/docs/", "POWER Docs"),
                  " - methodology, services and examples."),
          tags$li(ext_link("https://power.larc.nasa.gov/docs/services/", "POWER data services (API)")),
          tags$li(ext_link("https://power.larc.nasa.gov/docs/tutorials/parameters/", "POWER parameter dictionary"),
                  " - what each parameter means and its units.")
        ),
        h4("NASA IMERG (Rain forecast tab, input data)"),
        tags$ul(
          tags$li(ext_link("https://data.nasa.gov/dataset/gpm-imerg-early-precipitation-l3-half-hourly-0-1-degree-x-0-1-degree-v07-gpm-3imerghhe-at--e91fc",
                           "GPM IMERG Early Precipitation L3 Half Hourly 0.1 degree V07 (GPM_3IMERGHHE)"),
                  " - the dataset used for the satellite rain frames."),
          tags$li(ext_link("https://search.earthdata.nasa.gov/search?q=GPM_3IMERGHHE_07", "Find and download it in Earthdata Search"))
        ),
        h4("pysteps (Rain forecast tab, forecast method)"),
        tags$ul(
          tags$li(ext_link("https://pysteps.readthedocs.io", "pysteps documentation"),
                  " - the STEPS ensemble nowcast used here."),
          tags$li(ext_link("https://github.com/pySTEPS/pysteps", "pysteps on GitHub")),
          tags$li(ext_link("https://doi.org/10.5194/gmd-12-4185-2019", "Pulkkinen et al. (2019)"),
                  " - Pysteps: an open-source Python library for probabilistic precipitation nowcasting (v1.0), ",
                  "Geoscientific Model Development 12, 4185-4219.")
        ),
        p(style = "color:#666; margin-top:20px;",
          "Note: pysteps was built for radar rain data. Here it is applied to satellite-based IMERG rain estimates.")
      )
    )
)


# 6. Server: POWER tab ----

power_server <- function(input, output, session) {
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
  # Server side clicking reactive: one day (all parameters) or a date range (one parameter)
  power_data <- reactive({
    req(clicked(), input$power_mode)
    pt <- clicked()
    withProgress(message = "Querying NASA POWER...", {
      tryCatch({
        if (input$power_mode == "day") {
          req(input$day)
          get_day_all(pt$lat, pt$lng, input$day)
        } else {
          req(input$dates, input$param)
          get_daily_parameter(pt$lat, pt$lng, input$dates[1], input$dates[2], input$param)
        }
      }, error = function(e) {
        showNotification(paste("POWER request failed:", conditionMessage(e)),
                         type = "error")
        NULL
      })
    })
  })

  observe({
    df <- power_data()
    pt <- clicked()
    req(df, pt)
    if (input$power_mode == "day") {
      rows <- sprintf("%s: %s", df$parameter,
                      ifelse(is.na(df$value), "unavailable", formatC(df$value, format = "f", digits = 2)))
      popup <- paste0("<b>", format(input$day), "</b><br>", paste(rows, collapse = "<br>"))
    } else {
      label <- names(parameter_choices)[parameter_choices == input$param]
      n_na <- sum(is.na(df$value))
      if (n_na == nrow(df)) {
        popup <- sprintf("<b>%s</b><br>unavailable for these dates", label)
      } else {
        popup <- sprintf("<b>%s</b><br>Mean: %.2f<br>Min: %.2f<br>Max: %.2f%s",
                         label,
                         mean(df$value, na.rm = TRUE),
                         min(df$value, na.rm = TRUE),
                         max(df$value, na.rm = TRUE),
                         if (n_na > 0) sprintf("<br>(%d of %d days unavailable)", n_na, nrow(df)) else "")
      }
    }

    leafletProxy("map") |>
      clearMarkers() |>
      clearPopups() |>
      addMarkers(lng = pt$lng, lat = pt$lat) |>
      addPopups(lng = pt$lng, lat = pt$lat, popup = popup)
  })
  # Rendering -> power_latency
  # NASA documents POWER's latency as about 2-3 days for weather values and 5-7 days for solar radiation.
  output$power_latency <- renderText({
    sprintf(paste0("Most recent data: POWER runs about 2-3 days behind real time for weather values ",
                   "(newest day is roughly %s) and 5-7 days for solar radiation (roughly %s)."),
            format(Sys.Date() - 3, "%b %d, %Y"), format(Sys.Date() - 7, "%b %d, %Y"))
  })
  # Rendering -> loc
  output$loc <- renderText({
    pt <- clicked()
    if (is.null(pt)) "No location selected" else
      sprintf("Lat: %.3f\nLon: %.3f", pt$lat, pt$lng)
  })
}


# 7. Server: rain forecast tab ----

# Codebook:
# center = the clicked point (longitude wrapped back into -180..180 if the map was scrolled around)
# The box preview updates whenever the center or the size slider changes.
# Run forecast: find/download frames -> STEPS -> store the 6 probability maps.
#   Replay off = the newest frame NASA has. Replay on = the selected date and time.
# Drawing: the slider chooses one of the 6 maps; cells under 1% are left clear so the map shows through.
# If observed frames exist (replay), the right-hand map shows where rain was recorded at that time, and the
#   info box scores STEPS against persistence ("what is falling now keeps falling") with the Brier score.
# fmt_time() = a time in UTC plus the computer's local time zone

fmt_time <- function(t) {
  tz <- Sys.timezone()
  if (is.null(tz) || is.na(tz)) tz <- "UTC"
  sprintf("%s UTC (%s)", format(t, "%b %d %H:%M", tz = "UTC"), format(t, "%H:%M %Z", tz = tz))
}

# leaflet before version 2.2.0 cannot draw terra rasters directly
as_leaflet_raster <- function(r) {
  if (utils::packageVersion("leaflet") >= "2.2.0") r else raster::raster(r)
}

# Probability colors: discrete bins on the viridis scale (purple = near zero, yellow = near certain).
# Small bins at the low end make 1-5%, 5-10%, 10-20% visibly different colors.
prob_bins <- c(0.01, 0.05, 0.10, 0.20, 0.40, 0.60, 0.80, 1.00)
prob_pal <- colorBin("viridis", domain = c(0, 1), bins = prob_bins, na.color = "transparent")
obs_col  <- "#ff00ff"   # magenta so observed rain never looks like a viridis color
obs_pal  <- colorNumeric(c(obs_col, obs_col), domain = c(0, 1), na.color = "transparent")

forecast_server <- function(input, output, session) {
  center <- reactiveVal(NULL)

  output$fc_map <- renderLeaflet({
    leaflet() |> addTiles() |> setView(lng = -77, lat = 39, zoom = 5)
  })

  output$obs_map <- renderLeaflet({
    leaflet() |> addTiles() |> setView(lng = -77, lat = 39, zoom = 5)
  })
  outputOptions(output, "obs_map", suspendWhenHidden = FALSE)

  observeEvent(input$fc_map_click, {
    click <- input$fc_map_click
    center(list(lat = click$lat, lng = ((click$lng + 180) %% 360) - 180))
  })

  output$fc_loc <- renderText({
    pt <- center()
    if (is.null(pt)) "No center selected" else sprintf("Lat: %.3f\nLon: %.3f", pt$lat, pt$lng)
  })

  # box preview
  observe({
    pt <- center(); req(pt)
    bb <- region_bbox(pt$lat, pt$lng, input$half_deg)
    leafletProxy("fc_map") |>
      clearGroup("region") |>
      addMarkers(lng = pt$lng, lat = pt$lat, group = "region") |>
      addRectangles(lng1 = bb[["xmin"]], lng2 = bb[["xmax"]],
                    lat1 = bb[["ymin"]], lat2 = bb[["ymax"]],
                    fill = FALSE, weight = 2, color = "#08306b", group = "region") |>
      # zoom so the whole forecast region fills the map (also refits when the size slider moves)
      fitBounds(lng1 = bb[["xmin"]], lat1 = bb[["ymin"]],
                lng2 = bb[["xmax"]], lat2 = bb[["ymax"]])
  })

  # run
  fc <- eventReactive(input$run_fc, {
    pt <- center()
    if (is.null(pt)) {
      showNotification("Click the map first to choose a center.", type = "warning")
      return(NULL)
    }
    bb <- region_bbox(pt$lat, pt$lng, input$half_deg)
    problem <- bbox_problem(bb)
    if (!is.null(problem)) {
      showNotification(problem, type = "error", duration = 10)
      return(NULL)
    }
    origin <- NULL
    if (isTRUE(input$replay)) {
      origin <- as.POSIXct(paste(input$replay_date, input$replay_time), format = "%Y-%m-%d %H:%M", tz = "UTC")
    }

    withProgress(message = "Rain forecast", value = 0, {
      tryCatch({
        step <- 0
        frames <- get_run_frames(bb, origin, progress = \(detail) {
          step <<- step + 1
          setProgress(min(0.7, 0.05 + 0.08 * step), detail = detail)
        })
        setProgress(0.8, detail = "Running STEPS")
        prob <- run_steps_once(frames)
        setProgress(1)
        c(frames[c("origin", "t_out", "obs", "bbox")],
          list(prob = prob, replay = !is.null(origin), last_in = frames$input[[nlyr(frames$input)]],
               made_at = Sys.time()))
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = NULL)
        NULL
      })
    })
  })

  # information box
  output$fc_info <- renderText({
    res <- fc()
    if (is.null(res)) return("No forecast yet. Click the map, then press Run forecast.")
    step_s <- step_min * 60
    age_h  <- as.numeric(difftime(res$made_at, res$origin + step_s, units = "hours"))
    n_past <- sum(res$t_out + step_s <= res$made_at)
    n_obs  <- sum(!vapply(res$obs, is.null, logical(1)))
    lines <- c(
      sprintf("Region: lon %.1f to %.1f, lat %.1f to %.1f",
              res$bbox[["xmin"]], res$bbox[["xmax"]], res$bbox[["ymin"]], res$bbox[["ymax"]]),
      sprintf("Newest satellite frame used: %s", fmt_time(res$origin)),
      if (res$replay) "(replay of an earlier time)"
      else sprintf("That frame ended %.1f hours ago (NASA's Early product runs hours behind real time).", age_h),
      sprintf("Forecast covers: %s to %s", fmt_time(res$t_out[1]), fmt_time(res$t_out[n_leads]))
    )
    if (n_past == n_leads) {
      lines <- c(lines, "All forecast times have already passed, so this is a hindcast.")
    } else if (n_past > 0) {
      lines <- c(lines, sprintf("%d of %d forecast times have already passed.", n_past, n_leads))
    }
    if (all(vapply(res$prob, \(r) max(values(r), na.rm = TRUE) == 0, logical(1)))) {
      lines <- c(lines, "Almost no rain in the region at the newest frame, so the chance of rain is 0% everywhere.")
    }
    if (n_obs > 0) {
      wet_last <- as.numeric(values(res$last_in) >= wet_thr)
      wet_last[is.na(wet_last)] <- 0
      brier_k <- \(k) {
        if (is.null(res$obs[[k]])) return(c(NA_real_, NA_real_))
        o <- as.numeric(values(res$obs[[k]]) >= wet_thr)
        o[is.na(o)] <- 0
        p <- as.numeric(values(res$prob[[k]]))
        c(mean((p - o)^2), mean((wet_last - o)^2))
      }
      sc <- t(vapply(seq_len(n_leads), brier_k, numeric(2)))
      ok <- !is.na(sc[, 1])
      lines <- c(lines, "", "Check against what happened (Brier score, lower is better):",
                 sprintf("+%3d min   STEPS %.3f   persistence %.3f",
                         (seq_len(n_leads) * step_min)[ok], sc[ok, 1], sc[ok, 2]))
    }
    paste(lines, collapse = "\n")
  })

  # show or hide the right-hand "observed" pane
  two_panes <- reactive({
    res <- fc()
    isTRUE(input$show_obs) && !is.null(res) && any(!vapply(res$obs, is.null, logical(1)))
  })
  observe({ session$sendCustomMessage("fc_two", two_panes()) })

  # drawing: left pane = forecast probability, right pane = what was recorded
  observe({
    res <- fc(); req(res)
    k <- round(input$lead_min / step_min)
    req(k >= 1, k <= n_leads)
    side <- two_panes()
    when <- sprintf("%s<br>+%d min", fmt_time(res$t_out[k]), k * step_min)
    bb <- res$bbox
    box <- \(m) addRectangles(m, lng1 = bb[["xmin"]], lng2 = bb[["xmax"]],
                              lat1 = bb[["ymin"]], lat2 = bb[["ymax"]],
                              fill = FALSE, weight = 2, color = "#08306b")

    p <- res$prob[[k]]
    p[p < prob_bins[1]] <- NA

    leafletProxy("fc_map") |>
      clearImages() |>
      clearControls() |>
      addRasterImage(as_leaflet_raster(p), colors = prob_pal, opacity = 0.7, project = TRUE) |>
      addLegend("bottomright", pal = prob_pal, values = c(0.01, 1), title = "Chance of rain",
                labFormat = labelFormat(transform = \(x) round(100 * x), suffix = "%"), opacity = 0.9) |>
      addControl(html = sprintf("<b>FORECAST</b><br>%s", when), position = "topright")

    obs_proxy <- leafletProxy("obs_map") |> clearImages() |> clearControls() |> clearShapes()
    if (side) {
      obs_proxy <- box(obs_proxy)
      if (is.null(res$obs[[k]])) {
        obs_proxy |> addControl(html = sprintf("<b>OBSERVED</b><br>%s<br>(no satellite data for this time)", when),
                                position = "topright")
      } else {
        o <- ifel(res$obs[[k]] >= wet_thr, 1, NA)
        obs_proxy |>
          addRasterImage(as_leaflet_raster(o), colors = obs_pal, opacity = 0.7, project = TRUE) |>
          addLegend("bottomright", colors = obs_col, labels = sprintf("Rain (at least %.1f mm/hr)", wet_thr), opacity = 0.8) |>
          addControl(html = sprintf("<b>OBSERVED</b><br>%s", when), position = "topright")
      }
    }
  })
}


# 8. App call ----

server <- function(input, output, session) {
  observeEvent(input$go_power, updateTabsetPanel(session, "main_tabs", selected = "power"))
  observeEvent(input$go_steps, updateTabsetPanel(session, "main_tabs", selected = "steps"))
  power_server(input, output, session)
  forecast_server(input, output, session)
}

shiny::shinyApp(ui, server)
