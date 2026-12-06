# ==========================================================================
# IMERG + STEPS: probability-of-rain nowcast, from NASA request to scorecard
#
# What this script does, top to bottom:
#   1. Settings you can change
#   2. Packages
#   3. NASA login check
#   4. Ask NASA (CMR) which IMERG half-hourly files exist
#   5. Download each file, crop it to your area, keep the crop
#   6. Load the frames and check the clock
#   7. Find the Python that has pysteps
#   8. Hand the frames to Python
#   9. Run STEPS (the published ensemble nowcast method) for many forecast times
#  10. Read the forecasts back into R
#  11. Score: Brier score by lead time vs persistence and a constant
#  12. Reliability: when it says 30%, how often does it rain?
#  13. Animate the probability map for one forecast
#
# Run it from the top (macOS RStudio: Cmd+Option+R runs the whole file).
# Collapse / expand sections: click the small triangles next to the headers.
#
# Method reference: STEPS = Bowler, Pierce & Seed (2006);
# pysteps = Pulkkinen et al. (2019), Geoscientific Model Development 12, 4185.
# ==========================================================================


# 1. Settings ----

# Codebook:
# bbox          = area to forecast, in degrees: xmin (west), xmax (east), ymin (south), ymax (north)
# start_utc     = first IMERG half-hour to use (UTC)
# end_utc       = last IMERG half-hour to use (UTC)
# data_dir      = folder for the cropped IMERG frames (one GeoTIFF per half hour)
# work_dir      = folder for files passed between R and Python, and for results
# download      = TRUE: ask NASA for any frame missing from data_dir
#                 FALSE: use only the frames already in data_dir (no internet needed)
# cookie_file   = where the NASA login session cookie is kept
# step_min      = minutes between IMERG frames (half-hourly = 30)
# wet_thr       = mm/hr at or above which a cell counts as raining
# n_leads       = how many frames ahead to forecast (6 = 3 hours)
# n_members     = how many ensemble members STEPS makes (probability = share of members with rain)
# n_hist        = how many recent frames STEPS looks at to find motion (3 = the last hour)
# origin_every  = make a forecast every N frames (6 = every 3 hours)
# min_wet_cells = if fewer cells than this are wet at the forecast time, there is nothing to
#                 move forward: the forecast is 0% and STEPS is skipped
# n_workers     = CPU cores STEPS may use
# py_exe        = full path to the Python that has pysteps (NULL = search for it)
# rerun_python  = FALSE: reuse the saved forecasts if this exact setup was already run
# make_animation = TRUE: build the GIF in section 13

bbox          <- c(xmin = -90, xmax = -65, ymin = 30, ymax = 47)
start_utc     <- "2026-10-01T00:00:00Z"
end_utc       <- "2026-10-07T23:59:59Z"
data_dir      <- "imerg_train"
work_dir      <- "steps_work"
download      <- TRUE
cookie_file   <- "nasa_cookies.txt"
step_min      <- 30
wet_thr       <- 0.1
n_leads       <- 6
n_members     <- 20
n_hist        <- 3
origin_every  <- 6
min_wet_cells <- 10
n_workers     <- {
  cores <- parallel::detectCores()
  if (is.na(cores)) 2 else max(1, min(4, cores - 1))
}
py_exe        <- NULL
rerun_python  <- FALSE
make_animation <- TRUE


# 2. Packages ----

# Codebook:
# terra = grids (rasters); httr2 = web requests; purrr = map_chr(); ggplot2 = plots
# maps + gganimate + gifski = state outlines and the animated GIF (only if make_animation)
# Any package that is missing is installed automatically.

pkgs <- c("terra", "httr2", "purrr", "ggplot2")
if (make_animation) pkgs <- c(pkgs, "maps", "gganimate", "gifski")

missing_pkgs <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)
invisible(lapply(pkgs, library, character.only = TRUE))

dir.create(data_dir, showWarnings = FALSE)
dir.create(work_dir, showWarnings = FALSE)

start_time <- as.POSIXct(start_utc, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
end_time   <- as.POSIXct(end_utc,   format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
area       <- ext(bbox[["xmin"]], bbox[["xmax"]], bbox[["ymin"]], bbox[["ymax"]])


# 3. NASA login check ----

# Codebook:
# ~/.netrc must contain a line for urs.earthdata.nasa.gov (your Earthdata login).
# This only checks that the line exists; it never prints your password.

if (download) {
  netrc_path <- path.expand("~/.netrc")
  netrc_ok   <- file.exists(netrc_path) &&
    any(grepl("urs.earthdata.nasa.gov", readLines(netrc_path, warn = FALSE), fixed = TRUE))
  if (!netrc_ok) {
    stop("No Earthdata login found in ~/.netrc (needs a line for urs.earthdata.nasa.gov). ",
         "Set up the login, or set download <- FALSE to use frames already in '", data_dir, "'.")
  }
}


# 4. Ask NASA which IMERG files exist ----

# Codebook:
# short_name = "GPM_3IMERGHHE" = IMERG half-hourly, "Early" run (about 5-6 hours behind real time)
# temporal   = start and end time, separated by a comma
# sort_key   = "start_date" puts the files in time order
# page_size / page_num = CMR hands back results in pages; we keep asking until a page is short
# each entry has a list of links; the one that starts with https and ends in .HDF5 is the data file

search_imerg <- function(start, end, page_size = 2000) {
  entries <- list()
  page    <- 1
  repeat {
    resp <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
      req_url_query(short_name = "GPM_3IMERGHHE",
                    temporal   = paste(start, end, sep = ","),
                    sort_key   = "start_date",
                    page_size  = page_size,
                    page_num   = page) |>
      req_retry(max_tries = 3) |>
      req_perform() |>
      resp_body_json()
    got     <- resp$feed$entry
    entries <- c(entries, got)
    if (length(got) < page_size) break
    page <- page + 1
  }
  entries
}

if (download) {
  entries <- search_imerg(start_utc, end_utc)
  message("NASA lists ", length(entries), " IMERG files for this period.")
}


# 5. Download, crop, keep ----

# Codebook:
# For each file: download the full global HDF5 to a temporary file, keep only
#   "//Grid/precipitation" cropped to `area`, save as a small GeoTIFF, delete the download.
# if (file.exists(out)) next = skip frames already saved, so you can rerun after a failure
# req_options(netrc = 1L) = use the login in ~/.netrc
# req_cookie_preserve() = keep the login session cookie in cookie_file between requests
# req_retry() = retry a failed download up to 3 times
# tryCatch(...) = on an error, record the file name and keep going

if (download) {
  failed <- character()
  for (i in seq_along(entries)) {
    links <- map_chr(entries[[i]]$links, \(l) l$href)
    url   <- grep("^https.*\\.HDF5$", links, value = TRUE)[1]
    out   <- file.path(data_dir, sub("\\.HDF5$", ".tif", basename(url)))
    if (file.exists(out)) next

    ok <- tryCatch({
      tmp <- tempfile(fileext = ".HDF5")
      request(url) |>
        req_options(netrc = 1L) |>
        req_cookie_preserve(cookie_file) |>
        req_retry(max_tries = 3) |>
        req_perform(path = tmp)
      r <- crop(rast(tmp, subds = "//Grid/precipitation"), area)
      writeRaster(r, out, overwrite = TRUE)
      unlink(tmp)
      TRUE
    }, error = function(e) FALSE)

    if (!ok) failed <- c(failed, basename(url))
    if (i %% 24 == 0) message(i, " of ", length(entries), " files checked")
  }
  if (length(failed) > 0) {
    stop(length(failed), " downloads failed (rerun this script; finished files are skipped): ",
         paste(head(failed, 3), collapse = ", "), if (length(failed) > 3) ", ...")
  }
}


# 6. Load the frames and check the clock ----

# Codebook:
# The start time of each frame is read from its file name ("...IMERG.20261001-S000000-E...").
#   [0-9]{8} = 8 digits (the date); [0-9]{6} = 6 digits (the start time); \\1 \\2 = those two parts
# Frames are kept if their time is inside [start_time, end_time], then sorted by time.
# Every gap must be exactly step_min minutes, or the motion estimate would be wrong.
# values(imerg) = matrix: one row per cell, one column per frame (cells run along rows, west to east)
# km_px = side of a (square) pixel in km. A 0.1 degree cell is ~11.1 km tall and narrower going
#   north (x cos(latitude)); STEPS wants one number, so we use the geometric mean.

files       <- list.files(data_dir, pattern = "\\.tif$", full.names = TRUE)
frame_times <- as.POSIXct(sub(".*IMERG\\.([0-9]{8})-S([0-9]{6}).*", "\\1\\2", files),
                          format = "%Y%m%d%H%M%S", tz = "UTC")
keep        <- !is.na(frame_times) & frame_times >= start_time & frame_times <= end_time
files       <- files[keep][order(frame_times[keep])]
frame_times <- sort(frame_times[keep])

if (length(files) < n_hist + n_leads + 1) {
  stop("Only ", length(files), " frames found in '", data_dir, "' for this period; need at least ",
       n_hist + n_leads + 1, ".")
}

gaps <- as.numeric(diff(frame_times), units = "mins")
if (any(gaps != step_min)) {
  bad <- which(gaps != step_min)[1]
  stop("Frames are not evenly spaced: ", format(frame_times[bad], "%Y-%m-%d %H:%M"), " to ",
       format(frame_times[bad + 1], "%Y-%m-%d %H:%M"), " UTC. Rerun with download <- TRUE.")
}

imerg    <- rast(files)
n_frames <- nlyr(imerg)
n_row    <- nrow(imerg)
n_col    <- ncol(imerg)

found_ext <- unname(as.vector(ext(imerg)))
if (any(abs(found_ext - unname(bbox)) > max(res(imerg)))) {
  stop("Frames in '", data_dir, "' cover a different area than bbox (found: ",
       paste(round(found_ext, 3), collapse = ", "), "). ",
       "Use a different data_dir, or change bbox back.")
}
cat("Area of the frames (xmin, xmax, ymin, ymax):", paste(round(found_ext, 3), collapse = ", "), "\n")

rain <- values(imerg)
rain[is.na(rain)] <- 0
wet  <- rain >= wet_thr

lat_mid <- mean(c(bbox[["ymin"]], bbox[["ymax"]]))
dy_km   <- res(imerg)[2] * 111.2
dx_km   <- res(imerg)[1] * 111.3 * cos(lat_mid * pi / 180)
km_px   <- sqrt(dx_km * dy_km)

cat(n_frames, "frames,", n_row, "rows x", n_col, "columns;",
    format(min(frame_times), "%Y-%m-%d %H:%M"), "to", format(max(frame_times), "%Y-%m-%d %H:%M"),
    "UTC; pixel about", round(km_px, 1), "km\n")


# 7. Find the Python that has pysteps ----

# Codebook:
# STEPS is written in Python. R starts it as a separate program and passes files back and forth.
# (Separate program = no clash between an Apple Silicon R and the Intel-built conda environment.)
# Search order: py_exe above, the PYSTEPS_PYTHON environment variable, then usual conda locations.
# The check prints the pysteps version, or the Python error if the import fails.

find_pysteps_python <- function() {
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
         "python -c \"import sys; print(sys.executable)\"  and paste that path into py_exe above.")
  }
  cands[1]
}

if (is.null(py_exe)) py_exe <- find_pysteps_python()

ver <- suppressWarnings(system2(py_exe, c("-I", "-c",
        shQuote("from importlib.metadata import version; import pysteps; print(version('pysteps'))")),
        stdout = TRUE, stderr = TRUE))
if (!is.null(attr(ver, "status")) && attr(ver, "status") != 0) {
  stop("pysteps would not import with ", py_exe, ":\n", paste(tail(ver, 5), collapse = "\n"))
}
cat("Python:", py_exe, "\npysteps version:", tail(ver, 1), "\n")


# 8. Hand the frames to Python ----

# Codebook:
# frames.f32 = every frame as raw 32-bit numbers, in the order (frame, row, column).
#   as.vector(rain) goes down the columns of the cells x frames matrix = frame 1's cells, then frame 2's...
# origins = the frames we forecast FROM (1-based). The first needs n_hist frames behind it;
#   the last needs n_leads frames after it so there is something to score against.
# The embedded Python script (steps_run.py) is written once into work_dir.

frames_file <- file.path(work_dir, "frames.f32")
writeBin(as.vector(rain), frames_file, size = 4)

origins <- seq(n_hist, n_frames - n_leads, by = origin_every)
cat(length(origins), "forecast times:", format(frame_times[origins[1]], "%Y-%m-%d %H:%M"), "to",
    format(frame_times[tail(origins, 1)], "%Y-%m-%d %H:%M"), "UTC\n")

py_script <- file.path(work_dir, "steps_run.py")
writeLines(r"---(
import sys
import inspect
from datetime import datetime
from importlib.metadata import version

import numpy as np
from pysteps import motion, nowcasts
from pysteps.utils import transformation

# ---- arguments (all come from the R script) ----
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
oflow = motion.get_method("LK")     # Lucas-Kanade optical flow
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
    except Exception as e:      # keep going; R will leave this origin out of the scores
        failed.append(t)
        print(f"origin {t} failed: {type(e).__name__}: {e}", flush=True)
    if (k + 1) % 10 == 0:
        print(f"origin {k + 1} of {len(origins)}", flush=True)

out.tofile(out_file)
print(f"done; {n_dry} dry origins, {len(failed)} failed", flush=True)
)---", py_script)


# 9. Run STEPS ----

# Codebook:
# out_file name holds the setup (first frame, counts, leads, members, history), so a different
#   setup never reuses an old result. With rerun_python = FALSE, an existing file is reused.
# system2() starts Python; stdout and stderr both go to steps_log.txt (STEPS is chatty).
# A rough guide from my test on fake data: a few seconds per forecast time with 20 members.

out_file <- file.path(work_dir, sprintf("probs_%s_f%d_L%d_M%d_H%d_E%d.f32",
                      format(frame_times[1], "%Y%m%d%H%M"), n_frames, n_leads, n_members,
                      n_hist, origin_every))
log_file <- file.path(work_dir, "steps_log.txt")

if (!file.exists(out_file) || rerun_python) {
  t_start <- Sys.time()
  status <- system2(py_exe,
    args = c("-I", shQuote(py_script), shQuote(frames_file), shQuote(out_file),
             n_frames, n_row, n_col, paste(origins - 1, collapse = ","),
             n_leads, n_members, n_hist, format(km_px, digits = 8), step_min,
             wet_thr, min_wet_cells, n_workers),
    stdout = log_file, stderr = log_file)
  if (status != 0) {
    stop("STEPS run failed. Last lines of ", log_file, ":\n",
         paste(tail(readLines(log_file), 8), collapse = "\n"))
  }
  cat("STEPS took", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "minutes\n")
}
cat(paste(grep("^done;|failed:", readLines(log_file), value = TRUE), collapse = "\n"), "\n")


# 10. Read the forecasts back ----

# Codebook:
# Python wrote probabilities in the order (origin, lead, row, column), 4 bytes each.
# R fills arrays with the FIRST index running fastest, so the matching R shape is
#   probs[col, row, lead, origin].
# One slice as.vector(probs[, , l, o]) then lines up cell-for-cell with one column of `rain`/`wet`.
# NaN = STEPS failed for that forecast time; those are left out of the scores.

n_orig <- length(origins)
n_expected <- n_orig * n_leads * n_row * n_col
if (file.size(out_file) != 4 * n_expected) {
  stop("Forecast file has the wrong size; rerun with rerun_python <- TRUE.")
}
probs <- readBin(out_file, what = "numeric", n = n_expected, size = 4)
probs <- array(probs, dim = c(n_col, n_row, n_leads, n_orig))
cat("Forecast times with a failed STEPS run:", sum(apply(probs, 4, anyNA)), "of", n_orig, "\n")


# 11. Score: Brier score by lead time ----

# Codebook:
# For every forecast time o and lead l, compare the probability map with what actually happened:
#   obs  = was each cell wet at frame (origin + l)?   (1 = yes, 0 = no)
# Brier score = mean squared error of the probabilities (0 is perfect; lower is better).
# Three forecasts are scored on exactly the same cells and times:
#   STEPS       = the ensemble probability
#   persistence = "whatever is happening now keeps happening" (probability 0 or 1)
#   constant    = the same probability everywhere: the share of wet cells in the whole period
# skill_vs_x = 1 - Brier(STEPS) / Brier(x): positive means STEPS beats x
# Reliability counts (bins of 0.1) are collected in the same pass for section 12.

brier_of  <- \(p, o) mean((p - o)^2)
base_rate <- mean(wet)

score <- expand.grid(origin = seq_len(n_orig), lead = seq_len(n_leads))
score$steps <- score$persistence <- score$constant <- NA_real_

bin_n <- bin_o <- bin_p <- matrix(0, nrow = 10, ncol = n_leads)

for (k in seq_len(nrow(score))) {
  o  <- score$origin[k]
  l  <- score$lead[k]
  f0 <- origins[o]
  p  <- as.vector(probs[, , l, o])
  if (anyNA(p)) next
  obs  <- wet[, f0 + l]
  pers <- wet[, f0]
  score$steps[k]       <- brier_of(p, obs)
  score$persistence[k] <- brier_of(as.numeric(pers), obs)
  score$constant[k]    <- brier_of(base_rate, obs)

  idx <- pmin(floor(p * 10) + 1, 10)
  bin_n[, l] <- bin_n[, l] + tabulate(idx, 10)
  bin_o[, l] <- bin_o[, l] + tabulate(idx[obs], 10)
  p_sum <- tapply(p, factor(idx, levels = 1:10), sum)
  p_sum[is.na(p_sum)] <- 0
  bin_p[, l] <- bin_p[, l] + p_sum
}

by_lead <- aggregate(cbind(steps, persistence, constant) ~ lead, data = score, FUN = mean)
by_lead$minutes           <- by_lead$lead * step_min
by_lead$skill_vs_constant <- 1 - by_lead$steps / by_lead$constant
by_lead$skill_vs_persist  <- 1 - by_lead$steps / by_lead$persistence
print(round(by_lead[, c("minutes", "steps", "persistence", "constant",
                        "skill_vs_constant", "skill_vs_persist")], 4), row.names = FALSE)

brier_long <- rbind(
  data.frame(minutes = by_lead$minutes, forecast = "STEPS",       brier = by_lead$steps),
  data.frame(minutes = by_lead$minutes, forecast = "persistence", brier = by_lead$persistence),
  data.frame(minutes = by_lead$minutes, forecast = "constant",    brier = by_lead$constant))

ggplot(brier_long, aes(minutes, brier, colour = forecast)) +
  geom_line() + geom_point() +
  labs(x = "Minutes ahead", y = "Brier score (lower is better)", colour = NULL,
       title = "Forecast error by lead time")


# 12. Reliability: when it says 30%, how often does it rain? ----

# Codebook:
# bin = predicted probability range; p = mean predicted probability in the bin;
# o = share of those cells that actually had rain; n = cells in the bin
# se  = standard error of o if the forecasts were perfectly honest
# gap = (o - p) / se. Neighbouring cells are alike, so the effective sample is smaller than n:
#   treat big gaps as a warning, not a precise test.
# Points on the diagonal of the plot mean honest probabilities.

rel <- data.frame(bin = c("0-0.1", "0.1-0.2", "0.2-0.3", "0.3-0.4", "0.4-0.5",
                          "0.5-0.6", "0.6-0.7", "0.7-0.8", "0.8-0.9", "0.9-1"),
                  n = rowSums(bin_n), p = rowSums(bin_p) / pmax(rowSums(bin_n), 1),
                  o = rowSums(bin_o) / pmax(rowSums(bin_n), 1))
rel$se  <- sqrt(rel$p * (1 - rel$p) / pmax(rel$n, 1))
rel$gap <- (rel$o - rel$p) / rel$se
rel     <- rel[rel$n > 0, ]
print(rel, row.names = FALSE, digits = 3)

ggplot(rel, aes(p, o)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_line() + geom_point(aes(size = n)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Forecast probability", y = "Observed share raining", size = "Cells",
       title = "Reliability (all lead times pooled)")


# 13. Animate the probability map for one forecast ----

# Codebook:
# o_show = the forecast time with the most wet cells at the start (the most interesting one)
# xyFromCell() = longitude and latitude of each cell's centre, in the same order as the probabilities
# label = the valid time of each frame and how far ahead it is; transition_manual() steps through them
# map_data("state") = US state outlines
# The GIF is saved as steps_probability.gif in the working folder.

if (make_animation) {
  o_show <- which.max(colSums(wet[, origins, drop = FALSE]))
  f_show <- origins[o_show]
  xy     <- xyFromCell(imerg, seq_len(ncell(imerg)))

  anim_df <- do.call(rbind, lapply(seq_len(n_leads), \(l) {
    valid <- frame_times[f_show] + l * step_min * 60
    data.frame(x = xy[, 1], y = xy[, 2], prob = as.vector(probs[, , l, o_show]),
               label = sprintf("%s UTC   +%d min", format(valid, "%b %d %H:%M"), l * step_min))
  }))
  anim_df$label <- factor(anim_df$label, levels = unique(anim_df$label))

  states <- map_data("state")
  p_anim <- ggplot(anim_df, aes(x, y)) +
    geom_raster(aes(fill = prob)) +
    geom_path(data = states, aes(long, lat, group = group), inherit.aes = FALSE,
              colour = "grey30", linewidth = 0.3) +
    scale_fill_gradient(low = "white", high = "navy", limits = c(0, 1), name = "P(rain)") +
    coord_fixed(xlim = c(bbox[["xmin"]], bbox[["xmax"]]),
                ylim = c(bbox[["ymin"]], bbox[["ymax"]])) +
    labs(title = "{current_frame}", x = NULL, y = NULL) +
    transition_manual(label)

  anim <- gganimate::animate(p_anim, nframes = n_leads, fps = 2, renderer = gifski_renderer())
  gganimate::anim_save("steps_probability.gif", anim)
  anim
}
