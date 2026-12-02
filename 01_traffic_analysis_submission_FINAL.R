# Forecasting Hourly Traffic Volume on Interstate 94
# Frazer Clark | HarvardX PH125.9x | November 2026
# Submission script: preparation, development, evaluation, sensitivity.
#
# HOW TO RUN
# 1. Put this script beside the final report Rmd, with the supplied data/
#    folder alongside both files. Set the R working directory to this folder
#    (RStudio: Session > Set Working Directory > To Source File Location).
# 2. Install required packages once if needed:
#    install.packages(c("dplyr", "rpart", "randomForest", "ncdf4", "ggplot2", "knitr", "rmarkdown"))
# 3. Run source("01_traffic_analysis_submission_FINAL.R") in a fresh R session.
#    The complete development sequence fits many forests and can take time.
# 4. Knit the final report Rmd after the script finishes successfully.
#
# INPUTS AND PROVENANCE
# Core traffic: Hogue (2019), UCI Metro Interstate Traffic Volume,
# https://doi.org/10.24432/C5X60B (CC BY 4.0).
# The UCI archive is downloaded automatically if absent. The supplied copy
# also permits running without downloading it again.
# Weather: historical GFS 24-hour-ahead forecasts from NSF NCAR / GDEX,
# https://gdex.ucar.edu/datasets/d084001/ (point: 45 N, 93 W).
# The two development extracts and the original holdout GFS archive are
# required in data/. Keep the holdout .tar intact. This script checks
# for the inputs before fitting any models. Recreating the original archive
# request requires authentication and the original data selections.
# Hence the relevant data extracts are provided in a GitHub repository 
# at https://github.com/frazerclark/harvardx-traffic-volume-capstone.
# 
# OUTPUTS
# data/prepared_development_data.rds and data/final_holdout_data.rds;
# results/development_results.rds; results/final_holdout_predictions.rds;
# results/final_holdout_results.rds;
# results/actual_vs_forecast_holdout_predictions.rds;
# results/actual_vs_forecast_holdout_results.rds;
# results/session_info.txt and results/development_diagnostics.pdf.
# Existing generated outputs with these names are overwritten.
#
# REPRODUCIBILITY
# The four analysis stages run in order below. The final evaluation uses
# the component settings and adaptive window frozen in development.
# Separate local scopes prevent temporary objects from one stage leaking
# into the next. Later stages read only their explicitly saved inputs.
# No cached model results are used to bypass model development.

(function() {
required_packages <- c("dplyr", "rpart", "randomForest", "ncdf4")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Install required R packages first: ",
       paste(missing_packages, collapse = ", "), call. = FALSE)
}
development_temperature_path <- "data/development_temperature_forecasts.csv"
development_precipitation_path <- "data/development_precipitation_forecasts.rds"
holdout_gfs_archive <- file.path(
  "data", "gfs.0p25.2018063000-25.2018093018.f024.grib2.nc.tar"
)
weather_inputs <- c(
  development_temperature_path, development_precipitation_path, holdout_gfs_archive
)
if (!all(file.exists(weather_inputs))) {
  stop("Missing GFS inputs: ",
       paste(weather_inputs[!file.exists(weather_inputs)], collapse = ", "),
       ". Place the supplied data folder beside this script and use that ",
       "folder as the working directory.", call. = FALSE)
}
dir.create("results", showWarnings = FALSE)

traffic_timezone <- "America/Chicago"
traffic_forecast_horizon_hours <- 24
weather_release_lag_hours <- 6  # Assumption for the historical backtest.

# Traffic timestamps mark the start of the observation hour. Use the
# established Minneapolis civil-time convention. If a local timestamp
# occurs twice at the autumn clock change, use the earlier occurrence
# for the weather cutoff so the lookup cannot select a later run.
traffic_time_utc <- function(date_time) {
  local_label <- as.character(date_time)
  timestamp <- as.POSIXct(
    local_label,
    format = "%Y-%m-%d %H:%M:%S",
    tz = traffic_timezone
  )
  to_local_label <- function(x) {
    format(x, "%Y-%m-%d %H:%M:%S", tz = traffic_timezone)
  }
  
  if (anyNA(timestamp) || any(to_local_label(timestamp) != local_label)) {
    stop("A traffic timestamp could not be mapped to Minneapolis civil time.")
  }
  
  earlier <- timestamp - 3600
  repeated_hour <- to_local_label(earlier) == local_label
  timestamp[repeated_hour] <- earlier[repeated_hour]
  
  as.POSIXct(as.numeric(timestamp), origin = "1970-01-01", tz = "UTC")
}

# Return the original row number of the latest eligible weather product.
# Use the archived f024 value as a predictor even when its valid time is
# earlier than the traffic target. Eligibility is based on release time.
# Missing products are skipped. A target before the first eligible product
# receives NA. Supply one six-hourly series and one usability flag per row.
weather_at_issue <- function(target_utc, source, usable) {
  stopifnot(
    inherits(target_utc, "POSIXct"),
    !anyNA(target_utc),
    inherits(source$run_initialised_utc, "POSIXct"),
    inherits(source$valid_time_utc, "POSIXct"),
    !anyNA(source$run_initialised_utc),
    !anyNA(source$valid_time_utc),
    !anyDuplicated(source$run_initialised_utc),
    length(usable) == nrow(source),
    !anyNA(usable)
  )
  
  source_rows <- which(usable)
  source_rows <- source_rows[order(source$run_initialised_utc[source_rows])]
  stopifnot(length(source_rows) > 0L)
  
  issue_utc <- target_utc - traffic_forecast_horizon_hours * 3600
  available_utc <- source$run_initialised_utc + weather_release_lag_hours * 3600
  position <- findInterval(
    as.numeric(issue_utc),
    as.numeric(available_utc[source_rows])
  )
  position[position == 0L] <- NA_integer_
  selected <- source_rows[position]
  
  matched <- !is.na(selected)
  stopifnot(all(available_utc[selected[matched]] <= issue_utc[matched]))
  
  data.frame(
    source_row = selected,
    issue_utc = issue_utc,
    available_utc = available_utc[selected]
  )
}

read_development_temperature <- function() {
  temperature_column <- "Temperature@Specified height above ground: 2 m"

  temperature_forecast <- read.csv(development_temperature_path, check.names = FALSE)
  stopifnot(all(
    c("Date", "Time", temperature_column) %in% names(temperature_forecast)
  ))

  temperature_forecast$valid_time_utc <- as.POSIXct(
    paste(temperature_forecast$Date, temperature_forecast$Time),
    format = "%m/%d/%Y %H:%M",
    tz = "UTC"
  )

  # The NCAR request confirmation identifies these as 24-hour forecasts.
  # The CSV timestamps are valid times, so subtract the product lead.
  temperature_forecast$run_initialised_utc <-
    temperature_forecast$valid_time_utc - 24 * 3600

  temperature_forecast$temp_forecast_c <-
    temperature_forecast[[temperature_column]] - 273.15

  stopifnot(
    !anyNA(temperature_forecast$valid_time_utc),
    !anyDuplicated(temperature_forecast$valid_time_utc)
  )
  temperature_forecast
}

add_temperature_at_issue <- function(traffic_data, source) {
  traffic_data$target_utc <- traffic_time_utc(traffic_data$date_time)
  
  matched <- weather_at_issue(
    traffic_data$target_utc,
    source,
    is.finite(source$temp_forecast_c)
  )
  
  traffic_data$issue_utc <- matched$issue_utc
  traffic_data$temp_forecast_c <- source$temp_forecast_c[matched$source_row]
  traffic_data$temp_run_initialised_utc <-
    source$run_initialised_utc[matched$source_row]
  traffic_data$temp_source_valid_time_utc <-
    source$valid_time_utc[matched$source_row]
  traffic_data$temp_available_utc <- matched$available_utc
  traffic_data
}

read_development_precipitation <- function() {
  precipitation_forecasts <- readRDS(development_precipitation_path)

  # The archived f024 accumulation ends 24 hours after run initialisation.
  precipitation_forecasts$run_initialised_utc <-
    precipitation_forecasts$valid_time_utc - 24 * 3600
  precipitation_forecasts
}

precipitation_fields <- c(
  precipitation_forecast_6h = "precipitation_mm",
  rain_forecast = "rain_fraction",
  freezing_rain_forecast = "freezing_rain_fraction",
  ice_pellet_forecast = "ice_pellet_fraction",
  snow_forecast = "snow_fraction"
)

add_precipitation_at_issue <- function(traffic_data, source) {
  stopifnot(all(precipitation_fields %in% names(source)))
  usable <- is.finite(source$precipitation_mm)

  matched <- weather_at_issue(traffic_data$target_utc, source, usable)
  selected <- source[matched$source_row, unname(precipitation_fields), drop = FALSE]
  names(selected) <- names(precipitation_fields)
  traffic_data[names(selected)] <- selected
  traffic_data$precipitation_run_initialised_utc <-
    source$run_initialised_utc[matched$source_row]
  traffic_data$precipitation_source_valid_time_utc <-
    source$valid_time_utc[matched$source_row]
  traffic_data$precipitation_available_utc <- matched$available_utc
  traffic_data
}

# Read the original holdout archive after development freezes. Each TAR
# member is a ZIP containing a single point NetCDF for one GFS f024 run.
read_holdout_gfs <- function(archive_path) {
  extraction_dir <- tempfile("gfs-")
  dir.create(extraction_dir)
  on.exit(unlink(extraction_dir, recursive = TRUE), add = TRUE)

  members <- utils::untar(archive_path, list = TRUE, tar = "internal")
  member_pattern <- "^gfs[.]0p25[.]([0-9]{10})[.]f024[.]grib2[.]nc[.]zip$"
  stopifnot(length(members) > 0L, all(grepl(member_pattern, members)))
  run_initialised_utc <- as.POSIXct(
    sub(member_pattern, "\\1", members), format = "%Y%m%d%H", tz = "UTC"
  )
  stopifnot(!anyNA(run_initialised_utc), !anyDuplicated(run_initialised_utc))
  extracted <- utils::untar(
    archive_path, files = members, exdir = extraction_dir, tar = "internal"
  )
  stopifnot(extracted == 0L)

  variables <- c(
    temperature_k = "TMP_L103",
    precipitation_mm = "A_PCP_L1_Accum_1",
    rain_fraction = "CRAIN_L1_Avg_1",
    freezing_rain_fraction = "CFRZR_L1_Avg_1",
    ice_pellet_fraction = "CICEP_L1_Avg_1",
    snow_fraction = "CSNOW_L1_Avg_1"
  )

  read_run <- function(member) {
    nc_member <- sub("[.]zip$", "", member)
    nc_path <- utils::unzip(
      file.path(extraction_dir, member), files = nc_member, exdir = extraction_dir
    )
    stopifnot(length(nc_path) == 1L, file.exists(nc_path))
    nc <- ncdf4::nc_open(nc_path)
    on.exit(ncdf4::nc_close(nc))
    stopifnot(
      ncdf4::ncvar_get(nc, "lat") == 45,
      ncdf4::ncvar_get(nc, "lon") == 267,
      ncdf4::ncvar_get(nc, "forecast_hour0") == 24,
      diff(as.numeric(ncdf4::ncvar_get(nc, "time_bnds1"))) == 6
    )
    vapply(variables, function(field) ncdf4::ncvar_get(nc, field), numeric(1L))
  }

  values <- as.data.frame(t(vapply(members, read_run, numeric(length(variables)))))
  names(values) <- names(variables)
  values$run_initialised_utc <- run_initialised_utc
  values$valid_time_utc <- run_initialised_utc + 24 * 3600
  values$temp_forecast_c <- values$temperature_k - 273.15
  values
}

rebuild_holdout_weather <- function(date_time) {
  archive <- read_holdout_gfs(holdout_gfs_archive)
  first_archive_run <- min(archive$run_initialised_utc)
  temperature_fields <- c("run_initialised_utc", "valid_time_utc", "temp_forecast_c")
  precipitation_source_fields <- c(
    "run_initialised_utc", "valid_time_utc", unname(precipitation_fields)
  )

  # Include development cycles before the archive starts. For the earliest
  # target hours they are the latest products released by forecast issue.
  development_temperature <- read_development_temperature()
  development_precipitation <- read_development_precipitation()
  temperature_source <- rbind(
    development_temperature[
      development_temperature$run_initialised_utc < first_archive_run,
      temperature_fields
    ],
    archive[temperature_fields]
  )
  precipitation_source <- rbind(
    development_precipitation[
      development_precipitation$run_initialised_utc < first_archive_run,
      precipitation_source_fields
    ],
    archive[precipitation_source_fields]
  )

  matched <- add_temperature_at_issue(data.frame(date_time), temperature_source)
  matched <- add_precipitation_at_issue(matched, precipitation_source)
  stopifnot(
    all(is.finite(matched$temp_forecast_c)),
    all(is.finite(matched$precipitation_forecast_6h)),
    all(matched$temp_available_utc <= matched$issue_utc),
    all(matched$precipitation_available_utc <= matched$issue_utc)
  )
  matched
}



# ========================================================================
# STAGE 1: DATA PREPARATION
# ========================================================================

# Metro Interstate Traffic Volume capstone
# Stage 1: obtain and prepare the core traffic data
#
# All paths are relative to the folder containing this consolidated script.
#
# The original UCI dataset is downloaded automatically. Repeated timestamps
# arise because one traffic hour can have more than one weather description.
# These repeated rows contain the same traffic-volume value, so the modelling
# dataset retains one traffic count per recorded hour.
#
# The final July-September 2018 holdout outcomes are separated here. They are
# not used for model development or selection.

(function() {
  
library(dplyr)


# ------------------------------------------------------------------------
# 1. Create the submission data and results folders
# ------------------------------------------------------------------------

dir.create(
  "data",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results",
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------------------
# 2. Download and read the original UCI dataset
# ------------------------------------------------------------------------

dataset_url <- paste0(
  "https://archive.ics.uci.edu/static/public/492/",
  "metro%2Binterstate%2Btraffic%2Bvolume.zip"
)

zip_path <- file.path(
  "data",
  "metro_traffic.zip"
)

traffic_file <- file.path(
  "data",
  "Metro_Interstate_Traffic_Volume.csv.gz"
)

# Download the source archive only when it is not already present.
if (!file.exists(zip_path)) {
  download.file(
    dataset_url,
    zip_path,
    mode = "wb"
  )
}

# Extract the source data only when the extracted file is absent.
if (!file.exists(traffic_file)) {
  unzip(
    zip_path,
    exdir = file.path(
      "data"
    )
  )
}

if (!file.exists(traffic_file)) {
  stop(
    "The UCI traffic-data file could not be found after extraction: ",
    traffic_file
  )
}

traffic <- read.csv(
  gzfile(traffic_file),
  stringsAsFactors = FALSE
)


# ------------------------------------------------------------------------
# 3. Check the source data
# ------------------------------------------------------------------------

required_variables <- c(
  "holiday",
  "temp",
  "rain_1h",
  "snow_1h",
  "clouds_all",
  "weather_main",
  "weather_description",
  "date_time",
  "traffic_volume"
)

missing_variables <- setdiff(
  required_variables,
  names(traffic)
)

if (length(missing_variables) > 0) {
  stop(
    "The traffic dataset is missing these expected variables: ",
    paste(
      missing_variables,
      collapse = ", "
    )
  )
}

stopifnot(
  nrow(traffic) == 48204,
  ncol(traffic) == 9,
  !anyNA(traffic$date_time),
  !anyNA(traffic$traffic_volume)
)

cat(
  "Original rows:",
  nrow(traffic),
  "\n"
)

cat(
  "Original columns:",
  ncol(traffic),
  "\n"
)

cat(
  "Source date range:",
  min(traffic$date_time),
  "to",
  max(traffic$date_time),
  "\n"
)

cat(
  "Repeated timestamp rows:",
  sum(duplicated(traffic$date_time)),
  "\n"
)


# ------------------------------------------------------------------------
# 4. Confirm that repeated timestamps agree on traffic volume
# ------------------------------------------------------------------------

traffic_volume_check <- traffic %>%
  group_by(
    date_time
  ) %>%
  summarise(
    distinct_traffic_values =
      n_distinct(traffic_volume),
    .groups = "drop"
  )

stopifnot(
  all(
    traffic_volume_check$distinct_traffic_values == 1
  )
)


# ------------------------------------------------------------------------
# 5. Create one traffic observation per recorded hour
# ------------------------------------------------------------------------

traffic_hourly <- traffic %>%
  group_by(
    date_time
  ) %>%
  summarise(
    traffic_volume =
      first(traffic_volume),
    .groups = "drop"
  ) %>%
  arrange(
    date_time
  )

stopifnot(
  nrow(traffic_hourly) == 40575,
  !anyDuplicated(traffic_hourly$date_time)
)

cat(
  "Distinct recorded traffic hours:",
  nrow(traffic_hourly),
  "\n"
)


# ------------------------------------------------------------------------
# 6. Create calendar and holiday variables
# ------------------------------------------------------------------------

# The source data record a holiday name on only one row of the relevant
# date. Convert this into a date-level indicator applying to every recorded
# hour of that holiday.
holiday_dates <- traffic %>%
  filter(
    holiday != "None"
  ) %>%
  transmute(
    calendar_date =
      substr(date_time, 1, 10)
  ) %>%
  distinct()

# Fixed weekday names make the result independent of the computer's
# language and regional settings.
weekday_names <- c(
  "Sunday",
  "Monday",
  "Tuesday",
  "Wednesday",
  "Thursday",
  "Friday",
  "Saturday"
)

add_calendar_variables <- function(data) {
  
  data <- data %>%
    mutate(
      calendar_date =
        substr(date_time, 1, 10),
      
      hour =
        as.integer(
          substr(date_time, 12, 13)
        ),
      
      month =
        as.integer(
          substr(date_time, 6, 7)
        ),
      
      weekday_number =
        as.POSIXlt(
          as.Date(calendar_date)
        )$wday,
      
      weekday =
        weekday_names[
          weekday_number + 1
        ],
      
      is_holiday =
        ifelse(
          calendar_date %in%
            holiday_dates$calendar_date,
          "holiday",
          "ordinary"
        ),
      
      season =
        case_when(
          month %in% c(12, 1, 2) ~ "Winter",
          month %in% c(3, 4, 5) ~ "Spring",
          month %in% c(6, 7, 8) ~ "Summer",
          month %in% c(9, 10, 11) ~ "Autumn"
        )
    )
  
  data$weekday <- factor(
    data$weekday,
    levels = c(
      "Monday",
      "Tuesday",
      "Wednesday",
      "Thursday",
      "Friday",
      "Saturday",
      "Sunday"
    )
  )
  
  data$is_holiday <- factor(
    data$is_holiday,
    levels = c(
      "ordinary",
      "holiday"
    )
  )
  
  data$season <- factor(
    data$season,
    levels = c(
      "Winter",
      "Spring",
      "Summer",
      "Autumn"
    )
  )
  
  data
}

traffic_hourly <- add_calendar_variables(
  traffic_hourly
)

stopifnot(
  !anyNA(traffic_hourly$hour),
  !anyNA(traffic_hourly$month),
  !anyNA(traffic_hourly$weekday),
  !anyNA(traffic_hourly$is_holiday),
  !anyNA(traffic_hourly$season)
)


# ------------------------------------------------------------------------
# 7. Define the chronological modelling periods
# ------------------------------------------------------------------------

# Earlier years contain substantial gaps. The main analysis therefore uses
# the comparatively complete period beginning in October 2016.
analysis_data <- traffic_hourly %>%
  filter(
    date_time >= "2016-10-01 00:00:00"
  )

# The periods follow chronological order so that later observations cannot
# influence models intended to predict earlier ones.
model_train <- analysis_data %>%
  filter(
    date_time < "2018-01-01 00:00:00"
  )

validation_set <- analysis_data %>%
  filter(
    date_time >= "2018-01-01 00:00:00",
    date_time < "2018-07-01 00:00:00"
  )

final_holdout <- analysis_data %>%
  filter(
    date_time >= "2018-07-01 00:00:00"
  )

period_summary <- data.frame(
  period = c(
    "Training",
    "Validation",
    "Final holdout"
  ),
  
  observations = c(
    nrow(model_train),
    nrow(validation_set),
    nrow(final_holdout)
  ),
  
  first_timestamp = c(
    min(model_train$date_time),
    min(validation_set$date_time),
    min(final_holdout$date_time)
  ),
  
  last_timestamp = c(
    max(model_train$date_time),
    max(validation_set$date_time),
    max(final_holdout$date_time)
  )
)

print(period_summary)

stopifnot(
  nrow(model_train) == 10883,
  nrow(validation_set) == 4329,
  nrow(final_holdout) == 2204,
  
  max(model_train$date_time) <
    min(validation_set$date_time),
  
  max(validation_set$date_time) <
    min(final_holdout$date_time)
)

# ------------------------------------------------------------------------
# 8. Save development and holdout data separately
# ------------------------------------------------------------------------

# The model-development file deliberately excludes the final holdout
# observations. This ensures that the holdout outcomes cannot be accessed
# during model selection.

prepared_development_data <- list(
  traffic_source = traffic %>%
    filter(
      date_time < "2018-07-01 00:00:00"
    ),
  
  traffic_hourly = traffic_hourly %>%
    filter(
      date_time < "2018-07-01 00:00:00"
    ),
  model_train = model_train,
  validation_set = validation_set,
  holiday_dates = holiday_dates,
  period_summary = period_summary
)

development_data_path <- file.path(
  "data",
  "prepared_development_data.rds"
)

saveRDS(
  prepared_development_data,
  development_data_path
)

# Store the final holdout in a separate file that will be read only by the
# final-evaluation script after the model specification has been frozen.

final_holdout_data <- list(
  final_holdout = final_holdout,
  
  holdout_source_records = traffic %>%
    filter(
      date_time >= "2018-07-01 00:00:00"
    )
)

holdout_data_path <- file.path(
  "data",
  "final_holdout_data.rds"
)

saveRDS(
  final_holdout_data,
  holdout_data_path
)

cat(
  "\nPrepared development data saved to:",
  development_data_path,
  "\n"
)

cat(
  "Development file size:",
  file.info(development_data_path)$size,
  "bytes\n"
)

cat(
  "\nFinal holdout data saved separately to:",
  holdout_data_path,
  "\n"
)

cat(
  "Holdout file size:",
  file.info(holdout_data_path)$size,
  "bytes\n"
)

cat(
  "\nSubmission data preparation completed successfully.\n"
)
})()

# ========================================================================
# STAGE 2: MODEL DEVELOPMENT AND SELECTION
# ========================================================================

# Metro Interstate Traffic Volume capstone
# Stage 2: model development and selection
#
# This stage follows data preparation. It uses only training and validation
# periods. The July-September 2018 final holdout outcomes are neither
# inspected nor evaluated here.
#
# The script documents the complete model-development sequence:
#   1. import and align 24-hour-ahead NCAR weather forecasts;
#   2. compare benchmark, regression-tree and random-forest approaches;
#   3. tune weather predictors using chronological validation;
#   4. test stability using expanding-window backtests;
#   5. develop the holiday-aware adaptive weekly-anomaly adjustment; and
#   6. freeze and save the selected specification for final evaluation.

(function() {
  pdf("results/development_diagnostics.pdf", width = 9, height = 5)
  on.exit(dev.off(), add = TRUE)
  
library(dplyr)
library(rpart)
library(randomForest)


# ------------------------------------------------------------------------
# 1. Load the prepared traffic data
# ------------------------------------------------------------------------

prepared_data_path <-
  "data/prepared_development_data.rds"

if (!file.exists(prepared_data_path)) {
  stop(
    "Prepared traffic data not found. Run ",
    "the data-preparation stage first."
  )
}

prepared_traffic_data <- readRDS(
  prepared_data_path
)

traffic <- prepared_traffic_data$traffic_source
traffic_hourly <- prepared_traffic_data$traffic_hourly
model_train <- prepared_traffic_data$model_train
validation_set <- prepared_traffic_data$validation_set

stopifnot(
  nrow(model_train) == 10883,
  nrow(validation_set) == 4329
)


# Filter the rows used for fitting. Keep the full chronological source
# datasets intact so later rolling folds can use observations as they mature.
completed_training_rows <- function(training_data, first_target_utc) {
  stopifnot(length(first_target_utc) == 1L, !is.na(first_target_utc))
  first_issue_utc <- first_target_utc - traffic_forecast_horizon_hours * 3600
  training_data %>%
    filter(target_utc + 3600 <= first_issue_utc)
}

model_train$target_utc <- traffic_time_utc(model_train$date_time)
validation_set$target_utc <- traffic_time_utc(validation_set$date_time)
initial_validation_first_target_utc <- min(validation_set$target_utc)
initial_fit_train <- completed_training_rows(
  model_train,
  initial_validation_first_target_utc
)
stopifnot(nrow(initial_fit_train) > 0L)


# ------------------------------------------------------------------------
# 2. Define common error measures
# ------------------------------------------------------------------------

calculate_errors <- function(actual, predicted) {
  c(
    RMSE = sqrt(mean((actual - predicted)^2)),
    MAE = mean(abs(actual - predicted))
  )
}


# ----------------------------------------------------------------------------
# 3. Set up simple benchmark models (corresponding day/hour & regression tree)
# ----------------------------------------------------------------------------

# The first benchmark predicts traffic for each hour in the validation data
# using the mean of all available training observations with the same
# weekday and hour of day.

weekday_hour_means <- initial_fit_train %>%
  group_by(weekday, hour) %>%
  summarise(
    predicted_traffic = mean(traffic_volume),
    .groups = "drop"
  )

benchmark_validation <- validation_set %>%
  left_join(
    weekday_hour_means,
    by = c("weekday", "hour")
  )

stopifnot(!anyNA(benchmark_validation$predicted_traffic))

benchmark_errors <- calculate_errors(
  benchmark_validation$traffic_volume,
  benchmark_validation$predicted_traffic
)

# The second benchmark fits a single regression tree using hour, weekday and 
# month to predict traffic volume. It is evaluated on the same initial 
# validation period as the weekday-hour mean benchmark. This provides a 
# calendar-based comparison with the random-forest models developed later.

set.seed(1)

regression_tree <- rpart(
  traffic_volume ~ hour + weekday + month,
  data = initial_fit_train,
  method = "anova",
  control = rpart.control(
    cp = 0.001,
    minsplit = 50
  )
)

tree_prediction <- predict(
  regression_tree,
  newdata = validation_set
)

tree_errors <- calculate_errors(
  validation_set$traffic_volume,
  tree_prediction
)

initial_model_results <- data.frame(
  model = c(
    "Weekday-hour mean benchmark",
    "Regression tree"
  ),
  RMSE = c(
    unname(benchmark_errors["RMSE"]),
    unname(tree_errors["RMSE"])
  ),
  MAE = c(
    unname(benchmark_errors["MAE"]),
    unname(tree_errors["MAE"])
  )
)

cat("Initial model comparison:\n")
print(initial_model_results)


# ------------------------------------------------------------------------
# 4. Select development temperature forecasts available at issue time
# ------------------------------------------------------------------------

temperature_forecast <- read_development_temperature()

model_train_temp <- add_temperature_at_issue(model_train, temperature_forecast)
validation_temp <- add_temperature_at_issue(validation_set, temperature_forecast)

weather_validation <- validation_temp %>%
  filter(!is.na(temp_forecast_c))

unmatched_validation <- validation_temp %>%
  filter(is.na(temp_forecast_c)) %>%
  select(date_time, traffic_volume)

cat(
  "\nTraining rows with an eligible temperature forecast:",
  sum(!is.na(model_train_temp$temp_forecast_c)),
  "of", nrow(model_train_temp), "\n"
)
cat(
  "Validation rows with an eligible temperature forecast:",
  nrow(weather_validation), "of", nrow(validation_temp), "\n"
)

# ------------------------------------------------------------------------
# 5. Align six-hour precipitation forecasts to forecast issue time
# ------------------------------------------------------------------------

precipitation_forecasts <- read_development_precipitation()

model_train_weather <- add_precipitation_at_issue(
  model_train_temp, precipitation_forecasts
)
validation_weather <- add_precipitation_at_issue(
  weather_validation, precipitation_forecasts
)

cat(
  "\nTraining rows with an eligible precipitation forecast:",
  sum(is.finite(model_train_weather$precipitation_forecast_6h)),
  "of", nrow(model_train_weather), "\n"
)
cat(
  "Validation rows with an eligible precipitation forecast:",
  sum(is.finite(validation_weather$precipitation_forecast_6h)),
  "of", nrow(validation_weather), "\n"
)

# ------------------------------------------------------------------------
# 6. Compare prospective forecasting models
# ------------------------------------------------------------------------

forecast_predictors <- c(
  "hour", "weekday", "month", "is_holiday", "temp_forecast_c",
  names(precipitation_fields)
)

# Retain the full matched training-period data for later rolling checks.
# Only comparison_train is restricted to the initial model-fit cutoff.
comparison_train_full <- model_train_weather[
  complete.cases(model_train_weather[forecast_predictors]),
]
comparison_train <- completed_training_rows(
  comparison_train_full,
  initial_validation_first_target_utc
)
comparison_validation <- validation_weather[
  complete.cases(validation_weather[forecast_predictors]),
]

comparison_validation <- completed_training_rows(
  comparison_validation,
  traffic_time_utc("2018-07-01 00:00:00")
)

for (field in c("weekday", "is_holiday")) {
  comparison_train_full[[field]] <- factor(comparison_train_full[[field]])
  comparison_train[[field]] <- factor(comparison_train[[field]])
  comparison_validation[[field]] <- factor(
    comparison_validation[[field]],
    levels = levels(comparison_train[[field]])
  )
}

stopifnot(
  nrow(comparison_train) > 0L,
  nrow(comparison_validation) > 0L,
  all(complete.cases(comparison_validation[forecast_predictors]))
)

cat("Common initial-fit observations:", nrow(comparison_train), "\n")
cat("Common validation observations:", nrow(comparison_validation), "\n")

# ------------------------------------------------------------------------
# Model 1: calendar and holiday information only
# ------------------------------------------------------------------------

cat("Fitting calendar model...\n")

set.seed(1)

calendar_forecast_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday,
  data = comparison_train,
  ntree = 300,
  mtry = 2,
  nodesize = 10,
  importance = TRUE
)

calendar_forecast_prediction <- predict(
  calendar_forecast_model,
  newdata = comparison_validation
)

calendar_forecast_errors <- calculate_errors(
  comparison_validation$traffic_volume,
  calendar_forecast_prediction
)

# ------------------------------------------------------------------------
# Model 2: new calendar-and-holiday model, now also including  
# prospective temperature data from weather forecasts
# ------------------------------------------------------------------------

cat("Fitting temperature-forecast model...\n")

set.seed(1)

temperature_forecast_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday +
    temp_forecast_c,
  data = comparison_train,
  ntree = 300,
  mtry = 2,
  nodesize = 10,
  importance = TRUE
)

temperature_forecast_prediction <- predict(
  temperature_forecast_model,
  newdata = comparison_validation
)

temperature_forecast_errors <- calculate_errors(
  comparison_validation$traffic_volume,
  temperature_forecast_prediction
)

# ------------------------------------------------------------------------
# Model 3: new calendar-and-holiday model, now including weather forecast   
# data on precipitation amount and type, as well as on temperature
# ------------------------------------------------------------------------

cat("Fitting full forecast-weather model...\n")

set.seed(1)

full_forecast_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday +
    temp_forecast_c +
    precipitation_forecast_6h +
    rain_forecast +
    freezing_rain_forecast +
    ice_pellet_forecast +
    snow_forecast,
  data = comparison_train,
  ntree = 300,
  mtry = 3,
  nodesize = 10,
  importance = TRUE
)

full_forecast_prediction <- predict(
  full_forecast_model,
  newdata = comparison_validation
)

full_forecast_errors <- calculate_errors(
  comparison_validation$traffic_volume,
  full_forecast_prediction
)

# ----------------------------------------------------------------------------
# 5. Compare model results and assess the importance of individual predictors
# ----------------------------------------------------------------------------

prospective_forecast_results <- rbind(
  calendar_and_holiday = calendar_forecast_errors,
  plus_forecast_temperature = temperature_forecast_errors,
  plus_all_forecast_weather = full_forecast_errors
)

cat("Prospective weather-model comparison:\n")
print(prospective_forecast_results)

cat("Variable importance in the full forecast model:\n")
print(importance(full_forecast_model))

# Show the variables ranked by their permutation importance.
# Retrieve predictor-importance measurements from the full weather model.
forecast_importance <- importance(full_forecast_model)

# Extract the scaled permutation-importance scores.
# These scores should not be interpreted as literal percentage increases in MSE.
forecast_importance_ranked <- data.frame(
  variable = rownames(forecast_importance),
  permutation_importance = forecast_importance[, "%IncMSE"],
  row.names = NULL
)

# Rank predictors from highest to lowest permutation importance.
forecast_importance_ranked <- forecast_importance_ranked[
  order(
    forecast_importance_ranked$permutation_importance,
    decreasing = TRUE
  ),
]

print(forecast_importance_ranked)

# ------------------------------------------------------------------------
# 6. Tune mtry for the complete forecast-weather model
# ------------------------------------------------------------------------

# The larger model has ten predictors. Test how many predictors should be
# made available at each split in the random forest (i.e. mtry values).

mtry_values <- 2:10

full_weather_tuning <- data.frame(
  mtry = mtry_values,
  RMSE = NA_real_,
  MAE = NA_real_
)

for (i in seq_along(mtry_values)) {
  
  current_mtry <- mtry_values[i]
  
  cat(
    "Testing full weather model with mtry =",
    current_mtry,
    "\n"
  )
  
  set.seed(1)
  
  current_model <- randomForest(
    traffic_volume ~
      hour +
      weekday +
      month +
      is_holiday +
      temp_forecast_c +
      precipitation_forecast_6h +
      rain_forecast +
      freezing_rain_forecast +
      ice_pellet_forecast +
      snow_forecast,
    data = comparison_train,
    ntree = 300,
    mtry = current_mtry,
    nodesize = 10
  )
  
  current_prediction <- predict(
    current_model,
    newdata = comparison_validation
  )
  
  current_errors <- calculate_errors(
    comparison_validation$traffic_volume,
    current_prediction
  )
  
  full_weather_tuning$RMSE[i] <- current_errors["RMSE"]
  full_weather_tuning$MAE[i] <- current_errors["MAE"]
}

cat("Full weather-model mtry results:\n")
print(full_weather_tuning)

best_full_mtry <- full_weather_tuning$mtry[
  which.min(full_weather_tuning$RMSE)
]

cat(
  "Best mtry for the full weather model:",
  best_full_mtry,
  "\n"
)

cat(
  "Lowest full weather-model validation RMSE:",
  min(full_weather_tuning$RMSE),
  "\n"
)


# ------------------------------------------------------------------------
# 7. Check whether the best mtry is stable across random seeds
# ------------------------------------------------------------------------

candidate_mtry <- 5:7
candidate_seeds <- c(1, 7, 21)

stability_results <- expand.grid(
  mtry = candidate_mtry,
  seed = candidate_seeds
)

stability_results$RMSE <- NA_real_
stability_results$MAE <- NA_real_

for (i in seq_len(nrow(stability_results))) {
  
  current_mtry <- stability_results$mtry[i]
  current_seed <- stability_results$seed[i]
  
  cat(
    "Testing mtry =",
    current_mtry,
    "with seed =",
    current_seed,
    "\n"
  )
  
  set.seed(current_seed)
  
  stability_model <- randomForest(
    traffic_volume ~
      hour +
      weekday +
      month +
      is_holiday +
      temp_forecast_c +
      precipitation_forecast_6h +
      rain_forecast +
      freezing_rain_forecast +
      ice_pellet_forecast +
      snow_forecast,
    data = comparison_train,
    ntree = 500,
    mtry = current_mtry,
    nodesize = 10
  )
  
  stability_prediction <- predict(
    stability_model,
    newdata = comparison_validation
  )
  
  stability_errors <- calculate_errors(
    comparison_validation$traffic_volume,
    stability_prediction
  )
  
  stability_results$RMSE[i] <- stability_errors["RMSE"]
  stability_results$MAE[i] <- stability_errors["MAE"]
}

cat("Results for every seed and mtry combination:\n")
print(stability_results)

stability_summary <- stability_results %>%
  group_by(mtry) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    minimum_RMSE = min(RMSE),
    maximum_RMSE = max(RMSE),
    mean_MAE = mean(MAE),
    .groups = "drop"
  )

cat("Average performance across seeds:\n")
print(stability_summary)

stable_best_mtry <- stability_summary$mtry[
  which.min(stability_summary$mean_RMSE)
]

cat(
  "Best mtry averaged across seeds:",
  stable_best_mtry,
  "\n"
)

# ------------------------------------------------------------------------
# 8. Test the selected model on an earlier chronological backtest
# ------------------------------------------------------------------------
# NB - not yet the final two-forest ensemble with adaptive weekly adjustment,
# Train on October 2016 to June 2017, then predict July to December 2017.
# These observations all remain within the development data.

backtest_first_target_utc <- traffic_time_utc("2017-07-01 00:00:00")

backtest_train <- comparison_train_full %>%
  filter(date_time < "2017-07-01 00:00:00") %>%
  completed_training_rows(backtest_first_target_utc)

backtest_check <- comparison_train_full %>%
  filter(date_time >= "2017-07-01 00:00:00")

cat(
  "Backtest training observations:",
  nrow(backtest_train),
  "\n"
)

cat(
  "Backtest checking observations:",
  nrow(backtest_check),
  "\n"
)

# Calendar-and-holiday model.
cat("Fitting backtest calendar model...\n")

set.seed(1)

backtest_calendar_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday,
  data = backtest_train,
  ntree = 500,
  mtry = 2,
  nodesize = 10
)

backtest_calendar_prediction <- predict(
  backtest_calendar_model,
  newdata = backtest_check
)

backtest_calendar_errors <- calculate_errors(
  backtest_check$traffic_volume,
  backtest_calendar_prediction
)

# Complete prospective forecast-weather model.
cat("Fitting backtest forecast-weather model...\n")

set.seed(1)

backtest_weather_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday +
    temp_forecast_c +
    precipitation_forecast_6h +
    rain_forecast +
    freezing_rain_forecast +
    ice_pellet_forecast +
    snow_forecast,
  data = backtest_train,
  ntree = 500,
  mtry = 6,
  nodesize = 10
)

backtest_weather_prediction <- predict(
  backtest_weather_model,
  newdata = backtest_check
)

backtest_weather_errors <- calculate_errors(
  backtest_check$traffic_volume,
  backtest_weather_prediction
)

backtest_forecast_results <- rbind(
  calendar_and_holiday = backtest_calendar_errors,
  full_forecast_weather = backtest_weather_errors
)

cat("Earlier chronological backtest:\n")
print(backtest_forecast_results)

backtest_improvement <- c(
  RMSE_percent =
    100 *
    (backtest_calendar_errors["RMSE"] -
       backtest_weather_errors["RMSE"]) /
    backtest_calendar_errors["RMSE"],
  
  MAE_percent =
    100 *
    (backtest_calendar_errors["MAE"] -
       backtest_weather_errors["MAE"]) /
    backtest_calendar_errors["MAE"]
)

cat("Percentage reduction in error from adding forecast weather:\n")
print(backtest_improvement)

# ------------------------------------------------------------------------
# 9. Feature-ablation analysis
# ------------------------------------------------------------------------

# Compare alternative combinations of calendar and forecast-weather predictors.
# Compare temperature and precipitation amount separately and together,
# then test whether adding common precipitation-type indicators (rain and snow)
# improves prediction. Finally, test whether also adding less common
# precipitation-type indicators (freezing rain and ice pellets) improves 
# prediction.

ablation_predictors <- list(
  
  calendar_only = c(
    "hour",
    "weekday",
    "month",
    "is_holiday"
  ),
  
  temperature_only = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "temp_forecast_c"
  ),
  
  precipitation_only = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "precipitation_forecast_6h"
  ),
  
  temperature_and_precipitation = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "temp_forecast_c",
    "precipitation_forecast_6h"
  ),
  
  common_weather = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "temp_forecast_c",
    "precipitation_forecast_6h",
    "rain_forecast",
    "snow_forecast"
  ),
  
  all_weather = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "temp_forecast_c",
    "precipitation_forecast_6h",
    "rain_forecast",
    "freezing_rain_forecast",
    "ice_pellet_forecast",
    "snow_forecast"
  )
)

# Test selected mtry values for each set of predictors (selected rather than 
# all, to avoid excessive runtime).
# Keep mtry = 2 for the calendar-and-holiday random forest.
# For the temperature, precipitation, combined temperature-and-precipitation,
# and common-weather models, test ranges extending up to all available
# predictors.
# For the full ten-predictor weather model, test mtry = 5, 6 and 7,
# the range examined in the earlier random-seed stability check.

ablation_mtry <- list(
  calendar_only = 2,
  temperature_only = 2:5,
  precipitation_only = 2:5,
  temperature_and_precipitation = 3:6,
  common_weather = 4:8,
  all_weather = 5:7
)

ablation_rows <- list()
result_number <- 1

for (model_name in names(ablation_predictors)) {
  
  predictors <- ablation_predictors[[model_name]]
  
  model_formula <- reformulate(
    predictors,
    response = "traffic_volume"
  )
  
  for (current_mtry in ablation_mtry[[model_name]]) {
    
    cat(
      "Screening",
      model_name,
      "with mtry =",
      current_mtry,
      "\n"
    )
    
    set.seed(1)
    
    screening_model <- randomForest(
      model_formula,
      data = comparison_train,
      ntree = 300,
      mtry = current_mtry,
      nodesize = 10
    )
    
    screening_prediction <- predict(
      screening_model,
      newdata = comparison_validation
    )
    
    screening_errors <- calculate_errors(
      comparison_validation$traffic_volume,
      screening_prediction
    )
    
    ablation_rows[[result_number]] <- data.frame(
      model = model_name,
      mtry = current_mtry,
      validation_RMSE =
        unname(screening_errors["RMSE"]),
      validation_MAE =
        unname(screening_errors["MAE"])
    )
    
    result_number <- result_number + 1
  }
}

ablation_screening <- bind_rows(ablation_rows)

cat("All feature-ablation screening results:\n")
print(ablation_screening)

# Select the best mtry for each predictor group using validation RMSE.
ablation_selected <- ablation_screening %>%
  group_by(model) %>%
  slice_min(
    order_by = validation_RMSE,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

cat("Best validation result for each predictor group:\n")
print(ablation_selected)

# ------------------------------------------------------------------------
# 10. Apply each selected specification to the earlier backtest
# ------------------------------------------------------------------------

ablation_selected$backtest_RMSE <- NA_real_
ablation_selected$backtest_MAE <- NA_real_

for (i in seq_len(nrow(ablation_selected))) {
  
  model_name <- ablation_selected$model[i]
  selected_mtry <- ablation_selected$mtry[i]
  predictors <- ablation_predictors[[model_name]]
  
  model_formula <- reformulate(
    predictors,
    response = "traffic_volume"
  )
  
  cat(
    "Backtesting",
    model_name,
    "with selected mtry =",
    selected_mtry,
    "\n"
  )
  
  set.seed(1)
  
  selected_backtest_model <- randomForest(
    model_formula,
    data = backtest_train,
    ntree = 500,
    mtry = selected_mtry,
    nodesize = 10
  )
  
  selected_backtest_prediction <- predict(
    selected_backtest_model,
    newdata = backtest_check
  )
  
  selected_backtest_errors <- calculate_errors(
    backtest_check$traffic_volume,
    selected_backtest_prediction
  )
  
  ablation_selected$backtest_RMSE[i] <-
    unname(selected_backtest_errors["RMSE"])
  
  ablation_selected$backtest_MAE[i] <-
    unname(selected_backtest_errors["MAE"])
}

# Arrange models in their intended conceptual sequence.
model_order <- names(ablation_predictors)

ablation_selected$model <- factor(
  ablation_selected$model,
  levels = model_order
)

ablation_selected <- ablation_selected %>%
  arrange(model)

cat("Selected models across both evaluation periods:\n")
print(ablation_selected)

# Calculate changes relative to the calendar-only model.
calendar_validation_rmse <- ablation_selected$validation_RMSE[
  ablation_selected$model == "calendar_only"
]

calendar_backtest_rmse <- ablation_selected$backtest_RMSE[
  ablation_selected$model == "calendar_only"
]

ablation_selected <- ablation_selected %>%
  mutate(
    validation_RMSE_change_percent =
      100 *
      (calendar_validation_rmse - validation_RMSE) /
      calendar_validation_rmse,
    
    backtest_RMSE_change_percent =
      100 *
      (calendar_backtest_rmse - backtest_RMSE) /
      calendar_backtest_rmse
  )

cat("Improvements relative to the calendar-only model:\n")
print(ablation_selected)

# ------------------------------------------------------------------------
# 11. Expanding-window validation across several seasons
# ------------------------------------------------------------------------

# Restore the full matched training period for the rolling checks. Each
# fold applies its own cutoff to the rows used to fit its models.
# Final model selection ends at the first scheduled holdout issue time.
holdout_first_target_utc <- traffic_time_utc("2018-07-01 00:00:00")
rolling_data <- bind_rows(
  comparison_train_full,
  comparison_validation
) %>%
  completed_training_rows(holdout_first_target_utc) %>%
  arrange(target_utc)

stopifnot(nrow(rolling_data) > 0L, !anyDuplicated(rolling_data$target_utc))

rolling_folds <- data.frame(
  fold = c(
    "2017 Q2",
    "2017 Q3",
    "2017 Q4",
    "2018 Q1",
    "2018 Q2"
  ),
  
  train_end = c(
    "2017-03-31 23:59:59",
    "2017-06-30 23:59:59",
    "2017-09-30 23:59:59",
    "2017-12-31 23:59:59",
    "2018-03-31 23:59:59"
  ),
  
  check_start = c(
    "2017-04-01 00:00:00",
    "2017-07-01 00:00:00",
    "2017-10-01 00:00:00",
    "2018-01-01 00:00:00",
    "2018-04-01 00:00:00"
  ),
  
  check_end = c(
    "2017-06-30 23:59:59",
    "2017-09-30 23:59:59",
    "2017-12-31 23:59:59",
    "2018-03-31 23:59:59",
    "2018-06-30 23:59:59"
  )
)

rolling_rows <- list()
rolling_result_number <- 1

for (fold_number in seq_len(nrow(rolling_folds))) {
  
  current_fold <- rolling_folds[fold_number, ]
  
  rolling_train <- rolling_data %>%
    filter(date_time <= current_fold$train_end) %>%
    completed_training_rows(traffic_time_utc(current_fold$check_start))
  
  rolling_check <- rolling_data %>%
    filter(
      date_time >= current_fold$check_start,
      date_time <= current_fold$check_end
    )
  
  cat(
    "Fold:",
    current_fold$fold,
    "- training rows:",
    nrow(rolling_train),
    "- checking rows:",
    nrow(rolling_check),
    "\n"
  )
  
  for (model_name in names(ablation_predictors)) {
    
    predictors <- ablation_predictors[[model_name]]
    
    model_formula <- reformulate(
      predictors,
      response = "traffic_volume"
    )
    
    selected_mtry <- ablation_selected$mtry[
      ablation_selected$model == model_name
    ]
    
    cat(
      "  Fitting",
      model_name,
      "with mtry =",
      selected_mtry,
      "\n"
    )
    
    set.seed(1)
    
    rolling_model <- randomForest(
      model_formula,
      data = rolling_train,
      ntree = 300,
      mtry = selected_mtry,
      nodesize = 10
    )
    
    rolling_prediction <- predict(
      rolling_model,
      newdata = rolling_check
    )
    
    rolling_errors <- calculate_errors(
      rolling_check$traffic_volume,
      rolling_prediction
    )
    
    rolling_rows[[rolling_result_number]] <- data.frame(
      fold = current_fold$fold,
      model = model_name,
      mtry = selected_mtry,
      training_rows = nrow(rolling_train),
      checking_rows = nrow(rolling_check),
      RMSE = unname(rolling_errors["RMSE"]),
      MAE = unname(rolling_errors["MAE"])
    )
    
    rolling_result_number <- rolling_result_number + 1
  }
}

rolling_results <- bind_rows(rolling_rows)

# Add the calendar-model result for the corresponding fold so that every
# richer model can be compared with the same fold-specific benchmark.
rolling_calendar_results <- rolling_results %>%
  filter(model == "calendar_only") %>%
  select(
    fold,
    calendar_RMSE = RMSE,
    calendar_MAE = MAE
  )

rolling_results <- rolling_results %>%
  left_join(
    rolling_calendar_results,
    by = "fold"
  ) %>%
  mutate(
    RMSE_improvement_percent =
      100 * (calendar_RMSE - RMSE) / calendar_RMSE,
    
    MAE_improvement_percent =
      100 * (calendar_MAE - MAE) / calendar_MAE
  )

rolling_results$model <- factor(
  rolling_results$model,
  levels = names(ablation_predictors)
)

rolling_results <- rolling_results %>%
  arrange(fold, model)

cat("Results for every expanding-window fold:\n")
print(
  tibble::as_tibble(rolling_results),
  n = Inf,
  width = Inf
)

rolling_summary <- rolling_results %>%
  group_by(model) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    
    mean_RMSE_improvement_percent =
      mean(RMSE_improvement_percent),
    
    mean_MAE_improvement_percent =
      mean(MAE_improvement_percent),
    
    folds_with_better_RMSE =
      sum(RMSE < calendar_RMSE),
    
    folds_with_better_MAE =
      sum(MAE < calendar_MAE),
    
    .groups = "drop"
  )

cat("Summary across all expanding-window folds:\n")
print(
  tibble::as_tibble(rolling_summary),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------------------
# 12. Test simple ensembles across the expanding-window folds
# ------------------------------------------------------------------------

ensemble_member_names <- c(
  "temperature_only",
  "precipitation_only",
  "all_weather"
)

ensemble_rows <- list()
ensemble_result_number <- 1

for (fold_number in seq_len(nrow(rolling_folds))) {
  
  current_fold <- rolling_folds[fold_number, ]
  
  ensemble_train <- rolling_data %>%
    filter(date_time <= current_fold$train_end) %>%
    completed_training_rows(traffic_time_utc(current_fold$check_start))
  
  ensemble_check <- rolling_data %>%
    filter(
      date_time >= current_fold$check_start,
      date_time <= current_fold$check_end
    )
  
  fold_predictions <- data.frame(
    actual = ensemble_check$traffic_volume
  )
  
  for (model_name in ensemble_member_names) {
    
    predictors <- ablation_predictors[[model_name]]
    
    model_formula <- reformulate(
      predictors,
      response = "traffic_volume"
    )
    
    selected_mtry <- ablation_selected$mtry[
      ablation_selected$model == model_name
    ]
    
    cat(
      "Ensemble fold",
      current_fold$fold,
      "- fitting",
      model_name,
      "\n"
    )
    
    set.seed(1)
    
    member_model <- randomForest(
      model_formula,
      data = ensemble_train,
      ntree = 300,
      mtry = selected_mtry,
      nodesize = 10
    )
    
    fold_predictions[[model_name]] <- predict(
      member_model,
      newdata = ensemble_check
    )
  }
  
  # Fixed equal-weight ensembles.
  fold_predictions$temperature_precipitation_ensemble <-
    rowMeans(
      fold_predictions[
        c(
          "temperature_only",
          "precipitation_only"
        )
      ]
    )
  
  fold_predictions$precipitation_all_weather_ensemble <-
    rowMeans(
      fold_predictions[
        c(
          "precipitation_only",
          "all_weather"
        )
      ]
    )
  
  fold_predictions$three_model_ensemble <-
    rowMeans(
      fold_predictions[
        c(
          "temperature_only",
          "precipitation_only",
          "all_weather"
        )
      ]
    )
  
  models_to_score <- c(
    ensemble_member_names,
    "temperature_precipitation_ensemble",
    "precipitation_all_weather_ensemble",
    "three_model_ensemble"
  )
  
  for (model_name in models_to_score) {
    
    current_errors <- calculate_errors(
      fold_predictions$actual,
      fold_predictions[[model_name]]
    )
    
    ensemble_rows[[ensemble_result_number]] <- data.frame(
      fold = current_fold$fold,
      model = model_name,
      RMSE = unname(current_errors["RMSE"]),
      MAE = unname(current_errors["MAE"])
    )
    
    ensemble_result_number <- ensemble_result_number + 1
  }
}

ensemble_results <- bind_rows(ensemble_rows)

ensemble_calendar_results <- rolling_results %>%
  filter(model == "calendar_only") %>%
  select(
    fold,
    calendar_RMSE = RMSE,
    calendar_MAE = MAE
  )

ensemble_results <- ensemble_results %>%
  left_join(
    ensemble_calendar_results,
    by = "fold"
  ) %>%
  mutate(
    RMSE_improvement_percent =
      100 * (calendar_RMSE - RMSE) / calendar_RMSE,
    
    MAE_improvement_percent =
      100 * (calendar_MAE - MAE) / calendar_MAE
  )

ensemble_summary <- ensemble_results %>%
  group_by(model) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    
    mean_RMSE_improvement_percent =
      mean(RMSE_improvement_percent),
    
    mean_MAE_improvement_percent =
      mean(MAE_improvement_percent),
    
    folds_with_better_RMSE =
      sum(RMSE < calendar_RMSE),
    
    folds_with_better_MAE =
      sum(MAE < calendar_MAE),
    
    .groups = "drop"
  ) %>%
  arrange(mean_RMSE)

cat("Ensemble summary across the five folds:\n")

for (i in seq_len(nrow(ensemble_summary))) {
  cat(sprintf(
    "%-38s RMSE %.1f; RMSE change %+.2f%%; RMSE wins %d/5; MAE %.1f; MAE change %+.2f%%; MAE wins %d/5\n",
    ensemble_summary$model[i],
    ensemble_summary$mean_RMSE[i],
    ensemble_summary$mean_RMSE_improvement_percent[i],
    ensemble_summary$folds_with_better_RMSE[i],
    ensemble_summary$mean_MAE[i],
    ensemble_summary$mean_MAE_improvement_percent[i],
    ensemble_summary$folds_with_better_MAE[i]
  ))
}
 

# ------------------------------------------------------------------------
# 13. Compare forecast weather with retrospectively observed weather
# ------------------------------------------------------------------------

# Clean the two identified types of implausible values (0 Kelvin / -273 Celsius 
# and hourly rainfall > 100mm). These occur outside the modelling period,    
# but are stated here to make data preparation reproducible.
# Original temperature data are in Kelvin. Convert here to Celsius. 

actual_weather_records <- traffic %>%
  mutate(
    temp_actual_c = ifelse(
      temp == 0,
      NA_real_,
      temp - 273.15
    ),
    
    rain_actual_mm_h = ifelse(
      rain_1h > 100,
      NA_real_,
      rain_1h
    ),
    
    precipitation_actual_mm_h =
      rain_actual_mm_h + snow_1h
  )

# Functions that safely aggregate duplicate weather records.
safe_mean <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    mean(x, na.rm = TRUE)
  }
}

safe_max <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    max(x, na.rm = TRUE)
  }
}

# Several rows can describe different weather conditions at the same timestamp.
# We need to produce one actual-weather record for each traffic hour.
actual_weather_hourly <- actual_weather_records %>%
  group_by(date_time) %>%
  summarise(
    temp_actual_c = safe_mean(temp_actual_c),
    
    precipitation_actual_mm_h =
      safe_max(precipitation_actual_mm_h),
    
    .groups = "drop"
  )

actual_rolling_data <- rolling_data %>%
  left_join(
    actual_weather_hourly,
    by = "date_time"
  )

cat(
  "Development observations without actual temperature:",
  sum(is.na(actual_rolling_data$temp_actual_c)),
  "\n"
)

cat(
  "Development observations without actual precipitation:",
  sum(is.na(
    actual_rolling_data$precipitation_actual_mm_h
  )),
  "\n"
)

# Fit an actual-temperature model and an actual-precipitation model within
# each expanding-window fold, then average their predictions exactly as for
# the selected prospective ensemble.
actual_weather_rows <- list()
actual_result_number <- 1

for (fold_number in seq_len(nrow(rolling_folds))) {
  
  current_fold <- rolling_folds[fold_number, ]
  
  actual_train <- actual_rolling_data %>%
    filter(date_time <= current_fold$train_end) %>%
    completed_training_rows(traffic_time_utc(current_fold$check_start)) %>%
    filter(
      !is.na(temp_actual_c),
      !is.na(precipitation_actual_mm_h)
    )
  
  actual_check <- actual_rolling_data %>%
    filter(
      date_time >= current_fold$check_start,
      date_time <= current_fold$check_end,
      !is.na(temp_actual_c),
      !is.na(precipitation_actual_mm_h)
    )
  
  cat(
    "Actual-weather comparison:",
    current_fold$fold,
    "\n"
  )
  
  set.seed(1)
  
  actual_temperature_model <- randomForest(
    traffic_volume ~
      hour +
      weekday +
      month +
      is_holiday +
      temp_actual_c,
    data = actual_train,
    ntree = 300,
    mtry = 3,
    nodesize = 10
  )
  
  actual_temperature_prediction <- predict(
    actual_temperature_model,
    newdata = actual_check
  )
  
  set.seed(1)
  
  actual_precipitation_model <- randomForest(
    traffic_volume ~
      hour +
      weekday +
      month +
      is_holiday +
      precipitation_actual_mm_h,
    data = actual_train,
    ntree = 300,
    mtry = 3,
    nodesize = 10
  )
  
  actual_precipitation_prediction <- predict(
    actual_precipitation_model,
    newdata = actual_check
  )
  
  actual_ensemble_prediction <- rowMeans(
    cbind(
      actual_temperature_prediction,
      actual_precipitation_prediction
    )
  )
  
  actual_ensemble_errors <- calculate_errors(
    actual_check$traffic_volume,
    actual_ensemble_prediction
  )
  
  actual_weather_rows[[actual_result_number]] <- data.frame(
    fold = current_fold$fold,
    actual_weather_RMSE =
      unname(actual_ensemble_errors["RMSE"]),
    actual_weather_MAE =
      unname(actual_ensemble_errors["MAE"])
  )
  
  actual_result_number <- actual_result_number + 1
}

actual_weather_results <- bind_rows(
  actual_weather_rows
)

# Retrieve the equivalent prospective temperature-precipitation ensemble.
forecast_weather_results <- ensemble_results %>%
  filter(
    model == "temperature_precipitation_ensemble"
  ) %>%
  select(
    fold,
    forecast_weather_RMSE = RMSE,
    forecast_weather_MAE = MAE
  )

weather_information_comparison <- actual_weather_results %>%
  left_join(
    forecast_weather_results,
    by = "fold"
  ) %>%
  mutate(
    RMSE_difference =
      forecast_weather_RMSE - actual_weather_RMSE,
    
    MAE_difference =
      forecast_weather_MAE - actual_weather_MAE
  )

cat("Actual versus forecast weather by fold:\n")
print(
  tibble::as_tibble(weather_information_comparison),
  n = Inf,
  width = Inf
)

weather_information_summary <- weather_information_comparison %>%
  summarise(
    mean_actual_RMSE = mean(actual_weather_RMSE),
    mean_forecast_RMSE = mean(forecast_weather_RMSE),
    
    mean_actual_MAE = mean(actual_weather_MAE),
    mean_forecast_MAE = mean(forecast_weather_MAE),
    
    folds_actual_better_RMSE =
      sum(actual_weather_RMSE < forecast_weather_RMSE),
    
    folds_actual_better_MAE =
      sum(actual_weather_MAE < forecast_weather_MAE)
  )

cat("Overall actual-versus-forecast comparison:\n")
print(
  tibble::as_tibble(weather_information_summary),
  width = Inf
)

# ------------------------------------------------------------------------
# 14. Create traffic-volume predictors from the previous day and week
# ------------------------------------------------------------------------

# Confirm that duplicate weather records at the same timestamp contain
# only one traffic-volume value.
traffic_volume_check <- traffic %>%
  group_by(date_time) %>%
  summarise(
    distinct_volumes = n_distinct(traffic_volume),
    .groups = "drop"
  )

stopifnot(
  all(traffic_volume_check$distinct_volumes == 1)
)

# Produce one traffic-volume observation per timestamp, using the complete
# historical dataset so that early modelling rows can use earlier lags.
traffic_history <- traffic %>%
  group_by(date_time) %>%
  summarise(
    traffic_volume = first(traffic_volume),
    .groups = "drop"
  )

stopifnot(!anyDuplicated(traffic_history$date_time))

# Create a target timestamp a specified number of calendar days later.
# This preserves the same local clock hour across daylight-saving changes.
move_timestamp_forward <- function(date_time, number_of_days) {
  
  date_part <- as.Date(
    substr(date_time, 1, 10)
  )
  
  time_part <- substr(
    date_time,
    12,
    19
  )
  
  paste(
    date_part + number_of_days,
    time_part
  )
}

# Use the count that starts 25 elapsed hours before the target. It ends
# exactly at issue time. Match in UTC so clock changes cannot shift the lag.
# Restrict the source conversion to dates that can supply a modelled hour.
lag_source_start <- format(
  min(rolling_data$target_utc) - 25 * 3600,
  "%Y-%m-%d 00:00:00",
  tz = traffic_timezone
)
lag_25_lookup <- traffic_history %>%
  filter(date_time >= lag_source_start, date_time <= max(rolling_data$date_time)) %>%
  transmute(
    target_utc = traffic_time_utc(date_time) + 25 * 3600,
    traffic_lag_25 = traffic_volume
  )

# Similarly, create a lookup that assigns each recorded traffic count to the 
# same local clock hour seven calendar days later, for use as a previous-week  
# traffic predictor.
lag_168_lookup <- traffic_history %>%
  transmute(
    date_time = move_timestamp_forward(
      date_time,
      7
    ),
    traffic_lag_168 = traffic_volume
  )

stopifnot(
  !anyDuplicated(lag_25_lookup$target_utc),
  !anyDuplicated(lag_168_lookup$date_time)
)

# Join the elapsed 25-hour lag and the same-local-hour weekly lag.
rolling_lag_data <- rolling_data %>%
  left_join(
    lag_25_lookup,
    by = "target_utc"
  ) %>%
  left_join(
    lag_168_lookup,
    by = "date_time"
  )

cat(
  "Development observations:",
  nrow(rolling_lag_data),
  "\n"
)

cat(
  "Observations with a 25-hour traffic lag:",
  sum(!is.na(rolling_lag_data$traffic_lag_25)),
  "\n"
)

cat(
  "Observations with a same-local-hour weekly traffic lag:",
  sum(!is.na(rolling_lag_data$traffic_lag_168)),
  "\n"
)

cat(
  "Observations with both traffic lags:",
  sum(complete.cases(
    rolling_lag_data[
      c(
        "traffic_lag_25",
        "traffic_lag_168"
      )
    ]
  )),
  "\n"
)

# Examine lag coverage within each rolling validation period.
lag_coverage_by_fold <- lapply(
  seq_len(nrow(rolling_folds)),
  function(fold_number) {
    
    current_fold <- rolling_folds[fold_number, ]
    
    fold_data <- rolling_lag_data %>%
      filter(
        date_time >= current_fold$check_start,
        date_time <= current_fold$check_end
      )
    
    data.frame(
      fold = current_fold$fold,
      observations = nrow(fold_data),
      
      with_lag_25 =
        sum(!is.na(fold_data$traffic_lag_25)),
      
      with_lag_168 =
        sum(!is.na(fold_data$traffic_lag_168)),
      
      with_both_lags =
        sum(complete.cases(
          fold_data[
            c(
              "traffic_lag_25",
              "traffic_lag_168"
            )
          ]
        ))
    )
  }
)

lag_coverage_by_fold <- bind_rows(
  lag_coverage_by_fold
)

cat("Lag coverage by validation fold:\n")
print(lag_coverage_by_fold)

# ------------------------------------------------------------------------
# 15. Tune models containing lagged traffic volumes
# ------------------------------------------------------------------------

# Reconstruct the original principal training and validation periods,
# retaining only observations with both lagged traffic values.
lag_training <- rolling_lag_data %>%
  filter(date_time <= "2017-12-31 23:59:59") %>%
  completed_training_rows(initial_validation_first_target_utc) %>%
  filter(
    complete.cases(
      traffic_lag_25,
      traffic_lag_168
    )
  )

lag_validation <- rolling_lag_data %>%
  filter(date_time >= "2018-01-01 00:00:00") %>%
  filter(
    complete.cases(
      traffic_lag_25,
      traffic_lag_168
    )
  )

cat(
  "Lag-model training observations:",
  nrow(lag_training),
  "\n"
)

cat(
  "Lag-model validation observations:",
  nrow(lag_validation),
  "\n"
)

lag_predictors <- list(
  
  calendar_and_lags = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "traffic_lag_25",
    "traffic_lag_168"
  ),
  
  temperature_and_lags = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "temp_forecast_c",
    "traffic_lag_25",
    "traffic_lag_168"
  ),
  
  precipitation_and_lags = c(
    "hour",
    "weekday",
    "month",
    "is_holiday",
    "precipitation_forecast_6h",
    "traffic_lag_25",
    "traffic_lag_168"
  )
)

lag_mtry_values <- list(
  calendar_and_lags = 3:6,
  temperature_and_lags = 3:7,
  precipitation_and_lags = 3:7
)

lag_tuning_rows <- list()
lag_tuning_number <- 1

for (model_name in names(lag_predictors)) {
  
  model_formula <- reformulate(
    lag_predictors[[model_name]],
    response = "traffic_volume"
  )
  
  for (current_mtry in lag_mtry_values[[model_name]]) {
    
    cat(
      "Tuning",
      model_name,
      "with mtry =",
      current_mtry,
      "\n"
    )
    
    set.seed(1)
    
    lag_tuning_model <- randomForest(
      model_formula,
      data = lag_training,
      ntree = 300,
      mtry = current_mtry,
      nodesize = 10
    )
    
    lag_tuning_prediction <- predict(
      lag_tuning_model,
      newdata = lag_validation
    )
    
    lag_tuning_errors <- calculate_errors(
      lag_validation$traffic_volume,
      lag_tuning_prediction
    )
    
    lag_tuning_rows[[lag_tuning_number]] <- data.frame(
      model = model_name,
      mtry = current_mtry,
      RMSE = unname(lag_tuning_errors["RMSE"]),
      MAE = unname(lag_tuning_errors["MAE"])
    )
    
    lag_tuning_number <- lag_tuning_number + 1
  }
}

lag_tuning_results <- bind_rows(
  lag_tuning_rows
)

cat("All lag-model tuning results:\n")
print(lag_tuning_results)

selected_lag_models <- lag_tuning_results %>%
  group_by(model) %>%
  slice_min(
    order_by = RMSE,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

cat("Selected lag-model specifications:\n")
print(
  tibble::as_tibble(selected_lag_models),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------------------
# 16. Test a conservative, holiday-aware weekly-lag adjustment
# ------------------------------------------------------------------------

# Construct one holiday classification for every calendar date. In the
# original data, the named holiday appears only on the midnight record,
# so it must be expanded to the whole date.
holiday_by_date <- traffic %>%
  mutate(
    calendar_date = substr(date_time, 1, 10)
  ) %>%
  group_by(calendar_date) %>%
  summarise(
    holiday_name = {
      named_holidays <- unique(
        holiday[
          !is.na(holiday) &
            holiday != "None"
        ]
      )
      
      if (length(named_holidays) == 0) {
        "None"
      } else {
        named_holidays[1]
      }
    },
    .groups = "drop"
  )

# Add the holiday identity of both the target date and the date supplying
# the seven-day lag.
lag_analysis_data <- rolling_lag_data %>%
  mutate(
    target_date = as.Date(
      substr(date_time, 1, 10)
    ),
    
    weekly_lag_date = target_date - 7,
    
    target_holiday_name =
      holiday_by_date$holiday_name[
        match(
          as.character(target_date),
          holiday_by_date$calendar_date
        )
      ],
    
    weekly_lag_holiday_name =
      holiday_by_date$holiday_name[
        match(
          as.character(weekly_lag_date),
          holiday_by_date$calendar_date
        )
      ]
  )

# Dates without a named holiday are ordinary days.
lag_analysis_data$target_holiday_name[
  is.na(lag_analysis_data$target_holiday_name)
] <- "None"

lag_analysis_data$weekly_lag_holiday_name[
  is.na(lag_analysis_data$weekly_lag_holiday_name)
] <- "None"

# Classify the relationship between target and source days.
lag_analysis_data <- lag_analysis_data %>%
  mutate(
    weekly_lag_category = case_when(
      target_holiday_name == "None" &
        weekly_lag_holiday_name == "None" ~
        "Both ordinary",
      
      target_holiday_name != "None" &
        weekly_lag_holiday_name == "None" ~
        "Target holiday only",
      
      target_holiday_name == "None" &
        weekly_lag_holiday_name != "None" ~
        "Lag-source holiday only",
      
      target_holiday_name ==
        weekly_lag_holiday_name ~
        "Same named holiday",
      
      TRUE ~
        "Different holidays"
    ),
    
    # Allow the weekly adjustment only when both dates are non-holidays and
    # the previous-week traffic count is available. Exclude all holiday pairs,
    # including cases where both dates are holidays (since this does not
    # in itself guarantee similar traffic patterns).
    weekly_lag_usable =
      weekly_lag_category == "Both ordinary" &
      !is.na(traffic_lag_168)
  )

# Diagnose the raw weekly lag separately for each type of comparison.
weekly_lag_diagnostics <- lag_analysis_data %>%
  filter(!is.na(traffic_lag_168)) %>%
  group_by(weekly_lag_category) %>%
  summarise(
    observations = n(),
    
    correlation = cor(
      traffic_volume,
      traffic_lag_168
    ),
    
    RMSE = sqrt(mean(
      (traffic_volume - traffic_lag_168)^2
    )),
    
    MAE = mean(abs(
      traffic_volume - traffic_lag_168
    )),
    
    .groups = "drop"
  )

cat("Weekly-lag accuracy by holiday comparability:\n")
print(
  tibble::as_tibble(weekly_lag_diagnostics),
  n = Inf,
  width = Inf
)

cat(
  "Observations eligible for a conservative weekly-lag adjustment:",
  sum(lag_analysis_data$weekly_lag_usable),
  "of",
  nrow(lag_analysis_data),
  "\n"
)
# ------------------------------------------------------------------------
# 17. Evaluate a holiday-aware weekly-lag adjustment
# ------------------------------------------------------------------------

# Check the lag sample's structure. Its size depends on weather coverage.
component_forest <- list(seed = 1L, ntree = 300L, nodesize = 10L)

stopifnot(
  nrow(lag_analysis_data) > 0L,
  !anyNA(lag_analysis_data$target_utc),
  !anyDuplicated(lag_analysis_data$target_utc),
  !is.unsorted(lag_analysis_data$target_utc),
  all(lag_analysis_data$target_utc < holdout_first_target_utc),
  "weekly_lag_usable" %in% names(lag_analysis_data)
)

# Test modest weights because the weekly lag is intended to supplement,
# rather than replace, the weather-and-calendar ensemble.
raw_lag_weights <- c(
  0,
  0.05,
  0.10,
  0.15,
  0.20
)

# These lists will retain the fold-level predictions and results. Section 18
# will reuse them without fitting the random forests again.
lag_fold_predictions <- list()
raw_lag_result_rows <- list()

raw_result_number <- 1

# Ensure that all timestamps use exactly the same text representation.
lag_analysis_timestamps <- as.character(
  lag_analysis_data$date_time
)

for (fold_number in seq_len(nrow(rolling_folds))) {
  
  current_fold <- rolling_folds[fold_number, ]
  
  fold_train <- lag_analysis_data %>%
    filter(date_time <= current_fold$train_end) %>%
    completed_training_rows(traffic_time_utc(current_fold$check_start))
  
  fold_check <- lag_analysis_data %>%
    filter(
      date_time >= current_fold$check_start,
      date_time <= current_fold$check_end
    )
  
  cat(
    "Holiday-aware lag fold:",
    current_fold$fold,
    "\n"
  )
  
  cat(
    "  Training observations:",
    nrow(fold_train),
    "\n"
  )
  
  cat(
    "  Checking observations:",
    nrow(fold_check),
    "\n"
  )
  
  # Fit two separate random forests, both using calendar and holiday predictors.
  # One also includes forecast temperature; the other includes forecast
  # precipitation amount. Average their predictions to form the ensemble.
  set.seed(component_forest$seed)
  
  fold_temperature_model <- randomForest(
    reformulate(
      ablation_predictors$temperature_only,
      response = "traffic_volume"
    ),
    data = fold_train,
    ntree = component_forest$ntree,
    mtry = ablation_selected$mtry[
      ablation_selected$model == "temperature_only"
    ],
    nodesize = component_forest$nodesize
  )
  
  set.seed(component_forest$seed)
  
  fold_precipitation_model <- randomForest(
    reformulate(
      ablation_predictors$precipitation_only,
      response = "traffic_volume"
    ),
    data = fold_train,
    ntree = component_forest$ntree,
    mtry = ablation_selected$mtry[
      ablation_selected$model == "precipitation_only"
    ],
    nodesize = component_forest$nodesize
  )
  
  # For each observation in the current checking period, average the predictions
  # from the temperature and precipitation forests, giving each equal weight.
  current_temperature_prediction <- predict(
    fold_temperature_model,
    newdata = fold_check
  )
  
  current_precipitation_prediction <- predict(
    fold_precipitation_model,
    newdata = fold_check
  )
  
  base_ensemble_prediction <- rowMeans(
    cbind(
      current_temperature_prediction,
      current_precipitation_prediction
    )
  )
  
  # Identify the corresponding local-clock hour seven calendar days before
  # each checking observation.
  lag_source_times <- move_timestamp_forward(
    fold_check$date_time,
    -7
  )
  
  lag_source_times <- as.character(
    lag_source_times
  )
  
  lag_source_indices <- match(
    lag_source_times,
    lag_analysis_timestamps
  )
  
  lag_source_rows <- lag_analysis_data[
    lag_source_indices,
  ]
  
  # Confirm how many seven-day source observations were successfully found.
  source_timestamp_available <- !is.na(
    lag_source_indices
  )
  
  # The source observation must also contain every predictor required by
  # both component models.
  required_source_predictors <- unique(c(
    ablation_predictors$temperature_only,
    ablation_predictors$precipitation_only
  ))
  
  source_predictors_available <- complete.cases(
    lag_source_rows[
      required_source_predictors
    ]
  )
  
  # Apply lag information only when:
  # 1. Section 16 judged the target and source dates comparable;
  # 2. the source timestamp was found;
  # 3. its model predictors are complete; and
  # 4. its observed traffic volume is available.
  lag_eligible <-
    !is.na(fold_check$weekly_lag_usable) &
    fold_check$weekly_lag_usable &
    source_timestamp_available &
    source_predictors_available &
    !is.na(fold_check$traffic_lag_168)
  
  stopifnot(
    all(
      fold_check$hour[lag_eligible] ==
        lag_source_rows$hour[lag_eligible]
    ),
    
    all(
      fold_check$traffic_lag_168[lag_eligible] ==
        lag_source_rows$traffic_volume[lag_eligible]
    )
  )
  
  cat(
    "  Eligible observations:",
    sum(lag_eligible),
    "of",
    nrow(fold_check),
    "\n"
  )
  
  # Predict traffic for the same local clock hour one week earlier.
  # Calculate the discrepancy between actual traffic and predicted traffic
  # at that earlier hour. This discrepancy is referred to henceforth as the 
  # "weekly anomaly".
  source_ensemble_prediction <- rep(
    NA_real_,
    nrow(fold_check)
  )
  
  if (any(lag_eligible)) {
    
    source_temperature_prediction <- predict(
      fold_temperature_model,
      newdata = lag_source_rows[lag_eligible, ]
    )
    
    source_precipitation_prediction <- predict(
      fold_precipitation_model,
      newdata = lag_source_rows[lag_eligible, ]
    )
    
    source_ensemble_prediction[lag_eligible] <- rowMeans(
      cbind(
        source_temperature_prediction,
        source_precipitation_prediction
      )
    )
  }
  
  weekly_anomaly <- rep(
    0,
    nrow(fold_check)
  )
  
  weekly_anomaly[lag_eligible] <-
    fold_check$traffic_lag_168[lag_eligible] -
    source_ensemble_prediction[lag_eligible]
  
  # Retain all information needed for both lag experiments.
  lag_fold_predictions[[current_fold$fold]] <- data.frame(
    fold = current_fold$fold,
    date_time = fold_check$date_time,
    actual_traffic = fold_check$traffic_volume,
    base_prediction = base_ensemble_prediction,
    weekly_traffic = fold_check$traffic_lag_168,
    lag_eligible = lag_eligible,
    source_prediction = source_ensemble_prediction,
    weekly_anomaly = weekly_anomaly
  )
  
  # First evaluate the simpler approach: blend a small proportion of last
  # week's raw traffic volume into the main ensemble prediction.
  for (raw_lag_weight in raw_lag_weights) {
    
    raw_lag_prediction <- base_ensemble_prediction
    
    raw_lag_prediction[lag_eligible] <-
      (1 - raw_lag_weight) *
      base_ensemble_prediction[lag_eligible] +
      raw_lag_weight *
      fold_check$traffic_lag_168[lag_eligible]
    
    raw_lag_errors <- calculate_errors(
      fold_check$traffic_volume,
      raw_lag_prediction
    )
    
    raw_lag_result_rows[[raw_result_number]] <- data.frame(
      fold = current_fold$fold,
      lag_weight = raw_lag_weight,
      eligible_observations = sum(lag_eligible),
      RMSE = unname(raw_lag_errors["RMSE"]),
      MAE = unname(raw_lag_errors["MAE"])
    )
    
    raw_result_number <- raw_result_number + 1
  }
}

raw_lag_results <- bind_rows(
  raw_lag_result_rows
)

# Obtain the unadjusted ensemble result for each fold.
raw_lag_base_results <- raw_lag_results %>%
  filter(
    lag_weight == 0
  ) %>%
  select(
    fold,
    base_RMSE = RMSE,
    base_MAE = MAE
  )

raw_lag_results <- raw_lag_results %>%
  left_join(
    raw_lag_base_results,
    by = "fold"
  ) %>%
  mutate(
    RMSE_improvement_percent =
      100 * (base_RMSE - RMSE) / base_RMSE,
    
    MAE_improvement_percent =
      100 * (base_MAE - MAE) / base_MAE
  )

cat(
  "Holiday-aware raw weekly-lag results by fold:\n"
)

print(
  as.data.frame(raw_lag_results)
)

raw_lag_summary <- raw_lag_results %>%
  group_by(
    lag_weight
  ) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    
    mean_RMSE_improvement_percent =
      mean(RMSE_improvement_percent),
    
    mean_MAE_improvement_percent =
      mean(MAE_improvement_percent),
    
    RMSE_wins =
      sum(RMSE < base_RMSE),
    
    MAE_wins =
      sum(MAE < base_MAE),
    
    worst_RMSE_change_percent =
      min(RMSE_improvement_percent),
    
    worst_MAE_change_percent =
      min(MAE_improvement_percent),
    
    .groups = "drop"
  ) %>%
  arrange(
    mean_RMSE
  )

cat(
  "Summary of holiday-aware raw weekly-lag results:\n"
)

print(
  as.data.frame(raw_lag_summary)
)


# ------------------------------------------------------------------------
# 18. Evaluate an anomaly-adjusted weekly traffic lag
# ------------------------------------------------------------------------

# The raw lag can still compare weeks with different underlying traffic
# levels. A more targeted approach asks whether traffic last week was
# unusually high or low relative to the model's prediction for last week:
#
# weekly anomaly =
# actual traffic last week - predicted traffic last week
#
# A proportion of this anomaly is added to the current prediction.

anomaly_weights <- c(
  0,
  0.10,
  0.20,
  0.30,
  0.40
)

# Capping limits the influence of an exceptional source observation.
# "Inf" represents an uncapped adjustment.
anomaly_caps <- c(
  500,
  1000,
  Inf
)

anomaly_result_rows <- list()
anomaly_result_number <- 1

for (fold_name in names(lag_fold_predictions)) {
  
  fold_predictions <- lag_fold_predictions[[fold_name]]
  
  cat(
    "Anomaly-adjusted lag fold:",
    fold_name,
    "\n"
  )
  
  cat(
    "  Eligible observations:",
    sum(fold_predictions$lag_eligible),
    "of",
    nrow(fold_predictions),
    "\n"
  )
  
  for (anomaly_cap in anomaly_caps) {
    
    capped_weekly_anomaly <- pmax(
      -anomaly_cap,
      pmin(
        anomaly_cap,
        fold_predictions$weekly_anomaly
      )
    )
    
    for (anomaly_weight in anomaly_weights) {
      
      anomaly_adjusted_prediction <-
        fold_predictions$base_prediction +
        anomaly_weight * capped_weekly_anomaly
      
      anomaly_errors <- calculate_errors(
        fold_predictions$actual_traffic,
        anomaly_adjusted_prediction
      )
      
      anomaly_result_rows[[anomaly_result_number]] <- data.frame(
        fold = fold_name,
        
        anomaly_cap = ifelse(
          is.infinite(anomaly_cap),
          "No cap",
          as.character(anomaly_cap)
        ),
        
        anomaly_weight = anomaly_weight,
        
        eligible_observations =
          sum(fold_predictions$lag_eligible),
        
        RMSE =
          unname(anomaly_errors["RMSE"]),
        
        MAE =
          unname(anomaly_errors["MAE"])
      )
      
      anomaly_result_number <-
        anomaly_result_number + 1
    }
  }
}

anomaly_lag_results <- bind_rows(
  anomaly_result_rows
)

# With an anomaly weight of zero, predictions are unchanged regardless of
# the cap. Retain one set of these unadjusted results as the benchmark
# for each fold.
anomaly_base_results <- anomaly_lag_results %>%
  filter(
    anomaly_weight == 0,
    anomaly_cap == "500"
  ) %>%
  select(
    fold,
    base_RMSE = RMSE,
    base_MAE = MAE
  )

anomaly_lag_results <- anomaly_lag_results %>%
  left_join(
    anomaly_base_results,
    by = "fold"
  ) %>%
  mutate(
    RMSE_improvement_percent =
      100 * (base_RMSE - RMSE) / base_RMSE,
    
    MAE_improvement_percent =
      100 * (base_MAE - MAE) / base_MAE
  )

cat(
  "Anomaly-adjusted weekly-lag results by fold:\n"
)

print(
  as.data.frame(anomaly_lag_results)
)

# ------------------------------------------------------------------------
# 19. Compare and select the lag-adjustment specifications
# ------------------------------------------------------------------------

# Summarise performance across the five expanding-window validation folds.
anomaly_lag_summary <- anomaly_lag_results %>%
  group_by(
    anomaly_cap,
    anomaly_weight
  ) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    
    mean_RMSE_improvement_percent =
      mean(RMSE_improvement_percent),
    
    mean_MAE_improvement_percent =
      mean(MAE_improvement_percent),
    
    RMSE_wins =
      sum(RMSE < base_RMSE),
    
    MAE_wins =
      sum(MAE < base_MAE),
    
    worst_RMSE_change_percent =
      min(RMSE_improvement_percent),
    
    worst_MAE_change_percent =
      min(MAE_improvement_percent),
    
    .groups = "drop"
  ) %>%
  arrange(
    mean_RMSE
  )

cat(
  "Summary of anomaly-adjusted weekly-lag experiments:\n"
)

print(
  as.data.frame(anomaly_lag_summary)
)

# Identify the specification with the lowest average RMSE.
best_anomaly_by_mean_RMSE <- anomaly_lag_summary %>%
  slice_min(
    mean_RMSE,
    n = 1,
    with_ties = FALSE
  )

cat(
  "Best anomaly-adjusted specification by mean RMSE:\n"
)

print(
  as.data.frame(best_anomaly_by_mean_RMSE)
)

# Also identify specifications that improve RMSE in every validation fold.
robust_anomaly_candidates <- anomaly_lag_summary %>%
  filter(
    anomaly_weight > 0,
    RMSE_wins == nrow(rolling_folds),
    worst_RMSE_change_percent > 0
  ) %>%
  arrange(
    mean_RMSE
  )

cat(
  "Specifications improving RMSE in every fold:\n"
)

if (nrow(robust_anomaly_candidates) == 0) {
  
  cat(
    "No anomaly-adjusted specification improved RMSE in all five folds.\n"
  )
  
} else {
  
  print(
    as.data.frame(robust_anomaly_candidates)
  )
}

# Repeat the robustness check using MAE.
robust_anomaly_MAE_candidates <- anomaly_lag_summary %>%
  filter(
    anomaly_weight > 0,
    MAE_wins == nrow(rolling_folds),
    worst_MAE_change_percent > 0
  ) %>%
  arrange(
    mean_MAE
  )

cat(
  "Specifications improving MAE in every fold:\n"
)

if (nrow(robust_anomaly_MAE_candidates) == 0) {
  
  cat(
    "No anomaly-adjusted specification improved MAE in all five folds.\n"
  )
  
} else {
  
  print(
    as.data.frame(robust_anomaly_MAE_candidates)
  )
}

# Compare the best raw-lag and anomaly-adjusted specifications directly.
best_raw_lag_specification <- raw_lag_summary %>%
  slice_min(
    mean_RMSE,
    n = 1,
    with_ties = FALSE
  ) %>%
  transmute(
    method = "Holiday-aware raw weekly lag",
    specification = paste0(
      "Weight ",
      lag_weight
    ),
    mean_RMSE,
    mean_MAE,
    RMSE_wins,
    MAE_wins,
    worst_RMSE_change_percent,
    worst_MAE_change_percent
  )

best_anomaly_lag_specification <-
  best_anomaly_by_mean_RMSE %>%
  transmute(
    method = "Anomaly-adjusted weekly lag",
    specification = paste0(
      "Cap ",
      anomaly_cap,
      "; weight ",
      anomaly_weight
    ),
    mean_RMSE,
    mean_MAE,
    RMSE_wins,
    MAE_wins,
    worst_RMSE_change_percent,
    worst_MAE_change_percent
  )

best_lag_method_comparison <- bind_rows(
  best_raw_lag_specification,
  best_anomaly_lag_specification
)

cat(
  "Comparison of the best lag specifications:\n"
)

print(
  as.data.frame(best_lag_method_comparison)
)

# ------------------------------------------------------------------------
# 20. Test an adaptive weekly-anomaly adjustment
# ------------------------------------------------------------------------

# The discrepancy between actual and predicted traffic one week earlier
# may be more informative in some periods than others. Rather than use
# a fixed adjustment weight, estimate the weight from the recent relationship
# between these discrepancies and subsequent prediction errors, using only
# outcomes available when each 24-hour-ahead forecast would have been issued.
#
# Three predetermined trailing periods are compared:
# 28, 56 and 84 days.
#
# The weekly anomaly is capped at 500 vehicles, and the estimated weight is
# constrained to lie between zero and 0.5. A minimum of 168 eligible earlier
# observations is required before any adjustment is applied.

adaptive_window_days <- c(
  28,
  56,
  84
)

adaptive_anomaly_cap <- 500
adaptive_minimum_observations <- 168
adaptive_maximum_weight <- 0.5
forecast_horizon_hours <- traffic_forecast_horizon_hours

adaptive_result_rows <- list()
adaptive_prediction_rows <- list()

adaptive_result_number <- 1
adaptive_prediction_number <- 1

for (fold_name in names(lag_fold_predictions)) {
  
  fold_predictions <- lag_fold_predictions[[fold_name]]
  
  # Keep observations in chronological order.
  fold_predictions$date_time_parsed <- traffic_time_utc(fold_predictions$date_time)
  
  fold_predictions <- fold_predictions %>%
    arrange(
      date_time_parsed
    ) %>%
    mutate(
      current_model_error =
        actual_traffic - base_prediction,
      
      capped_weekly_anomaly =
        pmax(
          -adaptive_anomaly_cap,
          pmin(
            adaptive_anomaly_cap,
            weekly_anomaly
          )
        )
    )
  
  for (window_days in adaptive_window_days) {
    
    cat(
      "Adaptive lag fold:",
      fold_name,
      "- trailing window:",
      window_days,
      "days\n"
    )
    
    adaptive_weight <- rep(
      0,
      nrow(fold_predictions)
    )
    
    available_history <- integer(
      nrow(fold_predictions)
    )
    
    adaptive_prediction <-
      fold_predictions$base_prediction
    
    for (observation_number in seq_len(
      nrow(fold_predictions)
    )) {
      
      current_time <-
        fold_predictions$date_time_parsed[
          observation_number
        ]
      
      # The forecast is issued 24 hours before the target hour.
      latest_available_time <-
        current_time -
        forecast_horizon_hours * 60 * 60
      
      earliest_available_time <-
        latest_available_time -
        window_days * 24 * 60 * 60
      
      # Retain observations within the selected trailing window.
      # Add one hour to each historical timestamp to check when its traffic
      # count was complete, assuming no additional reporting delay.
      historical_rows <- which(
        fold_predictions$date_time_parsed >=
          earliest_available_time &
          
          fold_predictions$date_time_parsed + 60 * 60 <=
          latest_available_time &
          
          fold_predictions$lag_eligible &
          
          is.finite(
            fold_predictions$capped_weekly_anomaly
          ) &
          
          is.finite(
            fold_predictions$current_model_error
          )
      )
      
      available_history[observation_number] <-
        length(historical_rows)
      
      if (
        length(historical_rows) >=
        adaptive_minimum_observations
      ) {
        
        historical_anomaly <-
          fold_predictions$capped_weekly_anomaly[
            historical_rows
          ]
        
        historical_error <-
          fold_predictions$current_model_error[
            historical_rows
          ]
        
        anomaly_denominator <-
          sum(
            historical_anomaly^2
          )
        
        if (anomaly_denominator > 0) {
          
          estimated_weight <-
            sum(
              historical_anomaly *
                historical_error
            ) /
            anomaly_denominator
          
          # Negative recent relationships do not justify a positive lag
          # adjustment. Very large estimates are capped at 0.5.
          adaptive_weight[observation_number] <-
            max(
              0,
              min(
                adaptive_maximum_weight,
                estimated_weight
              )
            )
        }
      }
      
      # Ineligible target observations retain the base prediction.
      if (
        !is.na(
          fold_predictions$lag_eligible[
            observation_number
          ]
        ) &&
        fold_predictions$lag_eligible[
          observation_number
        ]
      ) {
        
        adaptive_prediction[observation_number] <-
          fold_predictions$base_prediction[
            observation_number
          ] +
          adaptive_weight[observation_number] *
          fold_predictions$capped_weekly_anomaly[
            observation_number
          ]
      }
    }
    
    adaptive_errors <- calculate_errors(
      fold_predictions$actual_traffic,
      adaptive_prediction
    )
    
    base_errors <- calculate_errors(
      fold_predictions$actual_traffic,
      fold_predictions$base_prediction
    )
    
    adaptive_result_rows[[adaptive_result_number]] <- data.frame(
      fold = fold_name,
      window_days = window_days,
      
      RMSE =
        unname(adaptive_errors["RMSE"]),
      
      MAE =
        unname(adaptive_errors["MAE"]),
      
      base_RMSE =
        unname(base_errors["RMSE"]),
      
      base_MAE =
        unname(base_errors["MAE"]),
      
      mean_weight =
        mean(adaptive_weight),
      
      median_weight =
        median(adaptive_weight),
      
      maximum_weight =
        max(adaptive_weight),
      
      observations_with_positive_weight =
        sum(adaptive_weight > 0),
      
      eligible_observations =
        sum(fold_predictions$lag_eligible),
      
      observations_with_sufficient_history =
        sum(
          available_history >=
            adaptive_minimum_observations
        )
    )
    
    adaptive_prediction_rows[[adaptive_prediction_number]] <- data.frame(
      fold = fold_name,
      date_time = fold_predictions$date_time,
      window_days = window_days,
      actual_traffic =
        fold_predictions$actual_traffic,
      base_prediction =
        fold_predictions$base_prediction,
      adaptive_prediction =
        adaptive_prediction,
      adaptive_weight =
        adaptive_weight,
      capped_weekly_anomaly =
        fold_predictions$capped_weekly_anomaly,
      lag_eligible =
        fold_predictions$lag_eligible,
      available_history =
        available_history
    )
    
    adaptive_result_number <-
      adaptive_result_number + 1
    
    adaptive_prediction_number <-
      adaptive_prediction_number + 1
  }
}

adaptive_lag_results <- bind_rows(
  adaptive_result_rows
) %>%
  mutate(
    RMSE_improvement_percent =
      100 * (base_RMSE - RMSE) / base_RMSE,
    
    MAE_improvement_percent =
      100 * (base_MAE - MAE) / base_MAE
  )

adaptive_lag_predictions <- bind_rows(
  adaptive_prediction_rows
)

cat(
  "Adaptive weekly-anomaly results by fold:\n"
)

print(
  as.data.frame(adaptive_lag_results)
)

adaptive_lag_summary <- adaptive_lag_results %>%
  group_by(
    window_days
  ) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    
    mean_RMSE_improvement_percent =
      mean(RMSE_improvement_percent),
    
    mean_MAE_improvement_percent =
      mean(MAE_improvement_percent),
    
    RMSE_wins =
      sum(RMSE < base_RMSE),
    
    MAE_wins =
      sum(MAE < base_MAE),
    
    worst_RMSE_change_percent =
      min(RMSE_improvement_percent),
    
    worst_MAE_change_percent =
      min(MAE_improvement_percent),
    
    mean_adaptive_weight =
      mean(mean_weight),
    
    folds_using_positive_weight =
      sum(
        observations_with_positive_weight > 0
      ),
    
    .groups = "drop"
  ) %>%
  arrange(
    mean_RMSE, mean_MAE, window_days
  )

stopifnot(nrow(adaptive_lag_summary) > 0L)
selected_window_days <- adaptive_lag_summary$window_days[[1L]]

cat(
  "Summary of adaptive weekly-anomaly results:\n"
)

print(
  as.data.frame(adaptive_lag_summary)
)

cat(
  "Best adaptive specification by mean RMSE:\n"
)

print(as.data.frame(adaptive_lag_summary[1L, , drop = FALSE]))

# ------------------------------------------------------------------------
# 21. Examine the selected adaptive model's prediction errors by hour,
#     weekday, season and traffic volume
# ------------------------------------------------------------------------

# Select the adaptive window with the lowest mean development RMSE.
selected_adaptive_predictions <- adaptive_lag_predictions %>%
  filter(
    window_days == selected_window_days
  )

# Create one calendar-information row per timestamp.
calendar_diagnostic_data <- lag_analysis_data %>%
  select(
    date_time,
    hour,
    weekday,
    month,
    is_holiday
  ) %>%
  distinct(
    date_time,
    .keep_all = TRUE
  )

# Join the calendar fields to the stored out-of-sample predictions.
selected_model_diagnostics <-
  selected_adaptive_predictions %>%
  left_join(
    calendar_diagnostic_data,
    by = "date_time"
  ) %>%
  mutate(
    base_error =
      actual_traffic - base_prediction,
    
    adaptive_error =
      actual_traffic - adaptive_prediction,
    
    absolute_adaptive_error =
      abs(adaptive_error),
    
    season = case_when(
      month %in% c(12, 1, 2) ~ "Winter",
      month %in% c(3, 4, 5) ~ "Spring",
      month %in% c(6, 7, 8) ~ "Summer",
      month %in% c(9, 10, 11) ~ "Autumn"
    ),
    
    # Include each lower boundary and exclude the upper boundary.
    # For example, counts from 1,000 to 2,999 enter the second band.
    traffic_band = cut(
      actual_traffic,
      breaks = c(
        -Inf,
        1000,
        3000,
        5000,
        Inf
      ),
      labels = c(
        "0-999",
        "1,000-2,999",
        "3,000-4,999",
        "5,000 or more"
      ),
      right = FALSE
    )
  )

stopifnot(
  !anyNA(selected_model_diagnostics$hour),
  !anyNA(selected_model_diagnostics$weekday),
  !anyNA(selected_model_diagnostics$month)
)

# Overall distribution of the selected model's residuals.
cat(
  "Selected adaptive-model residual summary:\n"
)

print(
  summary(
    selected_model_diagnostics$adaptive_error
  )
)

cat(
  "Correlation between predictions and actual traffic:\n"
)

print(
  cor(
    selected_model_diagnostics$actual_traffic,
    selected_model_diagnostics$adaptive_prediction
  )
)

# ------------------------------------------------------------------------
# 21a. Performance by hour of day
# ------------------------------------------------------------------------

diagnostic_by_hour <-
  selected_model_diagnostics %>%
  group_by(
    hour
  ) %>%
  summarise(
    observations = n(),
    
    mean_actual_traffic =
      mean(actual_traffic),
    
    mean_prediction =
      mean(adaptive_prediction),
    
    mean_error =
      mean(adaptive_error),
    
    RMSE =
      sqrt(
        mean(adaptive_error^2)
      ),
    
    MAE =
      mean(
        abs(adaptive_error)
      ),
    
    base_RMSE =
      sqrt(
        mean(base_error^2)
      ),
    
    RMSE_improvement_percent =
      100 * (base_RMSE - RMSE) / base_RMSE,
    
    .groups = "drop"
  )

cat(
  "Performance by hour of day:\n"
)

print(
  as.data.frame(diagnostic_by_hour)
)


# ------------------------------------------------------------------------
# 21b. Performance by weekday
# ------------------------------------------------------------------------

diagnostic_by_weekday <-
  selected_model_diagnostics %>%
  group_by(
    weekday
  ) %>%
  summarise(
    observations = n(),
    
    mean_actual_traffic =
      mean(actual_traffic),
    
    mean_error =
      mean(adaptive_error),
    
    RMSE =
      sqrt(
        mean(adaptive_error^2)
      ),
    
    MAE =
      mean(
        abs(adaptive_error)
      ),
    
    .groups = "drop"
  )

cat(
  "Performance by weekday:\n"
)

print(
  as.data.frame(diagnostic_by_weekday)
)


# ------------------------------------------------------------------------
# 21c. Performance by season
# ------------------------------------------------------------------------

diagnostic_by_season <-
  selected_model_diagnostics %>%
  group_by(
    season
  ) %>%
  summarise(
    observations = n(),
    
    mean_actual_traffic =
      mean(actual_traffic),
    
    mean_error =
      mean(adaptive_error),
    
    RMSE =
      sqrt(
        mean(adaptive_error^2)
      ),
    
    MAE =
      mean(
        abs(adaptive_error)
      ),
    
    .groups = "drop"
  ) %>%
  arrange(
    match(
      season,
      c(
        "Winter",
        "Spring",
        "Summer",
        "Autumn"
      )
    )
  )

cat(
  "Performance by season:\n"
)

print(
  as.data.frame(diagnostic_by_season)
)


# ------------------------------------------------------------------------
# 21d. Performance by observed traffic-volume band
# ------------------------------------------------------------------------

diagnostic_by_traffic_band <-
  selected_model_diagnostics %>%
  group_by(
    traffic_band
  ) %>%
  summarise(
    observations = n(),
    
    mean_actual_traffic =
      mean(actual_traffic),
    
    mean_prediction =
      mean(adaptive_prediction),
    
    mean_error =
      mean(adaptive_error),
    
    RMSE =
      sqrt(
        mean(adaptive_error^2)
      ),
    
    MAE =
      mean(
        abs(adaptive_error)
      ),
    
    .groups = "drop"
  )

cat(
  "Performance by actual traffic-volume band:\n"
)

print(
  as.data.frame(diagnostic_by_traffic_band)
)


# ------------------------------------------------------------------------
# 21e. Plot hourly bias and error
# ------------------------------------------------------------------------

old_plot_settings <- par(
  mfrow = c(1, 2)
)

plot(
  diagnostic_by_hour$hour,
  diagnostic_by_hour$mean_error,
  type = "b",
  pch = 16,
  xlab = "Hour of day",
  ylab = "Mean residual",
  main = "Prediction bias by hour"
)

abline(
  h = 0,
  col = "red",
  lty = 2
)

plot(
  diagnostic_by_hour$hour,
  diagnostic_by_hour$RMSE,
  type = "b",
  pch = 16,
  xlab = "Hour of day",
  ylab = "RMSE",
  main = "Prediction error by hour"
)

par(
  old_plot_settings
)

# ------------------------------------------------------------------------
# Final model specification frozen after development
# ------------------------------------------------------------------------

# The final model design was selected without examining the July-September
# 2018 final holdout outcomes.
#
# Base prediction:
#   Equal-weight ensemble combining two random forests:
#   1. a random forest using calendar, holiday and archived GFS forecast
#      temperature information; and
#   2. a random forest using calendar, holiday and archived GFS forecast
#      precipitation information.
#
# Adaptive adjustment:
#   The base prediction is adjusted using the previous week's traffic
#   anomaly, defined as the difference between the traffic actually observed
#   one week earlier and the model prediction for that earlier hour.
#
#   The anomaly is capped at plus or minus 500 vehicles. Its weight is
#   estimated over the development-selected trailing window using only errors
#   for traffic hours complete at forecast issue time. The weight is constrained to the range 0 to 0.5.
#
#   The weekly adjustment is not applied when one or both of the target date 
#   and previous-week source date are holidays, since these combinations 
#   would not be expected to have comparable traffic levels.
#
# This specification must not be changed after examining final holdout
# performance.
# ------------------------------------------------------------------------
# Save the frozen development results required by later scripts
# ------------------------------------------------------------------------

dir.create(
  "results",
  recursive = TRUE,
  showWarnings = FALSE
)

# Store the objects needed for the final evaluation and report. Saving a
# defined list, rather than the entire R workspace, makes the dependency
# between scripts explicit and prevents unrelated temporary objects from
# entering the submission package.
# These two saved helper functions use base R only. Give them a base
# environment so the saved list does not capture the entire local stage.
environment(calculate_errors) <- baseenv()
environment(move_timestamp_forward) <- baseenv()

development_results <- list(
  traffic = traffic,
  traffic_hourly = traffic_hourly,
  model_train = model_train,
  validation_set = validation_set,
  initial_model_results = initial_model_results,
  model_train_temp = model_train_temp,
  weather_validation = weather_validation,
  rolling_data = rolling_data,
  rolling_folds = rolling_folds,
  ablation_predictors = ablation_predictors,
  ablation_selected = ablation_selected,
  rolling_results = rolling_results,
  rolling_summary = rolling_summary,
  ensemble_results = ensemble_results,
  ensemble_summary = ensemble_summary,
  weather_information_comparison =
    weather_information_comparison,
  weather_information_summary =
    weather_information_summary,
  lag_analysis_data = lag_analysis_data,
  adaptive_lag_results = adaptive_lag_results,
  adaptive_lag_summary = adaptive_lag_summary,
  adaptive_lag_predictions = adaptive_lag_predictions,
  selected_model_diagnostics = selected_model_diagnostics,
  diagnostic_by_hour = diagnostic_by_hour,
  diagnostic_by_weekday = diagnostic_by_weekday,
  diagnostic_by_season = diagnostic_by_season,
  diagnostic_by_traffic_band = diagnostic_by_traffic_band,
  calculate_errors = calculate_errors,
  move_timestamp_forward = move_timestamp_forward,
  frozen_specification = list(
    ensemble_components = c(
      "temperature_only",
      "precipitation_only"
    ),
    ensemble_weights = c(0.5, 0.5),
    selected_window_days = selected_window_days,
    component_forest = component_forest,
    adaptive_anomaly_cap = adaptive_anomaly_cap,
    adaptive_minimum_observations = adaptive_minimum_observations,
    adaptive_maximum_weight = adaptive_maximum_weight,
    forecast_horizon_hours = forecast_horizon_hours,
    weather_release_lag_hours = weather_release_lag_hours
  )
)

development_results_path <- file.path(
  "results",
  "development_results.rds"
)

saveRDS(
  development_results,
  development_results_path
)

cat(
  "\nFrozen development results saved to:",
  development_results_path,
  "\n"
)

cat(
  "Saved file size:",
  file.info(development_results_path)$size,
  "bytes\n"
)

cat(
  "\nModel development completed without evaluating the final holdout.\n"
)
})()

# ========================================================================
# STAGE 3: FINAL HOLDOUT EVALUATION
# ========================================================================

# Metro Interstate Traffic Volume capstone
# Stage 3: final holdout evaluation
#
# This stage follows the model development activities outlined above.
#
# The selected specification is loaded from the frozen development-results
# file. This script performs no further tuning or model selection. It opens
# the separately stored July-September 2018 holdout only for this definitive
# evaluation.

(function() {
library(dplyr)
library(randomForest)


# ------------------------------------------------------------------------
# 1. Load the frozen development results and the sealed holdout
# ------------------------------------------------------------------------

development_results_path <-
  "results/development_results.rds"

holdout_data_path <-
  "data/final_holdout_data.rds"

required_files <- c(
  development_results_path,
  holdout_data_path,
  holdout_gfs_archive
)

if (!all(file.exists(required_files))) {
  stop(
    "Required final-evaluation files are missing: ",
    paste(
      required_files[!file.exists(required_files)],
      collapse = ", "
    )
  )
}

development_results <- readRDS(
  development_results_path
)

holdout_package <- readRDS(
  holdout_data_path
)

# Recover only the explicitly saved development objects required below.
rolling_data <- development_results$rolling_data
ablation_predictors <- development_results$ablation_predictors
ablation_selected <- development_results$ablation_selected
adaptive_lag_predictions <-
  development_results$adaptive_lag_predictions
calculate_errors <- development_results$calculate_errors
move_timestamp_forward <-
  development_results$move_timestamp_forward

final_test <- holdout_package$final_holdout

# Holiday names are contained in the original source records. Combine the
# development and holdout source records only after model selection has been
# completed and frozen.
traffic <- bind_rows(
  development_results$traffic,
  holdout_package$holdout_source_records
)

required_objects <- c(
  "rolling_data",
  "final_test",
  "traffic",
  "ablation_predictors",
  "ablation_selected",
  "adaptive_lag_predictions",
  "calculate_errors",
  "move_timestamp_forward"
)

object_check <- vapply(
  required_objects,
  exists,
  logical(1),
  envir = environment()
)

print(
  data.frame(
    object = required_objects,
    exists = object_check
  )
)

stopifnot(
  all(object_check),
  nrow(final_test) == 2204,
  min(final_test$date_time) ==
    "2018-07-01 00:00:00",
  max(final_test$date_time) ==
    "2018-09-30 23:00:00"
)

# Confirm the frozen adaptive specification saved during development.
frozen_specification <-
  development_results$frozen_specification

selected_window_days <-
  frozen_specification$selected_window_days

adaptive_anomaly_cap <-
  frozen_specification$adaptive_anomaly_cap

adaptive_minimum_observations <-
  frozen_specification$adaptive_minimum_observations

forecast_horizon_hours <-
  frozen_specification$forecast_horizon_hours

adaptive_maximum_weight <- frozen_specification$adaptive_maximum_weight
component_forest <- frozen_specification$component_forest

stopifnot(
  length(selected_window_days) == 1L,
  is.finite(selected_window_days), selected_window_days > 0,
  adaptive_anomaly_cap > 0,
  adaptive_minimum_observations > 0,
  adaptive_maximum_weight >= 0,
  forecast_horizon_hours == traffic_forecast_horizon_hours,
  frozen_specification$weather_release_lag_hours == weather_release_lag_hours
)

holdout_weather <- rebuild_holdout_weather(final_test$date_time)
stopifnot(all(rolling_data$target_utc + 3600 <= min(holdout_weather$issue_utc)))

# ------------------------------------------------------------------------
# 2. Recreate calendar predictors and join holdout weather forecasts
# ------------------------------------------------------------------------

stopifnot(
  !anyDuplicated(final_test$date_time),
  !anyDuplicated(holdout_weather$date_time)
)

# Identify dates marked as holidays in the original UCI data. The holiday
# name is recorded only on one observation for each holiday date, so the
# indicator must be extended to every recorded hour on that date.
holiday_dates <- traffic %>%
  filter(
    holiday != "None"
  ) %>%
  transmute(
    calendar_date =
      substr(date_time, 1, 10)
  ) %>%
  distinct()

# Fixed English weekday names avoid dependence on the computer's language
# or regional settings.
weekday_names <- c(
  "Sunday",
  "Monday",
  "Tuesday",
  "Wednesday",
  "Thursday",
  "Friday",
  "Saturday"
)

holdout_model_data <- final_test %>%
  mutate(
    calendar_date =
      substr(date_time, 1, 10),
    
    hour =
      as.integer(
        substr(date_time, 12, 13)
      ),
    
    month =
      as.integer(
        substr(date_time, 6, 7)
      ),
    
    weekday_number =
      as.POSIXlt(
        as.Date(calendar_date)
      )$wday,
    
    weekday =
      weekday_names[
        weekday_number + 1
      ],
    
    is_holiday =
      ifelse(
        calendar_date %in%
          holiday_dates$calendar_date,
        "holiday",
        "ordinary"
      )
  ) %>%
  left_join(
    holdout_weather,
    by = "date_time"
  )

required_holdout_fields <- c(
  "date_time",
  "traffic_volume",
  "hour",
  "weekday",
  "month",
  "is_holiday",
  "temp_forecast_c",
  "precipitation_forecast_6h"
)

stopifnot(
  all(
    required_holdout_fields %in%
      names(holdout_model_data)
  )
)

stopifnot(
  all(
    complete.cases(
      holdout_model_data[
        required_holdout_fields
      ]
    )
  )
)

# Match the factor levels used when fitting the development models.
holdout_model_data$weekday <- factor(
  holdout_model_data$weekday,
  levels = levels(rolling_data$weekday)
)

holdout_model_data$is_holiday <- factor(
  holdout_model_data$is_holiday,
  levels = levels(rolling_data$is_holiday)
)

stopifnot(
  !anyNA(holdout_model_data$weekday),
  !anyNA(holdout_model_data$is_holiday),
  nrow(holdout_model_data) ==
    nrow(final_test)
)

cat(
  "Holdout observations with complete predictors:",
  nrow(holdout_model_data),
  "\n"
)

cat(
  "Holdout observations classified as holidays:",
  sum(
    holdout_model_data$is_holiday ==
      "holiday"
  ),
  "\n"
)

cat(
  "Holdout holiday dates:\n"
)

print(
  unique(
    holdout_model_data$calendar_date[
      holdout_model_data$is_holiday ==
        "holiday"
    ]
  )
)

# ------------------------------------------------------------------------
# 3. Recover the frozen random-forest specifications
# ------------------------------------------------------------------------

temperature_predictors <-
  ablation_predictors$temperature_only

precipitation_predictors <-
  ablation_predictors$precipitation_only

temperature_mtry <- ablation_selected$mtry[
  as.character(ablation_selected$model) ==
    "temperature_only"
]

precipitation_mtry <- ablation_selected$mtry[
  as.character(ablation_selected$model) ==
    "precipitation_only"
]

stopifnot(
  length(temperature_mtry) == 1,
  length(precipitation_mtry) == 1,
  temperature_mtry %in% seq_along(temperature_predictors),
  precipitation_mtry %in% seq_along(precipitation_predictors)
)

temperature_formula <- reformulate(
  temperature_predictors,
  response = "traffic_volume"
)

precipitation_formula <- reformulate(
  precipitation_predictors,
  response = "traffic_volume"
)


# ------------------------------------------------------------------------
# 4. Refit the two frozen components on development data available at first issue
# ------------------------------------------------------------------------

cat("Fitting final temperature-forecast model...\n")

set.seed(component_forest$seed)

final_temperature_model <- randomForest(
  temperature_formula,
  data = rolling_data,
  ntree = component_forest$ntree,
  mtry = temperature_mtry,
  nodesize = component_forest$nodesize
)

cat("Fitting final precipitation-forecast model...\n")

set.seed(component_forest$seed)

final_precipitation_model <- randomForest(
  precipitation_formula,
  data = rolling_data,
  ntree = component_forest$ntree,
  mtry = precipitation_mtry,
  nodesize = component_forest$nodesize
)


# ------------------------------------------------------------------------
# 5. Generate the frozen ensemble prediction
# ------------------------------------------------------------------------

ensemble_weights <- setNames(
  frozen_specification$ensemble_weights,
  frozen_specification$ensemble_components
)
stopifnot(
  length(ensemble_weights) == 2L,
  setequal(names(ensemble_weights), c("temperature_only", "precipitation_only")),
  all(is.finite(ensemble_weights)), all(ensemble_weights >= 0),
  isTRUE(all.equal(sum(ensemble_weights), 1))
)

combine_components <- function(temperature, precipitation) {
  ensemble_weights[["temperature_only"]] * temperature +
    ensemble_weights[["precipitation_only"]] * precipitation
}

holdout_temperature_prediction <- predict(
  final_temperature_model,
  newdata = holdout_model_data
)

holdout_precipitation_prediction <- predict(
  final_precipitation_model,
  newdata = holdout_model_data
)

holdout_base_prediction <- combine_components(
  holdout_temperature_prediction,
  holdout_precipitation_prediction
)

stopifnot(
  length(holdout_base_prediction) ==
    nrow(holdout_model_data),
  all(is.finite(holdout_base_prediction))
)


# ------------------------------------------------------------------------
# 6. Generate comparable model predictions for weekly source observations
# ------------------------------------------------------------------------

# Weekly anomalies require the model prediction and observed traffic for the
# same local clock hour seven days earlier. Create final-model predictions
# for both the development period and holdout period.

development_temperature_prediction <- predict(
  final_temperature_model,
  newdata = rolling_data
)

development_precipitation_prediction <- predict(
  final_precipitation_model,
  newdata = rolling_data
)

development_base_prediction <- combine_components(
  development_temperature_prediction,
  development_precipitation_prediction
)

development_prediction_data <- rolling_data %>%
  transmute(
    date_time,
    traffic_volume,
    is_holiday,
    base_prediction =
      development_base_prediction
  )

holdout_prediction_data <- holdout_model_data %>%
  transmute(
    date_time,
    traffic_volume,
    is_holiday,
    base_prediction =
      holdout_base_prediction
  )

prediction_history <- bind_rows(
  development_prediction_data,
  holdout_prediction_data
) %>%
  arrange(date_time)

stopifnot(
  !anyDuplicated(prediction_history$date_time)
)

# Each observation becomes the weekly source for the corresponding local
# clock hour seven calendar days later.
weekly_source_lookup <- prediction_history %>%
  transmute(
    date_time = move_timestamp_forward(
      date_time,
      7
    ),
    weekly_traffic = traffic_volume,
    weekly_base_prediction =
      base_prediction,
    weekly_source_holiday =
      as.character(is_holiday)
  )

stopifnot(
  !anyDuplicated(weekly_source_lookup$date_time)
)


# ------------------------------------------------------------------------
# 7. Construct the weekly anomalies for the holdout period
# ------------------------------------------------------------------------

holdout_evaluation <- holdout_model_data %>%
  transmute(
    date_time,
    actual_traffic = traffic_volume,
    target_holiday =
      as.character(is_holiday),
    target_utc,
    issue_utc,
    temp_run_initialised_utc,
    temp_source_valid_time_utc,
    temp_available_utc,
    precipitation_run_initialised_utc,
    precipitation_source_valid_time_utc,
    precipitation_available_utc,
    base_prediction =
      holdout_base_prediction
  ) %>%
  left_join(
    weekly_source_lookup,
    by = "date_time"
  ) %>%
  mutate(
    # The lag is usable only when both the target and source are ordinary
    # days. This prevents holidays from being compared with ordinary days.
    lag_eligible =
      !is.na(weekly_traffic) &
      !is.na(weekly_base_prediction) &
      target_holiday == "ordinary" &
      weekly_source_holiday == "ordinary",
    
    weekly_anomaly =
      weekly_traffic -
      weekly_base_prediction,
    
    capped_weekly_anomaly =
      pmax(
        -adaptive_anomaly_cap,
        pmin(
          adaptive_anomaly_cap,
          weekly_anomaly
        )
      )
  )

cat(
  "Holdout observations with a weekly source:",
  sum(!is.na(holdout_evaluation$weekly_traffic)),
  "of",
  nrow(holdout_evaluation),
  "\n"
)

cat(
  "Holdout observations eligible for lag adjustment:",
  sum(holdout_evaluation$lag_eligible),
  "of",
  nrow(holdout_evaluation),
  "\n"
)

stopifnot(
  all(
    holdout_evaluation$lag_eligible %in%
      c(TRUE, FALSE)
  )
)


# ------------------------------------------------------------------------
# 8. Prepare the already observed development history
# ------------------------------------------------------------------------

development_adaptive_history <-
  adaptive_lag_predictions %>%
  filter(
    window_days ==
      selected_window_days
  ) %>%
  transmute(
    date_time,
    actual_traffic,
    base_prediction,
    lag_eligible,
    capped_weekly_anomaly,
    current_model_error =
      actual_traffic -
      base_prediction
  )

stopifnot(
  nrow(development_adaptive_history) > 0L,
  !anyDuplicated(
    development_adaptive_history$date_time
  )
)

development_adaptive_history$date_time_parsed <-
  traffic_time_utc(development_adaptive_history$date_time)


# ------------------------------------------------------------------------
# 9. Apply the frozen adaptive adjustment sequentially
# ------------------------------------------------------------------------

holdout_evaluation$date_time_parsed <-
  holdout_evaluation$target_utc

holdout_evaluation <- holdout_evaluation %>%
  arrange(date_time_parsed)

holdout_evaluation$current_model_error <-
  holdout_evaluation$actual_traffic -
  holdout_evaluation$base_prediction

holdout_evaluation$adaptive_weight <- 0

holdout_evaluation$available_history <- 0L

holdout_evaluation$adaptive_prediction <-
  holdout_evaluation$base_prediction

for (observation_number in seq_len(
  nrow(holdout_evaluation)
)) {
  
  # Use the same forecast issue timestamp as the GFS weather lookup.
  latest_available_time <- holdout_evaluation$issue_utc[observation_number]
  
  earliest_available_time <-
    latest_available_time -
    selected_window_days * 24 * 60 * 60
  
  # Development predictions came from the rolling validation exercise.
  # Retain eligible observations within the trailing window whose hourly
  # traffic counts were complete by forecast issue time.
  development_history_rows <- which(
    development_adaptive_history$date_time_parsed >=
      earliest_available_time &
      
      development_adaptive_history$date_time_parsed + 60 * 60 <=
      latest_available_time &
      
      development_adaptive_history$lag_eligible &
      
      is.finite(
        development_adaptive_history$capped_weekly_anomaly
      ) &
      
      is.finite(
        development_adaptive_history$current_model_error
      )
  )
  
  historical_anomaly <-
    development_adaptive_history$capped_weekly_anomaly[
      development_history_rows
    ]
  
  historical_error <-
    development_adaptive_history$current_model_error[
      development_history_rows
    ]
  
  # As the holdout progresses, include eligible earlier holdout observations
  # within the trailing window, provided their hourly traffic counts were
  # complete by forecast issue time.
  earlier_holdout_rows <- which(
    holdout_evaluation$date_time_parsed >=
      earliest_available_time &
      
      holdout_evaluation$date_time_parsed + 60 * 60 <=
      latest_available_time &
      
      holdout_evaluation$lag_eligible &
      
      is.finite(
        holdout_evaluation$capped_weekly_anomaly
      ) &
      
      is.finite(
        holdout_evaluation$current_model_error
      )
  )
  
  historical_anomaly <- c(
    historical_anomaly,
    holdout_evaluation$capped_weekly_anomaly[
      earlier_holdout_rows
    ]
  )
  
  historical_error <- c(
    historical_error,
    holdout_evaluation$current_model_error[
      earlier_holdout_rows
    ]
  )
  
  available_history <-
    length(historical_anomaly)
  
  holdout_evaluation$available_history[
    observation_number
  ] <- available_history
  
  estimated_weight <- 0
  
  if (
    available_history >=
    adaptive_minimum_observations
  ) {
    
    anomaly_denominator <- sum(
      historical_anomaly^2
    )
    
    if (anomaly_denominator > 0) {
      
      estimated_weight <- sum(
        historical_anomaly *
          historical_error
      ) /
        anomaly_denominator
      
      estimated_weight <- max(
        0,
        min(
          adaptive_maximum_weight,
          estimated_weight
        )
      )
    }
  }
  
  holdout_evaluation$adaptive_weight[
    observation_number
  ] <- estimated_weight
  
  # Ineligible target observations retain the base prediction.
  if (
    holdout_evaluation$lag_eligible[
      observation_number
    ]
  ) {
    
    holdout_evaluation$adaptive_prediction[
      observation_number
    ] <-
      holdout_evaluation$base_prediction[
        observation_number
      ] +
      estimated_weight *
      holdout_evaluation$capped_weekly_anomaly[
        observation_number
      ]
  }
}

# ------------------------------------------------------------------------
# 10. Final integrity checks before revealing performance
# ------------------------------------------------------------------------

stopifnot(
  nrow(holdout_evaluation) ==
    nrow(final_test),
  
  !anyDuplicated(
    holdout_evaluation$date_time
  ),
  
  all(
    is.finite(
      holdout_evaluation$base_prediction
    )
  ),
  
  all(
    is.finite(
      holdout_evaluation$adaptive_prediction
    )
  ),
  
  all(
    holdout_evaluation$adaptive_weight >= 0
  ),
  
  all(
    holdout_evaluation$adaptive_weight <= adaptive_maximum_weight
  ),
  
  all(
    holdout_evaluation$available_history >= 0
  )
)

cat(
  "Final integrity checks passed.\n"
)

cat(
  "Mean adaptive weight:",
  mean(holdout_evaluation$adaptive_weight),
  "\n"
)

cat(
  "Median adaptive weight:",
  median(holdout_evaluation$adaptive_weight),
  "\n"
)

cat(
  "Maximum adaptive weight:",
  max(holdout_evaluation$adaptive_weight),
  "\n"
)

cat(
  "Eligible observations with a positive adjustment weight:",
  sum(
    holdout_evaluation$adaptive_weight > 0 &
      holdout_evaluation$lag_eligible
  ),
  "of",
  nrow(holdout_evaluation),
  "\n"
)


# ------------------------------------------------------------------------
# 11. Calculate the single final holdout evaluation
# ------------------------------------------------------------------------

base_holdout_errors <- calculate_errors(
  holdout_evaluation$actual_traffic,
  holdout_evaluation$base_prediction
)

adaptive_holdout_errors <- calculate_errors(
  holdout_evaluation$actual_traffic,
  holdout_evaluation$adaptive_prediction
)

final_holdout_results <- data.frame(
  model = c(
    "Frozen temperature-precipitation ensemble",
    "Frozen ensemble with adaptive weekly anomaly"
  ),
  
  RMSE = c(
    unname(base_holdout_errors["RMSE"]),
    unname(adaptive_holdout_errors["RMSE"])
  ),
  
  MAE = c(
    unname(base_holdout_errors["MAE"]),
    unname(adaptive_holdout_errors["MAE"])
  )
)

final_holdout_results$RMSE_improvement_percent <-
  c(
    0,
    100 * (
      final_holdout_results$RMSE[1] -
        final_holdout_results$RMSE[2]
    ) /
      final_holdout_results$RMSE[1]
  )

final_holdout_results$MAE_improvement_percent <-
  c(
    0,
    100 * (
      final_holdout_results$MAE[1] -
        final_holdout_results$MAE[2]
    ) /
      final_holdout_results$MAE[1]
  )


# ------------------------------------------------------------------------
# 12. Save the final results before displaying them
# ------------------------------------------------------------------------

dir.create(
  "results",
  showWarnings = FALSE
)

saveRDS(
  holdout_evaluation,
  "results/final_holdout_predictions.rds"
)

saveRDS(
  final_holdout_results,
  "results/final_holdout_results.rds"
)

cat("\nFINAL HOLDOUT RESULTS:\n")

print(
  final_holdout_results,
  row.names = FALSE
)

cat(
  "\nSaved predictions to:",
  "results/final_holdout_predictions.rds\n"
)

cat(
  "Saved results to:",
  "results/final_holdout_results.rds\n"
)
})()

# ========================================================================
# STAGE 4: POST-HOC WEATHER SENSITIVITY ANALYSIS
# ========================================================================

# Metro Interstate Traffic Volume capstone
# Stage 4: post-hoc actual-weather sensitivity analysis
#
# This stage follows the definitive final evaluation.
#
# The definitive operational model uses weather forecasts that would have
# been available 24 hours in advance. This separate analysis asks how its
# unadjusted ensemble would have performed if the eventual observed weather
# had been known, and hence actual weather data used rather than forecasts. 
# It is retrospective and does not alter model selection or the reported 
# final holdout result.

(function() {
  
library(dplyr)
library(randomForest)


# ------------------------------------------------------------------------
# 1. Load the frozen development, holdout and prediction files
# ------------------------------------------------------------------------

development_results_path <-
  "results/development_results.rds"

holdout_data_path <-
  "data/final_holdout_data.rds"

final_prediction_path <-
  "results/final_holdout_predictions.rds"

required_files <- c(
  development_results_path,
  holdout_data_path,
  final_prediction_path
)

if (!all(file.exists(required_files))) {
  stop(
    "Required sensitivity-analysis files are missing: ",
    paste(
      required_files[!file.exists(required_files)],
      collapse = ", "
    )
  )
}

development_results <- readRDS(
  development_results_path
)

holdout_package <- readRDS(
  holdout_data_path
)

prospective_holdout_results <- readRDS(
  final_prediction_path
)

rolling_data <- development_results$rolling_data
frozen_specification <- development_results$frozen_specification
component_forest <- frozen_specification$component_forest
ablation_selected <- development_results$ablation_selected
component_mtry <- setNames(ablation_selected$mtry, as.character(ablation_selected$model))
ensemble_weights <- setNames(
  frozen_specification$ensemble_weights,
  frozen_specification$ensemble_components
)
final_test <- holdout_package$final_holdout
calculate_errors <- development_results$calculate_errors

# Observed weather for both periods is needed for this explicitly post-hoc
# comparison. The holdout source records are opened only after the definitive
# evaluation has already been completed and saved.
traffic <- bind_rows(
  development_results$traffic,
  holdout_package$holdout_source_records
)

stopifnot(
  nrow(final_test) == 2204,
  nrow(prospective_holdout_results) == 2204
)

# ------------------------------------------------------------------------
# 2. Clean and consolidate retrospectively observed weather
# ------------------------------------------------------------------------

# Apply exactly the same cleaning rules as in the development comparison.
# Original temperature data are in Kelvin. Convert here to Celsius. 

actual_weather_records <- traffic %>%
  mutate(
    temp_actual_c = ifelse(
      temp == 0,
      NA_real_,
      temp - 273.15
    ),
    
    rain_actual_mm_h = ifelse(
      rain_1h > 100,
      NA_real_,
      rain_1h
    ),
    
    precipitation_actual_mm_h =
      rain_actual_mm_h + snow_1h
  )

# Functions that safely aggregate duplicated weather records.
safe_mean <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    mean(x, na.rm = TRUE)
  }
}

safe_max <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    max(x, na.rm = TRUE)
  }
}

# Different weather descriptions can occur at the same timestamp.
# Produce one actual-weather record for each traffic hour.
actual_weather_hourly <- actual_weather_records %>%
  group_by(date_time) %>%
  summarise(
    temp_actual_c =
      safe_mean(temp_actual_c),
    
    precipitation_actual_mm_h =
      safe_max(precipitation_actual_mm_h),
    
    .groups = "drop"
  )

stopifnot(
  !anyDuplicated(actual_weather_hourly$date_time)
)


# ------------------------------------------------------------------------
# 3. Add actual weather to the complete development data
# ------------------------------------------------------------------------

actual_development_data <- rolling_data %>%
  left_join(
    actual_weather_hourly,
    by = "date_time"
  )

cat(
  "Development observations without actual temperature:",
  sum(is.na(
    actual_development_data$temp_actual_c
  )),
  "\n"
)

cat(
  "Development observations without actual precipitation:",
  sum(is.na(
    actual_development_data$
      precipitation_actual_mm_h
  )),
  "\n"
)

actual_development_complete <-
  actual_development_data %>%
  filter(
    !is.na(temp_actual_c),
    !is.na(precipitation_actual_mm_h)
  )

cat(
  "Complete actual-weather development observations:",
  nrow(actual_development_complete),
  "of",
  nrow(actual_development_data),
  "\n"
)


# ------------------------------------------------------------------------
# 4. Recreate calendar variables for the holdout
# ------------------------------------------------------------------------

holiday_dates <- traffic %>%
  filter(
    holiday != "None"
  ) %>%
  transmute(
    calendar_date =
      substr(date_time, 1, 10)
  ) %>%
  distinct()

weekday_names <- c(
  "Sunday",
  "Monday",
  "Tuesday",
  "Wednesday",
  "Thursday",
  "Friday",
  "Saturday"
)

actual_holdout_data <- final_test %>%
  mutate(
    calendar_date =
      substr(date_time, 1, 10),
    
    hour =
      as.integer(
        substr(date_time, 12, 13)
      ),
    
    month =
      as.integer(
        substr(date_time, 6, 7)
      ),
    
    weekday_number =
      as.POSIXlt(
        as.Date(calendar_date)
      )$wday,
    
    weekday =
      weekday_names[
        weekday_number + 1
      ],
    
    is_holiday =
      ifelse(
        calendar_date %in%
          holiday_dates$calendar_date,
        "holiday",
        "ordinary"
      )
  ) %>%
  left_join(
    actual_weather_hourly,
    by = "date_time"
  )

# Match the factor levels used in development.
actual_holdout_data$weekday <- factor(
  actual_holdout_data$weekday,
  levels = levels(rolling_data$weekday)
)

actual_holdout_data$is_holiday <- factor(
  actual_holdout_data$is_holiday,
  levels = levels(rolling_data$is_holiday)
)

cat(
  "Holdout observations without actual temperature:",
  sum(is.na(
    actual_holdout_data$temp_actual_c
  )),
  "\n"
)

cat(
  "Holdout observations without actual precipitation:",
  sum(is.na(
    actual_holdout_data$
      precipitation_actual_mm_h
  )),
  "\n"
)

actual_holdout_complete <- actual_holdout_data %>%
  filter(
    !is.na(temp_actual_c),
    !is.na(precipitation_actual_mm_h)
  )

stopifnot(
  !anyNA(actual_holdout_complete$weekday),
  !anyNA(actual_holdout_complete$is_holiday)
)

cat(
  "Complete actual-weather holdout observations:",
  nrow(actual_holdout_complete),
  "of",
  nrow(actual_holdout_data),
  "\n"
)


# ------------------------------------------------------------------------
# 5. Fit the actual-temperature model using the frozen component settings
# ------------------------------------------------------------------------

cat(
  "Fitting retrospective actual-temperature model...\n"
)

set.seed(component_forest$seed)

final_actual_temperature_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday +
    temp_actual_c,
  
  data = actual_development_complete,
  
  ntree = component_forest$ntree,
  mtry = component_mtry[["temperature_only"]],
  nodesize = component_forest$nodesize
)

actual_temperature_prediction <- predict(
  final_actual_temperature_model,
  newdata = actual_holdout_complete
)


# ------------------------------------------------------------------------
# 6. Fit the actual-precipitation model using the frozen component settings
# ------------------------------------------------------------------------

cat(
  "Fitting retrospective actual-precipitation model...\n"
)

set.seed(component_forest$seed)

final_actual_precipitation_model <- randomForest(
  traffic_volume ~
    hour +
    weekday +
    month +
    is_holiday +
    precipitation_actual_mm_h,
  
  data = actual_development_complete,
  
  ntree = component_forest$ntree,
  mtry = component_mtry[["precipitation_only"]],
  nodesize = component_forest$nodesize
)

actual_precipitation_prediction <- predict(
  final_actual_precipitation_model,
  newdata = actual_holdout_complete
)


# ------------------------------------------------------------------------
# 7. Construct the retrospective actual-weather ensemble
# ------------------------------------------------------------------------

actual_weather_ensemble_prediction <-
  ensemble_weights[["temperature_only"]] * actual_temperature_prediction +
  ensemble_weights[["precipitation_only"]] * actual_precipitation_prediction

actual_weather_holdout <- actual_holdout_complete %>%
  transmute(
    date_time,
    actual_traffic = traffic_volume,
    actual_weather_prediction =
      actual_weather_ensemble_prediction
  )

# Retrieve the equivalent prospective ensemble prediction before its
# adaptive weekly-anomaly adjustment.
prospective_comparison <- prospective_holdout_results %>%
  select(
    date_time,
    prospective_actual_traffic =
      actual_traffic,
    forecast_weather_prediction =
      base_prediction
  )

weather_holdout_comparison <-
  actual_weather_holdout %>%
  inner_join(
    prospective_comparison,
    by = "date_time"
  )

stopifnot(
  nrow(weather_holdout_comparison) > 0L,
  !anyDuplicated(weather_holdout_comparison$date_time),
  nrow(weather_holdout_comparison) ==
    nrow(actual_holdout_complete),
  
  all(
    weather_holdout_comparison$actual_traffic ==
      weather_holdout_comparison$
      prospective_actual_traffic
  )
)


# ------------------------------------------------------------------------
# 8. Calculate the post-hoc sensitivity results
# ------------------------------------------------------------------------

actual_weather_errors <- calculate_errors(
  weather_holdout_comparison$actual_traffic,
  weather_holdout_comparison$
    actual_weather_prediction
)

forecast_weather_errors <- calculate_errors(
  weather_holdout_comparison$actual_traffic,
  weather_holdout_comparison$
    forecast_weather_prediction
)

actual_weather_bias <- mean(
  weather_holdout_comparison$actual_traffic -
    weather_holdout_comparison$
    actual_weather_prediction
)

forecast_weather_bias <- mean(
  weather_holdout_comparison$actual_traffic -
    weather_holdout_comparison$
    forecast_weather_prediction
)

weather_sensitivity_results <- data.frame(
  weather_information = c(
    "Prospective 24-hour weather forecasts",
    "Retrospectively observed actual weather"
  ),
  
  RMSE = c(
    unname(forecast_weather_errors["RMSE"]),
    unname(actual_weather_errors["RMSE"])
  ),
  
  MAE = c(
    unname(forecast_weather_errors["MAE"]),
    unname(actual_weather_errors["MAE"])
  ),
  
  mean_error = c(
    forecast_weather_bias,
    actual_weather_bias
  )
)

weather_sensitivity_results <-
  weather_sensitivity_results %>%
  mutate(
    RMSE_difference_from_forecast =
      RMSE - RMSE[1],
    
    MAE_difference_from_forecast =
      MAE - MAE[1],
    
    RMSE_difference_percent =
      100 * (
        RMSE - RMSE[1]
      ) / RMSE[1],
    
    MAE_difference_percent =
      100 * (
        MAE - MAE[1]
      ) / MAE[1]
  )


# ------------------------------------------------------------------------
# 9. Save and display the sensitivity analysis
# ------------------------------------------------------------------------

saveRDS(
  weather_holdout_comparison,
  "results/actual_vs_forecast_holdout_predictions.rds"
)

saveRDS(
  weather_sensitivity_results,
  "results/actual_vs_forecast_holdout_results.rds"
)

cat(
  "\nPOST-HOC ACTUAL-VERSUS-FORECAST WEATHER SENSITIVITY:\n"
)

print(
  weather_sensitivity_results,
  row.names = FALSE
)

cat(
  "\nThis sensitivity analysis does not alter the selected prospective",
  "model or its definitive holdout result.\n"
)
})()

writeLines(capture.output(sessionInfo()), "results/session_info.txt")
cat("\nAnalysis completed. Results saved in results/.\n",
    "The final report Rmd can now be knitted from this folder.\n")
})()
