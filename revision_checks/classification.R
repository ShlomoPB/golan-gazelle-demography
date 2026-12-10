source("revision_checks/common.R")
library(ggplot2)
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
raw_path <- if (length(args)) args[1] else "data/raw/full-export_2026-04-15_2006.csv"
flash_path <- if (length(args) == 2L) args[2] else "data/raw/full-export_2026-04-15_1717.csv"
tz <- "Asia/Jerusalem"

# Import only the standalone time functions from the established analyses.
load_time_functions <- function(file, names_to_load) {
  expr <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                   is.symbol(x[[2]]) && as.character(x[[2]]) %in% names_to_load,
                 as.list(parse(file)))
  stopifnot(length(expr) == length(names_to_load))
  for (item in expr) eval(item, envir = globalenv())
}
load_time_functions("demographic_nocturnality_astronomical.R", "solar_elevation")
load_time_functions("definitive_hierarchical_diel_GAM.R", c("equation_of_time", "apparent_solar_hour"))
light <- function(elevation) fifelse(elevation >= 0, "Day", "Night")

raw <- read_table(raw_path)[Species == "Gazella gazella"]
save_table(data.table(field = names(raw), nonmissing_gazelle_rows = vapply(
  raw, function(x) sum(!is.na(x) & nzchar(as.character(x))), integer(1)
)), "classification_export_schema")
raw <- raw[, .(camera = as.integer(`Camera Name`),
               session = as.character(`Trap Station Session ID`),
               stamp = `Date/Time`, lat = `Camelot GPS Latitude`, lon = `Camelot GPS Longitude`,
               sex = Sex, stage = `Life stage`, attention = `Attention Needed Flag`,
               quantity = `Sighting Quantity`)]
recorded <- as.POSIXct(raw$stamp, format = "%d/%m/%Y %H:%M:%S", tz = tz)
missing <- is.na(recorded)
recorded[missing] <- as.POSIXct(raw$stamp[missing], format = "%d/%m/%Y %H:%M", tz = tz)
stopifnot(!anyNA(raw[, .(camera, session, lat, lon)]), !anyNA(recorded))
fixes <- read_table("camera_timestamp_corrections.csv")[, .(
  camera = camera_name, session = as.character(trap_station_session_id), offset_days)]
stopifnot(!anyDuplicated(fixes[, .(camera, session)]))
raw[, date := as.Date(recorded, tz = tz)]
raw[, clock := format(recorded, "%H:%M:%S", tz = tz)]
raw[fixes, on = .(camera, session), date := date + i.offset_days]
raw[, time := as.POSIXct(paste(date, clock), format = "%Y-%m-%d %H:%M:%S", tz = tz)]
stopifnot(!anyNA(raw$time))
rounds <- obs[Days.Operational > 0, .(
  camera = `Camera Number`, round = `Round Number`,
  start = as.Date(`Start date`, "%d/%m/%Y"), end = as.Date(`End Date`, "%d/%m/%Y")
)]
# A shared boundary date goes to the deployment with the later start date.
setorder(rounds, start, round)
for (i in seq_len(nrow(rounds))) {
  d <- rounds[i]
  raw[camera == d$camera & date >= d$start & date <= d$end, round := d$round]
}
stopifnot(!anyNA(raw$round))

raw[, class := fcase(
  stage == "Juvenile", "Juvenile",
  stage == "Adult" & sex == "Female", "Adult female",
  stage == "Adult" & sex == "Male", "Adult male",
  stage == "Sub-adult", "Sub-adult",
  default = "Unresolved"
)]
raw[, reason := fcase(
  class != "Unresolved", "Demographic category recorded",
  stage == "Too far", "Too far",
  stage == "Adult", "Adult, sex unresolved",
  stage == "Unidentifiable", "Life stage unidentifiable",
  default = "Life stage missing"
)]
raw[, row_light := light(solar_elevation(time, lat, lon))]
save_table(raw[, .(rows = .N), by = .(row_light, class, reason, sex, stage, attention)],
           "classification_raw_labels")
flash <- read_table(flash_path)
stopifnot(all(flash$Species == "Gazella gazella"))
save_table(data.table(field = names(flash), nonmissing_gazelle_rows = vapply(
  flash, function(x) sum(!is.na(x) & nzchar(as.character(x))), integer(1)
)), "classification_flash_export_schema")
flash <- flash[, .(camera = as.integer(`Camera Name`),
                   session = as.character(`Trap Station Session ID`),
                   stamp = `Date/Time`, flag = Flash)]
flash <- flash[, .(
  flash = if (uniqueN(flag, na.rm = TRUE) == 1L) na.omit(flag)[1] else NA_character_
), by = .(camera, session, stamp)]
raw[flash, on = .(camera, session, stamp), flash := i.flash]
r <- raw[, .(rows = .N), by = .(row_light, flash, unresolved = class == "Unresolved")]
save_table(r, "classification_flash_labels")
setorder(raw, camera, session, time)
raw[, episode := cumsum(seq_len(.N) == 1L | as.numeric(time - shift(time), units = "mins") > 30),
    by = .(camera, session)]
raw[, unresolved := class == "Unresolved"]
episodes <- raw[, .(
  time = time[1], round = round[1], lat = lat[1], lon = lon[1], n_rows = .N,
  any_unresolved = any(unresolved), all_unresolved = all(unresolved),
  any_focal = any(class %in% unname(class_names)), any_attention = any(attention %in% TRUE)
), by = .(camera, session, episode)]
stopifnot(nrow(episodes) == 3688L)
episodes[, elevation := solar_elevation(time, lat, lon)]
episodes[, `:=`(light = light(elevation),
                status = fcase(all_unresolved, "No resolved labels",
                               any_unresolved, "Mixed resolved and unresolved",
                               default = "All labels resolved"))]
save_table(episodes[, .(encounters = .N, cameras = uniqueN(camera)),
                    by = .(light, status)][order(light, status)],
           "classification_encounters")
save_table(episodes[, .(encounters = .N, completely_unresolved = sum(all_unresolved),
                        any_unresolved = sum(any_unresolved), no_focal = sum(!any_focal),
                        flagged = sum(any_attention), cameras = uniqueN(camera)),
                    by = .(light)], "classification_encounter_totals")

classification_model <- function(outcome, sample, data) {
  data[, night := as.integer(light == "Night")]
  data[, outcome_value := as.integer(get(outcome))]
  warnings <- character()
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(outcome_value ~ night + factor(round) + (1 | camera),
                     data = data, family = binomial()),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  co <- summary(fit)$coefficients$cond["night", ]
  data.table(outcome, sample, encounters = nrow(data), cameras = uniqueN(data$camera),
             odds_ratio_night_vs_day = exp(co[1]),
             lower_95 = exp(co[1] - qnorm(.975) * co[2]),
             upper_95 = exp(co[1] + qnorm(.975) * co[2]), p = co[4],
             optimizer = fit$fit$convergence, pd_hessian = fit$sdr$pdHess,
             warnings = paste(warnings, collapse = " | "))
}
models <- rbindlist(lapply(c("all_unresolved", "any_unresolved"), function(outcome) {
  rbind(classification_model(outcome, "All encounters", copy(episodes)),
        classification_model(outcome, "Exclude solar elevation -6 to 0 deg",
                             episodes[elevation >= 0 | elevation <= -6]))
}))
save_table(models, "classification_night_models")

events <- fread("Gazella gazella_independent_events_30min_analysis_ready.csv",
                colClasses = list(character = "event_time"))
events[, time := as.POSIXct(sub("Z$", "", event_time), format = "%Y-%m-%dT%H:%M:%S", tz = tz)]
stopifnot(!anyNA(events$time))
events[, light := light(solar_elevation(time, camelot_gps_latitude, camelot_gps_longitude))]
sample_sizes <- rbindlist(lapply(names(class_names), function(key) {
  label <- if (key == "fawn") "juvenile" else key
  e <- events[gazelle_class == label]
  history <- read_history(key)
  stopifnot(sum(history, na.rm = TRUE) == sum(e$event_count))
  data.table(demographic_class = class_names[[key]], independent_class_events = nrow(e),
             summed_event_maxima = sum(e$event_count), cameras = uniqueN(e$camera_name),
             count_history_cameras = sum(rowSums(history, na.rm = TRUE) > 0),
             day_events = sum(e$light == "Day"), night_events = sum(e$light == "Night"))
}))
stopifnot(identical(sample_sizes$independent_class_events, c(180L, 1477L, 2268L)))
save_table(sample_sizes, "classification_sample_sizes")

# The raw juvenile timestamps define light and proximity to other labels.
co_detection <- raw[, {
  j <- which(class == "Juvenile")
  if (length(j)) {
    gap <- vapply(seq_len(.N), function(i) min(abs(as.numeric(time[i]) - as.numeric(time[j]))),
                 numeric(1))
    has_female <- class == "Adult female"
    other <- class != "Juvenile"
    data.table(time = time[j[1]], lat = lat[j[1]], lon = lon[j[1]],
               window = c("Exact timestamp", "Within 5 min", "Same 30-min-gap encounter"),
               adult_female = c(any(has_female & gap == 0), any(has_female & gap <= 300), any(has_female)),
               other_label = c(any(other & gap == 0), any(other & gap <= 300), any(other)))
  } else NULL
}, by = .(camera, session, episode)]
co_detection[, light := light(solar_elevation(time, lat, lon))]
co_detection[, group := fcase(adult_female, "Adult female co-detected",
                             other_label, "Other or unresolved co-detection",
                             default = "Juvenile labels only")]
save_table(co_detection[, .(encounters = .N, cameras = uniqueN(camera)),
                        by = .(window, group, light)], "classification_juvenile_codetections")
co_detection[, solar_bin_start_hour := 4L * floor(apparent_solar_hour(time, lon) / 4)]
codetection_bins <- co_detection[, .(encounters = .N), by = .(window, group, solar_bin_start_hour)]
bins <- unique(co_detection[, .(window, group)])[, .(solar_bin_start_hour = seq(0, 20, 4)),
                                                 by = .(window, group)]
bins[codetection_bins, on = .(window, group, solar_bin_start_hour), encounters := i.encounters]
bins[is.na(encounters), encounters := 0L]
save_table(bins, "classification_codetection_diel_bins")

# Resample whole cameras to retain within-camera dependence.
set.seed(20261202)
camera_boot <- co_detection[group != "Other or unresolved co-detection", {
  grouped <- function(ids, target, night_only = FALSE) {
    weights <- tabulate(ids, nbins = 60)
    sum(weights[camera[group == target & (!night_only | light == "Night")]])
  }
  difference <- function(ids) {
    a <- "Adult female co-detected"
    b <- "Juvenile labels only"
    grouped(ids, a, TRUE) / grouped(ids, a) - grouped(ids, b, TRUE) / grouped(ids, b)
  }
  draws <- replicate(3000, difference(sample.int(60, replace = TRUE)))
  q <- quantile(draws, c(.025, .975), na.rm = TRUE)
  .(difference_night_share = difference(1:60), lower_95 = q[1], upper_95 = q[2],
    finite_bootstrap_draws = sum(is.finite(draws)))
}, by = window]
save_table(camera_boot, "classification_codetection_bootstrap")

counts <- episodes[, .(encounters = .N), by = .(light, status)]
counts[, proportion := encounters / sum(encounters), by = light]
pc <- ggplot(counts, aes(light, proportion, fill = status)) +
  geom_col(width = .57) +
  scale_fill_manual(values = c("#2C6967", "#B9914C", "#944F47")) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(title = "A  Demographic labels in gazelle encounters", x = NULL, y = "Share of encounters",
       fill = NULL) + theme_bw(base_size = 10) + theme(legend.position = "bottom")
co_summary <- co_detection[, .(night_share = mean(light == "Night"), encounters = .N),
                           by = .(window, group)]
co_summary[, window := factor(window, levels = c("Exact timestamp", "Within 5 min",
                                                "Same 30-min-gap encounter"))]
pj <- ggplot(co_summary, aes(group, night_share)) +
  geom_point(colour = "#235E69", size = 2.6) +
  geom_text(aes(label = paste0("n = ", encounters)), nudge_y = .033, size = 2.7) +
  facet_wrap(~window, nrow = 1) +
  scale_x_discrete(labels = c("Adult female co-detected" = "Adult female\nco-detected",
                              "Juvenile labels only" = "Juvenile\nlabels only",
                              "Other or unresolved co-detection" = "Other or unresolved\nco-detection")) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, .4)) +
  labs(title = "B  Nighttime share of encounters with juvenile labels",
       x = NULL, y = "Share recorded at night") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(size = 8))
save_figure(pc / pj, "classification_day_night", 10, 7)
