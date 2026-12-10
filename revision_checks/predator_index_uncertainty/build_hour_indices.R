source("revision_checks/common.R")
out_dir <- "revision_checks/predator_index_uncertainty"
export <- "data/raw/full-export_2026-04-15_2006.csv"
tz <- "Asia/Jerusalem"
effort <- obs[Days.Operational > 0, .(camera = `Camera Number`, round = `Round Number`,
  first_date = as.IDate(`Start date`, "%d/%m/%Y"), end_date = as.IDate(`End Date`, "%d/%m/%Y"),
  days = Days.Operational)]
effort[, mismatch := as.integer(end_date - first_date) != days]
stopifnot(nrow(effort) == 344L, sum(effort$days) == 5999L, nrow(effort[mismatch == TRUE]) == 1L,
          effort[mismatch == TRUE, camera] == 45L, effort[mismatch == TRUE, round] == 2L)
save_table(effort[mismatch == TRUE], "unknown_timing_effort_exclusion")

raw <- fread(export, select = c("Camera Name", "Date/Time", "Species", "Trap Station Session ID"),
             na.strings = c("NA", ""))[Species %chin% c("Canis aureus", "Canis lupus")]
setnames(raw, c("Camera Name", "Date/Time", "Species", "Trap Station Session ID"),
         c("camera", "date_time", "taxon", "session"))
raw[, `:=`(id = .I, camera = as.integer(camera), session = as.integer(session),
           taxon = ifelse(taxon == "Canis lupus", "wolf", "jackal"))]
time <- as.POSIXct(raw$date_time, "%d/%m/%Y %H:%M:%S", tz = tz)
missing <- is.na(time)
time[missing] <- as.POSIXct(raw$date_time[missing], "%d/%m/%Y %H:%M", tz = tz)
raw[, utc := as.numeric(time)]
corrections <- read_table("camera_timestamp_corrections.csv")
# Camera 24's round-1 session has no gazelle rows but the same January reset.
# Its Camelot window (1-12 Jan) shifts to 26 Aug-6 Sep, within the effort window.
corrections <- rbind(corrections, data.table(camera_name = 24L, trap_station_session_id = 25L,
  offset_days = 238L, expected_round = 1L, reason = "Same reset clock in first deployment"))
raw[, offset_days := 0L]
raw[corrections, on = .(camera = camera_name, session = trap_station_session_id),
    offset_days := i.offset_days]
raw[, utc := utc + offset_days * 86400]
raw[, date := as.IDate(as.POSIXct(utc, origin = "1970-01-01", tz = "UTC"), tz = tz)]
stopifnot(all(complete.cases(raw[, .(camera, session, date)])))
audit <- function(d, stage) d[, .(stage, n = .N), by = taxon]
matches <- merge(raw, effort, by = "camera", allow.cartesian = TRUE)[date >= first_date & date <= end_date]
setorder(matches, id, -first_date, -round)
matches <- unique(matches, by = "id")
save_table(raw[camera %in% c(22L, 24L), .(annotations = .N, first = min(date), last = max(date)),
               by = .(camera, session, taxon, offset_days)], "clock_session_audit")
stopifnot(nrow(matches[camera == 24L & session == 25L & round == 1L & taxon == "jackal"]) == 288L)
interior <- matches[!mismatch & date > first_date & date < end_date]
events <- unique(interior[, .(camera, round, session, taxon, utc)],
                 by = c("camera", "round", "session", "taxon", "utc"))
save_table(rbindlist(list(audit(raw, "Raw annotations"), audit(matches, "Annotations matched to round"),
  audit(interior, "Interior annotations in dated deployments"), audit(events, "Interior unique timestamps"))),
  "hour_source_audit")

# Date endpoints can be partial operational days. Use only the strict interior
# dates of deployments with fully allocatable effort. Epoch bins handle DST.
window <- effort[!mismatch & end_date > first_date + 1L]
window[, `:=`(start_utc = as.numeric(as.POSIXct(as.character(first_date + 1L), tz = tz)),
               end_utc = as.numeric(as.POSIXct(as.character(end_date), tz = tz)))]
make_hours <- function(bin_hours, shift_hours, index) {
  stride <- bin_hours * 3600; offset <- shift_hours * 3600
  h <- window[, {
    a <- ceiling((start_utc - offset) / stride)
    b <- floor((end_utc - offset) / stride) - 1L
    .(bin = seq(a, b))
  }, by = .(camera, round)]
  positive <- unique(events[, .(camera, round, taxon, bin = floor((utc - offset) / stride))])
  h[, `:=`(wolf = 0L, jackal = 0L)]
  for (species in c("wolf", "jackal")) {
    h[positive[taxon == species], on = .(camera, round, bin), (species) := 1L]
  }
  h[, date := as.IDate(as.POSIXct(offset + stride * (bin + .5), origin = "1970-01-01", tz = "UTC"), tz = tz)]
  origin <- as.IDate("2020-08-24")
  h[, .(index, exposure = .N, wolf = sum(wolf), jackal = sum(jackal)),
     by = .(camera, round, week = as.integer(date - origin) %/% 7L)]
}
indices <- rbindlist(list(make_hours(1, 0, "hour"), make_hours(1, .5, "shifted_hour"),
                          make_hours(2, 0, "two_hour")))
stopifnot(all(indices$exposure > 0), all(indices$wolf <= indices$exposure), all(indices$jackal <= indices$exposure),
  all(indices[, identical(sort(unique(camera)), 1:60), by = index]$V1))
save_table(indices, "predator_hours_by_camera_week_round")

# Compare gap-based definitions on the same deployments and dates.
setorder(events, camera, round, session, taxon, utc)
gap <- events[, .(next_gap_minutes = diff(utc) / 60), by = .(camera, round, session, taxon)]
save_table(gap[, .(n = .N, percentiles = c(.10, .25, .5, .75, .9, .95, .99),
                   minutes = unname(quantile(next_gap_minutes, c(.10, .25, .5, .75, .9, .95, .99)))),
               by = taxon], "timestamp_gap_quantiles")
events[, gap_minutes := (utc - shift(utc)) / 60, by = .(camera, round, session, taxon)]
gap_counts <- rbindlist(lapply(c(15L, 30L, 60L), function(g) {
  events[, .(encounters = sum(is.na(gap_minutes) | gap_minutes > g), minutes = g), by = .(camera, round, taxon)]
}))
save_table(gap_counts[, .(encounters = sum(encounters)), by = .(taxon, minutes)], "interior_encounter_counts")
denom <- indices[index == "hour", .(hours = sum(exposure)), by = .(camera, round)]
ranks <- indices[, .(wolf = sum(wolf) / sum(exposure), jackal = sum(jackal) / sum(exposure)), by = .(index, camera)]
for (g in unique(gap_counts$minutes)) {
  d <- dcast(gap_counts[minutes == g], camera + round ~ taxon, value.var = "encounters", fill = 0)
  d <- d[denom, on = .(camera, round)]
  d[is.na(wolf), `:=`(wolf = 0L, jackal = 0L)]
  ranks <- rbind(ranks, d[, .(index = paste0("gap_", g), wolf = sum(wolf) * 2400 / sum(hours),
                             jackal = sum(jackal) * 2400 / sum(hours)), by = camera], use.names = TRUE)
}
ranks <- rbind(ranks, data.table(index = "archived", camera = site$Camera.ID,
                                wolf = site$Null.Wolf.Abundance, jackal = site$null.jackal.abundance))
save_table(ranks, "predator_index_values_by_definition")
rank_reference <- ranks[index == "hour", .(camera, wolf_ref = wolf, jackal_ref = jackal)]
save_table(merge(ranks, rank_reference, by = "camera")[, .(
  wolf_rho = cor(wolf, wolf_ref, method = "spearman"), jackal_rho = cor(jackal, jackal_ref, method = "spearman"),
  wolf_jackal_rho = cor(wolf, jackal, method = "spearman")), by = index], "predator_index_agreement")

# Leave out a whole survey round: compare same-camera rates to a study-wide rate.
loss <- rbindlist(lapply(c("wolf", "jackal"), function(species) {
  rbindlist(lapply(1:7, function(test) {
    train <- indices[index == "hour" & round != test, .(n = sum(get(species)), e = sum(exposure)), by = camera]
    held <- indices[index == "hour" & round == test, .(n = sum(get(species)), e = sum(exposure)), by = camera]
    stopifnot(all(held$camera %in% train$camera))
    prob <- (train$n[match(held$camera, train$camera)] + .5) /
      (train$e[match(held$camera, train$camera)] + 1)
    base <- (sum(train$n) + .5) / (sum(train$e) + 1)
    logloss <- function(p) -sum(held$n * log(p) + (held$e - held$n) * log1p(-p)) / sum(held$e)
    data.table(species, held_out_round = test, cameras = nrow(held), hours = sum(held$e),
               positive_hours = sum(held$n), station_log_loss = logloss(prob), pooled_log_loss = logloss(base),
               rank_cor = cor(prob, held$n / held$e, method = "spearman"))
  }))
}))
save_table(loss, "predator_hour_holdout_rounds")
print(indices[, .(deployments = uniqueN(paste(camera, round)), weeks = uniqueN(week), hours = sum(exposure),
                  wolf_positive = sum(wolf), jackal_positive = sum(jackal)), by = index])
