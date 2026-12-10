source("revision_checks/round2/common.R")
library(ggplot2)
library(patchwork)

archive_dir <- file.path("data", "predator_index_archive")
archived <- read_table(file.path(archive_dir, "Null Jackal abundance with SE.csv"))
setnames(archived, 1, "camera")
archived <- archived[!is.na(camera)][order(camera)]
counts <- as.matrix(read_table(file.path(archive_dir, "Canis_aureus_Abundance.csv")))
historical_obs <- read_table(file.path(archive_dir, "Detection Covariates_For_MS.csv"))
historical_days <- matrix(historical_obs$Days.Operational, nrow = 60, byrow = TRUE)
current_days <- matrix(obs$Days.Operational, nrow = 60, byrow = TRUE)
stopifnot(identical(archived$camera, 1:60), identical(dim(counts), c(60L, 7L)),
          nrow(historical_obs) == 420L, identical(unname(is.na(counts)), is.na(historical_days)),
          all(historical_days[!is.na(historical_days)] > 0),
          all(rowSums(historical_days, na.rm = TRUE) == rowSums(current_days, na.rm = TRUE)),
          max(abs(archived$jackal_abundance_stand - site$null.jackal.abundance)) < 1e-8)

# A calendar date can overlap a partial deployment day or two service rounds.
windows <- obs[Days.Operational > 0, .(camera = `Camera Number`, round = `Round Number`,
    start = as.Date(`Start date`, "%d/%m/%Y"), end = as.Date(`End Date`, "%d/%m/%Y"))]
exposed_dates <- windows[, .(date = seq(start, end, by = "day")), by = .(camera, round)]
jackal_events <- read_table("dynamic_predator_GAMM_predator_independent_events.csv")[
  taxon == "Jackal", .(camera = camera_id, round, date = as.Date(timestamp, tz = "Asia/Jerusalem"))]
stopifnot(nrow(jackal_events) > 0L, !anyNA(jackal_events),
          nrow(jackal_events[!exposed_dates, on = .(camera, round, date)]) == 0)
days <- unique(exposed_dates[, .(camera, date)])[, .(active_dates = .N), by = camera]
positive <- jackal_events[, .(detected_dates = uniqueN(date)), by = camera]
stations <- merge(days, positive, by = "camera", all.x = TRUE)[order(camera)]
stations[is.na(detected_dates), detected_dates := 0L]
stopifnot(identical(stations$camera, 1:60), all(stations$detected_dates <= stations$active_dates))
stations[, `:=`(
  archived = site$null.jackal.abundance,
  archived_interval_low = archived[["2.50%"]] / max(archived$abundance),
  archived_interval_high = archived[["97.50%"]] / max(archived$abundance),
  wolf_z = site$wolf_z, polygon = site$Polygon.Name, management = site$Polygon.Type,
  archived_count = rowSums(counts, na.rm = TRUE), effort_days = rowSums(historical_days, na.rm = TRUE),
  day_frequency = detected_dates / active_dates)]
stations[, count_rate := 100 * archived_count / effort_days]
save_table(stations, "index_station_values")
long <- melt(stations[, c("camera", "polygon", "management", "wolf_z", names(index_labels)),
                       with = FALSE], id.vars = c("camera", "polygon", "management", "wolf_z"),
             variable.name = "index", value.name = "value", variable.factor = FALSE)
long[, jackal_z := z(value), by = index]
long[, `:=`(rank = frank(value, ties.method = "average"),
            low = value <= sort(value)[15], high = value >= sort(value, decreasing = TRUE)[15]),
     by = index]
reference <- long[index == "archived", .(camera, reference_z = jackal_z, reference_rank = rank,
                                       reference_low = low, reference_high = high)]
long <- merge(long, reference, by = "camera", sort = FALSE)
save_table(long, "index_station_rankings")
comparison <- long[, .(stations = .N, pearson_vs_archived = cor(jackal_z, reference_z),
   spearman_vs_archived = cor(jackal_z, reference_z, method = "spearman"),
   median_absolute_rank_shift = median(abs(rank - reference_rank)),
   largest_absolute_rank_shift = max(abs(rank - reference_rank)),
   low_count = sum(low), archived_low_retained = sum(low & reference_low),
   high_count = sum(high), archived_high_retained = sum(high & reference_high),
   opposite_extreme = sum(high & reference_low | low & reference_high),
   pearson_vs_wolf = cor(jackal_z, wolf_z), raw_mean = mean(value), raw_sd = sd(value)), by = index]
save_table(long[, .(stations = .N, mean_z = mean(jackal_z), median_z = median(jackal_z),
                    min_z = min(jackal_z), max_z = max(jackal_z)),
                by = .(index, management, polygon)], "index_by_polygon")
save_table(long[, .(stations = .N, mean_z = mean(jackal_z), median_z = median(jackal_z)),
                by = .(index, management)], "index_by_management")

support <- long[, rbindlist(lapply(seq(1, .1, by = -.05), function(a) {
  joint_support(wolf_z, jackal_z, polygon, corners(a))[, half_width := round(a, 2)]
})), by = index]
ok <- support[, .(supported = all(inside_hull & nearby_stations >= 3 & nearby_polygons >= 2)),
              by = half_width]
common_width <- if (any(ok$supported)) max(ok[supported == TRUE, half_width]) else NA_real_
stopifnot(is.finite(common_width))
save_table(support[half_width %in% c(1, common_width, .45)], "index_joint_support")
comparison[support[half_width == 1, .(corners_inside_hull = sum(inside_hull),
           min_wide_nearby_stations = min(nearby_stations)), by = index], on = "index",
           `:=`(corners_inside_hull = i.corners_inside_hull,
                min_wide_nearby_stations = i.min_wide_nearby_stations)]
comparison[, joint_common_half_width := common_width]
save_table(comparison, "index_comparison")

model_results <- rbindlist(lapply(adult_keys, function(key) {
  d <- adult_data(key)
  rows <- obs[, .(camera = `Camera Number`, round = factor(`Round Number`),
                 effort_days = Days.Operational)]
  rows[, `:=`(count = as.vector(t(d$y)), cattle = as.vector(t(d$det.covs$cattle_sightings.z)))]
  rows <- rows[effort_days > 0]
  rows[, `:=`(open_z = site$open_z[camera], human_z = site$human_z[camera],
              polygon = factor(site$Polygon.Name[camera]), wolf_z = site$wolf_z[camera])]
  rbindlist(lapply(names(index_labels), function(index_id) {
    idx <- long[index == index_id]
    rows[, jackal_z := idx$jackal_z[match(camera, idx$camera)]]
    result <- fit_glmm(count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
        offset(log(effort_days)) + (1 | polygon / camera), rows, glmmTMB::nbinom2())
    co <- summary(result$fit)$coefficients$cond["wolf_z:jackal_z", ]
    vc <- glmmTMB::VarCorr(result$fit)$cond
    cbind(data.table(demographic_class = class_names[[key]], index = index_id,
        family = "Encounter-count NB GLMM", estimate = co[1],
        lower_95 = co[1] - q95 * co[2], upper_95 = co[1] + q95 * co[2], p = co[4],
        interval_type = "Wald CI", cameras = uniqueN(rows$camera), polygons = uniqueN(rows$polygon),
        effort_days = sum(rows$effort_days), polygon_sd = as.numeric(attr(vc$polygon, "stddev")),
        camera_sd = as.numeric(attr(vc[["camera:polygon"]], "stddev")),
        nb_size = sigma(result$fit)), result$diagnostics)
  }))
}))
old <- read_table("revision_checks/spatial_polygon_encounter_rates.csv")
stopifnot(max(abs(model_results[index == "archived", estimate] - old$estimate)) < 1e-6)
save_table(model_results, "spatial_glmm_diagnostics")
old_latent <- read_table("revision_checks/spatial_confounding.csv")[specification == "Final Bayesian model",
    .(demographic_class, index = "archived", family = "Submitted N-mixture (reference)",
      estimate, lower_95, upper_95, interval_type = "Posterior CrI",
      cameras = 60L, polygons = 12L, observations = 344L, effort_days = 5999L)]
effects <- rbind(model_results, old_latent, fill = TRUE)
effects[, `:=`(positive = estimate > 0, interval_excludes_zero = (lower_95 > 0 | upper_95 < 0),
               supported_half_width = common_width)]
effects[, `:=`(ratio_of_rate_ratios = exp((2 * common_width)^2 * estimate),
               ratio_lower_95 = exp((2 * common_width)^2 * lower_95),
               ratio_upper_95 = exp((2 * common_width)^2 * upper_95))]
setnames(effects, "ratio_of_rate_ratios", "ratio_of_ratios")
save_table(effects, "spatial_interaction_robustness")

base <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
long[, label := factor(index_labels[index], levels = unname(index_labels))]
palette <- c("High culling" = "#37698D", "Low culling" = "#A45336",
             "Minefields" = "#745A9A", "Nature Reserve" = "#118070")
p1 <- ggplot(long[index != "archived"], aes(reference_z, jackal_z, colour = management)) +
  geom_abline(linetype = 3, colour = "grey50") + geom_point(size = 2) +
  facet_wrap(~label, nrow = 1) + scale_colour_manual(values = palette) +
  labs(x = "Archived jackal activity (SD)", y = "Alternative jackal index (SD)",
       colour = "Management", title = "A  Agreement across the same 60 cameras") + base
grid <- merge(CJ(index = names(index_labels), corner = corners(1)$corner),
              support[half_width == 1], by = c("index", "corner"))
grid[, label := factor(index_labels[index], levels = unname(index_labels))]
p2 <- ggplot(long, aes(wolf_z, jackal_z, colour = management)) +
  geom_hline(yintercept = 0, linetype = 3, colour = "grey70") +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey70") +
  geom_point(size = 2) + geom_point(data = grid, aes(wolf_z, jackal_z), inherit.aes = FALSE,
                                  shape = 4, size = 3) +
  facet_wrap(~label, nrow = 1) + scale_colour_manual(values = palette) +
  labs(x = "Archived wolf activity (SD)", y = "Jackal index (SD)", colour = "Management",
       title = "B  Joint predictor support", subtitle = "Crosses mark the manuscript's +/-1 SD corners.") + base
save_figure((p1 / p2) + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
            "index_comparison", 9, 7.2)
effects[, label := ifelse(index == "archived" & grepl("Submitted", family),
                   "Archived empirical Bayes (latent state)", index_labels[index])]
effects[, label := factor(label, levels = rev(c(unname(index_labels),
                                               "Archived empirical Bayes (latent state)")))]
fore <- ggplot(effects, aes(estimate, label, colour = family)) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = 3) +
  geom_segment(aes(x = lower_95, xend = upper_95, yend = label), linewidth = .65) +
  geom_point(size = 2.6) + facet_wrap(~demographic_class, nrow = 1) +
  scale_colour_manual(values = c("#1D756E", "#805230")) +
  labs(x = "Wolf x jackal coefficient (log scale per standardized product)",
       y = NULL, colour = NULL, title = "Adult spatial interaction across jackal indices",
       subtitle = "Points and 95% intervals. The latent-state reference is shown for context.") + base
save_figure(fore, "spatial_interaction_robustness", 9, 4.1)
