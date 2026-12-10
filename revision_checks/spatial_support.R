source("revision_checks/common.R")
library(ggplot2)
library(ggrepel)
library(patchwork)

draws <- fread("data/spatial_posterior_slopes.csv")
stations <- site[, .(camera = Camera.ID, polygon = Polygon.Name,
                     management = Polygon.Type, wolf_index = Null.Wolf.Abundance,
                     jackal_index = null.jackal.abundance, wolf_z, jackal_z)]
effort <- obs[, .(effort_days = sum(Days.Operational, na.rm = TRUE)),
              by = .(camera = `Camera Number`)]
stations <- merge(stations, effort, by = "camera")
stopifnot(sum(stations$effort_days) == 5999, all(stations$effort_days > 0))
observed <- rbindlist(lapply(names(class_names), function(key) {
  counts <- rowSums(read_history(key), na.rm = TRUE)
  stations[, .(camera, wolf_z, jackal_z, demographic_class = class_names[[key]],
               count = counts, per_100_camera_days = 100 * counts / effort_days)]
}))
save_table(stations, "spatial_station_indices")
save_table(observed, "spatial_observed_counts")
save_table(stations[, .(stations = .N, wolf_mean = mean(wolf_z),
                         jackal_mean = mean(jackal_z)), by = .(polygon, management)],
           "spatial_polygon_indices")

xy <- as.matrix(stations[, .(wolf_z, jackal_z)])
hull <- xy[chull(xy), , drop = FALSE]
hull <- rbind(hull, hull[1, ])
measure_support <- function(points) {
  rbindlist(lapply(seq_len(nrow(points)), function(i) {
    dx <- xy[, 1] - points$wolf_z[i]
    dy <- xy[, 2] - points$jackal_z[i]
    distance <- sqrt(dx^2 + dy^2)
    p <- c(points$wolf_z[i], points$jackal_z[i])
    a <- hull[-nrow(hull), , drop = FALSE]
    edge <- diff(hull)
    cross <- edge[, 1] * (p[2] - a[, 2]) - edge[, 2] * (p[1] - a[, 1])
    nearest <- order(distance)
    near <- distance <= 0.5
    cbind(points[i], data.table(
      inside_hull = all(cross >= -1e-10) || all(cross <= 1e-10),
      near_0.25 = sum(distance <= 0.25), near_0.50 = sum(near),
      near_0.75 = sum(distance <= 0.75),
      nearby_polygons_0.50 = uniqueN(stations$polygon[near]),
      nearest_camera = stations$camera[nearest[1]],
      nearest_distance = distance[nearest[1]], third_nearest_distance = distance[nearest[3]]
    ))
  }))
}
corners <- function(a) data.table(
  point = c("low_low", "low_wolf_high_jackal", "high_wolf_low_jackal", "high_high"),
  wolf_z = c(-a, -a, a, a), jackal_z = c(-a, a, -a, a)
)
wide <- measure_support(corners(1))
search <- rbindlist(lapply(seq(1, 0.1, by = -0.05), function(a) {
  measure_support(corners(a))[, half_range := a]
}))
# The range is chosen from the predictor distribution alone.
eligible <- search[, .(eligible = all(inside_hull & near_0.50 >= 3 &
                                       nearby_polygons_0.50 >= 2)), by = half_range]
stopifnot(any(eligible$eligible))
half_range <- max(eligible[eligible == TRUE, half_range])
narrow <- measure_support(corners(half_range))
save_table(eligible, "spatial_range_search")
support <- rbindlist(list(
  manuscript = wide, supported_range = narrow,
  reference = measure_support(data.table(point = "mean_indices", wolf_z = 0, jackal_z = 0))
), idcol = "range")
save_table(support, "spatial_support")

ratios <- rbind(
  c(1, 0, 0, -1), c(0, 1, 0, -1), c(1, -1, 0, 0),
  c(0, 0, 1, -1), c(1, 0, -1, 0), c(0, 1, 0, -1), c(1, -1, -1, 1)
)
rownames(ratios) <- c(
  "low_low_vs_high_high", "low_wolf_high_jackal_vs_high_wolf_high_jackal",
  "low_vs_high_jackal_at_low_wolf", "low_vs_high_jackal_at_high_wolf",
  "low_vs_high_wolf_at_low_jackal", "low_vs_high_wolf_at_high_jackal",
  "jackal_weakening_ratio_of_ratios"
)
summarize_draws <- function(draws) {
  q <- t(apply(draws, 2, quantile, probs = c(0.5, 0.025, 0.975)))
  data.table(median_ratio = q[, 1], lower_95 = q[, 2], upper_95 = q[, 3],
             posterior_pr_gt_1 = colMeans(draws > 1), draws = nrow(draws))
}
evaluate <- function(points, range) {
  design <- with(points, cbind(wolf_z, jackal_z, wolf_z * jackal_z))
  rbindlist(lapply(names(class_names), function(k) {
    beta <- as.matrix(draws[key == k, ..spatial_terms])
    stopifnot(nrow(beta) == 13500L, all(is.finite(beta)))
    contrasts <- rbind(diag(4), ratios)
    endpoints <- lapply(seq_len(nrow(contrasts)), function(i) which(contrasts[i, ] != 0))
    cbind(data.table(
      range, demographic_class = class_names[[k]],
      comparison = c(paste0(points$point, "_vs_mean"), rownames(ratios)),
      endpoints_inside_hull = vapply(endpoints, function(i) all(points$inside_hull[i]), logical(1)),
      minimum_nearby_stations = vapply(endpoints, function(i) min(points$near_0.50[i]), integer(1))
    ), summarize_draws(exp(beta %*% t(contrasts %*% design))))
  }))
}
contrasts <- rbind(evaluate(wide, "manuscript"), evaluate(narrow, "supported_range"))
old <- read_table("publication_spabundance_four_predator_contrasts.csv")
validation <- merge(old, contrasts[range == "manuscript"],
                    by.x = c("demographic_class", "contrast_id"),
                    by.y = c("demographic_class", "comparison"))
stopifnot(nrow(validation) == nrow(old),
          max(abs(with(validation, c(median_ratio - abundance_ratio,
             lower_95 - lower_95_CrI, upper_95 - upper_95_CrI)))) < 1e-10)
save_table(contrasts, "spatial_posterior_contrasts")

background <- function() {
  ggplot() +
    geom_polygon(data = as.data.frame(hull), aes(wolf_z, jackal_z),
                 fill = "#EDF1F2", colour = "#A0AAAC", linewidth = 0.4) +
    geom_hline(yintercept = 0, linewidth = 0.3, linetype = 3, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.3, linetype = 3, colour = "grey60") +
    coord_equal(xlim = range(c(xy[, 1], -1, 1)), ylim = range(c(xy[, 2], -1, 1))) +
    labs(x = "Wolf activity (SD)", y = "Jackal activity (SD)") +
    theme_bw(base_size = 10) + theme(panel.grid = element_blank())
}
labels <- stations[, .(polygon, panel_id = match(polygon, sort(unique(polygon))),
                       management, wolf_z, jackal_z)]
key <- unique(labels[, .(panel_id, polygon, management)])[order(panel_id)]
save_table(key, "spatial_polygon_key")
p1 <- background() +
  geom_point(data = labels, aes(wolf_z, jackal_z, colour = management),
             size = 2.7, alpha = 0.85) +
  geom_text_repel(data = labels, aes(wolf_z, jackal_z, label = panel_id, colour = management),
                  show.legend = FALSE, size = 2.4, seed = 20261202, box.padding = 0.16,
                  point.padding = 0.15, min.segment.length = 0, max.overlaps = Inf) +
  geom_point(data = support[range != "reference"], aes(wolf_z, jackal_z, shape = range),
             size = 4, stroke = 1.1, colour = "#24292B") +
  scale_shape_manual(values = c(manuscript = 4, supported_range = 3),
                     labels = c("Manuscript (+/-1 SD)", sprintf("Denser grid (+/-%.2f SD)", half_range))) +
  scale_colour_manual(values = c("#355B83", "#8C503A", "#6D4E85", "#267163")) +
  labs(colour = "Management category", shape = "Prediction grid",
       title = "A  Joint support across 60 camera stations",
       subtitle = "Numbers identify sampling polygons. Shaded area is the convex hull.") +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom", legend.box = "vertical")
p2 <- background() +
  geom_point(data = observed, aes(wolf_z, jackal_z, size = per_100_camera_days),
             shape = 21, fill = "#247269", colour = "#134E47", alpha = 0.65) +
  geom_point(data = wide, aes(wolf_z, jackal_z), shape = 4, size = 2.5) +
  facet_wrap(~ demographic_class, nrow = 1) +
  scale_size_continuous(range = c(0.7, 5), breaks = c(0, 25, 100, 250)) +
  labs(size = "Counts per 100 camera-days", title = "B  Observed gazelle count rates",
       subtitle = "Count histories use maximum simultaneous counts per independent detection.") +
  theme(legend.position = "bottom")
save_figure(p1 / p2 + plot_layout(heights = c(1.4, 1)), "spatial_joint_support", 9, 9)
