source("revision_checks/original_index_propagation/common.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

central <- function(x, p = c(.025, .5, .975)) as.numeric(quantile(x, p))
# Normal mixtures describe index-profile variation plus conditional fit uncertainty.
# They are not calibrated joint intervals.
mix <- function(b, s) {
  stopifnot(all(is.finite(c(b, s))), all(s >= 0))
  if (all(s == 0)) return(central(b))
  cdf <- function(x) mean(ifelse(s > 0, pnorm(x, b, pmax(s, .Machine$double.xmin)), x >= b))
  lo <- min(b - 12 * s) - 1e-8
  hi <- max(b + 12 * s) + 1e-8
  vapply(c(.025, .5, .975), function(p) uniroot(function(x) cdf(x) - p, c(lo, hi), tol = 1e-9)$root, numeric(1))
}
attempts <- read_audit("encounter_refits")
fixed <- read_audit("encounter_fixed_index")[term == "wolf_z:jackal_z"]
e <- attempts[term == "wolf_z:jackal_z" & numerical_fit_ok == TRUE & is.finite(se)]
e <- merge(e, fixed[, .(key, archived_estimate = estimate)], by = "key")
an <- e[, {
  q <- central(estimate)
  m <- mix(estimate, se)
  .(valid = .N, estimate_q025 = q[1], estimate_median = q[2], estimate_q975 = q[3],
    min_estimate = min(estimate), max_estimate = max(estimate),
    between_draw_SD = sd(estimate), RMS_conditional_SE = sqrt(mean(se^2)),
    combined_q025 = m[1], combined_median = m[2], combined_q975 = m[3],
    opposite_sign = sum(estimate * archived_estimate < 0), positive_conditional_interval = sum(lower > 0),
    negative_conditional_interval = sum(upper < 0))
}, by = key]
alt <- read_table("revision_checks/predator_index_uncertainty/spatial_fixed_index_sensitivity.csv")
alt <- alt[index == "hour" & term == "wolf_z:jackal_z", .(key, both_hours_fixed = estimate,
                                                          hours_lower = lower, hours_upper = upper)]
an <- merge(merge(an, fixed[, .(key, fixed_estimate = estimate, fixed_lower = lower, fixed_upper = upper)],
                  by = "key"), alt, by = "key")
an[, `:=`(attempted = length(draw_ids), definition_vs_conditional_shift =
             abs(both_hours_fixed - fixed_estimate) / abs(estimate_median - fixed_estimate))]
save_table(an, "encounter_interaction_summary")

g <- read_audit("diel_refits")
g0 <- read_audit("diel_fixed_index")
dg <- rbindlist(list(g[structure_ok == TRUE][, screen := "Full rank, converged"],
                     g[strict_ok == TRUE][, screen := "Also passes original gradient/Hessian screen"]))
ds <- dg[, {
  qr <- central(RMS)
  ranges <- central(peak_to_trough)
  q <- central(projection)
  m <- mix(projection, projection_se)
  p <- central(valid_P[is.finite(valid_P)])
  max_hour <- central(peak_hour)
  min_hour <- central(trough_hour)
  .(valid = .N, tests_available = sum(is.finite(valid_P)), RMS_q025 = qr[1], RMS_median = qr[2], RMS_q975 = qr[3],
    range_q025 = ranges[1], range_median = ranges[2], range_q975 = ranges[3],
    projection_q025 = q[1], projection_median = q[2], projection_q975 = q[3],
    projection_SD = sd(projection), RMS_conditional_SE = sqrt(mean(projection_se^2)),
    projection_combined_q025 = m[1], projection_combined_median = m[2], projection_combined_q975 = m[3],
    opposite_projection = sum(projection < 0), positive_projection_interval = sum(projection_lower > 0),
    nominal_p_lt_05 = sum(valid_P < .05, na.rm = TRUE), min_p = min(valid_P, na.rm = TRUE), max_p = max(valid_P, na.rm = TRUE),
    p_q025 = p[1], p_median = p[2], p_q975 = p[3], median_shape_correlation = median(shape_correlation),
    peak_q025 = max_hour[1], peak_median = max_hour[2], peak_q975 = max_hour[3],
    trough_q025 = min_hour[1], trough_median = min_hour[2], trough_q975 = min_hour[3],
    median_lag1 = median(lag_juvenile), min_lag1 = min(lag_juvenile), max_lag1 = max(lag_juvenile))
}, by = screen]
save_table(ds, "diel_interaction_summary")

cv <- read_audit("diel_interaction_curves")
cv_summary <- cv[draw %in% g[structure_ok == TRUE, draw], {
  q <- central(estimate)
  m <- mix(estimate, conditional_se)
  .(index_q025 = q[1], index_median = q[2], index_q975 = q[3],
    combined_q025 = m[1], combined_median = m[2], combined_q975 = m[3],
    between_draw_SD = sd(estimate), RMS_conditional_SE = sqrt(mean(conditional_se^2)))
}, by = apparent_solar_hour]
save_table(merge(cv_summary, cv[draw == 0L, .(apparent_solar_hour, archived = estimate,
                  archived_lower = lower, archived_upper = upper)], by = "apparent_solar_hour"), "diel_band_summary")

disp <- read_audit("draw_diagnostics")
disp[, `:=`(top_RMS_decile = rms_displacement >= quantile(rms_displacement, .9),
             jackal_ceiling_draw = jackal_at_K > 0, second_half = draw > length(draw_ids) / 2)]
extreme <- function(a, col) rbindlist(lapply(c("top_RMS_decile", "jackal_ceiling_draw", "second_half"), function(group) {
  b <- merge(a, disp[, c("draw", group), with = FALSE], by = "draw")
  b[, .(n = .N, median = median(get(col)), min = min(get(col)), max = max(get(col)),
        nominally_supported = sum(is.finite(p) & p < .05)), by = .(key, group_value = get(group))][, check := group]
}))
de <- g[structure_ok == TRUE, .(draw, key = "juvenile GAM (RMS)", RMS, p = valid_P)]
save_table(rbind(extreme(e, "estimate"), extreme(de, "RMS")), "extreme_draw_checks")
versions <- c("unmarked", "spAbundance", "mgcv", "glmmTMB", "data.table", "dplyr", "ggplot2", "patchwork")
save_table(data.table(software = c("R", versions), version = c(as.character(getRversion()),
  vapply(versions, function(x) as.character(packageVersion(x)), character(1)))), "software_versions")

palette <- c(archived = "#283448", samples = "#197676", alternate = "#A45024")
theme_set(theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold"),
  axis.title = element_text(size = 9), plot.margin = margin(7, 8, 5, 5)))
label_class <- function(x) factor(unname(class_names[x]), levels = rev(unname(class_names)))
an[, Class := label_class(key)]
space <- ggplot(an, aes(y = Class)) +
  geom_vline(xintercept = 0, color = "grey66", linetype = "dashed") +
  geom_segment(aes(x = fixed_lower, xend = fixed_upper, yend = Class), color = palette["archived"],
               linewidth = .55, position = position_nudge(y = .20)) +
  geom_point(aes(x = fixed_estimate), color = palette["archived"], position = position_nudge(y = .20), size = 2.1) +
  geom_segment(aes(x = estimate_q025, xend = estimate_q975, yend = Class), color = palette["samples"], linewidth = 1.3) +
  geom_point(aes(x = estimate_median), color = palette["samples"], size = 2.3) +
  geom_segment(aes(x = hours_lower, xend = hours_upper, yend = Class), color = palette["alternate"],
               linewidth = .55, position = position_nudge(y = -.20)) +
  geom_point(aes(x = both_hours_fixed), color = palette["alternate"], position = position_nudge(y = -.20), size = 2.1) +
  scale_y_discrete(expand = expansion(add = .55)) +
  labs(title = "A   Spatial encounter models", subtitle = "Secondary analysis, not latent abundance",
       y = NULL, x = expression("Wolf" %*% "jackal coefficient (log rate)"),
       caption = "Top: archive, conditional 95% interval.\nMiddle: within-index point estimates, central 95%.\nBottom: both encounter-hour indices, conditional 95% interval.")

cv_alt <- read_table("revision_checks/predator_index_uncertainty/juvenile_diel_fixed_curves.csv")[index == "hour" & rho == 0]
stopifnot(nrow(cv_alt) == nrow(cv_summary))
temporal <- ggplot(cv_summary, aes(x = apparent_solar_hour)) +
  geom_hline(yintercept = 0, color = "grey66", linetype = "dashed") +
  geom_ribbon(aes(ymin = combined_q025, ymax = combined_q975), fill = palette["samples"], alpha = .12) +
  geom_ribbon(aes(ymin = index_q025, ymax = index_q975), fill = palette["samples"], alpha = .25) +
  geom_line(aes(y = index_median), color = palette["samples"], linewidth = .8) +
  geom_line(data = cv[draw == 0L], aes(y = estimate), color = palette["archived"], linewidth = .8) +
  geom_line(data = cv_alt, aes(x = hour, y = estimate), color = palette["alternate"], linewidth = .65, linetype = "dashed") +
  scale_x_continuous(breaks = seq(0, 24, 4), limits = c(0, 24)) +
  labs(title = "B   Juvenile diel interaction", subtitle = "Centered time-varying coefficient",
       x = "Apparent solar hour", y = "Log-odds per interaction unit",
       caption = "Dark: archived fit. Teal: within-index median.\nShading: central 95% of point estimates (darker) and pointwise\nmixture including conditional fit uncertainty (lighter).\nDashed orange: both encounter-hour indices.")
save_figure((space | temporal) + plot_layout(widths = c(1, 1.15)) &
              theme(plot.caption = element_text(hjust = 0, size = 8)), "index_sensitivity_comparison", 9, 4.2)

s <- read_audit("site_posterior_verification")
s[, rank := frank(archived_mean, ties.method = "first"), by = species]
s[, constrained := mass_above_K_at_same_parameters > .01]
s[, species := factor(species, levels = c("Wolf", "Jackal"))]
post <- ggplot(s, aes(rank, archived_mean)) +
  geom_linerange(aes(ymin = lower, ymax = upper, color = constrained), linewidth = .44) +
  geom_point(aes(color = constrained), size = 1.25) +
  geom_hline(data = data.frame(species = "Jackal", ceiling = 302), aes(yintercept = ceiling),
             linetype = "dashed", color = palette["alternate"], linewidth = .4) +
  facet_wrap(~species, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c(`FALSE` = unname(palette["samples"]), `TRUE` = unname(palette["alternate"])), guide = "none") +
  labs(x = "Camera rank by archived mean (low to high)", y = "Historical latent count scale",
       title = "Predator indices: fixed-parameter site distributions",
       subtitle = "Points: archived empirical-Bayes means. Lines: discrete, equal-tail 95% intervals.",
       caption = "Orange: sites with >1% conditional mass above jackal K = 302 when evaluated at the same coefficients on wider support.")
save_figure(post, "archived_index_posterior_intervals", 8.1, 3.5)

print(an[, .(key, valid, estimate_median, combined_q025, combined_q975, positive_conditional_interval)])
print(ds[, .(screen, valid, RMS_median, projection_combined_q025, projection_combined_q975, nominal_p_lt_05)])
