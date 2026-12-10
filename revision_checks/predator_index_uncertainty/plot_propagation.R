source("revision_checks/common.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
out_dir <- "revision_checks/predator_index_uncertainty"
read <- function(name) read_table(file.path(out_dir, paste0(name, ".csv")))
a <- read("spatial_fixed_index_sensitivity")[term == "wolf_z:jackal_z" & index %in% c("archived", "hour")]
b <- read("spatial_propagated_intervals")[term == "wolf_z:jackal_z"]
labels <- c("Archived indices (fixed)", "Encounter hours (fixed)", "Encounter hours (weekly)",
            "Encounter hours (two-week blocks)")
points <- rbind(a[, .(key, label = ifelse(index == "archived", labels[1], labels[2]), estimate, lower, upper)],
  b[, .(key, label = ifelse(block_days == 7L, labels[3], labels[4]), estimate = median,
        lower = combined_lo, upper = combined_hi)])
points[, `:=`(class = factor(class_names[key], levels = class_names),
              label = factor(label, levels = rev(labels)))]
save_table(points, "reviewer_spatial_interactions")
sty <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
  panel.grid.major.y = element_blank(), plot.title.position = "plot")
p1 <- ggplot(points, aes(estimate, label, colour = label)) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = 3) +
  geom_segment(aes(x = lower, xend = upper, yend = label), linewidth = .65) + geom_point(size = 2.7) +
  facet_wrap(~class) + scale_colour_manual(values = c("#845520", "#3B6F66", "#3B6F66", "#344E74"), guide = "none") +
  labs(title = "A   Spatial wolf x jackal interaction", x = "Log encounter-rate interaction (95% intervals)",
       subtitle = "Fixed-index Wald intervals versus intervals combining index and outcome uncertainty", y = NULL) + sty
fixed <- read("juvenile_diel_fixed_curves")
fixed <- fixed[(index == "archived" & rho == 0) | (index == "hour" & rho == .4)]
weekly <- read("juvenile_diel_weekly_intervals")
curves <- rbind(fixed[, .(hour, label = ifelse(index == "archived", "Archived (rho = 0)",
  "Encounter hours, fixed (rho = 0.4)"), estimate, lower = estimate - qnorm(.975) * se,
  upper = estimate + qnorm(.975) * se)], weekly[, .(hour, label = "Encounter hours, weekly (rho = 0.4)",
  estimate = mean, lower = combined_pointwise_lo, upper = combined_pointwise_hi)])
curves[, label := factor(label, levels = c("Archived (rho = 0)", "Encounter hours, fixed (rho = 0.4)",
                                         "Encounter hours, weekly (rho = 0.4)"))]
p2 <- ggplot(curves, aes(hour, estimate)) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#5A7D94", alpha = .22) +
  geom_line(colour = "#344E74", linewidth = .75) + facet_wrap(~label) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(title = "B   Juvenile time-varying interaction", x = "Apparent solar hour",
       subtitle = "Centered smooth per one standardized interaction unit, with 95% pointwise intervals",
       y = "Centered log-odds effect") + sty
save_figure(p1 / p2, "predator_index_uncertainty_sensitivity", 9.5, 6.8)

# Do not turn a failed numerical approximation for a nearly zero smooth into
# a significant P value. Keep the raw diagnostic for traceability.
diagnostics <- read("juvenile_diel_weekly_refit_diagnostics")
diagnostics[, approximate_p_valid := is.finite(p) & between(p, 0, 1)]
save_table(diagnostics, "juvenile_diel_weekly_refit_diagnostics")
