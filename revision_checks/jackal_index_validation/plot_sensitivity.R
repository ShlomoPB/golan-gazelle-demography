source("revision_checks/round2/common.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
out_dir <- "revision_checks/jackal_index_validation"
read <- function(name) read_table(file.path(out_dir, paste0(name, ".csv")))
labels <- c(index_labels, station_only = "Station encounter model",
            camera_standardized = "Camera-standardized", habitat_adjusted = "With habitat covariates")
spatial <- read("adult_spatial_sensitivity")
spatial[, label := factor(labels[index], levels = rev(unname(labels)))]
spatial[, source := ifelse(index == "archived", "Archived", "Alternative")]
colors <- c(Archived = "#36577C", Alternative = "#147C6F")
theme <- theme_bw(base_size = 10.5) + theme(panel.grid.minor = element_blank(),
  panel.grid.major.y = element_blank(), legend.position = "bottom", plot.title.position = "plot")
adult <- ggplot(spatial, aes(ratio_of_ratios, label, colour = source)) +
  geom_vline(xintercept = 1, linetype = 3, colour = "grey55") +
  geom_segment(aes(x = ratio_lower_95, xend = ratio_upper_95, yend = label), linewidth = .55) +
  geom_point(size = 2.5) + facet_wrap(~demographic_class, nrow = 1) +
  scale_x_log10(breaks = c(.8, 1, 1.25, 1.5, 2)) + scale_colour_manual(values = colors, guide = "none") +
  labs(title = "A   Adult spatial association", y = NULL, x = "Ratio of encounter-rate ratios (95% Wald CI)",
       subtitle = "Same supported grid: wolf and jackal indices at +/-0.45 SD") + theme

curves <- read("juvenile_diel_interaction_curves")[
  (index == "archived" & rho %in% c(0, .4)) | (index == "camera_standardized" & rho == 0)]
curves[, label := factor(fcase(index == "camera_standardized", "Camera-standardized (rho = 0)",
  rho == .4, "Archived (rho = 0.4)", default = "Archived (rho = 0)"),
  levels = c("Archived (rho = 0)", "Archived (rho = 0.4)", "Camera-standardized (rho = 0)"))]
curves[, source := ifelse(index == "archived", "Archived", "Alternative")]
juvenile <- ggplot(curves, aes(time, log_odds_interaction_centered, colour = source, fill = source)) +
  geom_hline(yintercept = 0, linetype = 3, colour = "grey55") +
  geom_ribbon(aes(ymin = simultaneous_lower_95, ymax = simultaneous_upper_95), alpha = .14, colour = NA) +
  geom_line(linewidth = .75) + facet_wrap(~label, nrow = 1) +
  scale_x_continuous(breaks = seq(0, 24, 4), expand = expansion(mult = .015)) +
  scale_colour_manual(values = colors, guide = "none") + scale_fill_manual(values = colors, guide = "none") +
  labs(title = "B   Juvenile diel interaction", x = "Apparent solar hour", y = "Centered log-odds contrast",
       subtitle = "Time-varying component, with conditional 95% simultaneous bands") + theme
save_figure(adult / juvenile, "jackal_index_sensitivity", 9, 6.4)
