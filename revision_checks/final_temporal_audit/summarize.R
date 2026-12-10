source("revision_checks/final_temporal_audit/common.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
variants <- names(indices)
collect <- function(prefix, suffix, optional = FALSE) {
  rbindlist(lapply(variants, function(i) {
    file <- file.path(audit_dir, paste(prefix, i, paste0(suffix, ".csv"), sep = "_"))
    if (optional && !file.exists(file)) return(NULL)
    ans <- fread(file)
    if (!"index" %in% names(ans)) ans[, index := i]
    ans
  }), fill = TRUE)
}

omnibus <- collect("joint", "omnibus")
pairs <- collect("joint", "pairwise", optional = TRUE)
baseline <- collect("joint", "baseline_contrasts")
jd <- collect("joint", "diagnostics")
pa <- collect("pooled", "aic")
pt <- collect("pooled", "terms")
pd <- collect("pooled", "diagnostics")
juv <- load_csv("juvenile_refit_comparison")
loo <- load_csv("juvenile_leave_polygon_out")
curves <- collect("joint", "difference_curves")
class_curves <- collect("joint", "class_curves")
stopifnot(nrow(omnibus) == 9L, nrow(baseline) == 9L, nrow(pa) == 15L, nrow(juv) == 9L, nrow(loo) == 12L,
          all(juv$response_and_effort_identical), all(juv$smooth_specification_identical),
          all(jd$rows == 24768L), all(pd$positive == 3857L), nrow(curves) == 4338L)
save_csv(omnibus, "joint_omnibus_comparison")
if (nrow(pairs)) save_csv(pairs, "joint_pairwise_comparison")
save_csv(omnibus[, .(index, predator_effect, raw_P, holm_P,
  raw_gate_pass = !is.na(valid_P) & valid_P < .05, Holm_gate_pass = !is.na(holm_P) & holm_P < .05)],
  "joint_pairwise_gates")
save_csv(baseline, "baseline_demographic_comparison")
save_csv(pa, "pooled_selection_comparison")
save_csv(pt, "pooled_smooth_comparison")
save_csv(jd, "joint_numerical_comparison")
save_csv(curves[, .(max_absolute_difference = max(abs(estimate)),
                   any_simultaneous_band_excludes_zero = any(lower > 0 | upper < 0)),
                by = .(index, component, contrast)], "joint_curve_contrast_summary")
save_csv(class_curves[component == "Baseline diel shape at mean indices", .(
  fitted_peak_hour = Time[which.max(estimate)], peak_to_trough = diff(range(estimate))),
  by = .(index, demographic_class)], "baseline_shape_descriptives")

# A polygon summary of the existing ranks, not a new predator index.
ranks <- load_csv("juvenile_camera_ranks")
pg <- ranks[, .(positive_cameras = .N, positive_cells = sum(cells),
                median_archived_rank = median(archived_positive_rank), median_hour_rank = median(hour_positive_rank)),
            by = polygon]
pg[, `:=`(archived_polygon_order = rank(median_archived_rank), hour_polygon_order = rank(median_hour_rank))]
pg[, polygon_order_change := hour_polygon_order - archived_polygon_order]
save_csv(pg[order(-abs(polygon_order_change))], "juvenile_positive_polygon_order")

robust <- rbindlist(lapply(variants, function(i) {
  check <- list.files(audit_dir, pattern = paste0("^joint_", i, "_sensitivity_(k8|k16|sun|camera|independent|sun_camera)[.]csv$"), full.names = TRUE)
  main <- copy(omnibus[index == i])
  main[, specification := "primary"]
  if (i == "archived") {
    raw <- fread("joint_demographic_penalty_calibrated_outputs/penalty_calibrated_sensitivity_tests.csv")
    s <- raw[specification != "Primary apparent solar", .(index = i, specification,
      predator_effect = "Wolf x jackal x time", raw_P, valid_P = clean_p(raw_P))]
  } else {
    s <- rbindlist(lapply(check, function(path) fread(path)[, .(index, specification = scope, predator_effect, raw_P, valid_P)]))
  }
  rbind(main[, .(index, specification, predator_effect, raw_P, valid_P)], s, fill = TRUE)
}))
save_csv(robust[, .(tested = sum(!is.na(valid_P)), nominal_support = sum(valid_P < .05, na.rm = TRUE),
                    robust_all_seven = .N == 7L && all(!is.na(valid_P) & valid_P < .05)),
                by = .(index, predator_effect)], "joint_robustness_comparison")

pstats <- rbind(
  juv[effect == "interaction", .(index, check = "Juvenile wolf x jackal x time", p = valid_P)],
  omnibus[predator_effect == "Wolf x jackal x time", .(index, check = "Joint demographic interaction (Holm)", p = holm_P)],
  pt[candidate == "E" & effect == "interaction", .(index, check = "Pooled full-model interaction", p = valid_P)],
  pt[selected == TRUE & effect == "wolf", .(index, check = "Pooled selected wolf x time", p = valid_P)])
labs <- c(archived = "Archived indices", hour_jackal = "Encounter-hour jackal", hour_both = "Both encounter-hour indices")
palette <- c("Archived indices" = "#315B7B", "Encounter-hour jackal" = "#AF5F32", "Both encounter-hour indices" = "#21796C")
checks <- rev(unique(pstats$check))
pstats[, `:=`(label = factor(labs[index], levels = labs), check = factor(check, levels = checks))]
styled <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
  panel.grid.major.y = element_blank(), legend.position = "bottom")
a <- ggplot(pstats[!is.na(p)], aes(-log10(pmax(p, 1e-7)), check, colour = label)) +
  geom_vline(xintercept = -log10(.05), colour = "grey50", linetype = 3) +
  geom_point(position = position_dodge(width = .5), size = 2.5) +
  scale_colour_manual(values = palette) +
  labs(title = "A   Tests across predator indices", x = "-log10(P)", y = NULL, colour = NULL,
       subtitle = "Dotted line: P = 0.05. No point: term not retained. Tests are nominal unless marked Holm.") + styled
c <- curves[component == "Wolf x jackal x time" & contrast != "Adult female - Adult male"]
c[, label := factor(labs[index], levels = labs)]
b <- ggplot(c, aes(Time, estimate, colour = label, fill = label)) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = .16) +
  geom_line(linewidth = .65) + facet_grid(contrast ~ label) +
  scale_colour_manual(values = palette, guide = "none") + scale_fill_manual(values = palette, guide = "none") +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  labs(title = "B   Direct juvenile-adult differences in the joint model",
       subtitle = "Centered logit interaction curves, with 95% simultaneous bands per curve",
       x = "Apparent solar hour", y = "Difference in temporal interaction") + styled
ggsave(file.path(audit_dir, "temporal_index_comparison.pdf"), a / b + plot_layout(heights = c(1, 1.35)),
       width = 9.5, height = 7.4, device = grDevices::cairo_pdf)
ggsave(file.path(audit_dir, "temporal_index_comparison.png"), a / b + plot_layout(heights = c(1, 1.35)),
       width = 9.5, height = 7.4, dpi = 300, bg = "white")
cat("Verified the 3 joint primary fits, 15 pooled candidates, and 12 polygon exclusions.\n")
