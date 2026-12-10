source("revision_checks/round3/common.R")
library(ggplot2)
out_dir <- task("temporal")
p <- rbindlist(lapply(c("0", "0.4", "0.7"), function(x) fread(file.path(out_dir,
                                                     paste0("baseline_curves_rho", x, ".csv")))))
p[, rho := factor(rho, levels = c(0,.4,.7), labels = c("Archived (0)", "Working AR (0.4)", "Working AR (0.7)"))]
fig <- ggplot(p, aes(Time, estimate, ymin = lower, ymax = upper, color = rho, fill = rho)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray55") +
  geom_ribbon(alpha = .11, color = NA) + geom_line(linewidth = .65) +
  facet_wrap(~contrast, nrow = 1) + theme_bw(base_size = 10) +
  scale_x_continuous(breaks = seq(0,24,6)) +
  labs(x = "Apparent solar hour", y = "Difference in centered logit", color = NULL, fill = NULL)
save_figure(fig + theme(legend.position = "bottom"), "baseline_AR_contrasts", 9, 4)
