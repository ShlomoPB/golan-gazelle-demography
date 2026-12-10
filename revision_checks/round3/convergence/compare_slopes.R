source("revision_checks/round3/convergence/model.R")

primary <- "publication_unmarked_sensitivity_coefficients.csv"
hashes <- input_hashes(primary)
ml <- fread(primary)[, .(key = tolower(species), ml_term = term,
                         mean = estimate, lower = conf_low, upper = conf_high)]
term_map <- setNames(paste0("state:", spatial_terms), c("wolf_z", "jackal_z", "wolf_z:jackal_z"))
ml[, variable := unname(term_map[ml_term])]
ml <- ml[!is.na(variable)]
stopifnot(nrow(ml) == 9L, !anyDuplicated(ml[, .(key, variable)]))
ref <- fread(file.path(out_dir, "focal_slopes.csv"))
q <- rbind(ref[, .(variant, key, variable, mean, lower, upper)],
           ml[, .(variant = "Matched ML (S4)", key, variable, mean, lower, upper)])
q[, excludes_zero := lower > 0 | upper < 0]
q <- merge(q, q[variant == "Matched ML (S4)", .(key, variable, ml_mean = mean,
               ml_excludes_zero = excludes_zero)], by = c("key", "variable"))
q[, agrees_with_ml_sign_and_support := sign(mean) == sign(ml_mean) & excludes_zero == ml_excludes_zero]
save_table(q, "slope_comparison_including_ml")

ix <- q[variable == paste0("state:", spatial_terms[3L])]
ix[, class := factor(class_names[key], levels = unname(class_names))]
model_labels <- c(Archived = "Archived NB (poor mixing)", V1 = "V1 NB (poor mixing)",
                  V2 = "V2 Poisson (poor fit)", `Matched ML (S4)` = "Matched ML (Table S4)")
ix[, model := factor(model_labels[variant], levels = rev(unname(model_labels)))]
p <- ggplot(ix, aes(mean, model, xmin = lower, xmax = upper, color = model)) +
  geom_vline(xintercept = 0, linewidth = .35, linetype = "dashed", color = "grey45") +
  geom_pointrange(linewidth = .45) + facet_wrap(~class, nrow = 1) +
  scale_color_manual(values = setNames(c("#174560", "#477e8e", "#b15a32", "#42454a"), model_labels)) +
  labs(x = "Wolf x jackal coefficient (log scale)", y = NULL,
       subtitle = "95% credible intervals for Bayesian fits; 95% confidence intervals for maximum likelihood") +
  theme_bw(base_size = 10) + theme(legend.position = "none", panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), strip.background = element_rect(fill = "grey93"))
save_figure(p, "interaction_interval_comparison", 9, 3.1)
finish(out_dir, hashes, "_ml_comparison")
