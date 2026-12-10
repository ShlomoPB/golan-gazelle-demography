source("revision_checks/original_index_propagation/diel_model.R")
n_workers <- workers_from_cli(6L)
fixed <- gam_summary(list(fit = saved_gam, warnings = character()), diel, 0L)
replay <- fit_diel_draw(0L)
stopifnot(replay$summary$structure_ok, abs(fixed$summary$raw_P - replay$summary$raw_P) < 1e-8,
          max(abs(fixed$curve$estimate - replay$curve$estimate)) < 1e-6)
fixed$summary[, verified_fixed_refit_seconds := replay$summary$elapsed_seconds]
save_table(fixed$summary, "diel_fixed_index")
message("Juvenile GAM: ", length(draw_ids), " conditional predator profiles")
res <- run_jobs(as.list(draw_ids), "fit_diel_draw", "revision_checks/original_index_propagation/diel_model.R", n_workers)
a <- rbindlist(lapply(res, `[[`, "summary"), fill = TRUE)
save_table(a, "diel_refits")
save_table(rbindlist(c(list(fixed$curve), lapply(res, `[[`, "curve"))), "diel_interaction_curves")
print(a[, .(attempted = .N, usable = sum(structure_ok), strict = sum(strict_ok),
           median_RMS = median(RMS, na.rm = TRUE), p_lt_05 = sum(valid_P < .05, na.rm = TRUE))])
