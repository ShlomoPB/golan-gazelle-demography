source("revision_checks/original_index_propagation/encounter_model.R")
n_workers <- workers_from_cli(6L)
fixed <- fit_encounter_draw(0L)
old <- read_table("revision_checks/predator_index_uncertainty/spatial_fixed_index_sensitivity.csv")[index == "archived"]
check <- merge(fixed, old, by = c("key", "term"))
stopifnot(nrow(check) == 9L, max(abs(check$estimate.x - check$estimate.y)) < 1e-6,
          max(abs(check$se.x - check$se.y)) < 1e-6, all(fixed$numerical_fit_ok))
save_table(fixed, "encounter_fixed_index")
message("Matched encounter models: ", length(draw_ids), " draws x 3 classes")
res <- rbindlist(run_jobs(as.list(draw_ids), "fit_encounter_draw",
                         "revision_checks/original_index_propagation/encounter_model.R", n_workers), fill = TRUE)
save_table(res, "encounter_refits")
print(res[term == "wolf_z:jackal_z", .(usable = sum(numerical_fit_ok), median = median(estimate),
                                     supported_positive = sum(numerical_fit_ok & lower > 0)), by = key])
