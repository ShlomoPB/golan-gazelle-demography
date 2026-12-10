source("revision_checks/round2/common.R")

read_output <- function(name) read_table(file.path(out_dir, paste0(name, ".csv")))
spatial <- read_output("spatial_glmm_diagnostics")[, .(
  analysis = "Adult encounter counts", demographic_class, specification = index, observations,
  cameras, polygons, convergence, hessian_pd, max_fixed_gradient, aic, optimizer_message, warnings,
  numerical_fit_ok, interpretable = numerical_fit_ok)]
classification <- read_output("classification_diagnostics")[, .(
  analysis = "Classification", demographic_class = outcome, specification = configuration,
  observations, cameras, polygons, convergence, hessian_pd, max_fixed_gradient, aic,
  optimizer_message, warnings, numerical_fit_ok, interpretable = numerical_fit_ok)]
nmixture <- read_output("nmixture_stability")[source == "Round 2 refit", .(
  analysis = "Adult habitat-adjusted N-mixture", demographic_class, specification = paste0("K=", K),
  observations = 344L, cameras = 60L, polygons = 12L, convergence, hessian_pd, min_hessian_eigenvalue,
  max_fixed_gradient, aic, optimizer_message, warnings, max_state_tail_above_K, function_evaluations,
  numerical_fit_ok = convergence == 0L & hessian_pd & max_fixed_gradient < .01, interpretable)]
diagnostics <- rbindlist(list(spatial, classification, nmixture), fill = TRUE)
stopifnot(nrow(spatial) == 6L, nrow(nmixture) == 2L)
save_table(diagnostics, "model_diagnostics")
