# Run separately at rho 0 (archive read only), 0.4 and 0.7.
suppressPackageStartupMessages({library(dplyr); library(readr); library(mgcv); library(mvtnorm)})
source("revision_checks/round3/common.R")
out <- task("temporal")
arg <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arg) == 1L, arg %in% c("0", "0.4", "0.7"))
rho <- as.numeric(arg)
suffix <- paste0("_rho", rho)
joint <- new.env()
take("calibrate_joint_demographic_diel_GAM.R", c("cfg", "class_levels", "effect_variables", "contrast_pairs",
  "prepare_data", "add_site_shape_factors", "site_shape_terms", "predator_terms", "build_formula",
  "newdata_grid", "population_exclusions"), joint)
take("revision_checks/final_temporal_audit/common.R", c("curve_band", "same_design", "fit_diag"), globalenv())
legacy <- "joint_demographic_penalty_calibrated_outputs/checkpoints/penalty_calibrated_primary.rds"
old_j <- paste0("definitive_hierarchical_diel_checkpoints_apparent_primary/",
                "apparent_primary__final_fREML__Juvenile__E.rds")
reference <- "revision_checks/final_temporal_audit/joint_archived_baseline_contrasts.csv"
prior_ar <- "revision_checks/jackal_index_validation/test_gazelle_sensitivity.R"
daylight <- "joint_demographic_hierarchical_diel_outputs/astronomical_daylight_weighting.csv"
hashes <- input_hashes(c(joint$cfg$input, legacy, old_j, reference, prior_ar, daylight,
                       "calibrate_joint_demographic_diel_GAM.R", "revision_checks/final_temporal_audit/common.R"))
d <- joint$prepare_data()
g <- interaction(d$demographic_class, d$camera_round, drop = TRUE)
d$AR_start <- d$Time_bin == 0L
stopifnot(nrow(d) == 24768L, sum(d$trials) == 431928L, sum(d$success) == 4066L,
          sum(d$AR_start) == 1032L, all(vapply(split(d$Time_bin, g), function(x) identical(as.integer(x), 0:23), logical(1))),
          all(d$AR_start == !duplicated(g)))

fit_at_rho <- function(f, data, threads) bam(f, data = data, family = binomial(link = "logit"),
  method = "fREML", discrete = TRUE, select = TRUE, knots = list(Time = c(0, 24)),
  nthreads = threads, control = gam.control(trace = FALSE), rho = rho, AR.start = AR_start)
anchor <- readRDS(legacy)
stopifnot(identical(d$Time, anchor$fit$model$Time),
          all(d$success == anchor$fit$model[[1]][, 1]), all(d$failure == anchor$fit$model[[1]][, 2]),
          identical(as.character(d$camera_round_class), as.character(anchor$fit$model$camera_round_class)))
message("Joint baseline model at rho = ", rho)
m <- if (rho == 0) c(anchor, list(seconds = 0)) else capture_fit(
  fit_at_rho(joint$build_formula(joint$class_levels), d, joint$cfg$nthreads))
if (inherits(m$fit, "error")) {
  write_result(data.table(rho, error = conditionMessage(m$fit), warnings = paste(m$warnings, collapse = " | ")),
               out, paste0("fit_failure", suffix))
  stop(m$fit)
}
if (rho > 0) same_design(m$fit, anchor$fit)
rm(anchor); invisible(gc())
lag <- function(x, group) {
  if (is.null(x)) return(NA_real_)
  mean(data.table(x, group)[, .(r = suppressWarnings(cor(head(x, -1L), tail(x, -1L)))), by = group]$r, na.rm = TRUE)
}
diag <- fit_diag(m$fit, d, m$warnings)
diag[, `:=`(rho = rho, seconds = m$seconds,
            joint_working_juvenile_lag1 = lag(if (!is.null(m$fit$std.rsd))
              m$fit$std.rsd[d$response_class == "Juvenile"], d$camera_round[d$response_class == "Juvenile"]))]
write_result(diag, out, paste0("joint_diagnostics", suffix))

base <- setNames(lapply(joint$class_levels, function(cl) {
  predict(m$fit, joint$newdata_grid(d, cl, 0, 0), type = "lpmatrix",
          exclude = joint$population_exclusions(m$fit))
}), joint$class_levels)
center <- lapply(base, function(X) sweep(X, 2L, colMeans(X), "-"))
warnings <- character()
curves <- rbindlist(lapply(names(joint$contrast_pairs), function(nm) {
  p <- joint$contrast_pairs[[nm]]
  b <- withCallingHandlers(curve_band(center[[p[1]]] - center[[p[2]]], m$fit),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  cbind(data.table(rho, contrast = nm), b)
}))
write_result(data.table(rho, warning = paste(unique(warnings), collapse = " | ")), out, paste0("contrast_warnings", suffix))
tests <- curves[, .(raw_sup_P = first(global_sup_P), max_abs_difference = max(abs(estimate)),
                     any_curve_band_excludes_zero = any(lower > 0 | upper < 0)), by = .(rho, contrast)]
tests[, Holm_across_pairs := p.adjust(raw_sup_P, "holm")]
if (rho == 0) stopifnot(max(abs(tests$Holm_across_pairs - fread(reference)$Holm_across_pairs)) < 1e-10)
write_result(tests, out, paste0("baseline_contrasts", suffix))
write_result(curves, out, paste0("baseline_curves", suffix))
weights <- fread(daylight)
stopifnot(isTRUE(all.equal(weights$Time, unique(curves$Time)[-241L], tolerance = 1e-12)))
night <- 1 - weights$proportion_operational_camera_days_in_daylight
summary <- rbindlist(lapply(names(base), function(cl) {
  prob <- plogis(drop(base[[cl]] %*% coef(m$fit)))[seq_len(nrow(weights))]
  data.table(rho, demographic_class = cl, peak_solar_hour = weights$Time[which.max(prob)],
             fitted_night_fraction = sum(prob * night) / sum(prob))
}))
write_result(summary, out, paste0("baseline_timing", suffix))
if (rho != 0) saveRDS(m, file.path(out, paste0("joint_fit", suffix, ".rds")))
rm(m, base, center); invisible(gc())

j0 <- readRDS(old_j)
j <- as.data.table(d)[response_class == "Juvenile"]
for (v in c("camera_id", "camera_round", "round_factor")) set(j, j = v, value = factor(j[[v]], levels = levels(j0$model[[v]])))
stopifnot(identical(j$Time, j0$model$Time))
f <- if (rho == 0) list(fit = j0, warnings = character(), seconds = 0) else capture_fit(fit_at_rho(formula(j0), j, 1L))
if (inherits(f$fit, "error")) stop(f$fit)
if (rho > 0) {
  same_design(f$fit, j0)
  saveRDS(f, file.path(out, paste0("juvenile_fit", suffix, ".rds")))
}
row <- data.table(rho, pearson_lag1 = lag(residuals(f$fit, type = "pearson"), j$camera_round),
  working_lag1 = lag(f$fit$std.rsd, j$camera_round), warnings = paste(f$warnings, collapse = " | "))
write_result(row, out, paste0("juvenile_residuals", suffix))
finish(out, hashes, suffix)
print(tests)
print(row)
