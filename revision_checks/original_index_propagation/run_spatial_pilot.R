# Full original MCMC settings, on two prespecified profiles per class.
source("revision_checks/original_index_propagation/spatial_model.R")
n_workers <- workers_from_cli(6L)
dd <- read_audit("draw_diagnostics")
targets <- quantile(dd$rms_displacement, c(.5, .9))
ids <- vapply(targets, function(t) dd$draw[which.min(abs(dd$rms_displacement - t))], integer(1))
stopifnot(length(unique(ids)) == 2L)
f <- read_spatial_fits()
fixed <- rbindlist(lapply(names(f), function(key) nmix_summary(f[[key]], key, 0L)))
save_table(fixed, "nmix_fixed_index")
jobs <- lapply(names(f), function(key) lapply(unname(ids), function(i) list(key = key, draw = i)))
jobs <- unlist(jobs, recursive = FALSE)
cache <- vapply(jobs, function(j) file.path(out_dir, sprintf("nmix_%s_draw%03d.rds", j$key, j$draw)), character(1))
res <- vector("list", length(jobs))
cached <- file.exists(cache)
if (any(cached)) res[cached] <- lapply(cache[cached], function(f) readRDS(f)$summary)
if (any(!cached)) {
  message("Spatial pilot: draws ", paste(ids, collapse = ", "), "; ", sum(!cached), " new full-chain fits")
  res[!cached] <- run_jobs(jobs[!cached], "fit_nmix_draw", "revision_checks/original_index_propagation/spatial_model.R", n_workers)
}
for (job in jobs) {
  a <- readRDS(file.path(out_dir, sprintf("nmix_%s_draw%03d.rds", job$key, job$draw)))$invariant_design
  ref_fit <- f[[job$key]]
  stopifnot(identical(a, list(y = ref_fit$y, X_det = ref_fit$X.p, offset = ref_fit$offset,
                             X_re = ref_fit$X.re, X_det_re = ref_fit$X.p.re)))
}
result <- rbindlist(res)
result[, perturbation := ifelse(draw == ids[1], "Median RMS", "90th percentile RMS")]
result <- merge(result, dd[, .(draw, rms_displacement)], by = "draw")
save_table(result, "nmix_pilot")
print(result[focal_interaction == TRUE, .(key, draw, perturbation, median, lower, upper, Rhat, ESS, elapsed_seconds)])
