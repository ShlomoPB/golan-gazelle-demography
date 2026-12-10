source("revision_checks/round3/convergence/model.R")
out_dir <- task("spatial")
adults <- c("female", "male")
spatial_files <- file.path(out_dir, paste0("spNMix_diagnostics_", adults, ".csv"))
hashes <- input_hashes(c(spatial_fit_file, spatial_files))
archive <- read_spatial_fits()
d <- rbindlist(lapply(seq_along(adults), function(i) {
  k <- adults[i]
  nm <- fread(spatial_files[i])
  stopifnot(all(is.finite(nm$rhat)), all(is.finite(nm$ess_bulk)))
  x <- draw_matrix(archive[[k]], latent = FALSE)
  terms <- paste0("state:", spatial_terms)
  ref <- t(apply(x[, terms, drop = FALSE], 2, function(y) c(mean(y), quantile(y, c(.025, .975)))))
  q <- nm[match(terms, variable), .(class, variable, mean, lower, upper, rhat, ess_bulk, seconds)]
  stopifnot(identical(q$variable, terms))
  q[, `:=`(archived_mean = ref[, 1L], archived_lower = ref[, 2L], archived_upper = ref[, 3L],
            max_Rhat = max(nm$rhat), min_bulk_ESS = min(nm$ess_bulk),
            max_Rhat_parameter = nm$variable[which.max(nm$rhat)],
            pass_105 = all(nm$rhat <= 1.05 & nm$ess_bulk >= 400),
            pass_101 = all(nm$rhat <= 1.01 & nm$ess_bulk >= 400))]
  q
}))
save_table(d, "spatial_nmix_slope_comparison")
finish(out_dir, hashes, "_spNMix_comparison")
