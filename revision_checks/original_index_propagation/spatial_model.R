source("revision_checks/original_index_propagation/common.R")
nmix_abund <- ~ Null.Wolf.Abundance.z * null.jackal.abundance.z
nmix_det <- ~ log_days_operational.z + cattle_sightings.z

nmix_summary <- function(fit, key, draw, warnings = "") {
  b <- as.matrix(fit$beta.samples)
  j <- match(spatial_terms, colnames(b))
  a <- as.matrix(fit$alpha.samples)
  stopifnot(!anyNA(j), fit$n.chains == 3L, fit$n.burn == 5000L, fit$n.thin == 10L, nrow(b) == 13500L)
  v <- cbind(b, a, kappa = as.numeric(fit$kappa.samples))
  r <- c(fit$rhat$beta, fit$rhat$alpha, fit$rhat$kappa)
  ess <- unname(c(fit$ESS$beta, fit$ESS$alpha, fit$ESS$kappa))
  stopifnot(length(r) == ncol(v), length(ess) == ncol(v))
  q <- t(apply(v, 2, quantile, probs = c(.025, .5, .975)))
  data.table(draw, key, component = rep(c("State", "Detection", "Dispersion"), c(ncol(b), ncol(a), 1L)),
             term = colnames(v), lower = q[, 1], median = q[, 2], upper = q[, 3],
             mean = colMeans(v), conditional_sd = apply(v, 2, sd), Rhat = r, ESS = ess,
             focal_interaction = seq_len(ncol(v)) == j[3], adequate_mixing = r < 1.05 & ess >= 400,
             elapsed_seconds = unname(fit$run.time["elapsed"]), cpu_seconds = unname(sum(fit$run.time[1:2])),
             draws_retained = nrow(v), warnings)
}

fit_nmix_draw <- function(job) {
  key <- job$key
  i <- job$draw
  d <- readRDS(paste0("gazelle_", key, "_spNMix_data.rds"))
  z <- profile(i)
  cam <- match(as.integer(rownames(d$abund.covs)), z$camera)
  stopifnot(identical(cam, 1:60),
            isTRUE(all.equal(unname(d$y), read_history(key), check.attributes = FALSE)),
            max(abs(d$abund.covs$Null.Wolf.Abundance.z - archived$wolf_z)) < 1e-12,
            max(abs(d$abund.covs$null.jackal.abundance.z - archived$jackal_z)) < 1e-12,
            identical(is.na(as.vector(t(d$y))), is.na(obs$Days.Operational)))
  d$abund.covs$Null.Wolf.Abundance.z <- z$wolf_z[cam]
  d$abund.covs$null.jackal.abundance.z <- z$jackal_z[cam]
  N <- apply(d$y, 1, max, na.rm = TRUE)
  N[!is.finite(N)] <- 0
  warnings <- character()
  set.seed(20260623)
  fit <- withCallingHandlers(spAbundance::NMix(nmix_abund, nmix_det, d,
    inits = list(alpha = 0, beta = 0, N = N, kappa = 1),
    priors = list(beta.normal = list(mean = rep(0, 4), var = rep(100, 4)),
                  alpha.normal = list(mean = rep(0, 3), var = rep(2.72, 3)), kappa.unif = c(0, 10)),
    tuning = list(beta = 0.1, alpha = 0.1, kappa = 0.5),
    n.batch = 2000L, batch.length = 25L, n.burn = 5000L, n.thin = 10L, n.chains = 3L,
    family = "NB", n.omp.threads = 1L, verbose = FALSE), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(isTRUE(all.equal(fit$X, model.matrix(nmix_abund, d$abund.covs), check.attributes = FALSE)))
  result <- nmix_summary(fit, key, i, paste(unique(warnings), collapse = " | "))
  compare <- list(y = fit$y, X_det = fit$X.p, offset = fit$offset, X_re = fit$X.re, X_det_re = fit$X.p.re)
  saveRDS(list(summary = result, invariant_design = compare, conditional_draws = cbind(
    as.matrix(fit$beta.samples), as.matrix(fit$alpha.samples), kappa = as.numeric(fit$kappa.samples))),
    file.path(out_dir, sprintf("nmix_%s_draw%03d.rds", key, i)))
  result
}
