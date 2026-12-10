source("revision_checks/common.R")
out_dir <- "revision_checks/round2"
stopifnot(dir.exists(out_dir))

adult_keys <- c("female", "male")
q95 <- qnorm(.975)
index_labels <- c(archived = "Archived empirical Bayes",
                  count_rate = "Recorded count rate",
                  day_frequency = "Detection-day frequency")

adult_data <- function(key) {
  x <- readRDS(paste0("gazelle_", key, "_spNMix_data.rds"))
  stopifnot(isTRUE(all.equal(unname(x$y), read_history(key), check.attributes = FALSE)),
            identical(is.na(as.vector(t(x$y))), is.na(obs$Days.Operational)))
  x
}

fit_glmm <- function(formula, data, family) {
  flags <- character()
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(formula, data = data, family = family, na.action = na.fail),
    warning = function(w) {
      flags <<- c(flags, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  fixed_gradient <- max(abs(fit$sdr$gradient.fixed))
  diagnostics <- data.table(
    observations = nobs(fit), convergence = fit$fit$convergence,
    hessian_pd = fit$sdr$pdHess, max_fixed_gradient = fixed_gradient,
    aic = AIC(fit), optimizer_message = fit$fit$message, warnings = paste(flags, collapse = " | "),
    numerical_fit_ok = fit$fit$convergence == 0L && isTRUE(fit$sdr$pdHess) &&
      is.finite(fixed_gradient) && fixed_gradient < .01
  )
  list(fit = fit, diagnostics = diagnostics)
}

joint_support <- function(wolf, jackal, polygon, prediction) {
  xy <- cbind(wolf, jackal)
  hull <- xy[chull(xy), , drop = FALSE]
  shifted <- hull[c(seq_len(nrow(hull))[-1], 1), , drop = FALSE]
  edges <- shifted - hull
  rbindlist(lapply(seq_len(nrow(prediction)), function(i) {
    point <- c(prediction$wolf_z[i], prediction$jackal_z[i])
    diff_x <- point[1] - hull[, 1]
    diff_y <- point[2] - hull[, 2]
    side <- edges[, 1] * diff_y - edges[, 2] * diff_x
    distances <- sqrt((wolf - point[1])^2 + (jackal - point[2])^2)
    near <- distances <= .5 + 1e-10
    cbind(prediction[i], data.table(
      inside_hull = all(side >= -1e-10) || all(side <= 1e-10),
      nearby_stations = sum(near), nearby_polygons = uniqueN(polygon[near]),
      nearest_distance = min(distances)))
  }))
}

corners <- function(a) data.table(
  corner = c("Low / low", "Low / high", "High / low", "High / high"),
  wolf_z = c(-a, -a, a, a), jackal_z = c(-a, a, -a, a))
