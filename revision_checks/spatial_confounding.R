source("revision_checks/common.R")
library(unmarked)

fits <- read_spatial_fits()
site_covs <- site[, .(wolf_z, jackal_z, open_z, human_z, polygon = factor(Polygon.Name))]
save_table(site[, .(cameras = .N, wolf_sd = sd(wolf_z), jackal_sd = sd(jackal_z),
                     open_mean = mean(open_z), human_mean = mean(human_z)),
                by = .(polygon = Polygon.Name, management = Polygon.Type)],
           "spatial_within_polygon_support")
archive <- read_table("publication_unmarked_sensitivity_coefficients.csv")
term <- "wolf_z:jackal_z"
q95 <- qnorm(.975)

count_check <- rbindlist(lapply(c("female", "male"), function(key) {
  data <- readRDS(paste0("gazelle_", key, "_spNMix_data.rds"))
  rows <- cbind(obs[, .(camera = factor(`Camera Number`), round = factor(`Round Number`),
                        effort_days = Days.Operational)],
                site_covs[rep(1:60, each = 7)],
                data.table(count = as.vector(t(data$y)),
                           cattle = as.vector(t(data$det.covs$cattle_sightings.z))))
  stopifnot(identical(is.na(rows$count), is.na(rows$effort_days)))
  warnings <- character()
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
                        offset(log(effort_days)) + (1 | polygon / camera),
                      data = rows[effort_days > 0], family = glmmTMB::nbinom2()),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  co <- summary(fit)$coefficients$cond[term, ]
  vc <- glmmTMB::VarCorr(fit)$cond
  data.table(demographic_class = class_names[[key]], rounds = nobs(fit), estimate = co[1],
             lower_95 = co[1] - q95 * co[2], upper_95 = co[1] + q95 * co[2], p = co[4],
             optimizer = fit$fit$convergence, covariance_pd = fit$sdr$pdHess,
             polygon_sd = as.numeric(attr(vc[["polygon"]], "stddev")),
             camera_sd = as.numeric(attr(vc[["camera:polygon"]], "stddev")),
             warnings = paste(unique(warnings), collapse = " | "))
}))
save_table(count_check, "spatial_polygon_encounter_rates")

baseline <- ~ effort + cattle ~ wolf_z * jackal_z
habitat <- ~ effort + cattle ~ wolf_z * jackal_z + open_z + human_z
clustered <- ~ effort + cattle ~ wolf_z * jackal_z + open_z + human_z + (1 | polygon)
specifications <- list("Original detection, baseline" = baseline,
                       "Open cover and human activity" = habitat,
                       "Open cover, human activity and polygon RE" = clustered)

fit_adult <- function(frame, formula, K, label, key, start) {
  message(class_names[[key]], " / ", label, " / K = ", K)
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    pcount(formula, frame, K = K, mixture = "NB", engine = "TMB", starts = start,
           control = list(maxit = if (identical(formula, clustered) && key == "female") 20 else 180,
                          reltol = 1e-7)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  row <- data.table(demographic_class = class_names[[key]], specification = label, K)
  if (inherits(fit, "error")) {
    return(list(row = row[, warnings := conditionMessage(fit)], opt_par = start))
  }
  co <- coef(fit, type = "state")
  se <- SE(fit, type = "state")
  i <- match(paste0("lam(", term, ")"), names(co))
  stopifnot(!is.na(i))
  est <- unname(co[i])
  err <- unname(se[i])
  v <- vcov(fit)
  sd_poly <- if (identical(formula, clustered)) {
    exp(unname(fit["state"]@randomVarInfo$estimates[1]))
  } else NA_real_
  # K must be large relative to the fitted state distribution.
  mu <- predict(fit, type = "state")$Predicted
  size <- exp(unname(coef(fit, type = "alpha"))[1])
  row[, `:=`(estimate = est, lower_95 = est - q95 * err, upper_95 = est + q95 * err,
             p = 2 * pnorm(abs(est / err), lower.tail = FALSE),
             interval = "Wald CI", optimizer = fit@opt$convergence,
             covariance_pd = all(is.finite(v)) &&
               min(eigen(v, symmetric = TRUE, only.values = TRUE)$values) > 0,
             aic = fit@AIC, state_mean_max = max(mu), state_size = size,
             max_state_tail_above_K = max(pnbinom(K, mu = mu, size = size, lower.tail = FALSE)),
             polygon_sd = sd_poly, warnings = paste(unique(warnings), collapse = " | "))]
  list(row = row, opt_par = fit@opt$par)
}

results <- rbindlist(lapply(c("female", "male"), function(key) {
  f <- fits[[key]]
  data <- readRDS(paste0("gazelle_", key, "_spNMix_data.rds"))
  stopifnot(isTRUE(all.equal(unname(data$y), unname(f$y), check.attributes = FALSE)))
  effort <- data$det.covs$log_days_operational.z
  cattle <- data$det.covs$cattle_sightings.z
  use <- !is.na(data$y)
  design <- cbind(effort[use], cattle[use])
  stopifnot(isTRUE(all.equal(design, unname(f$X.p[, -1]), tolerance = 1e-12)))
  frame <- unmarkedFramePCount(y = data$y, siteCovs = as.data.frame(site_covs),
                               obsCovs = list(effort = effort, cattle = cattle))
  beta <- as.matrix(f$beta.samples)[, spatial_terms[3]]
  a <- archive[species == if (key == "female") "Female" else "Male"][term == "wolf_z:jackal_z"]
  stopifnot(nrow(a) == 1L)
  original <- data.table(demographic_class = class_names[[key]],
    specification = c("Final Bayesian model", "Archived matched unmarked"),
    estimate = c(median(beta), a$estimate),
    lower_95 = c(quantile(beta, .025), a$conf_low),
    upper_95 = c(quantile(beta, .975), a$conf_high),
    interval = c("Posterior CrI", "Wald CI"), p = c(NA_real_, a$p_value))
  # unmarked TMB order is detection, state, log polygon SD if used, log NB size.
  starts <- c(-2, 0, 0, log(4 * mean(apply(data$y, 1, max, na.rm = TRUE))), 0, 0, 0, 1)
  low_K <- max(150L, max(data$y, na.rm = TRUE) + 50L)
  extra <- rbindlist(lapply(c(low_K, 600L), function(K) {
    m1 <- fit_adult(frame, baseline, K, names(specifications)[1], key, starts)
    adjust_start <- append(m1$opt_par, c(0, 0), after = 7)
    m2 <- fit_adult(frame, habitat, K, names(specifications)[2], key, adjust_start)
    starts <<- m1$opt_par
    rows <- rbind(m1$row, m2$row, fill = TRUE)
    if (K == low_K) {
      polygon_start <- append(m2$opt_par, log(0.3), after = 9)
      m3 <- fit_adult(frame, clustered, K, names(specifications)[3], key, polygon_start)
      rows <- rbind(rows, m3$row, fill = TRUE)
    }
    rows
  }), fill = TRUE)
  rbind(original, extra, fill = TRUE)
}), fill = TRUE)
save_table(results, "spatial_confounding")
