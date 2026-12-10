source("revision_checks/round2/common.R")
library(unmarked)

archive <- read_table("revision_checks/spatial_confounding.csv")[
  specification == "Open cover and human activity"]
setnames(archive, c("optimizer", "covariance_pd"), c("convergence", "archived_covariance_pd"))
archive <- archive[, .(demographic_class, K, estimate, lower_95, upper_95, p,
                        convergence, archived_covariance_pd, aic, state_mean_max,
                        state_size, max_state_tail_above_K, warnings)]
archive[, source := "Round 1 archived"]

check <- function(key) {
  d <- adult_data(key)
  x <- site[, .(wolf_z, jackal_z, open_z, human_z)]
  frame <- unmarkedFramePCount(d$y, siteCovs = as.data.frame(x), obsCovs = list(
    effort = d$det.covs$log_days_operational.z, cattle = d$det.covs$cattle_sightings.z))
  start <- c(-2, 0, 0, log(4 * mean(apply(d$y, 1, max, na.rm = TRUE))),
             rep(0, 5), 1)
  K <- 1200L
  message("Fitting habitat-adjusted ", class_names[[key]], " at K = ", K)
  warnings <- character()
  f <- withCallingHandlers(
    pcount(~ effort + cattle ~ wolf_z * jackal_z + open_z + human_z,
           frame, K = K, mixture = "NB", engine = "TMB", starts = start,
           control = list(maxit = 180, reltol = 1e-7)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  opt <- f@opt
  grad <- max(abs(f@TMB$gr(opt$par)))
  h <- optimHess(opt$par, f@TMB$fn, f@TMB$gr)
  eig <- eigen(h, symmetric = TRUE, only.values = TRUE)$values
  co <- unname(coef(f, type = "state")["lam(wolf_z:jackal_z)"])
  se <- unname(SE(f, type = "state")["lam(wolf_z:jackal_z)"])
  mu <- predict(f, type = "state")$Predicted
  size <- exp(unname(coef(f, type = "alpha"))[1])
  tail <- pnbinom(K, size = size, mu = mu, lower.tail = FALSE)
  data.table(demographic_class = class_names[[key]], K, source = "Round 2 refit",
             estimate = co, lower_95 = co - q95 * se, upper_95 = co + q95 * se,
             p = 2 * pnorm(abs(co / se), lower.tail = FALSE),
             convergence = opt$convergence, optimizer_message = opt$message %||% "",
             function_evaluations = unname(opt$counts[1]), max_fixed_gradient = grad,
             hessian_pd = min(eig) > 0, min_hessian_eigenvalue = min(eig),
             aic = f@AIC, state_mean_max = max(mu), state_size = size,
             max_state_tail_above_K = max(tail), median_state_tail_above_K = median(tail),
             sites_with_tail_gt_1pct = sum(tail > .01), warnings = paste(warnings, collapse = " | "))
}

`%||%` <- function(x, y) if (length(x)) x else y
fresh <- rbindlist(lapply(adult_keys, check))
stability <- merge(fresh, archive[K == 600, .(demographic_class,
   estimate_600 = estimate, lower_95_600 = lower_95, upper_95_600 = upper_95,
   state_mean_max_600 = state_mean_max)], by = "demographic_class")
stability[, `:=`(max_log_interaction_change = pmax(abs(estimate - estimate_600),
  abs(lower_95 - lower_95_600), abs(upper_95 - upper_95_600)),
  state_mean_max_ratio = state_mean_max / state_mean_max_600)]
stability[, interpretable := convergence == 0L & hessian_pd & max_fixed_gradient < .01 &
  max_state_tail_above_K < .01 & max_log_interaction_change < .05 &
  abs(log(state_mean_max_ratio)) < log(1.10)]
save_table(rbind(archive, stability, fill = TRUE), "nmixture_stability")
