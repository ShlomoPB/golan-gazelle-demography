source("revision_checks/round2/common.R")
out_dir <- "revision_checks/predator_index_uncertainty"
read <- function(name) read_table(file.path(out_dir, paste0(name, ".csv")))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% c("spatial", "diel"))
base <- read("predator_index_values_by_definition")
primary <- base[index == "hour"][order(camera)]
variants <- list(hour_jackal_only = copy(primary), hour_wolf_only = copy(primary))
variants$hour_jackal_only$wolf <- site$Null.Wolf.Abundance
variants$hour_wolf_only$jackal <- site$null.jackal.abundance
for (i in names(variants)) variants[[i]][, index := i]
base <- rbindlist(c(list(base), variants))
setorder(base, index, camera)
stopifnot(all(base[, identical(camera, 1:60), by = index]$V1))
standardize <- function(d) d[, `:=`(wolf_z = z(wolf), jackal_z = z(jackal))]
base[, c("wolf_z", "jackal_z") := .(z(wolf), z(jackal)), by = index]

# Positive calendar-block multipliers retain all cameras while respecting
# paired predator exposures and shared survey-wide temporal variation.
panel <- read("predator_hours_by_camera_week_round")[index == "hour"]
stopifnot(sum(panel$exposure) == 135297L, sum(panel$wolf) == 835L, sum(panel$jackal) == 10022L)
draw_indices <- function(n, scale, seed) {
  set.seed(seed)
  block <- min(panel$week) + (panel$week - min(panel$week)) %/% scale
  key <- match(block, sort(unique(block)))
  rs <- rowsum(cbind(panel$wolf, panel$jackal, panel$exposure), panel$camera, reorder = TRUE)
  stopifnot(max(abs(rs[, 1] / rs[, 3] - primary$wolf)) < 1e-12,
            max(abs(rs[, 2] / rs[, 3] - primary$jackal)) < 1e-12)
  lapply(seq_len(n), function(i) {
    weights <- rexp(uniqueN(key))[key]
    ans <- rowsum(weights * cbind(panel$wolf, panel$jackal, panel$exposure), panel$camera, reorder = TRUE)
    d <- data.table(camera = as.integer(rownames(ans)), wolf = ans[, 1] / ans[, 3], jackal = ans[, 2] / ans[, 3])
    standardize(d)
    list(id = i, block_days = 7L * scale, d = d)
  })
}
weekly <- draw_indices(399L, 1L, 20261215L)
biweekly <- draw_indices(199L, 2L, 20261216L)

# Numerically integrate quantiles of the equal-weight mixture of each
# conditional large-sample Gaussian approximation, not a calibrated joint CI.
mixture_quantile <- function(m, s, q) {
  fn <- function(x) mean(pnorm(x, m, s)) - q
  lim <- range(c(m - 10 * s, m + 10 * s))
  uniroot(fn, lim, tol = 1e-9)$root
}

if (args == "spatial") {
  keys <- c("fawn", adult_keys)
  adult <- function(key) {
    d <- adult_data(key)
    rows <- obs[, .(camera = `Camera Number`, round = factor(`Round Number`), effort_days = Days.Operational)]
    rows[, `:=`(count = as.vector(t(d$y)), cattle = as.vector(t(d$det.covs$cattle_sightings.z)))]
    rows <- rows[effort_days > 0]
    rows[, `:=`(open_z = site$open_z[camera], human_z = site$human_z[camera],
                polygon = factor(site$Polygon.Name[camera]))]
    stopifnot(nrow(rows) == 344L, sum(rows$effort_days) == 5999L)
    rows
  }
  rows <- setNames(lapply(keys, adult), keys)
  spatial_fit <- function(d, data, fit_glmm) {
    rbindlist(lapply(names(data), function(key) {
      rows <- copy(data[[key]])
      rows[, `:=`(wolf_z = d$wolf_z[camera], jackal_z = d$jackal_z[camera])]
      result <- tryCatch(fit_glmm(count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
          offset(log(effort_days)) + (1 | polygon / camera), rows, glmmTMB::nbinom2()), error = identity)
      if (inherits(result, "error")) {
        return(data.table(key, numerical_fit_ok = FALSE, warnings = conditionMessage(result)))
      }
      coef <- summary(result$fit)$coefficients$cond[c("wolf_z", "jackal_z", "wolf_z:jackal_z"), , drop = FALSE]
      cbind(data.table(key, term = rownames(coef), estimate = coef[, 1], se = coef[, 2], p = coef[, 4]),
            result$diagnostics)
    }), fill = TRUE)
  }
  main <- rbindlist(lapply(unique(base$index), function(i) {
    message("Spatial reference: ", i)
    cbind(data.table(index = i), spatial_fit(base[index == i], rows, fit_glmm))
  }), fill = TRUE)
  stopifnot(all(main$numerical_fit_ok), all(is.finite(main$se)))
  main[, `:=`(lower = estimate - q95 * se, upper = estimate + q95 * se)]
  old <- read_table("revision_checks/jackal_index_validation/adult_spatial_sensitivity.csv")[index == "archived"]
  check <- main[index == "archived" & key %in% adult_keys & term == "wolf_z:jackal_z"]
  stopifnot(max(abs(check$estimate - old$estimate)) < 1e-6)
  save_table(main, "spatial_fixed_index_sensitivity")
  support <- rbindlist(lapply(unique(base$index), function(i) {
    v <- base[index == i]
    cbind(data.table(index = i), joint_support(v$wolf_z, v$jackal_z, site$Polygon.Name, corners(.45)))
  }))
  save_table(support, "spatial_joint_support_at_045")

  one_draw <- function(draw, data, fit, engine) {
    cbind(data.table(replicate = draw$id, block_days = draw$block_days), fit(draw$d, data, engine))
  }
  run <- function() {
    cl <- parallel::makeCluster(6L)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(data.table)))
    message("Propagating ", length(weekly), " weekly and ", length(biweekly), " two-week draws")
    rbindlist(parallel::parLapplyLB(cl, c(weekly, biweekly), one_draw,
                                  data = rows, fit = spatial_fit, engine = fit_glmm), fill = TRUE)
  }
  draws <- run()
  save_table(draws, "spatial_block_refits")
  valid <- draws[numerical_fit_ok == TRUE & is.finite(estimate) & is.finite(se) & se > 0]
  sum <- valid[, .(successful = .N, mean = mean(estimate), median = median(estimate),
       index_only_lo = quantile(estimate, .025), index_only_hi = quantile(estimate, .975),
       sd_across_indices = sd(estimate), root_mean_conditional_var = sqrt(mean(se^2)),
       combined_lo = mixture_quantile(estimate, se, .025), combined_hi = mixture_quantile(estimate, se, .975)),
       by = .(block_days, key, term)]
  save_table(sum, "spatial_propagated_intervals")
  print(sum[term == "wolf_z:jackal_z"])
}

if (args == "diel") {
  suppressPackageStartupMessages(library(mgcv))
  old <- readRDS("definitive_hierarchical_diel_checkpoints_apparent_primary/apparent_primary__final_fREML__Juvenile__E.rds")
  f <- formula(old)
  d <- read_table("definitive_hierarchical_diel_data.csv")[response_class == "Juvenile" &
        time_scale == "Apparent solar time" & history_type == "Raw sightings"]
  setorder(d, camera_id, round, Time_bin)
  stopifnot(identical(d$camera_round, as.character(old$model$camera_round)), identical(d$Time, old$model$Time),
            all(d$success == old$model[[1]][, 1]), all(d$failure == old$model[[1]][, 2]))
  d[, `:=`(camera = camera_id, camera_id = factor(camera_id), camera_round = factor(camera_round),
           round_factor = factor(round_factor), AR_start = Time_bin == 0)]
  lag1 <- function(x, group) {
    g <- data.table(camera_round = group, r = x)
    mean(g[, .(lag = suppressWarnings(cor(head(r, -1), tail(r, -1)))), by = camera_round]$lag, na.rm = TRUE)
  }
  test <- function(v, rho, dat_base, formula, fit = NULL) {
    dat <- copy(dat_base)
    dat[, `:=`(wolf_z = v$wolf_z[camera], jackal_z = v$jackal_z[camera])]
    dat[, wolf_jackal := wolf_z * jackal_z]
    flags <- character()
    if (is.null(fit)) fit <- tryCatch(withCallingHandlers(
      bam(formula, data = dat, family = binomial(), method = "fREML", discrete = TRUE, select = TRUE,
          knots = list(Time = c(0, 24)), nthreads = 1L, rho = rho, AR.start = AR_start),
      warning = function(w) {flags <<- c(flags, conditionMessage(w)); invokeRestart("muffleWarning")}), error = identity)
    if (inherits(fit, "error")) return(list(test = data.table(converged = FALSE, warnings = conditionMessage(fit))))
    j <- which(vapply(fit$smooth, function(x) x$label == "s(Time):wolf_jackal", logical(1)))
    sm <- fit$smooth[[j]]
    ii <- seq.int(sm$first.para, sm$last.para)
    t <- if (!sm$fixed && sm$null.space.dim == 0) mgcv:::reTest(fit, j) else {
      mgcv:::testStat(coef(fit)[ii], fit$R[, ii, drop = FALSE], fit$Vp[ii, ii, drop = FALSE],
                     min(length(ii), sum(fit$edf1[ii])), type = 0, res.df = -1)
    }
    # The centered product smooth per one standardized interaction unit.
    grid <- 0:23 + .5
    nd <- as.data.frame(dat[rep(1L, length(grid))])
    nd$Time <- grid
    nd$wolf_z <- nd$jackal_z <- nd$wolf_jackal <- 1
    X <- predict(fit, nd, type = "lpmatrix")[, ii, drop = FALSE]
    X <- sweep(X, 2L, colMeans(X), "-")
    eta <- as.vector(X %*% coef(fit)[ii]); V <- fit$Vp[ii, ii, drop = FALSE]
    se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
    list(test = data.table(converged = isTRUE(fit$converged) && !isTRUE(fit$boundary),
                           warnings = paste(flags, collapse = " | "), edf = sum(fit$edf[ii]), p = t$pval,
                           peak_to_trough = diff(range(eta)),
                           pearson_lag1 = lag1(residuals(fit, type = "pearson"), dat$camera_round),
                           working_lag1 = if (is.null(fit$std.rsd)) NA_real_ else lag1(fit$std.rsd, dat$camera_round)),
         curve = data.table(hour = grid, estimate = eta, se))
  }
  main <- list(); curves <- list()
  for (i in c("archived", "hour", "hour_jackal_only", "hour_wolf_only", "shifted_hour", "two_hour")) {
    for (rho in c(0, .4)) {
      message("Diel: ", i, " / rho = ", rho)
      x <- test(base[index == i], rho, d, f, fit = if (i == "archived" && rho == 0) old else NULL)
      main[[length(main) + 1L]] <- cbind(data.table(index = i, rho), x$test)
      if (!is.null(x$curve)) curves[[length(curves) + 1L]] <- cbind(data.table(index = i, rho), x$curve)
    }
  }
  save_table(rbindlist(main, fill = TRUE), "juvenile_diel_fixed_indices")
  save_table(rbindlist(curves), "juvenile_diel_fixed_curves")

  # Subset of the prespecified weekly draws, with moderate working dependence.
  message("Juvenile diel: propagating 119 paired weekly index perturbations at rho = 0.4")
  run_diel <- function(draw, test, dat_base, formula) {
    x <- test(draw$d, .4, dat_base, formula)
    x$test[, replicate := draw$id]
    if (!is.null(x$curve)) x$curve[, replicate := draw$id]
    x
  }
  run <- function() {
    cl <- parallel::makeCluster(4L)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages({library(data.table); library(mgcv)}))
    parallel::clusterExport(cl, "lag1")
    parallel::parLapplyLB(cl, weekly[1:119], run_diel, test = test, dat_base = d, formula = f)
  }
  b <- run()
  diagnostics <- rbindlist(lapply(b, `[[`, "test"), fill = TRUE)
  save_table(diagnostics, "juvenile_diel_weekly_refit_diagnostics")
  valid <- rbindlist(lapply(b, `[[`, "curve"))[replicate %in% diagnostics[converged == TRUE, replicate]]
  save_table(valid, "juvenile_diel_weekly_curves")
  save_table(valid[, .(draws = .N, mean = mean(estimate), sd_across_indices = sd(estimate),
                       combined_pointwise_lo = mixture_quantile(estimate, se, .025),
                       combined_pointwise_hi = mixture_quantile(estimate, se, .975)), by = hour],
             "juvenile_diel_weekly_intervals")
}
