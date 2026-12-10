source("revision_checks/round2/common.R")
out_dir <- "revision_checks/jackal_index_validation"
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% c("spatial", "diel"))

indices <- read_table(file.path(out_dir, "jackal_station_indices.csv"))[order(camera)]
idx <- c(names(index_labels), "station_only", "camera_standardized", "habitat_adjusted")
stopifnot(identical(indices$camera, site$Camera.ID), identical(indices$archived, site$null.jackal.abundance),
          max(abs(indices$wolf_z - site$wolf_z)) < 1e-12, all(is.finite(as.matrix(indices[, ..idx]))))
site_z <- setNames(lapply(idx, function(i) z(indices[[i]])), idx)

# Reuse the Round 2 support rule and keep the grid no wider than Round 2.
test_width <- seq(.45, .10, by = -.05)
support <- rbindlist(lapply(seq_along(site_z), function(i) {
  rbindlist(lapply(test_width, function(a) {
    cbind(data.table(index = names(site_z)[i], half_width = round(a, 2)),
          joint_support(indices$wolf_z, site_z[[i]], indices$polygon, corners(a)))
  }))
}))
eligible <- support[, .(pass = all(inside_hull & nearby_stations >= 3 & nearby_polygons >= 2)), by = half_width]
stopifnot(any(eligible$pass))
width <- max(eligible[pass == TRUE, half_width])
if (args == "spatial") {
  save_table(support, "common_gradient_support")
  formula <- count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
    offset(log(effort_days)) + (1 | polygon / camera)
  spatial <- rbindlist(lapply(adult_keys, function(key) {
    d <- adult_data(key)
    rows <- obs[, .(camera = `Camera Number`, round = factor(`Round Number`), effort_days = Days.Operational)]
    rows[, `:=`(count = as.vector(t(d$y)), cattle = as.vector(t(d$det.covs$cattle_sightings.z)))]
    rows <- rows[effort_days > 0]
    rows[, `:=`(open_z = site$open_z[camera], human_z = site$human_z[camera],
                wolf_z = site$wolf_z[camera], polygon = factor(site$Polygon.Name[camera]))]
    stopifnot(nrow(rows) == 344L, sum(rows$effort_days) == 5999L)
    rbindlist(lapply(idx, function(i) {
      message("Spatial: ", key, " / ", i)
      rows[, jackal_z := site_z[[i]][camera]]
      rbindlist(lapply(c(NA_character_, levels(rows$polygon)), function(exclude) {
        use <- if (is.na(exclude)) rows else rows[polygon != exclude]
        label <- data.table(demographic_class = class_names[[key]], index = i, excluded_polygon = exclude,
                            cameras = uniqueN(use$camera), polygons = uniqueN(use$polygon))
        result <- tryCatch(fit_glmm(formula, use, glmmTMB::nbinom2()), error = identity)
        if (inherits(result, "error")) {
          return(cbind(label, data.table(numerical_fit_ok = FALSE, warnings = conditionMessage(result))))
        }
        co <- summary(result$fit)$coefficients$cond["wolf_z:jackal_z", ]
        cbind(label, data.table(estimate = co[1], lower_95 = co[1] - q95 * co[2],
                                upper_95 = co[1] + q95 * co[2], p = co[4]), result$diagnostics)
      }), fill = TRUE)
    }))
  }))
  main <- spatial[is.na(excluded_polygon)]
  old <- read_table("revision_checks/round2/spatial_interaction_robustness.csv")[family == "Encounter-count NB GLMM"]
  check <- old[main, on = .(demographic_class, index), nomatch = 0L]
  stopifnot(nrow(check) == 6L, max(abs(check$estimate - check$i.estimate)) < 1e-6)
  main[, `:=`(half_width = width, ratio_of_ratios = exp((2 * width)^2 * estimate),
              ratio_lower_95 = exp((2 * width)^2 * lower_95), ratio_upper_95 = exp((2 * width)^2 * upper_95))]
  save_table(main, "adult_spatial_sensitivity")
  save_table(spatial[!is.na(excluded_polygon)], "adult_leave_polygon_out")
}

if (args == "diel") {
  suppressPackageStartupMessages(library(mgcv))
  reference_dir <- "definitive_hierarchical_diel_checkpoints_apparent_primary"
  saved <- readRDS(file.path(reference_dir, "apparent_primary__final_fREML__Juvenile__E.rds"))
  archived_terms <- readRDS(file.path(reference_dir, "term_table_v3__apparent_primary__final__Juvenile.rds"))
  formula <- formula(saved)
  d <- read_table("definitive_hierarchical_diel_data.csv")[response_class == "Juvenile" &
        history_type == "Raw sightings" & time_scale == "Apparent solar time"]
  setorder(d, camera_id, round, Time_bin)
  stopifnot(nrow(d) == 8256L, sum(d$success) == 183L, sum(d$trials) == 143976L,
            all(d[, identical(Time_bin, 0:23), by = camera_round]$V1),
            max(abs(d$jackal_z - site_z$archived[d$camera_id])) < 1e-12,
            max(abs(d$wolf_z - site$wolf_z[d$camera_id])) < 1e-12,
            identical(d$Time, saved$model$Time), identical(d$camera_round, as.character(saved$model$camera_round)),
            all(d$success == saved$model[[1]][, 1]), all(d$failure == saved$model[[1]][, 2]))
  d[, `:=`(camera = camera_id, camera_id = factor(camera_id), camera_round = factor(camera_round),
           round_factor = factor(round_factor), AR_start = Time_bin == 0L)]

  lag1 <- function(resid, group) {
    frame <- data.table(group, resid)
    mean(frame[, .(lag1 = suppressWarnings(cor(head(resid, -1), tail(resid, -1)))), by = group]$lag1,
         na.rm = TRUE)
  }
  summarize <- function(fit) {
    term <- which(vapply(fit$smooth, function(s) s$label == "s(Time):wolf_jackal", logical(1)))
    sm <- fit$smooth[[term]]
    j <- seq.int(sm$first.para, sm$last.para)
    test <- if (!sm$fixed && sm$null.space.dim == 0) mgcv:::reTest(fit, term) else {
      mgcv:::testStat(coef(fit)[j], fit$R[, j, drop = FALSE], fit$Vp[j, j, drop = FALSE],
                      min(length(j), sum(fit$edf1[j])), type = 0, res.df = -1)
    }
    data.table(edf = sum(fit$edf[j]), statistic = test$stat, p = test$pval,
               converged = isTRUE(fit$converged), boundary = isTRUE(fit$boundary),
               mean_pearson_lag1 = lag1(residuals(fit, type = "pearson"), d$camera_round),
               mean_whitened_lag1 = if (is.null(fit$std.rsd)) NA_real_ else lag1(fit$std.rsd, d$camera_round))
  }
  old <- archived_terms[archived_terms$term == "s(Time):wolf_jackal", ]
  base <- summarize(saved)
  stopifnot(abs(base$p - old$P) < 1e-8, abs(base$edf - old$EDF) < 1e-8, base$converged)

  curve <- function(fit) {
    t <- seq(0, 24, by = .25)
    nd <- as.data.frame(d[rep(1L, 4L * length(t))])
    nd$Time <- rep(t, 4L)
    grid <- corners(width)
    nd$wolf_z <- rep(grid$wolf_z, each = length(t))
    nd$jackal_z <- rep(grid$jackal_z, each = length(t))
    nd$wolf_jackal <- nd$wolf_z * nd$jackal_z
    x <- predict(fit, nd, type = "lpmatrix")
    ix <- seq_along(t)
    C <- x[ix, ] - x[ix + length(t), ] - x[ix + 2L * length(t), ] + x[ix + 3L * length(t), ]
    # Remove the time-constant interaction to isolate the diel modification.
    C <- sweep(C, 2L, colMeans(C[t < 24, , drop = FALSE]), "-")
    effect <- as.vector(C %*% coef(fit))
    cov <- C %*% fit$Vp %*% t(C)
    se <- sqrt(pmax(0, diag(cov)))
    e <- eigen(cov, symmetric = TRUE)
    keep <- e$values > max(e$values) * 1e-10
    if (any(keep) && all(se > 0)) {
      set.seed(3014)
      draws <- sweep(e$vectors[, keep, drop = FALSE], 2L, sqrt(e$values[keep]), "*") %*%
        matrix(rnorm(sum(keep) * 2000L), nrow = sum(keep))
      crit <- unname(quantile(apply(abs(draws / se), 2L, max), .95))
    } else crit <- NA_real_
    data.table(time = t, half_width = width, log_odds_interaction_centered = effect,
               conditional_se = se, simultaneous_lower_95 = effect - crit * se,
               simultaneous_upper_95 = effect + crit * se)
  }
  tests <- list(); curves <- list()
  for (rho in c(0, .4, .7)) {
    for (i in idx) {
      message("Juvenile diel: ", i, " / rho = ", rho)
      d[, `:=`(jackal_z = site_z[[i]][camera], wolf_jackal = wolf_z * site_z[[i]][camera])]
      flags <- character()
      fit <- if (rho == 0 && i == "archived") saved else tryCatch(withCallingHandlers(
        bam(formula, data = d, family = binomial(), method = "fREML", discrete = TRUE,
            select = TRUE, knots = list(Time = c(0, 24)), nthreads = 2, rho = rho, AR.start = AR_start),
        warning = function(w) {flags <<- c(flags, conditionMessage(w)); invokeRestart("muffleWarning")}),
        error = identity)
      key <- paste(i, rho)
      results <- if (inherits(fit, "error")) data.table(converged = FALSE, error = conditionMessage(fit)) else {
        curves[[key]] <- cbind(data.table(index = i, rho), curve(fit))
        ans <- summarize(fit)
        trace <- curves[[key]]
        ans[, `:=`(error = "", peak_to_trough_log_odds = diff(range(trace$log_odds_interaction_centered)),
                   hours_band_excludes_zero = .25 * sum((trace$simultaneous_lower_95 > 0 |
                     trace$simultaneous_upper_95 < 0) & trace$time < 24, na.rm = TRUE))]
        ans
      }
      tests[[key]] <- cbind(data.table(index = i, rho, warnings = paste(flags, collapse = " | ")), results)
    }
    save_table(rbindlist(tests, fill = TRUE), "juvenile_diel_sensitivity")
    save_table(rbindlist(curves), "juvenile_diel_interaction_curves")
  }
}
