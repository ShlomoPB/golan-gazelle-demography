source("revision_checks/original_index_propagation/common.R")
suppressPackageStartupMessages({library(mgcv); library(dplyr)})
take <- function(file, symbols, envir) {
  for (e in parse(file)) {
    if (is.call(e) && identical(e[[1]], quote(`<-`)) && is.symbol(e[[2]]) &&
        as.character(e[[2]]) %in% symbols) eval(e, envir)
  }
  stopifnot(all(vapply(symbols, exists, logical(1), envir = envir, inherits = FALSE)))
}
# Load model and validation helpers only, never run the original pipeline.
single <- new.env()
take("definitive_hierarchical_diel_GAM.R", c("cfg", "focal_terms", "hierarchy_terms", "ecological_terms",
  "build_formula", "fit_model", "extract_term_table"), single)
take("revision_checks/final_temporal_audit/common.R", c("clean_p", "fit_diag", "same_design", "fit_single",
  "single_test"), .GlobalEnv)

saved_gam <- readRDS("definitive_hierarchical_diel_checkpoints_apparent_primary/apparent_primary__final_fREML__Juvenile__E.rds")
diel <- read_table("definitive_hierarchical_diel_data.csv")[response_class == "Juvenile" &
          time_scale == "Apparent solar time" & history_type == "Raw sightings"]
setorder(diel, camera_id, round, Time_bin)
diel[, `:=`(camera = camera_id, camera_id = factor(camera_id, levels = levels(saved_gam$model$camera_id)),
            camera_round = factor(camera_round, levels = levels(saved_gam$model$camera_round)),
            round_factor = factor(round_factor, levels = levels(saved_gam$model$round_factor)))]
stopifnot(nrow(diel) == 8256L, sum(diel$success) == 183L, sum(diel$trials) == 143976L,
          uniqueN(diel$camera_round) == 344L, uniqueN(diel$camera_id) == 60L,
          identical(diel$camera_round, saved_gam$model$camera_round),
          identical(diel$camera_id, saved_gam$model$camera_id),
          identical(diel$round_factor, saved_gam$model$round_factor),
          identical(diel$Time, saved_gam$model$Time),
          all(diel$success == saved_gam$model[[1]][, 1]), all(diel$failure == saved_gam$model[[1]][, 2]),
          max(abs(diel$wolf_z - archived$wolf_z[diel$camera])) < 1e-12,
          max(abs(diel$jackal_z - archived$jackal_z[diel$camera])) < 1e-12)

grid <- 0:23 + .5
term_matrix <- function(fit, d) {
  s <- which(vapply(fit$smooth, function(x) x$label == "s(Time):wolf_jackal", logical(1)))
  stopifnot(length(s) == 1L)
  ii <- with(fit$smooth[[s]], first.para:last.para)
  nd <- as.data.frame(d[rep(1L, length(grid))])
  nd$Time <- grid
  nd$wolf_z <- nd$jackal_z <- nd$wolf_jackal <- 1
  X <- predict(fit, nd, type = "lpmatrix")[, ii, drop = FALSE]
  X <- sweep(X, 2L, colMeans(X), "-")
  list(X = X, b = coef(fit)[ii], V = fit$Vp[ii, ii, drop = FALSE])
}
reference <- term_matrix(saved_gam, diel)
reference <- drop(reference$X %*% reference$b)
reference_shape <- reference / sqrt(mean(reference^2))
gam_summary <- function(m, d, i) {
  f <- m$fit
  v <- term_matrix(f, d)
  eta <- drop(v$X %*% v$b)
  se <- sqrt(pmax(0, rowSums((v$X %*% v$V) * v$X)))
  L <- drop(crossprod(reference_shape, v$X)) / nrow(v$X)
  projection <- sum(L * v$b)
  projection_se <- sqrt(max(0, drop(L %*% v$V %*% L)))
  tests <- single_test(f, d, "E", "camera_round", 12L)[effect == "interaction"]
  diag <- fit_diag(f, d, m$warnings)
  stopifnot(nrow(tests) == 1L)
  structure_ok <- diag$converged && !diag$boundary && diag$rank == diag$coefficients && all(is.finite(c(eta, se)))
  list(summary = cbind(data.table(draw = i, RMS = sqrt(mean(eta^2)), peak_to_trough = diff(range(eta)),
                                  peak_hour = grid[which.max(eta)], trough_hour = grid[which.min(eta)],
                                  shape_correlation = cor(eta, reference), projection, projection_se,
                                  projection_lower = projection - qnorm(.975) * projection_se,
                                  projection_upper = projection + qnorm(.975) * projection_se,
                                  structure_ok, strict_ok = structure_ok && isTRUE(diag$original_numerical_screen) &&
                                    !length(m$warnings)), tests, diag),
       curve = data.table(draw = i, apparent_solar_hour = grid, estimate = eta, conditional_se = se,
                          lower = eta - qnorm(.975) * se, upper = eta + qnorm(.975) * se))
}

fit_diel_draw <- function(i) {
  elapsed <- proc.time()["elapsed"]
  d <- copy(diel)
  z <- profile(i)
  stopifnot(identical(z$camera, 1:60))
  # Use the frozen predictors themselves in the fixed-index replay.
  if (i != 0L) {
    d[, `:=`(wolf_z = z$wolf_z[camera], jackal_z = z$jackal_z[camera],
             wolf_index = z$wolf_score[camera], jackal_index = z$jackal_score[camera])]
    d[, wolf_jackal := wolf_z * jackal_z]
  }
  invariant <- setdiff(names(d), c("wolf_z", "jackal_z", "wolf_index", "jackal_index", "wolf_jackal"))
  stopifnot(identical(d[, ..invariant], diel[, ..invariant]))
  a <- tryCatch(fit_single(d, "E", "camera_round", 12L), error = identity)
  if (inherits(a, "error")) return(list(summary = data.table(draw = i, structure_ok = FALSE,
                                              strict_ok = FALSE, warnings = conditionMessage(a))))
  same_design(a$fit, saved_gam)
  out <- gam_summary(a, d, i)
  out$summary[, elapsed_seconds := as.numeric(proc.time()["elapsed"] - elapsed)]
  out
}
