# Run from the repository root. Fits and diagnostics are written only here.
suppressPackageStartupMessages({library(data.table); library(dplyr); library(mgcv)})
out <- "revision_checks/human_activity_diel"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) fwrite(x, file.path(out, paste0(name, ".csv")))

# Use production functions without executing the production pipelines.
take <- function(file, names, dest = parent.frame()) {
  for (e in parse(file)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
        as.character(e[[2]]) %in% names) eval(e, dest)
  }
  stopifnot(all(vapply(names, exists, logical(1), envir = dest, inherits = FALSE)))
}
single <- new.env()
take("definitive_hierarchical_diel_GAM.R", c("cfg", "focal_terms", "hierarchy_terms", "ecological_terms",
  "build_formula", "fit_model", "extract_term_table", "convergence_label"), single)
take("revision_checks/final_temporal_audit/common.R", c("same_design", "fit_diag", "clean_p"))
adjusted <- new.env(parent = single)
adjusted$build_formula <- function(model_id, hierarchy, k) {
  update(single$build_formula(model_id, hierarchy, k), . ~ . + human_z + s(Time, by = human_z, bs = "cc", k = 12))
}
adjusted$fit_model <- single$fit_model
environment(adjusted$fit_model) <- adjusted

spec <- data.table(response_class = c("Juvenile", "Adult female", "Adult male", "Pooled species"),
                   model_id = c("E", "E", "E", "B"),
                   hierarchy = c("camera_round", "site_shape", "site_shape", "site_shape"))
spec[, checkpoint := file.path("definitive_hierarchical_diel_checkpoints_apparent_primary",
       paste0("apparent_primary__final_fREML__", gsub(" ", "_", response_class), "__", model_id, ".rds"))]
hist_file <- "definitive_hierarchical_diel_data.csv"
sites_file <- "SiteCovs_060324.csv"
ratio_file <- "publication_fawn_female_beta_binomial_wolf_jackal_analysis_data.csv"
tests_file <- "revision_checks/diel_selected_smooths.csv"
file_list <- c(hist_file, sites_file, ratio_file, tests_file, spec$checkpoint,
               "definitive_hierarchical_diel_GAM.R", "revision_checks/final_temporal_audit/common.R")
start_md5 <- tools::md5sum(file_list)
stopifnot(all(!is.na(start_md5)))
pred_terms <- unname(single$focal_terms)
human <- "s(Time):human_z"
old_tests <- fread(tests_file)
stopifnot(nrow(old_tests) == 10L, all(old_tests$time_scale == "Apparent solar time"),
          all(old_tests$term %in% pred_terms),
          isTRUE(all.equal(old_tests$P_Holm_selected_smooths, p.adjust(old_tests$P, "holm"))))

h <- fread(hist_file)[time_scale == "Apparent solar time" & history_type == "Raw sightings"]
setorder(h, camera_id, round, Time_bin)
sites <- fread(sites_file)[order(Camera.ID)]
z <- function(x) as.numeric(scale(x))
stopifnot(identical(sites$Camera.ID, 1:60), all(is.finite(sites$human.abundance)))
cam <- unique(h[, .(camera_id, wolf_z, jackal_z, wolf_jackal)])[order(camera_id)]
stopifnot(identical(cam$camera_id, sites$Camera.ID),
          max(abs(cam$wolf_z - z(sites$Null.Wolf.Abundance))) < 1e-12,
          max(abs(cam$jackal_z - z(sites$null.jackal.abundance))) < 1e-12,
          max(abs(cam$wolf_jackal - cam$wolf_z * cam$jackal_z)) < 1e-12)
cam[, human_z := z(sites$human.abundance)]
ratio <- unique(fread(ratio_file)[, .(camera_id, human_z, wolf_z, jackal_z)])
stopifnot(nrow(ratio) == 50L, !anyDuplicated(ratio$camera_id),
          all(abs(ratio$human_z - cam$human_z[match(ratio$camera_id, cam$camera_id)]) < 1e-12))
ratio[, wolf_jackal := wolf_z * jackal_z]
calc_cor <- function(set, label) {
  rbindlist(lapply(c("wolf_z", "jackal_z", "wolf_jackal"), function(v) {
    data.table(camera_set = label, n_cameras = nrow(set), predictor = v,
               pearson = cor(set$human_z, set[[v]], method = "pearson"),
               spearman = cor(set$human_z, set[[v]], method = "spearman"))
  }))
}
pos_cams <- setNames(lapply(spec$response_class, function(cl) sort(unique(h[response_class == cl & success > 0L, camera_id]))),
                     spec$response_class)
stopifnot(length(pos_cams$Juvenile) == 31L)
save_csv(rbindlist(c(list(calc_cor(cam, "All stations"), calc_cor(ratio, "Ratio model (reference)")),
                    lapply(names(pos_cams), function(cl) calc_cor(cam[camera_id %in% pos_cams[[cl]]], cl)))),
         "correlations")

label_smooth <- function(fit) vapply(fit$smooth, function(x) x$label, character(1))
extract_tests <- function(m, sp) {
  tbl <- as.data.table(single$extract_term_table(m, sp$response_class, "Audit", sp$model_id,
                    sp$hierarchy, "Apparent solar time", 12L, "Raw sightings"))
  # Reuse the production extractor, which tests s(Time) and predator terms.
  tbl <- tbl[term %in% pred_terms, .(term, EDF, reference_df, statistic, raw_P = P)]
  labs <- label_smooth(m)
  if (human %in% labs) {
    i <- match(human, labs)
    s <- m$smooth[[i]]
    ii <- s$first.para:s$last.para
    test <- if (!s$fixed && s$null.space.dim == 0L && !is.null(m$R)) mgcv:::reTest(m, i) else {
      mgcv:::testStat(coef(m)[ii], m$R[, ii, drop = FALSE], m$Vp[ii, ii, drop = FALSE],
        min(length(ii), sum((if (is.null(m$edf1)) m$edf else m$edf1)[ii])), type = 0, res.df = -1)
    }
    tbl <- rbind(tbl, data.table(term = human, EDF = sum(m$edf[ii]), reference_df = test$rank,
                                statistic = test$stat, raw_P = test$pval))
  }
  tbl
}

grid <- 0:23 + .5
curve_data <- function(fit, d, terms) {
  nd <- as.data.frame(d[rep(1L, length(grid))])
  nd$Time <- grid
  nd$wolf_z <- nd$jackal_z <- nd$wolf_jackal <- nd$human_z <- 1
  X <- predict(fit, nd, type = "lpmatrix")
  labs <- label_smooth(fit)
  rbindlist(lapply(terms, function(term) {
    s <- fit$smooth[[match(term, labs)]]
    ii <- s$first.para:s$last.para
    effect <- drop(X[, ii, drop = FALSE] %*% coef(fit)[ii])
    data.table(term, hour = grid, centered_logit = effect - mean(effect))
  }))
}
curve_stats <- function(x) x[, .(RMS = sqrt(mean(centered_logit^2)),
                                peak_to_trough = diff(range(centered_logit)),
                                peak_hour = hour[which.max(centered_logit)],
                                trough_hour = hour[which.min(centered_logit)]), by = term]

predicted_peaks <- function(fit, d, id) {
  combos <- if (id == "B") data.table(wolf_z = c(-1, 1), jackal_z = 0) else
    CJ(wolf_z = c(-1, 1), jackal_z = c(-1, 1))
  ignore <- grep("camera", label_smooth(fit), value = TRUE, fixed = TRUE)
  rbindlist(lapply(seq_len(nrow(combos)), function(i) {
    nd <- as.data.frame(d[rep(1L, length(grid))])
    nd$Time <- grid
    nd$wolf_z <- combos$wolf_z[i]
    nd$jackal_z <- combos$jackal_z[i]
    nd$wolf_jackal <- nd$wolf_z * nd$jackal_z
    nd$human_z <- 0
    eta <- predict(fit, nd, type = "link", exclude = ignore)
    data.table(combos[i], human_z = 0, peak_hour = grid[which.max(eta)])
  }))
}

# Same QR definitions and direction as mgcv::concurvity(full = FALSE).
# Compute only the requested pairs, not every pair of camera-specific smooths.
pairwise_concurvity <- function(fit, terms) {
  X <- model.matrix(fit)
  labs <- label_smooth(fit)
  lens <- function(label) with(fit$smooth[[match(label, labs)]], first.para:last.para)
  pair <- function(explainer, target) {
    ia <- lens(explainer); ib <- lens(target)
    r <- length(ia)
    R <- qr.R(qr(X[, c(ia, ib), drop = FALSE], LAPACK = FALSE, tol = 0))[, -(1:r), drop = FALSE]
    Rt <- qr.R(qr(R, tol = 0))
    upper <- R[1:r, , drop = FALSE]
    b <- coef(fit)[ib]
    v <- c(worst = max(svd(forwardsolve(t(Rt), t(upper)), nu = 0, nv = 0)$d)^2,
           observed = sum((upper %*% b)^2) / sum((Rt %*% b)^2),
           estimate = sum(upper^2) / sum(R^2))
    v
  }
  rbindlist(lapply(terms, function(term) {
    p <- pair(human, term)
    hu <- pair(term, human)
    data.table(term, predator_from_human_worst = p["worst"], predator_from_human_observed = p["observed"],
               predator_from_human_estimate = p["estimate"], human_from_predator_worst = hu["worst"],
               human_from_predator_observed = hu["observed"], human_from_predator_estimate = hu["estimate"])
  }))
}

diagnostics <- function(fit, d, warnings, elapsed) {
  x <- fit_diag(fit, d, warnings)
  lag_cols <- grep("^lag_", names(x), value = TRUE)
  x[, mean_lag1_Pearson := max(unlist(.SD), na.rm = TRUE), .SDcols = lag_cols]
  x[, (lag_cols) := NULL]
  x[, `:=`(AIC = AIC(fit), convergence_message = single$convergence_label(fit), elapsed_seconds = elapsed)]
  x
}
kcheck <- function(fit, terms) {
  set.seed(20260824)
  keys <- unique(c("s(Time)", terms))
  res <- mgcv::k.check(fit, subsample = min(5000L, nobs(fit)), n.rep = 300L)
  stopifnot(all(keys %in% rownames(res)))
  data.table(term = keys, k_prime = res[keys, "k'"], k_index = res[keys, "k-index"], k_P = res[keys, "p-value"])
}
run <- function(sp) {
  cl <- sp$response_class
  message("Fitting ", cl, " (", sp$model_id, ", ", sp$hierarchy, ")")
  anchor <- readRDS(sp$checkpoint)
  d <- copy(h[response_class == cl])
  d[, `:=`(human_z = cam$human_z[match(camera_id, cam$camera_id)],
            camera_id = factor(camera_id, levels = levels(anchor$model$camera_id)),
            camera_round = factor(camera_round, levels = levels(anchor$model$camera_round)),
            round_factor = factor(round_factor, levels = levels(anchor$model$round_factor)))]
  stopifnot(nrow(d) == 8256L, sum(d$trials) == 143976L, nrow(d) == nrow(anchor$model),
            all(is.finite(d$human_z)), identical(d$camera_id, anchor$model$camera_id),
            identical(d$camera_round, anchor$model$camera_round), identical(d$round_factor, anchor$model$round_factor),
            identical(d$Time, anchor$model$Time),
            all(d$success == anchor$model[[1]][, 1]), all(d$failure == anchor$model[[1]][, 2]))
  old <- old_tests[response_class == cl]
  stopifnot(all(old$model_id == sp$model_id), all(old$hierarchy == sp$hierarchy))
  fit <- function(env) {
    log <- character()
    t <- proc.time()["elapsed"]
    m <- withCallingHandlers(env$fit_model(d, sp$model_id, sp$hierarchy, 12L),
      warning = function(w) {
        log <<- c(log, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(fit = m, warnings = unique(log), seconds = as.numeric(proc.time()["elapsed"] - t))
  }
  a <- fit(single)
  same_design(a$fit, anchor)
  b0 <- extract_tests(a$fit, sp)
  check <- merge(old[, .(term, EDF, statistic, raw_P = P)], b0, by = "term", suffixes = c("_archived", "_replay"))
  check[, `:=`(abs_EDF_difference = abs(EDF_replay - EDF_archived),
               abs_statistic_difference = abs(statistic_replay - statistic_archived),
               abs_P_difference = abs(raw_P_replay - raw_P_archived))]
  check[, replay_verified := abs_EDF_difference < 5e-5 & abs_statistic_difference < 5e-5 & abs_P_difference < 1e-4]
  stopifnot(nrow(check) == nrow(old), identical(sort(b0$term), sort(old$term)))
  if (!all(check$replay_verified %in% TRUE)) warning("Replay tolerance exceeded in ", cl)

  b <- fit(adjusted)
  b1 <- extract_tests(b$fit, sp)
  M <- b$fit$model
  stopifnot(identical(names(M)[names(M) != "human_z"], names(a$fit$model)),
            all(vapply(names(a$fit$model), function(v) identical(M[[v]], a$fit$model[[v]]), logical(1))),
            identical(b$fit$y, a$fit$y), identical(b$fit$prior.weights, a$fit$prior.weights),
            identical(b$fit$offset, a$fit$offset),
            identical(b$fit$family$family, a$fit$family$family), identical(b$fit$family$link, a$fit$family$link),
            identical(b$fit$method, a$fit$method), identical(b$fit$discrete, a$fit$discrete))
  sig <- function(f) setNames(lapply(f$smooth, function(s) list(class(s), s$term, s$by, s$bs.dim,
                    s$rank, s$null.space.dim, lapply(s$S, dim), s$id)), label_smooth(f))
  sig0 <- sig(a$fit); sig1 <- sig(b$fit)
  stopifnot(identical(sig1[names(sig0)], sig0), identical(setdiff(names(sig1), names(sig0)), human),
            identical(sort(b1$term), sort(c(b0$term, human))))

  c0 <- curve_data(a$fit, d, b0$term)
  c1 <- curve_data(b$fit, d, b1$term)
  k0 <- kcheck(a$fit, b0$term)
  k1 <- kcheck(b$fit, b1$term)
  pairs <- pairwise_concurvity(b$fit, b0$term)
  if (cl == "Juvenile") {
    ref <- mgcv::concurvity(b$fit, full = FALSE)
    for (v in names(ref)) stopifnot(
      isTRUE(all.equal(unname(ref[[v]][human, pairs$term]), pairs[[paste0("predator_from_human_", v)]], tolerance = 1e-8)),
      isTRUE(all.equal(unname(ref[[v]][pairs$term, human]), pairs[[paste0("human_from_predator_", v)]], tolerance = 1e-8)))
  }
  d0 <- diagnostics(a$fit, d, a$warnings, a$seconds)
  d1 <- diagnostics(b$fit, d, b$warnings, b$seconds)
  align <- function(x, y) merge(x, y, by = "term", all = TRUE, suffixes = c("_without_human", "_with_human"))
  summ <- align(Reduce(function(x, y) merge(x, y, by = "term"), list(b0, curve_stats(c0), k0[term != "s(Time)"])),
                Reduce(function(x, y) merge(x, y, by = "term"), list(b1, curve_stats(c1), k1[term != "s(Time)"])))
  change <- merge(c0, c1, by = c("hour", "term"))[, .(RMS_of_curve_difference = sqrt(mean((centered_logit.y - centered_logit.x)^2))), by = term]
  summ <- merge(merge(summ, change, by = "term", all.x = TRUE), pairs, by = "term", all.x = TRUE)
  summ[, `:=`(change_in_RMS = RMS_with_human - RMS_without_human,
               change_in_peak_to_trough = peak_to_trough_with_human - peak_to_trough_without_human)]
  add_class <- function(x) cbind(sp[, .(response_class, model_id, hierarchy)], x)
  prepost <- function(x, y) rbind(cbind(model = "Without human", x), cbind(model = "With human", y))
  list(tests = add_class(summ), replay = add_class(check), diagnostics = add_class(prepost(d0, d1)),
       curves = add_class(prepost(c0, c1)), k = add_class(prepost(k0, k1)),
       peaks = add_class(prepost(predicted_peaks(a$fit, d, sp$model_id), predicted_peaks(b$fit, d, sp$model_id))))
}

ans <- lapply(seq_len(nrow(spec)), function(i) run(spec[i]))
bind <- function(key) rbindlist(lapply(ans, `[[`, key))
r <- bind("tests")
stopifnot(nrow(r) == 14L, nrow(r[term %in% pred_terms]) == 10L, nrow(r[term == human]) == 4L)
r[term %in% pred_terms, `:=`(Holm_P_without_human = p.adjust(clean_p(raw_P_without_human), "holm", n = 10L),
                             Holm_P_with_human = p.adjust(clean_p(raw_P_with_human), "holm", n = 10L))]
diag <- bind("diagnostics")
diagwide <- dcast(diag, response_class ~ model, value.var = c("AIC", "mean_lag1_Pearson", "convergence_message",
  "converged", "boundary", "max_gradient", "min_hessian_eigen", "original_numerical_screen", "warnings"))
setnames(diagwide, names(diagwide), gsub(" ", "_", tolower(names(diagwide)), fixed = TRUE))
save_csv(merge(r, diagwide, by = "response_class", sort = FALSE), "results")
save_csv(diag, "diagnostics")
save_csv(bind("replay"), "archive_replay")
save_csv(bind("k"), "k_check")
save_csv(bind("curves"), "centered_smooth_curves")
save_csv(bind("peaks"), "prediction_peaks")
stopifnot(identical(start_md5, tools::md5sum(file_list)))
save_csv(data.table(input = names(start_md5), md5 = unname(start_md5)), "input_checksums")
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
print(r[, .(response_class, term, raw_P_without_human, raw_P_with_human, Holm_P_without_human, Holm_P_with_human)])
