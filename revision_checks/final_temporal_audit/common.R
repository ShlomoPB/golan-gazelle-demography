suppressPackageStartupMessages({library(data.table); library(dplyr); library(readr); library(mgcv); library(mvtnorm)})
audit_dir <- "revision_checks/final_temporal_audit"
save_csv <- function(d, name) fwrite(d, file.path(audit_dir, paste0(name, ".csv")))
load_csv <- function(name) fread(file.path(audit_dir, paste0(name, ".csv")))

# Import only pure helpers and constants. Never source a production runner.
take <- function(path, names, dest = parent.frame()) {
  expr <- parse(path)
  for (e in expr) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
        as.character(e[[2]]) %in% names) eval(e, dest)
  }
  stopifnot(all(vapply(names, exists, logical(1), envir = dest, inherits = FALSE)))
}
joint <- new.env()
take("calibrate_joint_demographic_diel_GAM.R", c("cfg", "class_levels", "effect_variables", "contrast_pairs",
  "prepare_data", "add_site_shape_factors", "site_shape_terms", "predator_terms", "build_formula", "fit_model",
  "smooth_inventory", "deviation_test_table", "newdata_grid", "population_exclusions", "effect_matrix"), joint)
single <- new.env()
take("definitive_hierarchical_diel_GAM.R", c("cfg", "focal_terms", "hierarchy_terms", "ecological_terms",
  "build_formula", "fit_model", "extract_term_table"), single)

site <- fread("SiteCovs_060324.csv")[order(Camera.ID)]
hours <- fread("revision_checks/predator_index_uncertainty/predator_index_values_by_definition.csv")[index == "hour"][order(camera)]
stopifnot(identical(site$Camera.ID, 1:60), identical(hours$camera, 1:60), all(is.finite(hours$jackal)), all(is.finite(hours$wolf)))
z <- function(x) as.numeric(scale(x))
indices <- list(archived = list(wolf = z(site$Null.Wolf.Abundance), jackal = z(site$null.jackal.abundance)),
                hour_jackal = list(wolf = z(site$Null.Wolf.Abundance), jackal = z(hours$jackal)),
                hour_both = list(wolf = z(hours$wolf), jackal = z(hours$jackal)))
swap <- function(d, variant) {
  cam <- match(as.character(d$camera_id), as.character(hours$camera))
  stopifnot(!anyNA(cam), all(abs(d$wolf_z - indices$archived$wolf[cam]) < 1e-12),
            all(abs(d$jackal_z - indices$archived$jackal[cam]) < 1e-12))
  a <- d
  if (variant != "archived") {
    if (variant == "hour_both") a$wolf_z <- indices[[variant]]$wolf[cam]
    a$jackal_z <- indices[[variant]]$jackal[cam]
    # Keep both raw and standardized fields internally consistent.
    if (variant == "hour_both") a$wolf_index <- hours$wolf[cam]
    a$jackal_index <- hours$jackal[cam]
    a$wolf_jackal <- a$wolf_z * a$jackal_z
  }
  invariant <- setdiff(names(d), c("wolf_z", "jackal_z", "wolf_jackal", "wolf_index", "jackal_index"))
  stopifnot(identical(a[invariant], d[invariant]), max(abs(a$wolf_jackal - a$wolf_z * a$jackal_z)) < 1e-12)
  a
}

clean_p <- function(p) ifelse(is.finite(p) & p >= 0 & p <= 1, p, NA_real_)
fit_diag <- function(fit, d, flags) {
  r <- data.table(camera_round = d$camera_round, class = d$response_class, bin = d$Time_bin,
                  pearson = residuals(fit, type = "pearson"))
  setorder(r, class, camera_round, bin)
  lag <- r[, .(lag = suppressWarnings(cor(head(pearson, -1), tail(pearson, -1)))), by = .(class, camera_round)]
  h <- fit$outer.info$hess
  grad <- fit$outer.info$grad
  min_h <- if (is.null(h)) NA_real_ else min(eigen((h + t(h)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  max_g <- if (is.null(grad)) NA_real_ else max(abs(grad))
  data.table(rows = nrow(d), positive = sum(d$success), trials = sum(d$trials), cameras = length(unique(d$camera_id)),
             camera_rounds = length(unique(d$camera_round)), converged = isTRUE(fit$converged),
             boundary = isTRUE(fit$boundary), max_gradient = max_g, min_hessian_eigen = min_h,
             original_numerical_screen = if (is.na(max_g) || is.na(min_h)) NA else max_g < 1e-4 && min_h > -1e-8,
             rank = fit$rank, coefficients = length(coef(fit)), deviance_explained = 1 - fit$deviance / fit$null.deviance,
             pearson_dispersion = sum(r$pearson^2) / df.residual(fit),
             lag_juvenile = if (any(lag$class == "Juvenile")) mean(lag[class == "Juvenile", lag], na.rm = TRUE) else NA_real_,
             lag_female = if (any(lag$class == "Adult female")) mean(lag[class == "Adult female", lag], na.rm = TRUE) else NA_real_,
             lag_male = if (any(lag$class == "Adult male")) mean(lag[class == "Adult male", lag], na.rm = TRUE) else NA_real_,
             lag_pooled = if (any(lag$class == "Pooled species")) mean(lag[class == "Pooled species", lag], na.rm = TRUE) else NA_real_,
             warnings = paste(flags, collapse = " | "))
}

same_design <- function(fresh, saved) {
  # Re-estimate smoothing parameters; only their specification is invariant.
  signature <- function(fit) {
    lapply(fit$smooth, function(s) list(label = s$label, class = class(s), bs.dim = s$bs.dim,
      by = s$by, term = s$term, rank = s$rank, null.space.dim = s$null.space.dim,
      first.para = s$first.para, last.para = s$last.para, first.sp = s$first.sp, last.sp = s$last.sp,
      penalty_dims = lapply(s$S, dim)))
  }
  stopifnot(identical(attr(terms(fresh), "term.labels"), attr(terms(saved), "term.labels")),
            identical(fresh$family$family, saved$family$family), identical(fresh$family$link, saved$family$link),
            identical(fresh$method, saved$method), identical(signature(fresh), signature(saved)),
            identical(fresh$y, saved$y), identical(fresh$prior.weights, saved$prior.weights),
            isTRUE(all.equal(fresh$offset, saved$offset, tolerance = 0)))
}

curve_band <- function(L, fit, seed = joint$cfg$seed, nsim = joint$cfg$simulations) {
  keep <- which(colSums(abs(L)) > 1e-12)
  L <- L[, keep, drop = FALSE]
  beta <- coef(fit)[keep]
  V <- vcov(fit, unconditional = TRUE)[keep, keep, drop = FALSE]
  set.seed(seed)
  curve <- drop(L %*% beta)
  sim <- L %*% t(rmvnorm(nsim, beta, V))
  se <- apply(sim, 1L, sd)
  maxz <- apply(abs(sweep(sweep(sim, 1L, curve, "-"), 1L, pmax(se, 1e-12), "/")), 2L, max)
  critical <- unname(quantile(maxz, .95))
  data.table(Time = seq(0, 24, by = .1), estimate = curve, lower = curve - critical * se,
    upper = curve + critical * se, global_sup_P = (1 + sum(maxz >= max(abs(curve) / pmax(se, 1e-12)))) / (nsim + 1))
}

history <- read_csv("definitive_hierarchical_diel_data.csv", show_col_types = FALSE)
single_data <- function(class_i, time = "Apparent solar time", history_type_i = "Raw sightings") {
  history %>%
    filter(response_class == class_i, time_scale == time, history_type == history_type_i) %>%
    mutate(round_factor = factor(round), camera_id = factor(camera_id), camera_round = factor(camera_round)) %>%
    arrange(camera_id, round, Time_bin) %>% droplevels()
}
fit_single <- function(d, id, hierarchy, k) {
  flags <- character()
  fit <- withCallingHandlers(single$fit_model(d, id, hierarchy, k), warning = function(w) {
    flags <<- c(flags, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(fit = fit, warnings = flags)
}
single_test <- function(fit, d, id, hierarchy, k) {
  a <- as.data.table(single$extract_term_table(fit, first(d$response_class), "Audit", id, hierarchy, k,
                                              first(d$time_scale), first(d$history_type)))
  a[term %in% single$focal_terms, .(effect = names(single$focal_terms)[match(term, single$focal_terms)],
    term, EDF, statistic, raw_P = P, valid_P = clean_p(P))]
}
