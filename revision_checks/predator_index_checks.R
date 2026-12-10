source("revision_checks/common.R")
library(unmarked)
archive <- file.path("data", "predator_index_archive")

uncertainty <- rbindlist(lapply(c("Wolf", "Jackal"), function(species) {
  file <- file.path(archive, paste0("Null ", species, " abundance with SE.csv"))
  d <- read_table(file)
  setnames(d, 1L, "camera")
  d <- d[!is.na(camera)][order(camera)]
  index <- d[[paste0(tolower(species), "_abundance_stand")]]
  archived_index <- if (species == "Wolf") site$Null.Wolf.Abundance else site$null.jackal.abundance
  stopifnot(identical(d$camera, 1:60), max(abs(index - archived_index)) < 1e-8,
            max(abs(index - d$abundance / max(d$abundance))) < 1e-8)
  width <- d[["97.50%"]] - d[["2.50%"]]
  normalized_width <- width / max(d$abundance)
  data.table(species, cameras = nrow(d), index_mean = mean(index), index_sd = sd(index),
             median_interval_width_index_units = median(normalized_width),
             min_interval_width_index_units = min(normalized_width),
             max_interval_width_index_units = max(normalized_width),
             median_interval_width_in_site_SD = median(normalized_width) / sd(index),
             rows_archived_SE_equals_interval_width = sum(abs(d$SE - width) < 1e-7))
}))
save_table(uncertainty, "predator_index_uncertainty")

selection <- rbindlist(lapply(c("Wolf", "Jackal"), function(species) {
  d <- read_table(file.path(archive, paste0(species, "_Detection_Functions_All.csv")))
  d[order(AIC), .(species, candidates = nrow(d), model, formula, AIC, delta, AICwt, Converge)][1:2]
}))
save_table(selection, "predator_archived_detection_selections")

workshop_file <- file.path(archive, "verification_only", "SEMWorkshop270624.RData")
if (file.exists(workshop_file)) {
  workspace <- new.env(parent = emptyenv())
  keys <- load(workshop_file, envir = workspace)
  gof <- keys[vapply(keys, function(key) inherits(workspace[[key]], "Nmix.chisq"), logical(1))]
  if (length(gof)) {
    summary <- rbindlist(lapply(gof, function(key) {
      x <- workspace[[key]]
      data.table(object = key, replicates = as.numeric(x$nsim)[1],
                 discrepancy = as.numeric(x$chi.square)[1],
                 simulated_p = as.numeric(x$p.value)[1], c_hat = as.numeric(x$c.hat.est)[1],
                 index_fit_attribution = "Unverified: archive object omits fitted model identity")
    }))
    save_table(summary, "predator_archived_gof_provenance")
  }
}

jackal <- as.matrix(read_table(file.path(archive, "Canis_aureus_Abundance.csv")))
archived_obs <- read_table(file.path(archive, "Detection Covariates_For_MS.csv"))
det_names <- c("Path.Type", "Camera.Model", "Vegetation.Structure", "Area.Behind.Camera")
stopifnot(identical(dim(jackal), c(60L, 7L)), nrow(archived_obs) == 420L,
          all(complete.cases(archived_obs[, ..det_names])[as.vector(t(!is.na(jackal)))]))
formula <- ~ Path.Type + Camera.Model + Vegetation.Structure + Area.Behind.Camera ~ 1
obs_factors <- as.data.frame(lapply(archived_obs[, ..det_names], factor))
frame <- unmarkedFramePCount(y = jackal, obsCovs = obs_factors)
K_default <- max(jackal, na.rm = TRUE) + 100L
design <- unmarked:::getDesign(frame, formula)
det_labels <- sub("^\\(Intercept\\)$", "Int", colnames(design$V))
archived_jackal <- read_table(file.path(archive, "Jackal_Detection_Functions_All.csv"))[model == "jm10"]
det_start <- as.numeric(archived_jackal[, paste0("p(", det_labels, ")"), with = FALSE])
poisson_start <- c(det_start, archived_jackal[["lam(Int)"]])
stopifnot(all(is.finite(poisson_start)))

diagnose <- function(fit, mixture, K) {
  if (inherits(fit, "error")) {
    return(data.table(mixture, K, error = conditionMessage(fit)))
  }
  state <- exp(unname(coef(fit, type = "state"))[1])
  size <- if (mixture == "NB") exp(unname(coef(fit, type = "alpha"))[1]) else Inf
  p <- matrix(predict(fit, type = "det")$Predicted, nrow = 60, byrow = TRUE)
  stopifnot(all(is.finite(p[!is.na(jackal)])))
  mean_count <- state * p
  variance_count <- mean_count + mean_count^2 / size
  statistic <- function(y) sum((y - mean_count)^2 / variance_count, na.rm = TRUE)
  observed <- statistic(jackal)
  # One latent count per site per simulation preserves replicate dependence.
  set.seed(20261202)
  simulated <- replicate(999L, {
    N <- if (mixture == "NB") rnbinom(60, mu = state, size = size) else rpois(60, state)
    draw <- matrix(rbinom(sum(!is.na(jackal)), size = rep(N, 7)[!is.na(jackal)],
                         prob = p[!is.na(jackal)]), ncol = 1)
    counts <- jackal
    counts[!is.na(counts)] <- draw
    statistic(counts)
  })
  covariance <- vcov(fit)
  data.table(mixture, K, aic = fit@AIC, optimizer = fit@opt$convergence,
             covariance_pd = all(is.finite(covariance)) &&
               min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values) > 0,
             state_mean = state, nb_size = size,
             state_tail_above_K = if (mixture == "NB") {
               pnbinom(K, mu = state, size = size, lower.tail = FALSE)
             } else ppois(K, state, lower.tail = FALSE),
             pearson_observed = observed, pearson_replicate_mean = mean(simulated),
             pearson_observed_over_expected = observed / mean(simulated),
             plug_in_tail_probability = (1 + sum(simulated >= observed)) / 1000,
             observed_round_counts = sum(!is.na(jackal)), sites = nrow(jackal))
}

fit_index <- function(mixture, K, start = NULL) {
  message("Jackal ", mixture, " / K = ", K)
  warnings <- character()
  parameters <- list(formula = formula, data = frame, K = K, mixture = mixture,
                     engine = "TMB", control = list(maxit = 220, reltol = 1e-8))
  if (!is.null(start)) parameters$starts <- start
  fit <- tryCatch(withCallingHandlers(do.call(pcount, parameters),
                  warning = function(w) {
                    warnings <<- c(warnings, conditionMessage(w))
                    invokeRestart("muffleWarning")
                  }), error = identity)
  list(fit = fit, row = diagnose(fit, mixture, K)[,
    warnings := paste(unique(warnings), collapse = " | ")])
}

models <- lapply(c(K_default, 2L * K_default), function(K) {
  poisson <- fit_index("P", K, poisson_start)
  nb <- fit_index("NB", K, c(poisson_start, log(3)))
  rbind(poisson$row, nb$row, fill = TRUE)
})
diagnostics <- rbindlist(models, fill = TRUE)
diagnostics[, delta_aic_within_K := aic - min(aic, na.rm = TRUE), by = K]
save_table(diagnostics, "predator_jackal_mixture_sensitivity")
