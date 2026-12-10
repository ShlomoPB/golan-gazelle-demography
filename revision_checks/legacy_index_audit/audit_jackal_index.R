# Run from the gazelle repository: Rscript revision_checks/legacy_index_audit/audit_jackal_index.R
#   [bootstrap replicates] [workers]. Separate legacy comparisons require optional inputs.
suppressPackageStartupMessages({library(unmarked); library(AICcmodavg)})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
B <- if (length(args) >= 1L) as.integer(args[1]) else 999L
workers <- if (length(args) == 2L) as.integer(args[2]) else 4L
stopifnot(B > 0L, workers > 0L)
out <- "revision_checks/legacy_index_audit"
save_csv <- function(d, name) write.csv(d, file.path(out, paste0(name, ".csv")), row.names = FALSE)
w <- file.path("data", "predator_index_archive")
optional <- file.path(w, "verification_only")
release <- optional
read <- function(dir, name) read.csv(file.path(dir, name), check.names = FALSE)
count_file <- "Canis_aureus_Abundance.csv"
obs_file <- "Detection Covariates_For_MS.csv"
obs2_file <- "ObsCovs_050524.csv"
site_file <- "SiteCovs_060324.csv"
pub <- file.path(optional, "published_data")
have_legacy <- all(file.exists(c(
  file.path(pub, c(site_file, obs2_file, count_file)),
  file.path(optional, c("SEMWorkshop270624.RData", "Jackal_null_abundance_with_SE.csv"))
)))
site <- read.csv(file.path(w, site_file))
current <- read.csv(site_file)
ids <- site$Camera.ID
stopifnot(identical(as.integer(ids), 1:60), identical(ids, current$Camera.ID))
obs <- read.csv(file.path(w, obs_file))
obs_current <- read.csv(obs2_file)
y <- as.matrix(read(w, count_file))
det <- c("Path.Type", "Camera.Model", "Vegetation.Structure", "Area.Behind.Camera")
mask <- !is.na(y)
observed <- as.vector(t(mask))
K <- 302L
stopifnot(identical(dim(y), c(60L, 7L)),
          sum(mask) == 344L, K == max(y, na.rm = TRUE) + 100L,
          all(complete.cases(obs[observed, det])))
factors <- function(d) {
  is_char <- vapply(d, is.character, logical(1))
  d[is_char] <- lapply(d[is_char], factor)
  d
}
site_model <- factors(read.csv(file.path(w, site_file)))
frame <- unmarkedFramePCount(y, siteCovs = site_model, obsCovs = factors(obs))
f_null <- ~ Path.Type + Camera.Model + Vegetation.Structure + Area.Behind.Camera ~ 1
f_top <- ~ Path.Type + Camera.Model + Vegetation.Structure + Area.Behind.Camera ~
  Jackal.Culling * Nature.Reserves + Null.Wolf.Abundance
det_v <- colnames(unmarked:::getDesign(frame, f_null)$V)
coef_names <- c(paste0("p(", sub("^[(]Intercept[)]$", "Int", det_v), ")"), "lam(Int)")
historical <- read(w, "Jackal_Detection_Functions_All.csv")
historical <- historical[historical$model == "jm10", ]
stopifnot(nrow(historical) == 1L)
start <- as.numeric(historical[coef_names])
stopifnot(all(is.finite(start)))
fit_tmb <- function(formula, data, start, se = FALSE) {
  unmarked::pcount(formula, data, K = 302L, mixture = "P", engine = "TMB",
                  starts = start, se = se, control = list(maxit = 300L, reltol = 1e-9))
}
message("Refitting the historical null specification")
fit <- fit_tmb(f_null, frame, start, se = TRUE)
c_fit <- pcount(f_null, frame, K = K, mixture = "P", engine = "C",
                starts = c(tail(start, 1), head(start, -1)), se = FALSE,
                control = list(maxit = 300L, reltol = 1e-9))
stopifnot(abs(fit@AIC - historical$AIC) < 1e-4, abs(fit@AIC - c_fit@AIC) < 1e-4,
          fit@opt$convergence == 0, c_fit@opt$convergence == 0,
          max(abs(coef(fit) - coef(c_fit))) < 1e-3)

obs_stat <- Nmix.chisq(fit)$chi.square
if (have_legacy) {
site_pub <- read.csv(file.path(pub, site_file))
obs_pub <- read.csv(file.path(pub, obs2_file))
stopifnot(identical(ids, site_pub$Camera.ID), identical(y, as.matrix(read(pub, count_file))),
          identical(obs_pub$Camera.Number, rep(1:60, each = 7)),
          identical(obs_pub$Round.Number, rep(1:7, 60)))
workspace <- new.env(parent = emptyenv())
load(file.path(optional, "SEMWorkshop270624.RData"), envir = workspace)
arch_boot <- workspace$obs.boot
workshop_fit <- workspace$jm101
stopifnot(isTRUE(all.equal(Nmix.chisq(workshop_fit)$chi.square, arch_boot$chi.square, tolerance = 1e-10)))
top_start <- c(coef(workshop_fit, type = "det"), unname(coef(workshop_fit, type = "state"))[1:3],
               0, unname(coef(workshop_fit, type = "state"))[4])
fit_top <- fit_tmb(f_top, frame, unname(top_start), se = TRUE)

raw <- read(w, "Null Jackal abundance with SE.csv")
raw <- raw[!is.na(raw[[1]]), ]; raw <- raw[order(raw[[1]]), ]
sup_export <- read(release, "Jackal_null_abundance_with_SE.csv")
stopifnot(identical(as.integer(raw[[1]]), 1:60), nrow(sup_export) == 60L)
re <- ranef(fit)
ci <- confint(re, level = 0.95)
eb_mean <- as.vector(bup(re, stat = "mean"))
# Recover exact plug-in posterior summaries at the exported historical coefficients.
arch_parameters <- pcount(f_null, frame, K = K, mixture = "P", engine = "C",
                           starts = c(tail(start, 1), head(start, -1)), se = FALSE,
                           control = list(maxit = 0L))
stopifnot(max(abs(coef(arch_parameters)[coef_names] - start)) < 1e-10)
arch_re <- ranef(arch_parameters)
arch_eb_mean <- as.vector(bup(arch_re, stat = "mean"))
arch_ci <- confint(arch_re, level = 0.95)
arch_width <- raw[["97.50%"]] - raw[["2.50%"]]
audit <- data.frame(camera = ids, archive_mean = raw$abundance, refit_eb_mean = eb_mean,
                    eb_mean_at_archived_coefficients = arch_eb_mean,
                    archive_lower = raw[["2.50%"]], refit_eb_lower = ci[, 1],
                    lower_at_archived_coefficients = arch_ci[, 1],
                    archive_upper = raw[["97.50%"]], refit_eb_upper = ci[, 2],
                    upper_at_archived_coefficients = arch_ci[, 2],
                    archive_SE = raw$SE, interval_width = arch_width,
                    historical_SEM_weight = site$Jackal_10.SE, public_SEM_weight = site_pub$Jackal_10.SE,
                    export_500_draw_mean = sup_export$mean, export_500_draw_SD = sup_export$SE,
                    export_500_draw_index = sup_export$activity_norm,
                    archive_index = raw$jackal_abundance_stand,
                    refit_eb_index = eb_mean / max(eb_mean), public_index = site_pub$null.jackal.abundance,
                    index_at_archived_coefficients = arch_eb_mean / max(arch_eb_mean),
                    gazelle_index = current$null.jackal.abundance)
stopifnot(identical(audit$archive_index, audit$gazelle_index),
          identical(audit$archive_index, audit$public_index),
          all(arch_width == raw$SE), max(abs(site$Jackal_10.SE - 10 / arch_width)) < 1e-8,
          identical(site$Jackal_10.SE, site_pub$Jackal_10.SE))
save_csv(audit, "site_index_verification")

cols <- c(det, "Days.Operational")
obs_comparisons <- function(candidate, label) {
  lhs <- obs[cols]; rhs <- candidate[cols]
  different <- mapply(function(a, b) {
    ans <- is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b)
    ans[is.na(ans)] <- FALSE
    ans
  }, lhs, rhs)
  data.frame(candidate = label, variable = cols, different_all_slots = colSums(different),
             different_used_slots = colSums(different[observed, , drop = FALSE]))
}
save_csv(rbind(obs_comparisons(obs_pub, "2025 public ObsCovs_050524"),
               obs_comparisons(obs_current, "gazelle ObsCovs_050524"),
               obs_comparisons(obsCovs(workshop_fit@data), "workshop fitted frame")),
         "input_comparison")
stopifnot(all(workshop_fit@data@y[mask] == y[mask]),
          identical(unname(is.na(workshop_fit@data@y)), unname(!mask)))
legacy_mean <- mean(arch_boot$t.star)
save_csv(data.frame(
  model = c("index null", "workshop integrated without wolf", "published integrated with wolf (refit)"),
  formula = sapply(list(fit, workshop_fit, fit_top), function(x) paste(deparse(formula(x)), collapse = " ")),
  aic = c(fit@AIC, workshop_fit@AIC, fit_top@AIC),
  K = c(fit@K, workshop_fit@K, fit_top@K),
  optimizer = sapply(list(fit, workshop_fit, fit_top), function(x) x@opt$convergence),
  chi_square = c(obs_stat, arch_boot$chi.square, Nmix.chisq(fit_top)$chi.square),
  archived_c_hat = c(NA, arch_boot$c.hat.est, 27.5),
  archived_nsim = c(NA, arch_boot$nsim, NA), archived_simulated_mean = c(NA, legacy_mean, NA)),
  "historical_model_comparison")
save_csv(data.frame(parameter = names(coef(fit_top)), estimate = unname(coef(fit_top)),
                    se = unname(sqrt(diag(vcov(fit_top))))), "integrated_coefficients")
} else {
  message("Optional historical-comparison files are absent; recorded comparisons are unchanged.")
}
save_csv(data.frame(
  parameter = names(coef(fit)), archived_index_coefficient = start[match(names(coef(fit)), coef_names)],
  refit_tmb = unname(coef(fit)), refit_c = unname(coef(c_fit))), "null_coefficients")

run_replicate <- function(y_sim, frame, formula, start) {
  warnings <- character()
  answer <- tryCatch(withCallingHandlers({
    frame@y <- y_sim
    m <- fit_tmb(formula, frame, start)
    data.frame(statistic = AICcmodavg::Nmix.chisq(m)$chi.square, convergence = m@opt$convergence,
               gradient_max = max(abs(m@TMB$gr(m@opt$par))), error = "")
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    data.frame(statistic = NA_real_, convergence = NA_integer_, gradient_max = NA_real_, error = conditionMessage(e))
  })
  answer$warnings <- paste(unique(warnings), collapse = " | ")
  answer
}
set.seed(20261203)
# One latent count per camera, conditionally independent counts on observed visits only.
state <- exp(unname(coef(fit, type = "state")))
p <- getP(fit, na.rm = FALSE)
stopifnot(all(is.finite(p[mask])))
sim <- replicate(B, {
  N <- rpois(nrow(y), state)
  y_sim <- y
  y_sim[mask] <- rbinom(sum(mask), size = N[row(y)[mask]], prob = p[mask])
  y_sim
}, simplify = FALSE)
message("Refitting ", B, " parametric-bootstrap replicates on ", workers, " workers")
fit_start <- unname(coef(fit)[coef_names])
bootstrap <- function() {
  if (workers == 1L) return(lapply(sim, run_replicate, frame = frame, formula = f_null, start = fit_start))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(unmarked)))
  parallel::clusterExport(cl, "fit_tmb")
  parallel::parLapply(cl, sim, run_replicate, frame = frame, formula = f_null, start = fit_start)
}
draws <- do.call(rbind, bootstrap())
draws$replicate <- seq_len(B)
save_csv(draws, "bootstrap_replicates")
ok <- with(draws, convergence == 0 & is.finite(statistic) & is.finite(gradient_max))
ok[is.na(ok)] <- FALSE
s <- draws$statistic[ok]
stopifnot(length(s) > 0L)
hessian_ev <- eigen(solve(vcov(fit)), symmetric = TRUE, only.values = TRUE)$values
summary <- data.frame(
  R = as.character(getRversion()), unmarked = as.character(packageVersion("unmarked")),
  AICcmodavg = as.character(packageVersion("AICcmodavg")), seed = 20261203L,
  sites = nrow(y), used_rounds = sum(mask), total_counts = sum(y, na.rm = TRUE),
  effort_days = sum(obs$Days.Operational, na.rm = TRUE), K = K, AIC = fit@AIC,
  optimizer = fit@opt$convergence, observed_gradient_max = max(abs(fit@TMB$gr(fit@opt$par))),
  observed_min_hessian_eigenvalue = min(hessian_ev), state_mean = state,
  state_tail_above_K = ppois(K, state, lower.tail = FALSE),
  attempted = B, converged = length(s), errors = sum(draws$error != ""),
  fits_with_warning = sum(draws$warnings != ""), max_bootstrap_gradient = max(draws$gradient_max[ok]),
  observed_pearson = obs_stat, bootstrap_mean = mean(s), bootstrap_sd = sd(s),
  bootstrap_min = min(s), bootstrap_max = max(s), c_hat = obs_stat / mean(s),
  exceedances = sum(s >= obs_stat), plus_one_p = (1 + sum(s >= obs_stat)) / (1 + length(s)))
save_csv(summary, "bootstrap_summary")
print(summary)
