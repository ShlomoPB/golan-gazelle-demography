# Run from the repository root with the original prepared gazelle *_spNMix_data.rds inputs.
suppressPackageStartupMessages(library(glmmTMB))
source("revision_checks/round3/common.R")

spatial_dir <- file.path(r3, "spatial")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript conditional_jackal_slopes.R [output_directory]")
out_dir <- if (length(args)) args[[1L]] else spatial_dir
keys <- c("female", "male", "fawn")
spatial_script <- file.path(spatial_dir, "run_spatial.R")
helpers <- "revision_checks/round2/common.R"
reference <- file.path(spatial_dir, "spatial_refits.csv")
inputs <- c(spatial_script, helpers, "revision_checks/common.R", "revision_checks/round3/common.R",
            reference, "ObsCovs_050524.csv", "SiteCovs_060324.csv", histories,
            paste0("gazelle_", keys, "_spNMix_data.rds"))
missing <- inputs[!file.exists(inputs)]
if (length(missing)) stop("Missing original inputs: ", paste(missing, collapse = ", "))
hashes <- input_hashes(inputs)
suffix <- "_conditional_jackal_slopes"
fit_paths <- file.path(out_dir, paste0("spatial_encounter_nonspatial_", keys, ".rds"))
csv_path <- file.path(out_dir, "conditional_jackal_slopes.csv")
outputs <- c(fit_paths, csv_path, file.path(out_dir, paste0(c("input_checksums", "session_info"),
                                                           suffix, c(".csv", ".txt"))))
check_new_paths <- function() {
  occupied <- outputs[file.exists(outputs)]
  if (length(occupied)) stop("Refusing to overwrite: ", paste(occupied, collapse = ", "),
                             ". Specify a new output directory to reproduce these fits.")
}
check_new_paths()

# Import only the original formula and helpers, not the spatial analysis runner.
take(spatial_script, "f", environment())
take(helpers, c("adult_data", "fit_glmm"), environment())
single <- setNames(lapply(names(class_names), function(key) {
  inp <- adult_data(key)
  a <- obs[, .(camera = factor(`Camera Number`), round = factor(`Round Number`), effort_days = Days.Operational)]
  a[, `:=`(count = as.vector(t(inp$y)), cattle = as.vector(t(inp$det.covs$cattle_sightings.z)))]
  a[, `:=`(wolf_z = site$wolf_z[as.integer(camera)], jackal_z = site$jackal_z[as.integer(camera)],
            open_z = site$open_z[as.integer(camera)], human_z = site$human_z[as.integer(camera)],
            polygon = factor(site$Polygon.Name[as.integer(camera)]))]
  a <- a[effort_days > 0]
  stopifnot(nrow(a) == 344L, sum(a$effort_days) == 5999L)
  fit_glmm(f, a, nbinom2())
}), names(class_names))

terms <- c("wolf_z", "jackal_z", "wolf_z:jackal_z")
ref <- fread(reference)[variant == "Nonspatial" & term %in% terms]
checks <- rbindlist(lapply(keys, function(k) {
  r <- ref[key == k]
  stopifnot(nrow(r) == length(terms), setequal(r$term, terms), all(is.finite(r$estimate)))
  fit <- single[[k]]$fit
  beta <- unname(fixef(fit)$cond[terms])
  original <- r$estimate[match(terms, r$term)]
  data.table(class = class_names[[k]], term = terms, convergence = fit$fit$convergence,
             hessian_pd = isTRUE(fit$sdr$pdHess), original, refit = beta, difference = beta - original)
}))
print(checks[, .(convergence = convergence[1L], hessian_pd = hessian_pd[1L],
                  max_abs_coefficient_difference = max(abs(difference))), by = class])
if (!all(is.finite(checks$difference)) || !all(checks$convergence == 0L) ||
    !all(checks$hessian_pd) || any(abs(checks$difference) > 1e-6)) {
  print(checks, digits = 12)
  stop("Refits failed the convergence, Hessian, or 1e-6 coefficient check. No outputs written.")
}

w <- c(-1, -0.45, 0, 0.45, 1)
j <- "jackal_z"
i <- "wolf_z:jackal_z"
crit <- qnorm(0.975)
res <- rbindlist(lapply(keys, function(k) {
  fit <- single[[k]]$fit
  beta <- fixef(fit)$cond
  V <- vcov(fit)$cond
  slope <- unname(beta[j] + w * beta[i])
  var <- V[j, j] + w^2 * V[i, i] + 2 * w * V[j, i]
  stopifnot(all(is.finite(var)), all(var > 0))
  se <- sqrt(var)
  lower <- slope - crit * se
  upper <- slope + crit * se
  z <- slope / se
  data.table(class = class_names[[k]], wolf_z = w, slope, se, lower, upper, z,
             p = 2 * pnorm(-abs(z)), pct_change = 100 * expm1(slope),
             pct_lower = 100 * expm1(lower), pct_upper = 100 * expm1(upper))
}))

stopifnot(identical(hashes, input_hashes(names(hashes))))
check_new_paths()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (k in seq_along(keys)) saveRDS(single[[keys[k]]]$fit, fit_paths[k])
fwrite(res, csv_path)
finish(out_dir, hashes, suffix)

display <- res[, .(class, wolf_z, slope = sprintf("%.3f", slope), se = sprintf("%.3f", se),
                   CI95 = sprintf("[%.3f, %.3f]", lower, upper), z = sprintf("%.3f", z),
                   p = formatC(p, digits = 3L, format = "g"),
                   pct_change_CI95 = sprintf("%.1f [%.1f, %.1f]", pct_change, pct_lower, pct_upper))]
cat("\n| Class | Wolf z | Slope | SE | Wald 95% CI | z | P | % change [95% CI] |\n",
    "|---|---:|---:|---:|---:|---:|---:|---:|\n", sep = "")
writeLines(apply(display, 1L, function(row) paste0("| ", paste(trimws(row), collapse = " | "), " |")))
