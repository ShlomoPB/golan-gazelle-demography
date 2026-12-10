suppressPackageStartupMessages({library(unmarked); library(AICcmodavg); library(data.table)})
archive <- file.path("data", "predator_index_archive")
out <- "revision_checks/predator_index_uncertainty"
read <- function(f) read.csv(file.path(archive, f), check.names = FALSE)
y <- as.matrix(read("Wolf Detection History for Manuscript.csv"))
vars <- c("Path.Type", "Camera.Model", "Vegetation.Structure", "Area.Behind.Camera")
obs <- read.csv(file.path(archive, "Detection Covariates_For_MS.csv"))[vars]
obs[] <- lapply(obs, factor)
u <- unmarkedFramePCount(y, obsCovs = obs)
f <- ~ Path.Type + Camera.Model + Vegetation.Structure + Area.Behind.Camera ~ 1
history <- read("Wolf_Detection_Functions_All.csv")
h <- history[history$model == "wm10", ]
v <- sub("^[(]Intercept[)]$", "Int", colnames(unmarked:::getDesign(u, f)$V))
co <- c("lam(Int)", paste0("p(", v, ")"), "psi(psi)")
c_start <- as.numeric(h[co])
stopifnot(all(is.finite(c_start)), sum(y, na.rm = TRUE) == 908L, max(y, na.rm = TRUE) == 22L)
fixed <- pcount(f, u, K = 122L, mixture = "ZIP", engine = "C", starts = c_start,
                se = FALSE, control = list(maxit = 0L))
stopifnot(abs(fixed@AIC - h$AIC) < 1e-7, max(abs(coef(fixed)[co] - c_start)) < 1e-10)
posterior <- ranef(fixed)
value <- as.numeric(bup(posterior, stat = "mean"))
ci <- confint(posterior, level = .95)
saved <- read("Null Wolf abundance with SE.csv")
saved <- saved[saved[[1]] %in% 1:60 & !is.na(saved[[1]]), ]
saved <- saved[order(saved[[1]]), ]
gazelle <- read.csv("SiteCovs_060324.csv")$Null.Wolf.Abundance
stopifnot(identical(as.integer(saved[[1]]), 1:60), all(ci[, 1] == saved[[2]]),
          all(ci[, 2] == saved[[3]]), max(abs(value / max(value) - gazelle)) < 1e-9,
          max(abs(gazelle - saved$wolf_abundance_stand)) < 1e-10)
write.csv(data.frame(camera = 1:60, archive_mean = saved$abundance, eb_mean = value,
                     archive_index = gazelle, reconstructed_index = value / max(value),
                     lower = ci[, 1], upper = ci[, 2]),
          file.path(out, "wolf_index_provenance.csv"), row.names = FALSE)

zip_fit <- function(u, f, start, se = FALSE) {
  unmarked::pcount(f, u, mixture = "ZIP", K = 122L, engine = "TMB", starts = start,
                  se = se, control = list(maxit = 300L, reltol = 1e-9))
}
tmb_order <- c(co[-c(1, length(co))], co[c(1, length(co))])
refit <- zip_fit(u, f, unname(coef(fixed)[tmb_order]), se = TRUE)
stopifnot(refit@opt$convergence == 0L, abs(refit@AIC - fixed@AIC) < 1e-4,
          max(abs(coef(refit)[co] - c_start)) < 1e-3)
fit_pred <- unname(coef(refit)[tmb_order])
obs_stat <- Nmix.chisq(refit)$chi.square
lambda <- exp(unname(coef(refit, type = "state")))
zero <- plogis(unname(coef(refit, type = "psi")))
p <- getP(refit, na.rm = FALSE)
mask <- !is.na(y)
stopifnot(all(is.finite(p[mask])))
set.seed(20261214)
B <- 499L
sims <- replicate(B, {
  N <- rpois(nrow(y), lambda) * rbinom(nrow(y), 1L, 1 - zero)
  a <- y
  a[mask] <- rbinom(sum(mask), size = N[row(y)[mask]], prob = p[mask])
  a
}, simplify = FALSE)
run <- function(a, u, formula, start) {
  flags <- character()
  result <- tryCatch(withCallingHandlers({
    u@y <- a
    m <- zip_fit(u, formula, start)
    data.frame(statistic = AICcmodavg::Nmix.chisq(m)$chi.square, optimizer = m@opt$convergence,
               gradient = max(abs(m@TMB$gr(m@opt$par))), error = "")
  }, warning = function(w) {flags <<- c(flags, conditionMessage(w)); invokeRestart("muffleWarning")}),
    error = function(e) data.frame(statistic = NA_real_, optimizer = NA_integer_, gradient = NA_real_,
                                   error = conditionMessage(e)))
  result$warnings <- paste(unique(flags), collapse = " | ")
  result
}
draw <- function() {
  cl <- parallel::makeCluster(4L)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(unmarked)))
  parallel::clusterExport(cl, "zip_fit")
  rbindlist(parallel::parLapply(cl, sims, run, u = u, formula = f, start = fit_pred))
}
message("Refitting ", B, " historical wolf ZIP bootstrap models")
b <- draw()
b[, replicate := .I]
fwrite(b, file.path(out, "wolf_zip_bootstrap_replicates.csv"))
s <- b[optimizer == 0L & is.finite(statistic) & is.finite(gradient)]$statistic
stopifnot(length(s) > 0L)
ev <- eigen(solve(vcov(refit)), symmetric = TRUE, only.values = TRUE)$values
summary <- data.table(observed_cells = sum(mask), total = sum(y, na.rm = TRUE), K = refit@K,
  aic = refit@AIC, lambda, zero_inflation = zero, min_hessian_eigen = min(ev),
  max_gradient = max(abs(refit@TMB$gr(refit@opt$par))), attempted = B, valid = length(s),
  observed = obs_stat, simulated_mean = mean(s), c_hat = obs_stat / mean(s), exceedances = sum(s >= obs_stat),
  plus_one_p = (1 + sum(s >= obs_stat)) / (1 + length(s)), warns = sum(b$warnings != ""))
fwrite(summary, file.path(out, "wolf_zip_bootstrap_summary.csv"))
print(summary)
