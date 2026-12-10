# From the repository root: Rscript revision_checks/original_index_propagation/recover_posteriors.R
suppressPackageStartupMessages(library(unmarked))
archive <- file.path("data", "predator_index_archive")
out <- Sys.getenv("GAZELLE_AUDIT_OUTPUT_DIR", unset = "revision_checks/original_index_propagation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
read_archive <- function(f) read.csv(file.path(archive, f), check.names = FALSE)
site <- read.csv("SiteCovs_060324.csv")
legacy_site <- read.csv(file.path(archive, "SiteCovs_060324.csv"))
stopifnot(identical(as.integer(site$Camera.ID), 1:60), identical(legacy_site$Camera.ID, site$Camera.ID))
det <- c("Path.Type", "Camera.Model", "Vegetation.Structure", "Area.Behind.Camera")
obs <- read.csv(file.path(archive, "Detection Covariates_For_MS.csv"))[det]
obs[] <- lapply(obs, factor)
f <- ~ Path.Type + Camera.Model + Vegetation.Structure + Area.Behind.Camera ~ 1

recover <- function(species, count_file, model_id, mixture, K, index_col, expected_cells, expected_total) {
  archive_fits <- paste0(species, "_Detection_Functions_All.csv")
  archive_eb <- paste("Null", species, "abundance with SE.csv")
  y <- as.matrix(read_archive(count_file))
  mask <- as.vector(t(!is.na(y)))
  stopifnot(identical(dim(y), c(60L, 7L)), sum(mask) == expected_cells,
            sum(y, na.rm = TRUE) == expected_total, nrow(obs) == length(y),
            max(y, na.rm = TRUE) + 100 == K, all(complete.cases(obs[mask, ])))
  u <- unmarkedFramePCount(y, obsCovs = obs)
  h <- subset(read_archive(archive_fits), model == model_id)
  X <- model.matrix(reformulate(det), data = obs[mask, ])
  pnames <- paste0("p(", sub("^[(]Intercept[)]$", "Int", colnames(X)), ")")
  cn <- c("lam(Int)", pnames, if (mixture == "ZIP") "psi(psi)")
  theta <- as.numeric(h[cn])
  stopifnot(nrow(h) == 1L, all(is.finite(theta)))
  # A model object at archived coefficients, with the optimizer disabled.
  fit <- pcount(f, u, K = K, mixture = mixture, engine = "C", starts = theta,
                se = FALSE, control = list(maxit = 0L))
  stopifnot(max(abs(coef(fit)[cn] - theta)) < 1e-10, abs(fit@AIC - h$AIC) < 1e-7)
  re <- ranef(fit)
  pmf <- re@post[, , 1]
  n <- 0:K
  mu <- as.numeric(bup(re, stat = "mean"))
  ci <- confint(re, level = .95)
  raw <- read_archive(archive_eb)
  raw <- raw[raw[[1]] %in% 1:60, ]
  raw <- raw[order(raw[[1]]), ]
  width <- ci[, 2] - ci[, 1]
  archived <- site[[index_col]]
  stopifnot(identical(as.integer(raw[[1]]), 1:60), all(ci[, 1] == raw[[2]]), all(ci[, 2] == raw[[3]]),
            all(raw$SE == width), max(abs(mu - raw$abundance)) < 1e-6,
            max(abs(mu / max(mu) - archived)) < 1e-8,
            max(abs(raw[[6]] - archived)) < 1e-10, identical(archived, legacy_site[[index_col]]))
  sem_weight <- legacy_site[[paste0(species, "_10.SE")]]
  stopifnot(max(abs(sem_weight[width > 0] - 10 / width[width > 0])) < 1e-8)

  # Independent log-domain calculation also supplies the marginal likelihood and tail check.
  pj <- seq_along(pnames) + 1L
  calc_p <- function(b) plogis(drop(X %*% b[pj]))
  stopifnot(max(abs(calc_p(theta) - as.vector(t(getP(fit, na.rm = FALSE)))[mask])) < 1e-12)
  cells <- split(seq_len(sum(mask)), rep(1:60, each = 7)[mask])
  yy <- as.vector(t(y))[mask]
  evaluate <- function(b, limit, historical_ranef = FALSE) {
    s <- 0:limit
    lambda <- exp(b[1])
    # In unmarked 1.5.0, ZIP ranef uses predict(type = 'state'), the marginal mean.
    if (historical_ranef && mixture == "ZIP") lambda <- lambda * plogis(tail(b, 1), lower.tail = FALSE)
    prior <- dpois(s, lambda, log = TRUE)
    if (mixture == "ZIP") {
      prior <- prior + plogis(tail(b, 1), lower.tail = FALSE, log.p = TRUE)
      prior[1] <- log(exp(prior[1]) + plogis(tail(b, 1)))
    }
    p <- calc_p(b)
    ll <- vapply(cells, function(j) {
      a <- prior
      for (i in j) a <- a + dbinom(yy[i], s, p[i], log = TRUE)
      a
    }, numeric(length(s)))
    center <- apply(ll, 2, max)
    b0 <- exp(sweep(ll, 2, center))
    denom <- colSums(b0)
    list(pmf = t(sweep(b0, 2, denom, "/")), nll = -sum(center + log(denom)))
  }
  likelihood <- evaluate(theta, K)
  direct <- evaluate(theta, K, historical_ranef = TRUE)
  likelihood_mean <- drop(likelihood$pmf %*% n)
  stopifnot(max(abs(direct$pmf - pmf)) < 1e-10,
            abs(2 * (likelihood$nll + length(theta)) - h$AIC) < 1e-7,
            identical(as.integer(colnames(pmf)), n), max(abs(rowSums(pmf) - 1)) < 1e-12)
  expanded <- evaluate(theta, 3L * K, historical_ranef = TRUE)$pmf
  stopifnot(max(expanded[, ncol(expanded)]) < 1e-12)
  above_K <- rowSums(expanded[, -(seq_along(n)), drop = FALSE])
  mean_expanded <- drop(expanded %*% (0:(3L * K)))
  sd_eb <- sqrt(rowSums(pmf * (matrix(n, nrow(pmf), length(n), byrow = TRUE) - mu)^2))

  # Diagnostic only: first-order shared-parameter covariance, not sampled downstream.
  information <- optimHess(theta, function(b) evaluate(b, K)$nll)
  min_info <- min(eigen(information, symmetric = TRUE, only.values = TRUE)$values)
  delta <- vapply(seq_along(theta), function(j) {
    step <- numeric(length(theta))
    step[j] <- 1e-4
    drop((evaluate(theta + step, K, TRUE)$pmf - evaluate(theta - step, K, TRUE)$pmf) %*% n) / (2 * step[j])
  }, numeric(60))
  if (min_info > 0) {
    vc <- solve(information)
    shared <- delta %*% vc %*% t(delta)
    total <- shared + diag(sd_eb^2)
    r <- cov2cor(total)[upper.tri(total)]
    param_ratio <- sqrt(diag(vc)) / as.numeric(h[paste0("SE", cn)])
  } else {
    shared <- matrix(NA_real_, 60L, 60L)
    r <- param_ratio <- NA_real_
  }

  sites <- data.frame(species, camera = 1:60, count_total = rowSums(y, na.rm = TRUE),
                      archived_mean = raw$abundance, recovered_mean = mu, conditional_sd = sd_eb,
                      archived_lower = raw[[2]], archived_upper = raw[[3]], lower = ci[, 1], upper = ci[, 2],
                      archived_SE = raw$SE, interval_width = width, sem_weight, archived_score = archived,
                      archived_z = as.numeric(scale(archived)), mass_at_K = pmf[, K + 1L],
                      mass_K_minus_5_to_K = rowSums(pmf[, (K - 5L:0L) + 1L, drop = FALSE]),
                      mass_above_K_at_same_parameters = above_K, mean_at_3K_same_parameters = mean_expanded,
                      likelihood_conditional_mean_at_K = likelihood_mean,
                      delta_method_shared_parameter_sd = sqrt(diag(shared)))
  summary <- data.frame(species, model_id, mixture, K, expected_cells, expected_total, archived_AIC = h$AIC,
                        lambda = exp(theta[1]), zero_inflation = if (mixture == "ZIP") plogis(tail(theta, 1)) else 0,
                        max_mean_delta = max(abs(mu - raw$abundance)),
                        max_score_delta = max(abs(mu / max(mu) - archived)),
                        max_pmf_delta = max(abs(pmf - direct$pmf)), n_bounds_match = sum(ci[, 1] == raw[[2]] & ci[, 2] == raw[[3]]),
                        all_widths_match_SE = all(width == raw$SE),
                        max_mean_difference_from_likelihood = max(abs(likelihood_mean - mu)),
                        max_difference_from_likelihood_in_archived_z = max(abs(likelihood_mean - mu)) / sd(mu),
                        max_total_variation_from_likelihood = max(rowSums(abs(likelihood$pmf - pmf))) / 2,
                        median_conditional_sd = median(sd_eb), archived_mean_sd = sd(mu),
                        median_conditional_SD_in_archived_z = median(sd_eb) / sd(mu),
                        max_mass_at_K = max(sites$mass_at_K), max_mass_last_6 = max(sites$mass_K_minus_5_to_K),
                        camera_max_above_K = which.max(above_K), max_mass_above_K = max(above_K),
                        cameras_above_K_gt_001 = sum(above_K > .01), max_mean_shift_at_3K = max(abs(mean_expanded - mu)),
                        min_information_eigenvalue = min_info, min_computed_to_archived_param_SE = min(param_ratio),
                        max_computed_to_archived_param_SE = max(param_ratio),
                        median_shared_parameter_sd = median(sqrt(diag(shared))),
                        max_abs_delta_method_site_correlation = max(abs(r)),
                        median_abs_delta_method_site_correlation = median(abs(r)))
  list(pmf = pmf, n = n, mu = mu, sites = sites, summary = summary,
       scale = c(max_mean = max(mu), center = mean(archived), sd = sd(archived)), shared = shared,
       files = c(count_file, archive_fits, archive_eb))
}

wolf <- recover("Wolf", "Wolf Detection History for Manuscript.csv", "wm10", "ZIP", 122L,
                "Null.Wolf.Abundance", 343L, 908L)
jackal <- recover("Jackal", "Canis_aureus_Abundance.csv", "jm10", "P", 302L,
                  "null.jackal.abundance", 344L, 11084L)
save_csv(rbind(wolf$sites, jackal$sites), "site_posterior_verification")
save_csv(rbind(wolf$summary, jackal$summary), "posterior_diagnostics")
save_csv(rbind(data.frame(species = "Wolf", t(wolf$scale)),
               data.frame(species = "Jackal", t(jackal$scale))), "archived_scaling")
src <- c(file.path(archive, c(wolf$files, jackal$files, "Detection Covariates_For_MS.csv", "SiteCovs_060324.csv")),
         "SiteCovs_060324.csv")
save_csv(data.frame(source = c(rep("Legacy", 8L), "Gazelle"), file = basename(src),
                    md5 = unname(tools::md5sum(src))), "index_input_checksums")
saveRDS(list(wolf = wolf, jackal = jackal), file.path(out, "historical_conditional_posteriors.rds"))

set.seed(20261203)
B <- 100L
draw <- function(x) t(vapply(seq_len(60), function(i) sample(x$n, B, replace = TRUE, prob = x$pmf[i, ]), integer(B)))
wn <- draw(wolf)
jn <- draw(jackal)
z <- function(n, x) (n / x$scale["max_mean"] - x$scale["center"]) / x$scale["sd"]
wz <- z(wn, wolf)
jz <- z(jn, jackal)
draws <- data.frame(draw = rep(seq_len(B), each = 60), camera = rep(1:60, B),
                    wolf_n = c(wn), jackal_n = c(jn), wolf_z = c(wz), jackal_z = c(jz))
save_csv(draws, "model_conditional_index_draws")
draw_diag <- data.frame(draw = seq_len(B),
                        rms_displacement = sqrt((colMeans((wz - wolf$sites$archived_z)^2) +
                                                   colMeans((jz - jackal$sites$archived_z)^2)) / 2),
                        wolf_rank_correlation = apply(wz, 2, cor, y = wolf$sites$archived_z, method = "spearman"),
                        jackal_rank_correlation = apply(jz, 2, cor, y = jackal$sites$archived_z, method = "spearman"),
                        wolf_at_K = colSums(wn == max(wolf$n)), jackal_at_K = colSums(jn == max(jackal$n)),
                        jackal_sites_gt_1pct_extended_tail_mean_draw = colMeans(jn[jackal$sites$mass_above_K_at_same_parameters > .01, , drop = FALSE]))
save_csv(draw_diag, "draw_diagnostics")
print(rbind(wolf$summary, jackal$summary), row.names = FALSE)
