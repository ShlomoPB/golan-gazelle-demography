source("revision_checks/round3/common.R")
suppressPackageStartupMessages({library(spAbundance); library(posterior); library(ggplot2)})
out_dir <- task("convergence")
keys <- names(class_names)
abund <- ~ Null.Wolf.Abundance.z * null.jackal.abundance.z
detect <- ~ log_days_operational.z + cattle_sightings.z
files <- c(spatial_fit_file, histories, paste0("gazelle_", keys, "_spNMix_data.rds"),
           "analyze_wolf_jackal_interaction_nmix.R", "SiteCovs_060324.csv", "ObsCovs_050524.csv",
           "revision_checks/spatial_support.R", "revision_checks/spatial_posterior_contrasts.csv",
           "publication_unmarked_sensitivity_coefficients.csv")

chain_file <- function(v, key, chain) file.path(out_dir, sprintf("%s_%s_chain%d.rds", v, key, chain))
design <- function(key) {
  a <- readRDS(paste0("gazelle_", key, "_spNMix_data.rds"))
  stopifnot(isTRUE(all.equal(a$y, read_history(key), check.attributes = FALSE)),
            max(abs(a$abund.covs$Null.Wolf.Abundance.z - site$wolf_z)) < 1e-12,
            max(abs(a$abund.covs$null.jackal.abundance.z - site$jackal_z)) < 1e-12)
  a
}
fit_chain <- function(v, key, chain) {
  path <- chain_file(v, key, chain)
  if (file.exists(path)) return(path)
  a <- design(key)
  # Disperse plausible starting detection probabilities and feasible states.
  initial_N <- ceiling(pmax(1, apply(a$y, 1L, max, na.rm = TRUE)) * c(8, 4, 2, 1.2)[chain])
  j <- c(-.25, -.1, .1, .25)[chain]
  inits <- list(N = initial_N, beta = c(log(mean(initial_N)), j, -j, j),
                alpha = c(c(-4, -2.75, -1.5, -.5)[chain], j, -j))
  family <- if (v == "V2") "Poisson" else "NB"
  priors <- list(beta.normal = list(mean = rep(0, 4), var = rep(2.72, 4)),
    alpha.normal = list(mean = rep(0, 3), var = c(if (v == "V3") 1 else 2.72, rep(2.72, 2))))
  tuning <- list(beta = .1, alpha = .1)
  if (family == "NB") {
    inits$kappa <- c(.6, 1.3, 3, 6)[chain]
    tuning$kappa <- .5
    priors$kappa.unif <- c(0, 10)
  }
  seed <- 20261210L + 1000L * match(v, c("V1", "V2", "V3")) + 100L * match(key, keys) + chain
  set.seed(seed)
  m <- capture_fit(NMix(abund.formula = abund, det.formula = detect, data = a,
    inits = inits, priors = priors, tuning = tuning, n.batch = 9600L, batch.length = 25L,
    n.burn = 60000L, n.thin = 30L, n.chains = 1L, family = family, n.omp.threads = 1L, verbose = FALSE))
  m$settings <- list(variant = v, class = key, chain = chain, seed = seed, priors = priors,
                     inits = inits, tuning = tuning, iterations = 240000L, burn = 60000L, thin = 30L)
  saveRDS(m, path)
  path
}
combine_variant <- function(v, key) {
  path <- vapply(1:4, function(i) chain_file(v, key, i), character(1))
  if (!all(file.exists(path))) return(NULL)
  a <- lapply(path, readRDS)
  if (any(vapply(a, function(x) inherits(x$fit, "error"), logical(1)))) {
    return(simpleError(paste(vapply(a, function(x) if (inherits(x$fit, "error")) conditionMessage(x$fit) else "",
                            character(1)), collapse = " | ")))
  }
  m <- a[[1]]$fit
  for (name in intersect(names(m), c("beta.samples", "alpha.samples", "kappa.samples", "N.samples", "mu.samples"))) {
    m[[name]] <- coda::mcmc(do.call(rbind, lapply(a, function(x) as.matrix(x$fit[[name]]))))
  }
  m$n.chains <- 4L
  m$audit_warnings <- unique(unlist(lapply(a, `[[`, "warnings")))
  m$run.time <- Reduce(`+`, lapply(a, function(x) x$fit$run.time))
  m
}
draw_matrix <- function(m, latent = TRUE) {
  a <- as.matrix(m$beta.samples); colnames(a) <- paste0("state:", colnames(m$X))
  b <- as.matrix(m$alpha.samples); colnames(b) <- paste0("detection:", colnames(m$X.p))
  N <- as.matrix(m$N.samples); colnames(N) <- paste0("N:", seq_len(ncol(N)))
  cbind(a, b, if (m$dist == "NB") cbind(kappa = as.numeric(m$kappa.samples)),
        if (latent) N)
}
diagnose <- function(m, v, k) {
  x <- draw_matrix(m)
  a <- array(x, dim = c(m$n.post, m$n.chains, ncol(x)),
             dimnames = list(NULL, NULL, colnames(x)))
  # The package concatenates retained draws by chain.
  b <- as.data.table(posterior::summarise_draws(posterior::as_draws_array(a),
                                "mean", "rhat", "ess_bulk", "ess_tail"))
  q <- t(apply(x, 2L, quantile, probs = c(.025, .975)))
  b[, `:=`(variant = v, class = class_names[[k]], key = k, lower = q[, 1L], upper = q[, 2L],
            latent = startsWith(variable, "N:"), draws = nrow(x))]
  stopifnot(identical(b$variable, colnames(x)))
  b
}
fit_overview <- function(b) b[, .(max_Rhat = max(rhat), min_bulk_ESS = min(ess_bulk), min_tail_ESS = min(ess_tail),
    pass_105 = all(is.finite(rhat) & rhat <= 1.05 & ess_bulk >= 400),
    pass_101 = all(is.finite(rhat) & rhat <= 1.01 & ess_bulk >= 400)), by = .(variant, key, class)]

pp_checks <- function(m, v, k) {
  # Marginal PPC: one new latent total per site/draw, shared by its rounds.
  set.seed(23841L + match(k, keys))
  obs <- !is.na(m$y); site_idx <- row(m$y)[obs]
  mu <- sweep(as.matrix(m$mu.samples), 2L, m$offset, "*")
  n <- nrow(mu)
  N <- matrix(if (m$dist == "NB") rnbinom(length(mu), size = as.numeric(m$kappa.samples), mu = c(mu))
               else rpois(length(mu), c(mu)), nrow = n)
  p <- plogis(as.matrix(m$alpha.samples) %*% t(m$X.p))
  ref <- mu[, site_idx] * p
  sim <- matrix(rbinom(length(p), size = c(N[, site_idx]), prob = c(p)), nrow = n)
  y <- matrix(m$y[obs], n, sum(obs), byrow = TRUE)
  f <- function(y, s, e, label) {
    a <- rowSums((sqrt(y) - sqrt(e))^2)
    b <- rowSums((sqrt(s) - sqrt(e))^2)
    data.table(variant = v, grouping = label, draws = n, observed_mean = mean(a),
               replicated_mean = mean(b), exceedances = sum(b > a), predictive_P = mean(b > a))[, key := k]
  }
  g <- function(a) t(rowsum(t(a), site_idx, reorder = TRUE))
  rbind(f(y, sim, ref, "Ungrouped"), f(g(y), g(sim), g(ref), "Grouped by camera"))
}

contrast_summary <- function(fits, v) {
  tr <- fread("revision_checks/spatial_posterior_contrasts.csv")[range == "supported_range"]
  a <- .45
  corners <- cbind(wolf = c(-a,-a,a,a), jackal = c(-a,a,-a,a))
  X <- cbind(corners, corners[, 1] * corners[, 2])
  R <- rbind(diag(4), rbind(c(1,0,0,-1),c(0,1,0,-1),c(1,-1,0,0),c(0,0,1,-1),
                            c(1,0,-1,0),c(0,1,0,-1),c(1,-1,-1,1)))
  rbindlist(lapply(keys, function(k) {
    b <- as.matrix(fits[[k]]$beta.samples)[,spatial_terms]
    info <- tr[demographic_class == class_names[[k]]][, .(demographic_class, comparison, minimum_nearby_stations)]
    stopifnot(nrow(info) == nrow(R))
    beta <- exp(b %*% t(R %*% X))
    info <- rbind(info, data.table(demographic_class = class_names[[k]], comparison = "Jackal +1 SD at mean wolf",
                                   minimum_nearby_stations = NA_integer_))
    beta <- cbind(beta, exp(b[,2]))
    q <- t(apply(beta, 2, quantile, c(.025, .5, .975)))
    cbind(data.table(variant = v), info, data.table(lower = q[,1], median = q[,2], upper = q[,3],
                                                  posterior_pr_gt_1 = colMeans(beta > 1)))
  }))
}

waic_compare <- function(m, K, v, k) {
  # 600 regular, stratified retained draws per fit for a feasible common comparison.
  n <- 600L %/% m$n.chains
  ii <- unlist(lapply(seq_len(m$n.chains), function(i)
    (i - 1L) * m$n.post + unique(round(seq(1, m$n.post, length.out = n)))))
  for (name in intersect(names(m), c("beta.samples", "alpha.samples", "kappa.samples", "N.samples", "mu.samples"))) {
    m[[name]] <- as.matrix(m[[name]])[ii, , drop = FALSE]
  }
  m$n.post <- n
  rbindlist(lapply(c(1L, 2L), function(mult) {
    set.seed(4973L)
    q <- capture_fit(spAbundance::waicAbund(m, N.max = mult * K))
    s <- q$fit
    data.table(variant = v, ceiling_multiplier = mult, max_K = max(K) * mult, draws = length(ii),
      integrated_WAIC = if (!inherits(s, "error")) unname(s["WAIC"]) else NA_real_,
      p_WAIC = if (!inherits(s, "error")) unname(s["pD"]) else NA_real_,
      seconds = q$seconds, warnings = paste(c(q$warnings, if (inherits(s, "error")) conditionMessage(s)), collapse = " | "))[, key := k]
  }))
}
