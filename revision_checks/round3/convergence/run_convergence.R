# archive: no refit. fit: fixed V1/V2 and gated V3. waic: common ceilings.
model <- "revision_checks/round3/convergence/model.R"
source(model)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L, args[1] %in% c("archive", "fit", "waic", "collect"))
mode <- args[1]
workers <- if (length(args) >= 2L) as.integer(args[2]) else 8L
stopifnot(is.finite(workers), workers >= 1L)
hashes <- input_hashes(files)
archive <- read_spatial_fits()

trace_archive <- function(fits) {
  rr <- chain <- trace <- list()
  for (k in keys) {
    m <- fits[[k]]
    a <- draw_matrix(m, latent = FALSE)
    ids <- rep(seq_len(m$n.chains), each = m$n.post)
    cor_table <- function(i) {
      x <- as.data.table(as.table(cor(a[i, , drop = FALSE])))
      setnames(x, c("parameter1", "parameter2", "r"))
      x[, `:=`(class = class_names[[k]], flag = abs(r) > .3 & parameter1 != parameter2)]
      x
    }
    rr[[k]] <- rbindlist(c(list(cbind(chain = 0L, cor_table(seq_len(nrow(a))))),
      lapply(seq_len(m$n.chains), function(i) cbind(chain = i, cor_table(which(ids == i))))))
    a <- as.data.table(a)
    a[, `:=`(chain = ids, class = class_names[[k]], retained_iteration = rep(seq(-m$n.thin + m$n.burn,
      length.out = m$n.post, by = m$n.thin) + 2L * m$n.thin, m$n.chains))]
    x <- melt(a, id.vars = c("class", "chain", "retained_iteration"), variable.name = "parameter", value.name = "value")
    chain[[k]] <- x[as.character(parameter) %in% paste0("state:", spatial_terms),
        .(mean = mean(value), lower = quantile(value, .025), upper = quantile(value, .975)), by = .(class, chain, parameter)]
    trace[[k]] <- x[grepl("^state:|^detection:\\(Intercept", parameter)][, parameter := factor(
      parameter, levels = c("state:(Intercept)", "detection:(Intercept)", paste0("state:", spatial_terms)),
      labels = c("State intercept", "Detection intercept", "Wolf slope", "Jackal slope", "Wolf x jackal slope"))]
  }
  save_table(rbindlist(rr), "archived_parameter_correlations")
  save_table(rbindlist(chain), "archived_chain_slopes")
  tt <- rbindlist(trace)
  tr <- ggplot(tt, aes(retained_iteration, value, color = factor(chain))) +
    geom_line(linewidth = .20, alpha = .65) + facet_wrap(~class + parameter, scales = "free_y", ncol = 5) +
    theme_bw(base_size = 9) + labs(x = "MCMC iteration", y = NULL, color = "Chain")
  den <- ggplot(tt, aes(value, color = factor(chain))) +
    geom_density(linewidth = .55, adjust = 1) + facet_wrap(~class + parameter, scales = "free", ncol = 5) +
    theme_bw(base_size = 9) + labs(x = "Parameter", y = "Density", color = "Chain")
  save_figure(tr, "archived_traces", 12, 7)
  save_figure(den, "archived_densities", 12, 7)
}

jobs <- function(f, j) {
  if (!length(j)) return(list())
  if (workers == 1L) return(lapply(j, function(x) do.call(f, x)))
  cl <- parallel::makePSOCKcluster(min(workers, length(j)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function(path) {source(path, local = globalenv()); NULL}, model)
  parallel::parLapplyLB(cl, j, function(j, f) do.call(get(f, envir = globalenv()), j), f)
}
collect_fits <- function() {
  a <- list(Archived = archive)
  for (v in c("V1", "V2", "V3")) {
    f <- setNames(lapply(keys, function(k) combine_variant(v, k)), keys)
    if (any(!vapply(f, is.null, logical(1)))) a[[v]] <- f
  }
  a
}
summarize_fits <- function(fits) {
  d <- ppc <- failures <- list()
  for (v in names(fits)) for (k in keys) {
    f <- fits[[v]][[k]]
    id <- paste(v, k)
    if (is.null(f)) next
    if (inherits(f, "error")) {
      failures[[id]] <- data.table(variant = v, error = conditionMessage(f))[, key := k]
      next
    }
    stopifnot(identical(f$X, archive[[k]]$X), identical(f$X.p, archive[[k]]$X.p),
              identical(f$y, archive[[k]]$y), identical(f$offset, archive[[k]]$offset))
    d[[id]] <- diagnose(f, v, k)
    d[[id]][, sd := apply(draw_matrix(f), 2L, stats::sd)]
    ppc[[id]] <- cbind(pp_checks(f, v, k), warning = paste(f$audit_warnings, collapse = " | "))
  }
  dx <- rbindlist(d)
  ppc <- rbindlist(ppc)
  sun <- list(all = fit_overview(dx), structural = fit_overview(dx[latent == FALSE]))
  save_table(dx, "all_parameter_diagnostics")
  save_table(sun$structural, "structural_parameter_overview")
  save_table(dx[variable %in% paste0("state:", spatial_terms)], "focal_slopes")
  save_table(ppc, "posterior_predictive_checks")
  if (length(failures)) save_table(rbindlist(failures), "failed_fits")
  eligible <- sun$all[, .(fully_mixed = .N == 3 && all(pass_105)), by = variant][fully_mixed == TRUE, variant]
  q <- dx[variable %in% paste0("state:", spatial_terms), .(variant, key, term = variable, mean, lower, upper)]
  q[, supported := lower > 0 | upper < 0]
  cmp <- merge(q, q[variant == "Archived", .(key, term, archived_mean = mean, archived_supported = supported)],
               by = c("key", "term"))
  cmp[, same_sign_and_support := sign(mean) == sign(archived_mean) & supported == archived_supported]
  save_table(cmp, "slope_comparison")
  if (length(eligible)) {
    save_table(dx[variant %in% eligible & variable %in% paste0("state:", spatial_terms),
                 .(variant, class, variable, mean, sd, lower, upper, rhat, ess_bulk, ess_tail)], "replacement_table1_candidates")
    save_table(rbindlist(lapply(eligible, function(v) contrast_summary(fits[[v]], v))),
               "replacement_contrast_candidates")
  }
  score <- dcast(ppc, variant + key ~ grouping, value.var = "predictive_P")
  tab <- merge(sun$all, score, by = c("variant", "key"))
  wall <- file.path(out_dir, "site_marginal_waic.csv")
  if (file.exists(wall)) {
    w <- fread(wall)[ceiling_multiplier == 2L, .(variant, key, integrated_WAIC, WAIC_draws = draws)]
    tab <- merge(tab, w, by = c("variant", "key"), all.x = TRUE)
  }
  save_table(tab, "table_S18_convergence")
  print(tab)
  invisible(sun$all)
}

if (mode == "archive") {
  trace_archive(archive)
  summarize_fits(list(Archived = archive))
}
if (mode == "fit") {
  todo <- CJ(v = c("V1","V2"), key = keys, chain = 1:4)
  todo <- split(todo, seq_len(nrow(todo)))
  message("Running 24 fixed V1/V2 chains (reuses this task's own files only).")
  jobs("fit_chain", todo)
  a <- collect_fits()
  q <- summarize_fits(a)
  v3 <- keys[!keys %in% q[variant %in% c("V1","V2") & pass_105 == TRUE, key]]
  if (length(v3)) {
    message("Both V1 and V2 failed the gate: starting V3 for ", paste(v3, collapse = ", "))
    j <- CJ(v = "V3", key = v3, chain = 1:4)
    jobs("fit_chain", split(j, seq_len(nrow(j))))
    summarize_fits(collect_fits())
  }
}
if (mode == "waic") {
  a <- collect_fits()
  for (k in keys) {
    x <- lapply(a, `[[`, k)
    x <- x[vapply(x, inherits, logical(1), "NMix")]
    K <- Reduce(pmax, lapply(x, function(f) apply(f$N.samples, 2, max))) + 10L
    save_table(data.table(camera = 1:60, K = K)[, key := k], paste0("WAIC_ceiling_", k))
    message("Integrated WAIC at common ceilings for ", k)
    jobs_k <- lapply(names(x), function(v) list(m = x[[v]], K = K, v = v, k = k))
    save_table(rbindlist(jobs("waic_compare", jobs_k)), paste0("WAIC_", k))
  }
  all <- rbindlist(lapply(keys, function(k) fread(file.path(out_dir, paste0("WAIC_", k, ".csv")))))
  save_table(all, "site_marginal_waic")
  summarize_fits(a)
}
if (mode == "collect") summarize_fits(collect_fits())
finish(out_dir, hashes)
software <- c("posterior", "spAbundance", "mgcv", "mvtnorm", "glmmTMB", "sf", "data.table", "ggplot2")
write_result(data.table(software = c("R", software),
                        version = c(as.character(getRversion()), vapply(software, function(s) as.character(packageVersion(s)), ""))),
             r3, "software_versions")
