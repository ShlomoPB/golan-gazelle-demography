# Exact log-mass recurrence, verified against spAbundance::waicAbund.
source("revision_checks/round3/convergence/model.R")
Rcpp::sourceCpp(file.path(out_dir,"site_integration.cpp"))
fit_loglik <- function(f, ii, K) {
  p <- plogis(as.matrix(f$alpha.samples[ii,,drop=FALSE]) %*% t(f$X.p))
  mu <- sweep(as.matrix(f$mu.samples[ii,,drop=FALSE]), 2L, f$offset, "*")
  k <- if (f$dist == "NB") as.numeric(f$kappa.samples)[ii] else numeric()
  site_loglik(f$y, p, mu, k, as.integer(K))
}
score <- function(M) {
  lppd <- sum(matrixStats::colLogSumExps(M) - log(nrow(M)))
  p <- sum(matrixStats::colVars(M))
  c(integrated_WAIC = -2 * (lppd - p), p_WAIC = p)
}
archive <- read_spatial_fits()
anchor <- archive$fawn
ii <- c(700,1500,7000,12000)
K0 <- apply(anchor$N.samples,2,max) + 10L
check <- score(fit_loglik(anchor,ii,K0)[[1]])[1]
for (nm in c("beta.samples","alpha.samples","kappa.samples","mu.samples","N.samples"))
  anchor[[nm]] <- as.matrix(anchor[[nm]])[ii,,drop=FALSE]
anchor$n.post <- length(ii)
anchor$n.chains <- 1L
other <- spAbundance::waicAbund(anchor, N.max=K0)[["WAIC"]]
stopifnot(isTRUE(all.equal(unname(check),other,tolerance=1e-7)))
save_table(data.table(exact_recurrence=unname(check),spAbundance=other,verification_draws=length(ii)),
           "WAIC_implementation_check")
all <- rbindlist(lapply(keys, function(k) {
  fits <- c(list(Archived = archive[[k]]),
            setNames(lapply(c("V1","V2","V3"), function(v) combine_variant(v,k)), c("V1","V2","V3")))
  fits <- fits[vapply(fits,inherits,logical(1),"NMix")]
  K <- Reduce(pmax,lapply(fits,function(f) apply(f$N.samples,2,max)))+10
  save_table(data.table(camera=1:60,K),paste0("WAIC_ceiling_",k))
  rbindlist(lapply(names(fits),function(v) {
    f <- fits[[v]]
    n <- 600L %/% f$n.chains
    ix <- unlist(lapply(seq_len(f$n.chains), function(i)
      (i-1)*f$n.post + unique(round(seq(1,f$n.post,length.out=n)))))
    M <- fit_loglik(f,ix,K)
    rbindlist(lapply(1:2, function(j) {
      s <- score(M[[j]])
      data.table(variant = v, class_id = k, ceiling_multiplier = j,
                 max_K = max(K) * j, draws = length(ix),
                 integrated_WAIC = s[["integrated_WAIC"]], p_WAIC = s[["p_WAIC"]],
                 max_abs_site_loglik_change = max(abs(M[[1]] - M[[2]])))
    }))[, key := class_id][, class_id := NULL]
  }))
}))
save_table(all,"site_marginal_waic")
print(all)
finish(out_dir,input_hashes(files),"_waic")
