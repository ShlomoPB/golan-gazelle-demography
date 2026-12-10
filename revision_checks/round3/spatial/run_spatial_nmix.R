# Spatial NB sensitivity for the two adults whose latent-state residual tests triggered it.
source("revision_checks/round3/convergence/model.R")
suppressPackageStartupMessages(library(sf))
out_dir <- task("spatial")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% c("female","male"))
k <- args
# Restricted authoritative input; the display grid is not suitable for refitting.
map <- "data/restricted/publication_camera_array_map_sites.csv"
hashes <- input_hashes(c(map, spatial_fit_file, paste0("gazelle_", k, "_spNMix_data.rds"),
                        "fit_single_species_spnmix.R", "revision_checks/round3/convergence/model.R"))
dat <- design(k)
coords <- fread(map)[order(Camera.ID)]
expected <- fread(file.path(out_dir, "input_checksums.csv"))[basename(file) == basename(map), md5]
stopifnot(length(expected) == 1L, unname(tools::md5sum(map)) == expected, identical(coords$Camera.ID, 1:60))
dat$coords <- st_coordinates(st_transform(st_as_sf(coords, coords = c("longitude","latitude"), crs = 4326), 2039))
D <- as.numeric(dist(dat$coords))
priors <- list(beta.normal = list(mean = rep(0,4), var = rep(100,4)),
               alpha.normal = list(mean = rep(0,3), var = rep(2.72,3)), kappa.unif = c(0,10),
               sigma.sq.ig = c(2,2), phi.unif = c(3/max(D), 3/min(D)))
inits <- list(N = apply(dat$y, 1,max,na.rm=TRUE), beta = 0, alpha = 0, kappa = 1,
              phi = mean(priors$phi.unif), sigma.sq = 1, w = rep(0,60))
fit <- function(batches, chains, burn) {
  set.seed(20261210 + match(k,keys) + if (chains == 1L) 900L else 950L)
  capture_fit(spNMix(abund, detect, dat, inits = inits, priors = priors,
    tuning = list(beta=.1,alpha=.1,kappa=.5,phi=1,w=.1), cov.model="exponential", NNGP=TRUE, n.neighbors=15L,
    n.batch=batches, batch.length=25L, n.chains=chains, n.burn=burn, n.thin=10L, n.omp.threads=1L,
    family="NB", verbose=FALSE))
}
pilot <- fit(40L,1L,250L)
forecast <- pilot$seconds * 150
status <- if (inherits(pilot$fit,"error")) conditionMessage(pilot$fit) else if (forecast > 7200)
  "Pilot projects over two hours; stopped" else "Full run started"
save_table(data.table(class=class_names[[k]], pilot_iterations=1000L, pilot_seconds=pilot$seconds,
                      projected_full_seconds=forecast, status), paste0("spNMix_budget_",k))
if (!inherits(pilot$fit,"error") && forecast <= 7200) {
  full <- fit(2000L,3L,5000L)
  saveRDS(c(full,list(priors=priors, covariance="exponential", coordinates_EPSG=2039L)),
          file.path(out_dir,paste0("spNMix_",k,".rds")))
  f <- full$fit
  if (inherits(f,"error")) {
    save_table(data.table(class=class_names[[k]], error=conditionMessage(f)),paste0("spNMix_failure_",k))
  } else {
    a <- draw_matrix(f)
    add <- cbind(f$theta.samples, f$w.samples)
    if (ncol(add) > 0L) colnames(add) <- paste0("spatial:",seq_len(ncol(add)))
    a <- cbind(a, add)
    pp <- array(a,c(f$n.post,f$n.chains,ncol(a)),dimnames=list(NULL,NULL,colnames(a)))
    s <- as.data.table(posterior::summarise_draws(posterior::as_draws_array(pp),"mean","rhat","ess_bulk","ess_tail"))
    t <- t(apply(a,2L,quantile,c(.025,.975)))
    s[, `:=`(lower=t[,1L],upper=t[,2L],class=class_names[[k]],seconds=full$seconds,
              warnings=paste(full$warnings,collapse=" | "))]
    save_table(s,paste0("spNMix_diagnostics_",k))
  }
}
finish(out_dir,hashes,paste0("_spNMix_",k))
