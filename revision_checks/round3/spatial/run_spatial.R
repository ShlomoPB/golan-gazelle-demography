# Run after the temporal check. No existing fits or outputs are changed.
suppressPackageStartupMessages({library(sf); library(glmmTMB); library(ggplot2)})
source("revision_checks/round3/common.R")
out_dir <- task("spatial")
take("revision_checks/round2/common.R", c("adult_data", "fit_glmm"), globalenv())
# Restricted authoritative input; request it from the authors, not the display grid.
geo <- "data/restricted/publication_camera_array_map_sites.csv"
joint_file <- "publication_unified_spatiotemporal_model_fits.rds"
refs <- "revision_checks/spatial_polygon_encounter_rates.csv"
d_files <- paste0("gazelle_", names(class_names), "_spNMix_data.rds")
h <- input_hashes(c(geo, joint_file, refs, spatial_fit_file, d_files, histories,
                    "ObsCovs_050524.csv", "SiteCovs_060324.csv",
                    "revision_checks/spatial_confounding.R", "run_unified_spatiotemporal_analysis.R"))
rows <- fread(geo)[order(Camera.ID)]
expected <- fread(file.path(out_dir, "input_checksums.csv"))[basename(file) == basename(geo), md5]
stopifnot(length(expected) == 1L, unname(tools::md5sum(geo)) == expected, identical(rows$Camera.ID, 1:60))
xy <- st_coordinates(st_transform(st_as_sf(rows, coords = c("longitude", "latitude"), crs = 4326), 2039))
D <- as.matrix(dist(xy))
stopifnot(all(D[row(D) != col(D)] > 0))
distances <- as.data.table(D); setnames(distances, paste0("camera_", 1:60))
write_result(cbind(data.table(camera = 1:60), distances), out_dir, "camera_distances_m")
work <- D; diag(work) <- Inf
nn <- apply(work, 1L, min)
write_result(data.table(stations = 60L, CRS = 2039L, nearest_min_m = min(nn),
  nearest_median_m = median(nn), pairs_below_km = sum(D[upper.tri(D)] < 1000)), out_dir, "distance_summary")

f <- count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
  offset(log(effort_days)) + (1 | polygon / camera)
single <- lapply(names(class_names), function(key) {
  inp <- adult_data(key)
  a <- obs[, .(camera = factor(`Camera Number`), round = factor(`Round Number`), effort_days = Days.Operational)]
  a[, `:=`(count = as.vector(t(inp$y)), cattle = as.vector(t(inp$det.covs$cattle_sightings.z)))]
  a[, `:=`(wolf_z = site$wolf_z[as.integer(camera)], jackal_z = site$jackal_z[as.integer(camera)],
            open_z = site$open_z[as.integer(camera)], human_z = site$human_z[as.integer(camera)],
            polygon = factor(site$Polygon.Name[as.integer(camera)]))]
  a <- a[effort_days > 0]
  stopifnot(nrow(a) == 344, sum(a$effort_days) == 5999L)
  x <- fit_glmm(f, a, nbinom2())
  x$data <- a
  if (key != "fawn") stopifnot(abs(fixef(x$fit)$cond["wolf_z:jackal_z"] -
                    fread(refs)[demographic_class == class_names[[key]], estimate]) < 1e-6)
  x
})
names(single) <- names(class_names)
both <- readRDS(joint_file)$space_full
stopifnot(inherits(both, "glmmTMB"), isTRUE(both$sdr$pdHess), all(table(both$frame$class) == 343))

by_camera <- function(x, cameras) data.table(camera = as.integer(as.character(cameras)), x)[,
                    .(residual = mean(x)), by = camera][order(camera)]
single_r <- rbindlist(lapply(names(single), function(key) {
  x <- single[[key]]
  cbind(data.table(source = "Separate NB encounter GLMM", class = class_names[[key]]),
        by_camera(residuals(x$fit, type = "pearson"), x$data$camera))
}))
u <- as.data.table(both$frame)
u[, pearson := residuals(both, type = "pearson")]
jr <- rbindlist(lapply(seq_along(class_names), function(i) {
  a <- u[u$class == levels(u$class)[i]]
  cbind(data.table(source = "Joint NB encounter GLMM", class = class_names[i]),
        by_camera(a$pearson, a$camera_factor))
}))
jr <- rbind(jr, cbind(data.table(source = "Joint NB encounter GLMM", class = "All classes"),
                      by_camera(u$pearson, u$camera_factor)))

nmix <- read_spatial_fits()
nr <- rbindlist(lapply(names(nmix), function(key) {
  fit <- nmix[[key]]
  a <- adult_data(key)
  mask <- !is.na(fit$y)
  stopifnot(isTRUE(all.equal(unname(fit$X.p[, -1L]), cbind(a$det.covs$log_days_operational.z[mask],
                   a$det.covs$cattle_sightings.z[mask]), check.attributes = FALSE)))
  ix <- row(fit$y)[mask]
  lambda <- exp(as.matrix(fit$beta.samples) %*% t(fit$X))
  det <- plogis(as.matrix(fit$alpha.samples) %*% t(fit$X.p))
  expected <- rowsum(colMeans(lambda[, ix, drop = FALSE] * det), ix, reorder = TRUE)[, 1]
  data.table(source = "Archived NB N-mixture", class = class_names[[key]], camera = 1:60,
             residual = rowSums(fit$y, na.rm = TRUE) - expected)
}))
rs <- rbindlist(list(single_r, jr, nr))
stopifnot(all(rs[, identical(camera, 1:60), by = .(source, class)]$V1))
save_table(rs, "station_residuals")

W <- 1 / work
K <- t(apply(work, 1L, function(x) rank(x, ties.method = "first") <= 4L)) * 1
K <- (K + t(K) > 0L) * 1
row_std <- function(a) a / pmax(rowSums(a), 1e-20)
breaks <- c(0, 2, 4, 8, 16, Inf)
n_pairs <- function(a, b) sum(D[upper.tri(D)] > a * 1000 & D[upper.tri(D)] <= b * 1000)
while (any(mapply(n_pairs, head(breaks, -1L), tail(breaks, -1L)) < 20L) && length(breaks) > 2L) {
  i <- which(mapply(n_pairs, head(breaks, -1L), tail(breaks, -1L)) < 20L)[1]
  breaks <- breaks[-min(i + 1L, length(breaks) - 1L)]
}
weights <- list("Inverse distance" = row_std(W), "4-nearest symmetric" = row_std(K))
for (i in seq_len(length(breaks) - 1L)) {
  a <- breaks[i]; b <- breaks[i + 1L]
  weights[[sprintf("%g-%g km", a, b)]] <- row_std((D > a * 1000 & D <= b * 1000) * 1)
}
set.seed(20261210)
perm <- replicate(9999L, sample.int(60L))
mods <- rs[, {
  a <- residual - mean(residual)
  sim <- cbind(a, matrix(a[perm], 60))
  rbindlist(lapply(names(weights), function(k) {
    w <- weights[[k]]
    scores <- 60 / sum(w) * colSums(sim * (w %*% sim)) / sum(a^2)
    E <- -1 / 59
    data.table(weights = k, pairs = sum((w + t(w))[upper.tri(w)] > 0),
               stations_with_neighbors = sum(rowSums(w) > 0),
               moran_I = scores[1], expected_I = E, perm_P = (1 + sum(abs(scores[-1] - E) >= abs(scores[1] - E))) / 10000)
  }))
}, by = .(source, class)]
mods[, Holm_classes := p.adjust(perm_P, "holm"), by = .(source, weights)]
mods[grepl(" km$", weights), Holm_distance_bins := p.adjust(perm_P, "holm"), by = .(source, class)]
save_table(mods, "table_S19_spatial_dependence")
bins <- mods[grepl(" km$", weights)]
bins[, weights := factor(weights, levels = names(weights)[-(1:2)])]
plt <- ggplot(bins, aes(weights, moran_I, group = class, color = class)) +
  geom_hline(yintercept = -1/59, linetype = 2, color = "gray55") +
  geom_line() + geom_point(aes(shape = Holm_distance_bins < .05), size = 2.2) +
  facet_wrap(~source, ncol = 1) + theme_bw(base_size = 10) +
  labs(x = "Distance band", y = "Moran's I", color = "Class", shape = "Holm P < 0.05")
save_figure(plt, "distance_correlogram", 7, 7)

primary <- mods[weights == "Inverse distance"]
eligible <- unique(primary[perm_P < .05 & class != "All classes", class])
comparison <- list()
extra <- function(form, data, is_joint) {
  data <- copy(as.data.table(data))
  idx <- as.integer(as.character(if (is_joint) data$camera_factor else data$camera))
  data[, `:=`(pos = numFactor(xy[idx, 1] / 1000, xy[idx, 2] / 1000), survey = factor("survey"))]
  if (is_joint) data[, log_days := get("offset(log_days)")]
  warnings <- character()
  out <- list()
  for (kind in c("exp", "mat")) {
    s <- update(form, if (is_joint) . ~ . - (1 | Polygon.Name / camera_factor) + (1 | Polygon.Name)
                       else . ~ . - (1 | polygon / camera) + (1 | polygon))
    s <- update(s, paste(". ~ . +", kind, "(pos + 0 | survey)"))
    attempt <- capture_fit(glmmTMB(s, data = data, family = nbinom2(),
      dispformula = if (is_joint) ~class else ~1L))
    m <- attempt$fit
    ok <- inherits(m, "glmmTMB") && m$fit$convergence == 0 && isTRUE(m$sdr$pdHess)
    out[[kind]] <- list(m = m, ok = ok, warnings = attempt$warnings)
    if (ok) break
  }
  out
}
summarize_fit <- function(m, key, variant, flags = character(), ok = TRUE) {
  diag <- data.table(key, variant, numerical_ok = ok, warnings = paste(flags, collapse = " | "))
  if (inherits(m, "error")) return(diag[, warnings := paste(warnings, conditionMessage(m))])
  s <- summary(m)$coefficients$cond
  ii <- grepl("wolf_z|jackal_z", rownames(s))
  cbind(diag, data.table(term = rownames(s)[ii], estimate = s[ii, 1L], lower = s[ii, 1L] - qnorm(.975) * s[ii, 2L],
                        upper = s[ii, 1L] + qnorm(.975) * s[ii, 2L], AIC = AIC(m)))
}
for (key in names(single)[class_names %in% eligible]) {
  x <- single[[key]]
  comparison[[key]] <- rbindlist(c(list(summarize_fit(x$fit, key, "Nonspatial")),
    lapply(names(a <- extra(f, x$data, FALSE)), function(s) summarize_fit(a[[s]]$m, key, s, a[[s]]$warnings, a[[s]]$ok))), fill = TRUE)
  saveRDS(a, file.path(out_dir, paste0("spatial_encounter_", key, ".rds")))
}
if (any(primary[source == "Joint NB encounter GLMM", perm_P < .05])) {
  a <- extra(formula(both), u, TRUE)
  comparison$joint <- rbindlist(c(list(summarize_fit(both, "joint", "Nonspatial")), lapply(names(a), function(s)
    summarize_fit(a[[s]]$m, "joint", s, a[[s]]$warnings, a[[s]]$ok))), fill = TRUE)
  saveRDS(a, file.path(out_dir, "spatial_encounter_joint.rds"))
}
save_table(if (length(comparison)) rbindlist(comparison, fill = TRUE) else
  data.table(status = "No primary inverse-distance test below 0.05; spatial encounter refits not triggered."), "spatial_refits")
finish(out_dir, h)
print(primary)
