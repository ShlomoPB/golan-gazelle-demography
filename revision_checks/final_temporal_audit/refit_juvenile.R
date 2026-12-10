source("revision_checks/final_temporal_audit/common.R")
d <- single_data("Juvenile")
stopifnot(nrow(d) == 8256L, sum(d$success) == 183L, sum(d$trials) == 143976L)
root <- "definitive_hierarchical_diel_checkpoints_apparent_primary"
old <- readRDS(file.path(root, "apparent_primary__final_fREML__Juvenile__E.rds"))
stopifnot(identical(d$Time, old$model$Time), identical(as.character(d$camera_id), as.character(old$model$camera_id)),
          identical(as.character(d$camera_round), as.character(old$model$camera_round)),
          all(d$success == old$model[[1]][, 1]), all(d$failure == old$model[[1]][, 2]),
          isTRUE(all.equal(d$wolf_z, old$model$wolf_z, tolerance = 1e-12)),
          isTRUE(all.equal(d$jackal_z, old$model$jackal_z, tolerance = 1e-12)),
          all(d$round == as.integer(as.character(old$model$round_factor))))

detect <- as.data.table(d)[, .(cells = sum(success), trials = sum(trials)), by = .(camera_id, polygon)]
detect[, camera := as.integer(as.character(camera_id))]
detect[, `:=`(archived = site$null.jackal.abundance[camera], hour = hours$jackal[camera])]
detect[, `:=`(archived_all_rank = rank(-archived), hour_all_rank = rank(-hour))]
ranking <- detect[cells > 0L]
stopifnot(nrow(ranking) == 31L, uniqueN(ranking$polygon) == 11L)
ranking[, `:=`(archived_positive_rank = rank(-archived), hour_positive_rank = rank(-hour))]
ranking[, `:=`(all_rank_change = hour_all_rank - archived_all_rank,
               positive_rank_change = hour_positive_rank - archived_positive_rank)]
ranking[, substantial := abs(positive_rank_change) >= 10L]
save_csv(ranking[order(-abs(positive_rank_change), camera)], "juvenile_camera_ranks")
save_csv(ranking[, .(positive_cameras = .N, positive_cells = sum(cells),
                     median_rank_change = median(positive_rank_change), max_abs_change = max(abs(positive_rank_change)),
                     substantial_cameras = sum(substantial)), by = polygon], "juvenile_polygon_ranks")

prior <- fread("revision_checks/predator_index_uncertainty/juvenile_diel_fixed_indices.csv")[rho == 0]
expected_index <- c(archived = "archived", hour_jackal = "hour_jackal_only", hour_both = "hour")
score <- function(fit, d) {
  t <- single_test(fit, d, "E", "camera_round", 12L)
  j <- which(vapply(fit$smooth, function(s) s$label == "s(Time):wolf_jackal", logical(1)))
  s <- fit$smooth[[j]]
  idx <- s$first.para:s$last.para
  rows <- as.data.frame(d[rep(1, 24L), ])
  rows$Time <- 0:23 + .5
  rows$wolf_z <- rows$jackal_z <- rows$wolf_jackal <- 1
  X <- predict(fit, rows, type = "lpmatrix")[, idx, drop = FALSE]
  y <- drop(X %*% coef(fit)[idx]); y <- y - mean(y)
  t[, `:=`(interaction_RMS = sqrt(mean(y^2)), interaction_peak_to_trough = diff(range(y)))]
  t
}
rows <- lapply(names(indices), function(i) {
  message("Juvenile matched refit: ", i)
  a <- swap(d, i)
  m <- fit_single(a, "E", "camera_round", 12L)
  same_design(m$fit, old)
  t <- score(m$fit, a)
  expect <- prior[index == expected_index[[i]]]
  stopifnot(abs(t[effect == "interaction", raw_P] - expect$p) < 1e-7,
            abs(t[effect == "interaction", EDF] - expect$edf) < 1e-6)
  cbind(data.table(index = i, response_and_effort_identical = TRUE, smooth_specification_identical = TRUE),
        t, fit_diag(m$fit, a, m$warnings))
})
save_csv(rbindlist(rows), "juvenile_refit_comparison")

# Omit each survey polygon once, irrespective of detection counts or results.
# Retain the full-survey index scales for comparability.
omit <- lapply(sort(unique(d$polygon)), function(pol) {
  message("Juvenile leave polygon out: ", pol)
  a <- droplevels(d[d$polygon != pol, ])
  m <- fit_single(a, "E", "camera_round", 12L)
  cbind(data.table(excluded_polygon = pol, removed_positive = sum(d$success[d$polygon == pol]),
                   removed_cameras = length(unique(d$camera_id[d$polygon == pol]))),
        score(m$fit, a)[effect == "interaction"], fit_diag(m$fit, a, m$warnings))
})
save_csv(rbindlist(omit), "juvenile_leave_polygon_out")
