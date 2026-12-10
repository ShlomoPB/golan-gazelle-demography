source("revision_checks/round2/common.R")
out_dir <- "revision_checks/jackal_index_validation"

events <- read_table("dynamic_predator_GAMM_predator_independent_events.csv")[taxon == "Jackal"]
stopifnot(nrow(events) == 10323L, !anyNA(events[, .(camera_id, round, timestamp)]),
          uniqueN(events, by = c("camera_id", "session_id", "timestamp")) == nrow(events))
effort <- obs[Days.Operational > 0, .(camera_id = `Camera Number`, round = `Round Number`,
    days = Days.Operational, start = as.Date(`Start date`, "%d/%m/%Y"),
    end = as.Date(`End Date`, "%d/%m/%Y"), hardware = factor(Camera.Model),
    delay = factor(ifelse(Capture.Delay == "1 minute", "1 minute", "Under 1 minute")),
    path = factor(Path.Type), vegetation = factor(Vegetation.Structure), passability = factor(Area.Behind.Camera))]
events <- effort[events, on = .(camera_id, round)]
dates <- as.Date(events$timestamp, tz = "Asia/Jerusalem")
stopifnot(!anyNA(events$days), all(dates >= events$start & dates <= events$end),
          !anyNA(effort), nrow(effort) == 344L, sum(effort$days) == 5999L)
effort[events[, .(encounters = .N), by = .(camera_id, round)], on = .(camera_id, round),
       encounters := i.encounters]
effort[is.na(encounters), encounters := 0L]
stopifnot(sum(effort$encounters) == 10323L, all(effort[, .N, by = camera_id]$N > 1L))
effort[, `:=`(camera = factor(camera_id), survey_round = factor(round))]
save_table(effort[, .(camera_id, round, days, encounters, hardware, delay, path, vegetation, passability)],
           "jackal_camera_round_encounters")

base <- encounters ~ offset(log(days)) + (1 | survey_round)
station <- update(base, . ~ . + (1 | camera))
setup <- update(station, . ~ . + hardware + delay)
habitat <- update(setup, . ~ . + path + vegetation + passability)
specs <- list(effort_only = base, station_only = station,
              camera_standardized = setup, habitat_adjusted = habitat)

# Integrate the predictive density over the random effect of a new round.
# Site modes and other parameters remain plug-in estimates, not fit draws.
nq <- 35L
jacobi <- matrix(0, nq, nq)
jacobi[cbind(1:(nq - 1L), 2:nq)] <- sqrt(1:(nq - 1L))
quad <- eigen(jacobi + t(jacobi), symmetric = TRUE)
quad_weights <- quad$vectors[1, ]^2
predict_round <- function(fit, d) {
  eta <- predict(fit, newdata = d, type = "link", allow.new.levels = TRUE)
  round_sd <- as.numeric(attr(glmmTMB::VarCorr(fit)$cond$survey_round, "stddev"))
  mu <- exp(outer(eta, quad$values * round_sd, "+"))
  pm <- function(q, cdf = FALSE) {
    f <- if (cdf) pnbinom else dnbinom
    as.vector(matrix(f(rep(q, ncol(mu)), mu = as.vector(mu), size = sigma(fit)),
                     nrow = nrow(d)) %*% quad_weights)
  }
  mean_count <- as.vector(mu %*% quad_weights)
  # Compute exact predictive quantiles for each discrete fitted mixture.
  qmix <- function(prob) {
    lo <- rep(-1, nrow(d)); hi <- pmax(1, ceiling(mean_count))
    while (any(x <- pm(hi, cdf = TRUE) < prob)) hi[x] <- 2 * hi[x]
    while (any(hi - lo > 1)) {
      mid <- floor((hi + lo) / 2)
      below <- pm(mid, cdf = TRUE) < prob
      hi[!below] <- mid[!below]; lo[below] <- mid[below]
    }
    hi
  }
  data.table(predicted = mean_count, nll = -log(pm(d$encounters)),
             prediction_lo = qmix(.025), prediction_hi = qmix(.975))
}

fits <- list()
diagnostics <- list()
predictions <- list()
for (spec in names(specs)) {
  message("Jackal model: ", spec)
  fit <- function(d) fit_glmm(specs[[spec]], d, glmmTMB::nbinom2())
  fits[[spec]] <- fit(effort)
  diagnostics[[spec]] <- cbind(data.table(spec, held_out_round = NA_integer_), fits[[spec]]$diagnostics)
  for (test in sort(unique(effort$round))) {
    train <- effort[round != test]
    heldout <- effort[round == test]
    stopifnot(all(heldout$camera_id %in% train$camera_id))
    result <- fit(train)
    key <- paste(spec, test)
    diagnostics[[key]] <- cbind(data.table(spec, held_out_round = test), result$diagnostics)
    if (!result$diagnostics$numerical_fit_ok) next
    predictions[[key]] <- cbind(data.table(spec, held_out_round = test),
                               heldout[, .(camera_id, days, encounters)], predict_round(result$fit, heldout))
  }
}
save_table(rbindlist(diagnostics), "jackal_model_diagnostics")
cv <- rbindlist(predictions)
stopifnot(all(is.finite(cv$nll)), all(is.finite(cv$predicted)))
cv[, covered := between(encounters, prediction_lo, prediction_hi)]
save_table(cv, "jackal_out_of_round_predictions")
score <- function(d) {
  by_round <- d[, .(weight = .N, rank_cor = if (sd(predicted / days) < 1e-10) NA_real_ else
    cor(predicted / days, encounters / days, method = "spearman")), by = held_out_round]
  d[, .(rounds = uniqueN(held_out_round), camera_rounds = .N, average_log_loss = mean(nll),
        mae = mean(abs(predicted - encounters)), predicted_observed_ratio = sum(predicted) / sum(encounters),
        predictive_95_coverage = mean(covered),
        mean_within_round_rank_cor = weighted.mean(by_round$rank_cor, by_round$weight, na.rm = TRUE))]
}
save_table(cv[, score(.SD), by = .(spec, held_out_round), .SDcols = names(cv)], "jackal_cv_by_round")
paired <- cv[, .(n_specs = uniqueN(spec)), by = .(held_out_round, camera_id)][n_specs == length(specs)]
paired_predictions <- cv[paired, on = .(held_out_round, camera_id)]
save_table(paired_predictions[, score(.SD), by = spec, .SDcols = names(cv)], "jackal_cv_scores")
loss <- dcast(paired_predictions, held_out_round + camera_id ~ spec, value.var = "nll")
save_table(loss[, .(camera_rounds = .N,
  camera_standardized_minus_station = mean(camera_standardized - station_only),
  habitat_adjusted_minus_station = mean(habitat_adjusted - station_only)), by = held_out_round],
  "jackal_cv_paired_loss")

station_indices <- read_table("revision_checks/round2/index_station_values.csv")[order(camera)]
stopifnot(identical(station_indices$camera, 1:60),
          identical(station_indices$archived, site$null.jackal.abundance))
indices <- station_indices[, .(camera, polygon, management, wolf_z, archived, count_rate, day_frequency)]
pooled_rates <- effort[, .(corrected_event_rate = 100 * sum(encounters) / sum(days)), by = camera_id]
indices[pooled_rates, on = .(camera = camera_id), corrected_event_rate := i.corrected_event_rate]

ref <- effort[, .N, by = .(hardware, delay, path, vegetation, passability)][order(-N)][1]
reference <- effort[match(indices$camera, camera_id)]
reference[, `:=`(days = 100, hardware = factor(ref$hardware, levels = levels(hardware)),
                 delay = factor(ref$delay, levels = levels(delay)),
                 path = factor(ref$path, levels = levels(path)),
                 vegetation = factor(ref$vegetation, levels = levels(vegetation)),
                 passability = factor(ref$passability, levels = levels(passability)),
                 survey_round = factor(NA, levels = levels(survey_round)))]
for (spec in names(specs)[-1]) {
  stopifnot(fits[[spec]]$diagnostics$numerical_fit_ok)
  indices[, (spec) := unname(predict(fits[[spec]]$fit, newdata = reference,
                                    type = "response", allow.new.levels = TRUE))]
}
save_table(ref, "jackal_index_prediction_reference")
save_table(indices, "jackal_station_indices")

idx <- c(names(index_labels), "corrected_event_rate", names(specs)[-1])
ref_rank <- rank(indices$archived)
save_table(rbindlist(lapply(idx, function(v) {
  rank <- rank(indices[[v]])
  data.table(index = v, spearman_vs_archived = cor(rank, ref_rank),
    spearman_vs_corrected_event_rate = cor(indices[[v]], indices$corrected_event_rate, method = "spearman"),
    median_rank_shift = median(abs(rank - ref_rank)), max_rank_shift = max(abs(rank - ref_rank)),
    opposite_extreme = sum((rank <= 15 & ref_rank > 45) | (rank > 45 & ref_rank <= 15)),
    pearson_vs_wolf = cor(indices[[v]], indices$wolf_z))
})), "jackal_index_agreement")
