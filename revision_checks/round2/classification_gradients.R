source("revision_checks/round2/common.R")
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
raw_path <- if (length(args)) args[1] else "data/raw/full-export_2026-04-15_2006.csv"

# Evaluate the exact Round 1 preparation expressions in an isolated environment.
# None of its plotting, modelling or output statements are executed.
prep <- new.env()
prep$raw_path <- raw_path
prep$tz <- "Asia/Jerusalem"
script <- as.list(parse("revision_checks/classification.R"))
names_of <- function(x) {
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]])) {
    as.character(x[[2]])
  } else ""
}
labels <- vapply(script, names_of, character(1))
time_setup <- which(labels == "load_time_functions")
# That helper writes only the three standalone solar functions.
for (i in time_setup:(time_setup + 3L)) eval(script[[i]], envir = prep)
start <- which(labels == "raw")[1]
end <- which(labels == "rounds")
expr <- script[start:(end + 3L)]
expr <- Filter(function(x) !(is.call(x) && identical(x[[1]], as.name("save_table"))), expr)
for (x in expr) eval(x, envir = prep)
raw <- prep$raw
stopifnot(nrow(raw) == 43433L, !anyNA(raw$round))
raw[, `:=`(
  juvenile = stage == "Juvenile" & !is.na(stage),
  resolved = !is.na(stage) & (stage %chin% c("Juvenile", "Sub-adult") |
               (stage == "Adult" & sex %chin% c("Female", "Male"))))]
setorder(raw, camera, session, time)
raw[, episode := cumsum(seq_len(.N) == 1L | as.numeric(time - shift(time), units = "mins") > 30),
    by = .(camera, session)]
d <- raw[, .(
  round = round[1], time = time[1], latitude = lat[1], longitude = lon[1],
  all_unresolved = !any(resolved), any_unresolved = any(!resolved),
  juvenile_seen = any(juvenile), n_rows = .N
), by = .(camera, session, episode)]
d[, elevation := solar_elevation(time, latitude, longitude)]
d[, night := as.integer(elevation < 0)]
d[, apparent_hour := apparent_solar_hour(time, longitude)]
d[, period := factor(fcase(night == 1, "Night", apparent_hour < 10, "Morning",
                            apparent_hour < 14, "Midday", default = "Afternoon"),
                     levels = c("Midday", "Morning", "Afternoon", "Night"))]
d[, `:=`(wolf_z = site$wolf_z[camera], jackal_z = site$jackal_z[camera],
        polygon = site$Polygon.Name[camera], round = factor(round))]
d[, context := paste(ifelse(wolf_z >= 0, "High", "Low"),
                     ifelse(jackal_z >= 0, "high", "low"), sep = " / ")]
counts <- d[, .(encounters = .N, cameras = uniqueN(camera),
                completely_unresolved = sum(all_unresolved), any_unresolved = sum(any_unresolved),
                juvenile_positive = sum(juvenile_seen)), by = night][order(night)]
prior <- read_table("revision_checks/classification_encounter_totals.csv")[order(light)]
for (col in c("encounters", "completely_unresolved", "any_unresolved", "cameras")) {
  stopifnot(identical(counts[[col]], prior[[col]]))
}
stopifnot(sum(counts$juvenile_positive) == 179L, !any(d$all_unresolved & d$juvenile_seen))
support_counts <- d[, .(encounters = .N, cameras = uniqueN(camera),
    completely_unresolved = sum(all_unresolved), unresolved_cameras = uniqueN(camera[all_unresolved]),
    any_unresolved = sum(any_unresolved), juvenile_positive = sum(juvenile_seen)),
    by = .(context, night)]
save_table(support_counts, "classification_context_counts")
save_table(d[, .(encounters = .N, cameras = uniqueN(camera),
                 completely_unresolved = sum(all_unresolved), any_unresolved = sum(any_unresolved)),
             by = period], "classification_period_counts")

site_subset <- unique(d[, .(camera, wolf_z, jackal_z, polygon)])
support <- rbindlist(lapply(seq(.45, .10, by = -.05), function(a) {
  joint_support(site_subset$wolf_z, site_subset$jackal_z, site_subset$polygon,
                corners(a))[, half_width := round(a, 2)]
}))
s <- support[, .(supported = all(inside_hull & nearby_stations >= 3 & nearby_polygons >= 2)),
             by = half_width]
a <- max(s[supported == TRUE, half_width])
stopifnot(is.finite(a))
pred_context <- rbind(data.table(corner = "Mean indices", wolf_z = 0, jackal_z = 0), corners(a))
pred_context <- joint_support(site_subset$wolf_z, site_subset$jackal_z, site_subset$polygon, pred_context)
save_table(pred_context, "classification_prediction_support")

round_dist <- d[, .(weight = .N / nrow(d)), by = round][order(round)]
design_rows <- function(specification, new) {
  labels <- switch(specification,
    "additive" = ~ night + wolf_z + jackal_z + round,
    "day_night" = ~ night * (wolf_z + jackal_z) + round,
    "joint_context" = ~ night * wolf_z * jackal_z + round,
    "four_periods" = ~ period + wolf_z + jackal_z + round)
  model.matrix(labels, new)
}
model_formulas <- list(
  additive = outcome ~ night + wolf_z + jackal_z + round + (1 | camera),
  day_night = outcome ~ night * (wolf_z + jackal_z) + round + (1 | camera),
  joint_context = outcome ~ night * wolf_z * jackal_z + round + (1 | camera),
  four_periods = outcome ~ period + wolf_z + jackal_z + round + (1 | camera))

contrast_tests <- function(fit) {
  b <- glmmTMB::fixef(fit)$cond
  v <- vcov(fit)$cond
  linear <- function(parts) {
    l <- setNames(rep(0, length(b)), names(b))
    l[parts] <- 1
    estimate <- sum(l * b)
    se <- sqrt(drop(t(l) %*% v %*% l))
    data.table(odds_ratio = exp(estimate), lower_95 = exp(estimate - q95 * se),
               upper_95 = exp(estimate + q95 * se), p = 2 * pnorm(abs(estimate / se), lower.tail = FALSE))
  }
  rbindlist(list(
    "Night vs day, mean indices" = linear("night"),
    "Wolf per SD, day" = linear("wolf_z"),
    "Jackal per SD, day" = linear("jackal_z"),
    "Wolf per SD, night" = linear(c("wolf_z", "night:wolf_z")),
    "Jackal per SD, night" = linear(c("jackal_z", "night:jackal_z")),
    "Night/day interaction per wolf SD" = linear("night:wolf_z"),
    "Night/day interaction per jackal SD" = linear("night:jackal_z")), idcol = "test")
}

predict_probs <- function(fit, configuration, outcome, prediction_grid) {
  b <- glmmTMB::fixef(fit)$cond
  v <- vcov(fit)$cond
  rbindlist(lapply(seq_len(nrow(prediction_grid)), function(i) {
    new <- cbind(prediction_grid[rep(i, nrow(round_dist))], round_dist)
    x <- design_rows(configuration, new)[, names(b), drop = FALSE]
    probs <- plogis(drop(x %*% b))
    p <- sum(probs * new$weight)
    gradient <- colSums(x * (new$weight * probs * (1 - probs)))
    se <- sqrt(drop(t(gradient) %*% v %*% gradient)) / (p * (1 - p))
    cbind(prediction_grid[i], data.table(outcome, configuration, probability = p,
                lower_95 = plogis(qlogis(p) - q95 * se), upper_95 = plogis(qlogis(p) + q95 * se)))
  }))
}

all_models <- lapply(c("all_unresolved", "any_unresolved"), function(outcome_id) {
  d[, outcome := get(outcome_id)]
  # Set an outcome-count rule for the exploratory joint contrast.
  strata <- d[, .(cases = sum(outcome), case_cameras = uniqueN(camera[outcome])), by = .(context, night)]
  joint_ok <- nrow(strata) == 8L && all(strata$cases >= 10L & strata$case_cameras >= 3L)
  ids <- c("additive", "day_night", if (joint_ok) "joint_context", "four_periods")
  fits <- setNames(lapply(ids, function(id) fit_glmm(model_formulas[[id]], d, binomial())), ids)
  diag <- rbindlist(lapply(fits, function(x) x$diagnostics), idcol = "configuration")
  diag[, `:=`(outcome = outcome_id, cameras = uniqueN(d$camera), polygons = uniqueN(d$polygon),
              failures = sum(d$outcome), joint_gate_met = joint_ok)]
  compare <- function(first, second) {
    lf <- logLik(fits[[first]]$fit)
    ls <- logLik(fits[[second]]$fit)
    lr <- 2 * as.numeric(ls - lf)
    df <- attr(ls, "df") - attr(lf, "df")
    data.table(outcome = outcome_id, comparison = paste(second, "vs", first), lr, df,
               p = pchisq(lr, df, lower.tail = FALSE))
  }
  tests <- rbind(compare("additive", "day_night"),
                 if (joint_ok) compare("day_night", "joint_context"))
  contrasts <- contrast_tests(fits$day_night$fit)[, outcome := outcome_id]
  if (joint_ok) {
    co <- summary(fits$joint_context$fit)$coefficients$cond
    tri <- co["night:wolf_z:jackal_z", ]
    contrasts <- rbind(contrasts, data.table(test = "Night x wolf x jackal (exploratory)",
        odds_ratio = exp(tri[1]), lower_95 = exp(tri[1] - q95 * tri[2]),
        upper_95 = exp(tri[1] + q95 * tri[2]), p = tri[4], outcome = outcome_id))
  }
  grid <- pred_context[rep(seq_len(.N), each = 2)][, night := rep(0:1, times = nrow(pred_context))]
  predictions <- rbind(predict_probs(fits$day_night$fit, "day_night", outcome_id, grid),
    if (joint_ok) predict_probs(fits$joint_context$fit, "joint_context", outcome_id, grid), fill = TRUE)
  periods <- predict_probs(fits$four_periods$fit, "four_periods", outcome_id,
    data.table(wolf_z = 0, jackal_z = 0, period = factor(levels(d$period), levels(d$period))))
  list(diag = diag, tests = tests, contrasts = contrasts, predictions = predictions, periods = periods)
})
combine <- function(name) rbindlist(lapply(all_models, `[[`, name), fill = TRUE)
save_table(combine("diag"), "classification_diagnostics")
save_table(combine("tests"), "classification_model_tests")
save_table(combine("contrasts"), "classification_gradient_checks")
pred <- combine("predictions")
save_table(pred, "classification_probabilities")
save_table(combine("periods"), "classification_period_probabilities")

hypothetical <- rbindlist(lapply(list(all = d, low_low = d[context == "Low / low"],
    low_high = d[context == "Low / high"], high_low = d[context == "High / low"],
    high_high = d[context == "High / high"]), function(data) {
  J <- sum(data$juvenile_seen)
  Jn <- sum(data$juvenile_seen & data$night == 1)
  Un <- sum(data$all_unresolved & data$night == 1)
  Ud <- sum(data$all_unresolved & data$night == 0)
  q <- c(0, .05, .10, .25)
  data.table(known_juvenile_encounters = J, known_night = Jn, unresolved_night = Un, unresolved_day = Ud,
      fraction_night = c(q, q[-1]), fraction_day = c(q, rep(0, length(q) - 1)))
}), idcol = "context")
hypothetical[, hypothetical_night_share :=
  (known_night + fraction_night * unresolved_night) /
  (known_juvenile_encounters + fraction_night * unresolved_night + fraction_day * unresolved_day)]
save_table(hypothetical, "classification_hypothetical_scenarios")
j <- counts[2, juvenile_positive]
n <- sum(counts$juvenile_positive)
target <- j / n + c(.05, .10)
n_extra <- ceiling((target * n - j) / (1 - target))
save_table(data.table(target_night_share = target, additional_night_only = n_extra,
                      share_of_unresolved_night = n_extra / counts[2, completely_unresolved]),
           "classification_hypothetical_thresholds")

pred <- pred[configuration == "day_night"]
pred[, `:=`(outcome = fifelse(outcome == "all_unresolved", "No resolved label", "Any unresolved label"),
           light = factor(ifelse(night == 1, "Night", "Day"), levels = c("Day", "Night")),
           corner = factor(corner, levels = pred_context$corner))]
pos <- position_dodge(width = .35)
fig <- ggplot(pred, aes(corner, probability, colour = light)) +
  geom_point(position = pos, size = 2.5) +
  geom_errorbar(aes(ymin = lower_95, ymax = upper_95), position = pos, width = .15) +
  facet_wrap(~outcome) + scale_colour_manual(values = c(Day = "#9C5D2A", Night = "#2E607E")) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Wolf / jackal activity", y = "Predicted unresolved-label probability", colour = NULL,
       title = "Demographic label resolution across predator gradients",
       subtitle = sprintf("Corners at +/-%.2f SD. Predictions average over rounds at a typical camera.", a)) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_figure(fig, "classification_gradient_probabilities", 9.5, 4.3)
