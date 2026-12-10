# Secondary estimand: encounter counts, not latent spatial abundance.
source("revision_checks/round2/common.R")
source("revision_checks/original_index_propagation/common.R")

matched_data <- function(key) {
  d <- adult_data(key)
  a <- obs[, .(camera = `Camera Number`, round = factor(`Round Number`), effort_days = Days.Operational)]
  a[, `:=`(count = as.vector(t(d$y)), cattle = as.vector(t(d$det.covs$cattle_sightings.z)))]
  a <- a[effort_days > 0]
  a[, `:=`(open_z = site$open_z[camera], human_z = site$human_z[camera],
            polygon = factor(site$Polygon.Name[camera]))]
  stopifnot(nrow(a) == 344L, sum(a$effort_days) == 5999L, uniqueN(a$camera) == 60L, !anyNA(a))
  a
}
encounter_inputs <- lapply(setNames(names(class_names), names(class_names)), matched_data)
encounter_formula <- count ~ wolf_z * jackal_z + open_z + human_z + cattle + round +
  offset(log(effort_days)) + (1 | polygon / camera)

fit_encounter_draw <- function(i) {
  z <- profile(i)
  stopifnot(identical(z$camera, 1:60))
  rbindlist(lapply(names(encounter_inputs), function(key) {
    start <- proc.time()["elapsed"]
    a <- copy(encounter_inputs[[key]])
    a[, `:=`(wolf_z = z$wolf_z[camera], jackal_z = z$jackal_z[camera])]
    b <- tryCatch(fit_glmm(encounter_formula, a, glmmTMB::nbinom2()), error = identity)
    elapsed_seconds <- as.numeric(proc.time()["elapsed"] - start)
    if (inherits(b, "error")) return(data.table(draw = i, key, numerical_fit_ok = FALSE,
                                               warnings = conditionMessage(b), elapsed_seconds))
    co <- summary(b$fit)$coefficients$cond
    keep <- c("wolf_z", "jackal_z", "wolf_z:jackal_z")
    estimate <- co[keep, 1L]
    se <- co[keep, 2L]
    cbind(data.table(draw = i, key, term = keep, estimate, se, p = co[keep, 4L],
                     lower = estimate - qnorm(.975) * se, upper = estimate + qnorm(.975) * se,
                     elapsed_seconds, cameras = uniqueN(a$camera), nights = sum(a$effort_days)), b$diagnostics)
  }), fill = TRUE)
}
