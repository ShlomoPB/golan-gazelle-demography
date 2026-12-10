source("revision_checks/final_temporal_audit/common.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% names(indices))
variant <- args[1]
suffix <- function(x) paste0("joint_", variant, "_", x)
legacy <- "joint_demographic_penalty_calibrated_outputs"
empty_checkpoint <- file.path(audit_dir, "unused_checkpoint.rds")
stopifnot(!file.exists(empty_checkpoint))

fit_one <- function(data, classes, k = 12L, hierarchy = "full") {
  joint$fit_model(data, classes, empty_checkpoint, k = k, hierarchy = hierarchy, save_checkpoint = FALSE)
}
tests <- function(fit, scope) {
  a <- as.data.table(joint$deviation_test_table(fit, scope))
  a[, `:=`(index = variant, valid_P = clean_p(raw_P))]
  a[, holm_P := p.adjust(valid_P, "holm", n = 3)]
  a
}
d <- swap(joint$prepare_data(), variant)
stopifnot(nrow(d) == 24768L, identical(as.integer(tapply(d$success, d$demographic_class, sum)),
          c(183L, 1576L, 2307L)), sum(d$trials) == 431928L)
message("Joint primary: ", variant)
m <- fit_one(d, joint$class_levels)
diagnostics <- fit_diag(m$fit, d, m$warnings)
o <- tests(m$fit, "All three classes")
save_csv(o, suffix("omnibus"))
save_csv(diagnostics, suffix("diagnostics"))
old <- fread(file.path(legacy, "penalty_calibrated_omnibus_tests.csv"))

if (variant == "archived") {
  prev <- readRDS(file.path(legacy, "checkpoints", "penalty_calibrated_primary.rds"))
  same_design(m$fit, prev$fit)
  stopifnot(max(abs(o$raw_P - old$raw_P)) < .002, max(abs(o$EDF - old$EDF)) < .02,
            abs(m$fit$deviance - prev$fit$deviance) < .1)
  save_csv(data.table(max_abs_delta_p = max(abs(o$raw_P - old$raw_P)),
                      max_abs_delta_edf = max(abs(o$EDF - old$EDF)),
                      deviance_delta = m$fit$deviance - prev$fit$deviance), suffix("archive_verification"))
  rm(prev); invisible(gc())
}

# Direct differences, not deductions from separate class-specific tests.
base_matrix <- function(class_i) {
  X <- predict(m$fit, joint$newdata_grid(d, class_i, 0, 0), type = "lpmatrix",
               exclude = joint$population_exclusions(m$fit))
  sweep(X, 2L, colMeans(X), "-")
}
base <- setNames(lapply(joint$class_levels, base_matrix), joint$class_levels)
interaction <- setNames(lapply(joint$class_levels, function(class_i) {
  joint$effect_matrix(m$fit, d, class_i, "Wolf x jackal x time")
}), joint$class_levels)

contrast_curve <- function(Ls, component) {
  rbindlist(lapply(names(joint$contrast_pairs), function(nm) {
    p <- joint$contrast_pairs[[nm]]
    z <- suppressWarnings(curve_band(Ls[[p[1]]] - Ls[[p[2]]], m$fit))
    cbind(data.table(index = variant, component, contrast = nm), z)
  }))
}
c <- rbind(contrast_curve(base, "Baseline diel shape at mean indices"),
           contrast_curve(interaction, "Wolf x jackal x time"))
save_csv(c, suffix("difference_curves"))
base_stats <- c[component == "Baseline diel shape at mean indices", .(
  raw_sup_P = first(global_sup_P), max_abs_difference = max(abs(estimate)),
  any_curve_band_excludes_zero = any(lower > 0 | upper < 0)), by = .(index, contrast)]
base_stats[, Holm_across_pairs := p.adjust(raw_sup_P, "holm")]
save_csv(base_stats, suffix("baseline_contrasts"))

save_csv(rbindlist(lapply(joint$class_levels, function(class_i) {
  b <- suppressWarnings(curve_band(base[[class_i]], m$fit))
  a <- suppressWarnings(curve_band(interaction[[class_i]], m$fit))
  cbind(data.table(index = variant, demographic_class = class_i),
        rbind(cbind(data.table(component = "Baseline diel shape at mean indices"), b),
              cbind(data.table(component = "Wolf x jackal x time"), a)))
})), suffix("class_curves"))
rm(m, base, interaction); invisible(gc())

# As in the original, run two-class submodels only after a raw omnibus pass.
# Interpretation additionally requires the all-class Holm gate and pair Holm.
eligible <- o[!is.na(valid_P) & valid_P < .05, predator_effect]
if (length(eligible)) {
  p <- lapply(names(joint$contrast_pairs), function(nm) {
    message("Joint pair: ", variant, " / ", nm)
    classes <- joint$contrast_pairs[[nm]]
    pair <- swap(joint$prepare_data(classes), variant)
    mod <- fit_one(pair, classes)
    data <- as.data.table(joint$deviation_test_table(mod$fit, nm, eligible))
    if (variant == "archived") {
      reference <- fread(file.path(legacy, "penalty_calibrated_pairwise_tests.csv"))[scope == nm]
      stopifnot(nrow(reference) == nrow(data), max(abs(reference$raw_P - data$raw_P)) < .002)
    }
    list(test = cbind(data.table(index = variant), data),
         diag = cbind(data.table(index = variant, contrast = nm), fit_diag(mod$fit, pair, mod$warnings)))
  })
  pairs <- rbindlist(lapply(p, `[[`, "test"))
  pairs[, `:=`(valid_P = clean_p(raw_P), holm_P = p.adjust(clean_p(raw_P), "holm", n = 3)), by = predator_effect]
  pairs[, omnibus_holm_pass := o$holm_P[match(predator_effect, o$predator_effect)] < .05]
  save_csv(pairs, suffix("pairwise"))
  save_csv(rbindlist(lapply(p, `[[`, "diag")), suffix("pairwise_diagnostics"))
} else {
  save_csv(data.table(index = variant, status = "Closed: no raw omnibus P below 0.05"), suffix("pairwise"))
}

# The existing seven archived checks target the three-way term. A failed
# alternative primary cannot meet that rule. Emergent terms stay exploratory.
if (variant != "archived" && "Wolf x jackal x time" %in% eligible) {
  specs <- list(k8 = list(k = 8L), k16 = list(k = 16L),
    sun = list(time_scale = "Sun time"), camera = list(hierarchy = "camera_only"),
    independent = list(history_type = "Independent 30-min histories"),
    sun_camera = list(time_scale = "Sun time", hierarchy = "camera_only"))
  for (nm in names(specs)) {
    message("Joint robustness: ", variant, " / ", nm)
    s <- specs[[nm]]
    d <- swap(do.call(joint$prepare_data, s[intersect(names(s), c("time_scale", "history_type"))]), variant)
    mod <- do.call(fit_one, c(list(data = d, classes = joint$class_levels), s[intersect(names(s), c("k", "hierarchy"))]))
    save_csv(tests(mod$fit, nm), suffix(paste0("sensitivity_", nm)))
    save_csv(fit_diag(mod$fit, d, mod$warnings), suffix(paste0("sensitivity_diagnostics_", nm)))
    rm(mod); invisible(gc())
  }
}
