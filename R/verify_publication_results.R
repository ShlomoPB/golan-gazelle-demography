# Read-only checks from the repository root. Never loads a fitting package.
csv <- function(path) read.csv(path, check.names = FALSE)
expect <- function(x, expected, digits, label) {
  stopifnot(length(x) == length(expected), all(round(x, digits) == expected))
  cat(label, ": ", paste(signif(x, 8), collapse = ", "), "\n", sep = "")
}
archive <- file.path("data", "predator_index_archive")
h <- csv("revision_checks/original_index_propagation/index_input_checksums.csv")
checks <- ifelse(h$source == "Legacy", file.path(archive, h$file), h$file)
stopifnot(identical(unname(tools::md5sum(checks)), h$md5))
for (s in c("Wolf", "Jackal")) {
  a <- csv(file.path(archive, paste0(s, "_Detection_Functions_All.csv")))
  stopifnot(nrow(a) == 20L, a$model[which.min(a$AIC)] == if (s == "Wolf") "wm10" else "jm10")
}

ev <- csv("Gazella gazella_independent_events_30min_analysis_ready.csv")
expect(as.integer(table(ev$gazelle_class)[c("juvenile", "female", "male")]), c(180, 1477, 2268), 0, "Independent class events")
stopifnot(nrow(ev) == 3925L)
night <- csv("demographic_nocturnality_summary.csv")
expect(night$nocturnal_percentage, c(17.2, 38.9, 43.2), 1, "Nocturnal percentages")
overlap <- csv("publication_overall_gazelle_diel_activity_class_overlap.csv")
stopifnot(all(overlap$estimator == "Dhat4"))
expect(overlap$overlap, c(.787, .742, .948), 3, "Diel overlap (juvenile/female, juvenile/male, female/male)")

term <- "Null.Wolf.Abundance.z:null.jackal.abundance.z"
sp <- subset(csv("publication_primary_spabundance_coefficients.csv"), term == "Null.Wolf.Abundance.z:null.jackal.abundance.z")
draws <- csv("data/spatial_posterior_slopes.csv")
stopifnot(nrow(draws) == 3 * 13500, all(is.finite(draws[[term]])))
for (s in c("Female", "Male")) {
  b <- draws[draws$key == tolower(s), term]
  v <- subset(sp, species == s)
  stopifnot(isTRUE(all.equal(mean(b), v$estimate)), isTRUE(all.equal(as.numeric(quantile(b, c(.025, .975))), c(v$lwr, v$upr))))
  expect(c(median(b), v$lwr, v$upr), if (s == "Female") c(.52, .04, 1.02) else c(.40, .03, .77), 2, paste(s, "posterior median / CrI"))
  cat(s, " Table 1 posterior mean: ", sprintf("%.8f", mean(b)), "\n", sep = "")
}

enc <- subset(csv("revision_checks/predator_index_uncertainty/spatial_fixed_index_sensitivity.csv"),
              index == "archived" & term == "wolf_z:jackal_z")
for (k in c("female", "male")) {
  e <- subset(enc, key == k)
  expect(c(e$estimate, e$lower, e$upper), if (k == "female") c(.51, .11, .91) else c(.43, .10, .76), 2, paste(k, "encounter GLMM"))
}
ct <- subset(csv("revision_checks/spatial_posterior_contrasts.csv"), comparison == "jackal_weakening_ratio_of_ratios")
stopifnot(isTRUE(all.equal(sort(ct$median_ratio[ct$range == "manuscript"]),
                          sort(vapply(split(draws[[term]], draws$key), function(x) median(exp(4 * x)), numeric(1))),
                          check.attributes = FALSE)))
for (s in c("Juvenile", "Adult female", "Adult male")) {
  p <- subset(ct, demographic_class == s & range == "supported_range")
  expect(c(p$median_ratio, p$lower_95, p$upper_95), switch(s, Juvenile = c(1.48, .84, 2.88),
    "Adult female" = c(1.52, 1.03, 2.28), "Adult male" = c(1.38, 1.02, 1.86)), 2, paste(s, "supported-range ratio of ratios"))
}
g <- csv("revision_checks/legacy_index_audit/bootstrap_summary.csv")
w <- csv("revision_checks/predator_index_uncertainty/wolf_zip_bootstrap_summary.csv")
expect(c(g$c_hat, w$c_hat), c(32.46, 4.16), 2, "Jackal and wolf dispersion ratios")
expect(c(g$converged, w$valid), c(999, 499), 0, "Jackal and wolf successful refits")
stopifnot(sum(as.matrix(csv(file.path(archive, "Canis_aureus_Abundance.csv"))), na.rm = TRUE) == 11084)
sites <- csv("revision_checks/original_index_propagation/site_posterior_verification.csv")
stopifnot(nrow(sites) == 120L, all(abs(sites$archived_mean - sites$recovered_mean) < 5e-8),
          all(sites$archived_lower == sites$lower), all(sites$archived_upper == sites$upper),
          all(sites$archived_SE == sites$upper - sites$lower))

c0 <- csv("revision_checks/classification_encounter_totals.csv")
expect(c(c0$completely_unresolved, c0$encounters), c(73, 133, 2106, 1582), 0, "Unresolved by day, night / corresponding denominators")
co <- subset(csv("revision_checks/round2/classification_gradient_checks.csv"),
             test == "Night vs day, mean indices" & outcome == "all_unresolved")
expect(c(co$odds_ratio, co$lower_95, co$upper_95), c(2.87, 2.04, 4.05), 2, "Night vs day classification OR")
ctest <- subset(csv("revision_checks/round2/classification_model_tests.csv"), outcome == "all_unresolved")
expect(ctest$p, .442, 3, "Classification joint slope test")
subad <- csv("publication_subadult_male_provenance.csv")
expect(subad$active_round_collapsed_events, rep(c(43, 5, 48), 2), 0, "Not Adult Male / Sub-adult / either label")

pair <- csv("revision_checks/diel_joint_pairwise.csv")
omni <- csv("revision_checks/diel_joint_omnibus.csv")
stopifnot(isTRUE(all.equal(p.adjust(pair$raw_P, "holm"), pair$Holm_adjusted_P)),
          isTRUE(all.equal(p.adjust(omni$raw_P, "holm"), omni$Holm_across_three_omnibus_terms)))
expect(pair$Holm_adjusted_P, c(.0121, .0111, .2767), 4, "Joint diel pairwise Holm P")
expect(omni$Holm_across_three_omnibus_terms[omni$predator_effect == "Wolf x jackal x time"], .018, 3,
       "Joint diel interaction omnibus Holm P")
noct <- subset(csv("demographic_nocturnality_model.csv"), retained_model)
stopifnot(isTRUE(all.equal(p.adjust(noct$raw_P, "holm"), noct$Holm_adjusted_P)))
cat("Day/night model Holm P:", noct$Holm_adjusted_P, "\n")
bb <- subset(csv("revision_checks/ratio_predator_intervals.csv"), model == "Preferred additive-season")
expect(bb$odds_ratio, c(.93, .94, 1.57), 2, "Beta-binomial ORs: wolf, jackal, Late vs Early")
cat("Saved-result checks passed. See MANUSCRIPT_MAP.md for reproduction coverage.\n")
