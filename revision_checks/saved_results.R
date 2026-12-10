source("revision_checks/common.R")

ratio <- read_table("publication_fawn_female_beta_binomial_coefficient_details.csv")
keep <- c("wolf_z", "jackal_z", "season_periodLate")
preferred <- ratio[model == "Preferred additive-season"]
preferred <- preferred[term %in% keep | grepl("Late", term)]
stopifnot(nrow(preferred) == 3)
interaction <- read_table("publication_fawn_female_beta_binomial_wolf_jackal_coefficients.csv")[
  model == "overall" & term %in% c("wolf_z", "jackal_z", "wolf_z:jackal_z")]
stopifnot(nrow(interaction) == 3)
ratio_summary <- rbind(
  preferred[, .(model, term, estimate_log_odds, odds_ratio, conf_low, conf_high, p_value)],
  interaction[, .(model = "Overall interaction sensitivity", term,
                   estimate_log_odds = estimate, odds_ratio, conf_low, conf_high, p_value)]
)
ratio_summary[, `:=`(relative_odds_change_low_pct = 100 * (conf_low - 1),
                     relative_odds_change_high_pct = 100 * (conf_high - 1))]
save_table(ratio_summary, "ratio_predator_intervals")

# The class/pooled family contains all predator smooths retained in the four
# selected models. Sensitivity fits keep their original interpretation.
gam <- read_table("definitive_hierarchical_diel_model_summary.csv")
terms <- c("s(Time):wolf_z", "s(Time):jackal_z", "s(Time):wolf_jackal")
primary <- gam[stage == "Final fREML" & term %in% terms,
               .(response_class, model_id, hierarchy, time_scale, term,
                 EDF, reference_df, statistic, P, supported_specifications,
                 tested_specifications, robustness_status)]
stopifnot(nrow(primary) == 10L)
primary[, P_Holm_selected_smooths := p.adjust(P, method = "holm")]
save_table(primary, "diel_selected_smooths")
save_table(gam[term %in% terms & stage != "Final fREML",
               .(response_class, stage, model_id, hierarchy, time_scale,
                 history_type, k, term, EDF, reference_df, statistic, P)],
           "diel_class_sensitivities")

joint_dir <- "joint_demographic_penalty_calibrated_outputs"
joint <- read_table(file.path(joint_dir, "penalty_calibrated_omnibus_tests.csv"))
joint <- joint[, .(scope, predator_effect, EDF, reference_df, statistic, raw_P)]
stopifnot(nrow(joint) == 3L)
joint[, Holm_across_three_omnibus_terms := p.adjust(raw_P, method = "holm")]
save_table(joint, "diel_joint_omnibus")
save_table(read_table(file.path(joint_dir, "penalty_calibrated_sensitivity_tests.csv")),
           "diel_joint_interaction_sensitivities")
save_table(read_table(file.path(joint_dir, "penalty_calibrated_pairwise_tests.csv")),
           "diel_joint_pairwise")
packages <- c("data.table", "ggplot2", "ggrepel", "patchwork", "scales", "glmmTMB", "unmarked", "TMB")
versions <- vapply(packages, function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_
}, character(1))
save_table(data.table(software = c("R", packages), version = c(as.character(getRversion()), versions)),
           "software_versions")
