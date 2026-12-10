# Assemble review tables from saved estimates. Never refit a model.
library(data.table)
dest <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "release_tables"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
get <- function(path) fread(path, check.names = FALSE)
save <- function(d, name) fwrite(d, file.path(dest, paste0(name, ".csv")), na = "")
rev <- "revision_checks/"
rc <- paste0(rev, "round3/convergence/")
rt <- paste0(rev, "round3/temporal/")
rs <- paste0(rev, "round3/spatial/")
file.copy(list.files("supplementary_tables", "^table_S(0[1-9]|10)_.+[.]csv$", full.names = TRUE),
          dest, overwrite = TRUE)
save(get(paste0(rev,"round2/spatial_interaction_robustness.csv")), "table_S11_spatial_robustness")
save(get("publication_unified_spatiotemporal_space_class_effect_differences.csv"), "table_S12_joint_encounter_contrasts")
save(get(paste0(rev,"predator_index_uncertainty/predator_index_agreement.csv")), "table_S13_predator_index_agreement")
save(get(paste0(rev,"jackal_index_validation/jackal_index_agreement.csv")), "table_S13_jackal_index_agreement")
h <- get(paste0(rev, "human_activity_diel/results.csv"))
h <- h[, .(response_class, term, EDF_without_human, statistic_without_human, raw_P_without_human,
           Holm_P_without_human, EDF_with_human, statistic_with_human, raw_P_with_human, Holm_P_with_human)]
hx <- h[term == "s(Time):human_z", .(response_class, human_time_EDF = EDF_with_human, human_time_raw_P = raw_P_with_human)]
h <- merge(h[term != "s(Time):human_z"], hx, by = "response_class", sort = FALSE)
stopifnot(nrow(h) == 10L, all.equal(h$Holm_P_with_human, p.adjust(h$raw_P_with_human, "holm")),
          all.equal(h$Holm_P_without_human, p.adjust(h$raw_P_without_human, "holm")))
save(h, "table_S14_diel_human_sensitivity")
temporal <- c(juvenile = "juvenile_refit_comparison", joint_omnibus = "joint_omnibus_comparison",
              joint_pairwise = "joint_pairwise_comparison", joint_robustness = "joint_robustness_comparison")
for (name in names(temporal)) save(get(paste0(rev,"final_temporal_audit/",temporal[[name]],".csv")), paste0("table_S15_", name))
save(get(paste0(rev,"predator_index_uncertainty/juvenile_diel_fixed_indices.csv")), "table_S15_juvenile_predator_working_AR1")
rho <- c("0", "0.4", "0.7")
bind_rho <- function(prefix) rbindlist(lapply(rho, function(x) get(paste0(rt,prefix,"_rho",x,".csv"))))
save(bind_rho("baseline_contrasts"), "table_S15_baseline_AR1_contrasts")
save(bind_rho("juvenile_residuals"), "table_S15_juvenile_AR1_residuals")
for (part in c("encounter_totals", "codetection_bootstrap", "codetection_diel_bins"))
  save(get(paste0(rev,"classification_",part,".csv")), paste0("table_S16_", part))
save(get("publication_gazelle_predator_diel_by_context_median_gazelle_predator_overlap.csv"), "table_S17_context_overlap")
fit <- get(paste0(rc, "table_S18_convergence.csv"))
save(fit, "table_S18_convergence")
save(get(paste0(rc, "slope_comparison_including_ml.csv")), "table_S18_slopes")
m <- get(paste0(rs,"table_S19_spatial_dependence.csv"))[!startsWith(weights,"Distance")]
m <- m[weights %in% c("Inverse distance", "4-nearest symmetric")]
stopifnot(nrow(m) > 0)
save(m, "table_S19_global_Moran_tests")
enc <- get(paste0(rs,"spatial_refits.csv"))
latent <- get(paste0(rs,"spatial_nmix_slope_comparison.csv"))
save(enc, "table_S20_encounter_covariance")
save(latent, "table_S20_spatial_N_mixture")

# Numeric crosswalk for the main-text summary, not a claim about final Word layout.
x <- fit[, .(model = paste(variant, class), check = "Joint convergence", value = max_Rhat,
             detail = paste("Minimum bulk ESS:", signif(min_bulk_ESS, 5)), evidence = "S18 (compare S2 and S4)")]
y <- bind_rho("baseline_contrasts")[rho != 0, .(model = "Joint diel GAM", check = contrast, value = Holm_across_pairs,
                 detail = paste("Baseline Holm P, rho =", rho), evidence = "S15")]
z <- enc[term == "wolf_z:jackal_z", .(model = paste(key, variant), check = "Wolf x jackal", value = estimate,
                                  detail = "Encounter GLMM log-rate scale", evidence = "S11/S20")]
g <- latent[grepl(":null.jackal.abundance.z$", variable), .(model = paste(class,"spatial N-mixture"),
           check = "Wolf x jackal", value = mean, detail = "Joint convergence requirements not met", evidence = "S20")]
s2 <- get("supplementary_tables/table_S02_spatial_model_specifications_and_diagnostics.csv")
s2 <- s2[grepl("[Cc]onvergence", item), .(model = paste(panel, analysis), check = item,
         value = NA_real_, detail = value, evidence = "S2 (historical diagnostics)")]
s4 <- get("supplementary_tables/table_S04_matched_unmarked_sensitivity.csv")[grepl("jackal interaction", term),
      .(model = paste(demographic_class, "matched ML"), check = term, value = estimate,
        detail = paste("95% CI:", signif(lower_95_CI, 5), signif(upper_95_CI, 5)), evidence = "S4")]
s11 <- get(paste0(rev,"round2/spatial_interaction_robustness.csv"))[
       , .(model = paste(demographic_class,index,family), check = "Wolf x jackal", value = estimate,
           detail = paste(interval_type, signif(lower_95, 5), signif(upper_95, 5)), evidence = "S11")]
save(rbindlist(list(x,y,z,g,s2,s4,s11)), "table_02_numeric_crosswalk")
