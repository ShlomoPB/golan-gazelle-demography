# Manuscript-to-output map

Run commands from the repository root. `Rscript R/generate_release_tables.R`
copies the verified S1-S10 numeric source tables and assembles S11-S20 and
a Table 2 crosswalk from saved outputs. It does not recreate Word layout or
fit any models. Table and panel labels below follow the revised numbering.

| Main item | Source | Reproduction and scope |
|---|---|---|
| Table 1, Panel A: encounter-count NB GLMMs | `revision_checks/round3/spatial/spatial_refits.csv` (`variant == "Nonspatial"`) | From the saved, unrounded coefficients and Wald interval bounds, calculate `SE = (upper - lower) / (2 * 1.959964)`, `z = estimate / SE`, and the two-sided Wald P value `2 * pnorm(-abs(z))`. No refit required. |
| Table 1, Panel B: spAbundance coefficients | `publication_primary_spabundance_coefficients.csv`, `data/spatial_posterior_slopes.csv` | `Rscript R/verify_publication_results.R`; original fit: `Rscript analyze_wolf_jackal_interaction_nmix.R` with prepared inputs. |
| Table 2 | S2, S4, S11, S15, S18 and S20 below | `Rscript R/generate_release_tables.R` creates `table_02_numeric_crosswalk.csv`; not a facsimile of the Word table. |
| Table 2, encounter-count NB GLMM row | `revision_checks/round3/spatial/spatial_refits.csv`, `revision_checks/round2/spatial_glmm_diagnostics.csv`, and Table S12 below | Use the saved class-specific estimates and fit diagnostics, and Table S12 for the joint encounter-model class contrasts. |
| Results: conditional jackal effects at low, average and high wolf activity | `revision_checks/round3/spatial/conditional_jackal_slopes.csv` | Nonspatial NB GLMM slopes and percent changes in encounter rate per 1 SD increase in jackal activity, with pointwise Wald intervals, at `wolf_z = -1, -0.45, 0, 0.45, 1`. `Rscript revision_checks/round3/spatial/conditional_jackal_slopes.R` reproduces the estimates with the original prepared inputs, which are not bundled here. |
| Figure 1 | `data/display/camera_grid_0p05deg.csv` | `Rscript R/plot_display_station_grid.R` draws a display-only overview. Original land-cover/inset composition not regenerated. |
| Figure 2 | Camera-trap photographs | Not distributed or regenerated; photo release not approved. |
| Figure 3 | `publication_spabundance_wolf_jackal_relative_heatmap.*`, `publication_spabundance_wolf_jackal_relative_prediction_grid.csv` | View the saved plot; `Rscript make_spabundance_relative_wolf_jackal_figure.R` needs the archived spatial fit. |
| Figure 4 | `publication_fawn_female_beta_binomial_coefficients.*` | View the saved forest plot; `Rscript make_fawn_female_beta_binomial_coefficient_plot.R` needs the archived ratio fit. |
| Figure 5 | `demographic_nocturnality_summary.csv`, `publication_focused_lfmsnmix_class_correlations.csv`, `publication_overall_gazelle_diel_activity_class_overlap.csv` | `Rscript make_demographic_diel_donut_maintext.R` for the nocturnality panel. Exact panel B composition is not regenerated; re-estimating the overlaps needs coordinate-bearing events. |
| Figure 6 | `definitive_hierarchical_diel_predictions.csv` and diel model summary/stability CSVs | `Rscript make_definitive_hierarchical_diel_maintext_figure.R`. |

| Supplement item | Source | Reproduction and scope |
|---|---|---|
| S1 residual spatial correlations | `supplementary_tables/table_S01_residual_spatial_correlations.csv` | Saved CSV; historical assembler `Rscript R/generate_supplementary_tables.R` requires archived fits. |
| S2 model specifications and diagnostics | `supplementary_tables/table_S02_spatial_model_specifications_and_diagnostics.csv` | Same historical assembler or saved CSV. |
| S3 conditional jackal effects | `supplementary_tables/table_S03_conditional_jackal_effects.csv` | Same historical assembler or saved CSV; `Rscript revision_checks/spatial_support.R` regenerates the supported-range contrasts. |
| S4 matched maximum-likelihood sensitivity | `supplementary_tables/table_S04_matched_unmarked_sensitivity.csv` | Same historical assembler or saved CSV; optional refit `Rscript fit_unmarked_wolf_jackal_sensitivity.R`. |
| S5 ratio-model comparisons | `supplementary_tables/table_S05_juvenile_female_candidate_models.csv` | Same historical assembler or saved CSV. |
| S6 ratio coefficients | `supplementary_tables/table_S06_juvenile_female_coefficients_and_sensitivity.csv` | Same historical assembler or saved CSV; not Word display formatting. |
| S7 diel model comparisons | `supplementary_tables/table_S07_diel_candidate_model_comparison.csv` | Saved CSV; `Rscript R/generate_supplementary_tables.R` with its archived inputs. |
| S8 selected diel terms and robustness | `supplementary_tables/table_S08_diel_effects_and_robustness.csv` | Same historical assembler or saved CSV. |
| S9 joint GAM tests | `supplementary_tables/table_S09_joint_gam_demographic_heterogeneity.csv` | Same historical assembler or saved CSV; costly refit `Rscript calibrate_joint_demographic_diel_GAM.R`. |
| S10 diel diagnostics | `supplementary_tables/table_S10_hierarchical_cyclic_gam_diagnostics.csv` | Same historical assembler or saved CSV. |
| S11 adult spatial sensitivity | `revision_checks/round2/spatial_interaction_robustness.csv` | Release generator; original sensitivity `Rscript revision_checks/round2/jackal_robustness.R` with archived inputs. |
| S12 joint encounter-model contrasts | `publication_unified_spatiotemporal_space_class_effect_differences.csv` | Release generator; original `Rscript run_unified_spatiotemporal_analysis.R` with restricted inputs where required. |
| S13 predator index agreement | `revision_checks/predator_index_uncertainty/predator_index_agreement.csv` and `revision_checks/jackal_index_validation/jackal_index_agreement.csv` | Release generator; alternative-index reconstruction needs restricted raw predator detections. |
| S14 diel smooths and human activity | `revision_checks/human_activity_diel/results.csv` | Release generator verifies Holm adjustment across the same ten predator terms. Original refit `Rscript revision_checks/human_activity_diel/run_human_activity_diel.R` needs archived checkpoint fits. |
| S15 juvenile/joint diel sensitivity | `revision_checks/final_temporal_audit/`, `revision_checks/predator_index_uncertainty/juvenile_diel_fixed_indices.csv`, `revision_checks/round3/temporal/` | Release generator, with separate AR(1) baseline contrasts and residuals. Archived juvenile interaction rho 0 and 0.4 are saved; do not confuse the rho 0.7 baseline result with the predator-interaction test. Full refits require the corresponding archive fits. |
| S16 night classification and co-detection | `revision_checks/classification_encounter_totals.csv`, `classification_codetection_bootstrap.csv`, `classification_codetection_diel_bins.csv` (same directory) | Release generator; original `Rscript revision_checks/classification.R` requires restricted Camelot inputs. |
| S17 diel overlap by predator context | `publication_gazelle_predator_diel_by_context_median_gazelle_predator_overlap.csv` | Release generator; recomputation requires approved raw access: `Rscript make_predator_context_class_diel_2x2.R --lower_quantile=0.5 --upper_quantile=0.5 --output_prefix=publication_predator_context_class_diel_2x2_median`, then `Rscript make_gazelle_predator_diel_context_grid.R`. |
| S18 N-mixture convergence, fit and slopes | `revision_checks/round3/convergence/table_S18_convergence.csv` and `slope_comparison_including_ml.csv` | Release generator; `Rscript revision_checks/round3/convergence/compare_slopes.R` uses saved summaries. WAIC and sampling diagnostics require posterior model draws/objects. |
| S19 global Moran tests | `revision_checks/round3/spatial/table_S19_spatial_dependence.csv` | Release generator selects global rows. `Rscript revision_checks/round3/spatial/run_spatial.R` requires the authoritative private coordinates and archived fits. |
| S20 slopes with and without spatial covariance | `revision_checks/round3/spatial/spatial_refits.csv` and `spatial_nmix_slope_comparison.csv` | Release generator; original spatial refits require controlled inputs. |
| Figure S1 | Original asset not verified | Not regenerated; no cleared independent source identified. |
| Figure S2 | `revision_checks/spatial_joint_support.png` | `Rscript revision_checks/spatial_support.R` uses standardized predator indices, not geographic coordinates. |
| Figure S3 | `revision_checks/classification_day_night.png` | Saved figure; `Rscript revision_checks/classification.R` needs restricted raw exports. |
