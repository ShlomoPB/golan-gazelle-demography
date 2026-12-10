# Data and column dictionary

Use `Rscript R/inventory_publication_data.R` to enumerate CSV columns.
This release includes no Office workbooks. Output statistics retain the
headers and units of their generating script; [MANUSCRIPT_MAP.md](MANUSCRIPT_MAP.md)
identifies the applicable model and estimand.

| Input / family | Observation unit and columns |
|---|---|
| `ObsCovs_050524.csv` | One camera × nominal round. `Camera Number`, `Round Number` are keys. `Start date`, `End Date` are local day/month/year deployment dates. `Days.Operational` is corrected camera-day exposure, not necessarily elapsed calendar days. `Cattle.Sightings` is the round cattle covariate. `Camera.Model`, `Camera.Sensitivity`, `Capture.Delay`, `Vegetation.Structure`, `Path.Type`, `Area.Behind.Camera`, `Bottleneck.`, `Livestock.Present.`, `Agricultural.Presence` are field or setting categories. |
| `SiteCovs_060324.csv` and historical version | `Camera.ID` is the station key; polygon labels and management type give grouping. Cropland, open space, orchards, built/road cover and reserve/field layers are landscape covariates; do not mix archived and corrected site tables. Culling fields are site/landscape predictors, not direct records of gazelle deaths. `Null.Wolf.Abundance` and `null.jackal.abundance` are maximum-scaled EB means; downstream z scoring is separate. Columns printed as `*_10/SE` become `*_10.SE` after R name repair; the historical wolf and jackal weights derive from interval widths. |
| `gazelle_*_abundance_60x7.csv` | One row per camera (`camera_name`); `X1`–`X7` are round-wise sums of maximum simultaneously visible individuals per independent event for that class. Missing is not sampled; zero is no detection at an operating camera. |
| `Gazella gazella_independent_events_30min_analysis_ready.csv` | One class-specific event. `camera_name` and `trap_station_session_id` identify the deployment; `gazelle_class` is juvenile, female or male; `event_id` identifies events within the grouping. `event_time` is a stored timestamp; use the established timezone handling in the analysis rather than inferring local interpretation from its suffix. `event_count` is the maximum simultaneously visible count; `n_rows_in_event` counts source rows. All 3,925 events are retained; exact coordinates have been removed. |
| `camera_timestamp_corrections.csv`, `event_classification_exclusions.csv` | Camera/session date offsets (`offset_days` signed in days), expected round and reason; or event key, duplicate class, retained class and reason. |
| `data/predator_index_archive/*Detection History*.csv`, `Canis_aureus_Abundance.csv` | Seven historical count columns in camera order 1–60. NA records missing visits; zero is an observed count. The jackal total is 11,084 summed counts, not a unique-animal or event count. |
| `Detection Covariates_For_MS.csv` | 420 rows in camera-major round order. Detection categories use the historical spellings; `Days.Operational` and cattle are included in the export but not the selected wolf/jackal detection formulas. |
| `Null * abundance with SE.csv` | Camera key (unnamed first column), discrete `2.50%` and `97.50%` EB bounds, `SE` = upper minus lower, `abundance` = posterior mean and species-specific `*_abundance_stand` = mean divided by the maximum archived mean. |
| `*_Detection_Functions_All.csv` | Candidate ID and formula, log state and detection logit coefficients, selected mixture parameter where applicable, `SE<term>` parameter SEs, optimizer status, information/likelihood summaries, AIC, delta AIC and weights. These parameter SEs are distinct from the `SE` widths in the index predictions. |
| `data/display/camera_grid_0p05deg.csv` | Station ID, sampling polygon and management context, with approximate positions rounded to 0.05 degrees. For Figure 1 display only; not a model input. |
| `data/spatial_posterior_slopes.csv` | Archived posterior draws of the three population-level predator slopes for each class. `key`, `chain`, and `draw` index the fits and saved draws. No site-level predictions, locations or full fit objects. |
| `definitive_hierarchical_diel_data.csv` | One aggregated class × camera-round × hourly bin per time/history specification; `success`, `failure`, `trials` are binomial counts, `Time` is cycling hour, and `wolf_z`, `jackal_z`, `wolf_jackal` are standardized covariates and their product. Not independent-event totals. |
| Fitted model objects | Not in the public Git tree. See `LARGE_FILES.csv` for the local Zenodo staging inventory and `MANUSCRIPT_MAP.md` for fit-dependent steps. |

The restricted Camelot exports are not in the manifest of shared data. The
all-species input has timestamps, counts, station/session identifiers, exact
coordinates and labels; the gazelle-only derivative adds flash labels.
The classification checks use the intended time correction and documented
active windows. See the [manuscript map](MANUSCRIPT_MAP.md).

## Fields shared across output tables

- `estimate` and `coefficient` follow the link scale of the generating model
  unless labelled otherwise. `odds_ratio`, `rate_ratio` and posterior
  `median_ratio` are already on the ratio scale. A ratio of ratios is a
  contrast between two conditional ratios, not a main effect.
- `lwr`, `upr`, `lower_95`, `upper_95`, `conf_low`, `conf_high` are interval
  bounds. Read the source before treating them as Wald, bootstrap or
  credible intervals; equal numeric labels do not imply equal methods.
- `raw_P` and `Holm_adjusted_P` distinguish unadjusted and multiplicity-adjusted
  tests. `EDF` describes a fitted smooth's effective degrees of freedom;
  shrinkage tests do not use an ordinary chi-square reference with that EDF.
- `AIC`, `delta_AIC`, `Rhat`, `ESS`, `gradient` and `hessian` are model
  comparison and numerical diagnostics. `edf`, `success` and `n` are not
  interchangeable across data histories. `draw`/`replicate` indexes a
  sensitivity simulation, not another sampled camera.
