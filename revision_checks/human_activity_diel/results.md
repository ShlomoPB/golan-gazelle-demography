# Human activity and the selected diel GAMs

`human_z` standardizes `SiteCovs_060324.csv:human.abundance` across 60 stations (mean 0.38429, sample SD 0.18693), matching the ratio model. Its 50-camera subset reproduces Pearson r = 0.053, 0.217, -0.093. Class subsets count each camera with a positive hourly cell once.

| Cameras | n | Wolf r / rho | Jackal r / rho | Wolf x jackal r / rho |
|---|---:|---:|---:|---:|
| All stations | 60 | 0.004 / 0.084 | 0.087 / 0.146 | 0.009 / -0.059 |
| Juvenile | 31 | 0.158 / 0.223 | 0.178 / 0.224 | -0.012 / -0.033 |
| Adult female | 50 | 0.053 / 0.071 | 0.217 / 0.287 | -0.093 / -0.199 |
| Adult male | 52 | 0.046 / 0.086 | 0.211 / 0.249 | -0.116 / -0.163 |
| Pooled | 53 | 0.030 / 0.049 | 0.224 / 0.270 | -0.132 / -0.193 |

The four unchanged refits reproduced the archived EDF and P values to numerical precision. The only additions were the human main effect and shrinkage cyclic human-by-time smooth; all archived observations were retained.

| Model | Wolf x time | Jackal x time | Wolf x jackal x time | Human x time EDF; raw P |
|---|---:|---:|---:|---:|
| Juvenile | 0.237 to 0.234 | 1.000 to 0.905 | **0.00174 to 0.00201** | 0.000028; 0.639 |
| Adult female | **0.00200 to 0.00369** | 1.000 to 0.552 | 0.188 to 0.104 | 3.13; 0.000195 |
| Adult male | 0.188 to 0.104 | 1.000 to 0.552 | **0.00349 to 0.00330** | 5.58; 1.02e-6 |
| Pooled | **0.00173 to 0.00208** | Not fitted | Not fitted | 5.12; <0.001* |

Predator P values are Holm-adjusted across the ten Table S14 terms. *The pooled human test returned numerical zero, not an exact zero probability.*

All fits converged at full rank; worst pairwise concurvity was 0.012. Juvenile lag-1 remained 0.729 and minimum time k-index was 0.8520 to 0.8526 (both minimum P = 0.020). Population peaks were unchanged on the hourly grid at mean human activity.

**Supplement.** Across all 60 stations, site-level human activity was weakly correlated with the standardized wolf index, jackal index and their product (Pearson r = 0.004, 0.087 and 0.009). Adding human activity and its time-varying smooth left the same four predator smooths supported after Holm correction, although the human smooth was nominally supported in both adult models and the pooled model. The juvenile interaction's centered RMS changed from 0.305 to 0.304 log-odds units; its residual autocorrelation was unchanged.

**Reviewer response.** Adjusting the four selected diel GAMs for site-level human activity and its time-varying effect did not change which predator smooths passed Holm correction, but this sensitivity check does not address within-site timing of human activity.

Run `Rscript revision_checks/human_activity_diel/run_human_activity_diel.R` from the repository root. See [full results](results.csv), [diagnostics](diagnostics.csv), [k checks](k_check.csv), [curves](centered_smooth_curves.csv), [prediction peaks](prediction_peaks.csv), and [session info](session_info.txt).
