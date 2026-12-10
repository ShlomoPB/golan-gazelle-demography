# Software and run environments

The saved runs report **R 4.5.3** (Windows x64, UCRT) and
`Asia/Jerusalem` for local solar/clock processing. Use Git LFS for hydrated
binary artifacts, and Cairo-compatible graphics devices for the PDF figures.
`readxl` is needed for workbook schemas and the map input. A C/C++ toolchain
compatible with the R release (Rtools on Windows) is needed only if compiled
packages must be built from source. Excel COM is optional and Windows-only;
the canonical table outputs are CSV.

| Package | Recorded version(s) | Workflow |
|---|---|---|
| spAbundance | 0.2.1 | Bayesian spatial N-mixture |
| unmarked | 1.5.0 | Historical ZIP/Poisson EB replay and NB checks |
| AICcmodavg | 2.3.4 | Historical Pearson discrepancy/parametric bootstrap |
| mgcv | 1.9-4 | Cyclic and joint diel GAMs |
| glmmTMB / TMB | 1.1.13 / 1.9.18 | Beta-binomial and matched encounter models |
| activity / overlap / suntools | 1.3.4 / 0.3.9 / 1.0.1 | Diel overlap and solar-time tools |
| data.table / dplyr / tidyr / readr | 1.17.8 / 1.1.4 / 1.3.1 / 2.1.5 | Data preparation and tables |
| ggplot2 / patchwork | 4.0.0 / 1.3.2 | Plots and composites |
| sf / sp / mvtnorm | 1.0-21 / 2.2-0 / 1.3-3 | Spatial diagrams, geometry, simulated curves |

This consolidates versions recorded in [primary package provenance](publication_package_versions.csv),
[diel session information](definitive_hierarchical_diel_session_info.txt),
[joint GAM session information](joint_demographic_penalty_calibrated_outputs/sessionInfo.txt)
and [index replay versions](revision_checks/original_index_propagation/software_versions.csv).
These multiple historical environments are documented rather than presented
as one tested lockfile. Preserve the archived `unmarked` version to reproduce
the ZIP extraction convention. Do not compare versions of the approximation
tests without recording package changes.
