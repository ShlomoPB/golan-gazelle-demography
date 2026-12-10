# Reviewer 3 checks

No primary model, manuscript, data file or saved result was modified. These
are sensitivity analyses. The archived, standardized predator indices were
used throughout; no jackal observations were rescreened. The earlier
distinction between the 10,931 reported jackal detections and the 11,084
summed historical fitted counts is unchanged.

## Temporal dependence

The confirmatory joint GAM was re-estimated with working AR(1) at rho 0.4
and 0.7, resetting every class-by-camera-round series. The data, hierarchy,
bases, penalties and baseline contrast family were unchanged. The rho = 0
archived contrast results reproduced exactly. Both AR fits passed the original
numerical screen (maximum gradient 7.91e-5 and 7.40e-5), but the dependence was
not removed. The direct contrasts compare centered fitted logit curves at
mean predator activity, not odds or probabilities of night detection.

| Joint baseline contrast / juvenile diagnostic | Archived | rho 0.4 | rho 0.7 |
|---|---:|---:|---:|
| Juvenile vs adult female, Holm P | 0.0116 | 0.1276 | 0.2675 |
| Juvenile vs adult male, Holm P | 0.00060 | 0.00120 | 0.0144 |
| Adult female vs adult male, Holm P | 0.0400 | 0.1276 | 0.1508 |
| Juvenile class-only Pearson lag-1 | 0.729 | 0.736 | 0.723 |
| Juvenile class-only normalized working lag-1 | Not provided | 0.650 | 0.528 |

Model-based nighttime fractions remained ordered in both sensitivity fits
(juvenile 19.9–22.3%, female 33.9–34.2%, male 43.5–44.2%), descriptive rather
than direct tests. Separately, the saved *astronomical event* analysis gave
17.2%, 38.9%, and 43.2% nighttime detections (camera-bootstrap intervals
11.8–21.6%, 30.8–45.7%, 38.4–48.4%). Camera-bootstrap differences for
juvenile–female, juvenile–male, and female–male were -0.216 [-0.309, -0.118],
-0.260 [-0.341, -0.191], and -0.043 [-0.127, 0.026]; the archived
round-adjusted mixed-model ORs were 0.373 [0.243, 0.572], 0.256 [0.167, 0.391],
and 0.686 [0.585, 0.804] (all Holm P < 0.001). No event model or bootstrap was
rerun. The [working-AR approximation](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/bam.html)
does not establish validated temporal inference.

**Reviewer wording:** “Under working AR(1) residuals, the baseline juvenile–
adult male diel contrast remained supported (Holm P = 0.0012 at rho = 0.4;
0.0144 at rho = 0.7). The juvenile–adult female contrast no longer passed
Holm correction (P = 0.128 and 0.268), and positive residual dependence
persisted. The direction of the observed night-detection differences was
unchanged; we distinguish this descriptive result from the model-based
curve tests.”

## Spatial dependence

Authoritative camera-map coordinates, including the corrected camera 51,
were projected to EPSG:2039. The minimum nearest-neighbor distance was 946 m
and the median 1,688 m; two pairs were closer than the nominal 1-km design
target. Moran's I is a residual diagnostic, not proof of independence if a
test fails to reject.

| Residual series | Juvenile I (P) | Adult female I (P) | Adult male I (P) |
|---|---:|---:|---:|
| Separate encounter GLMM | -0.052 (0.139) | -0.033 (0.510) | -0.012 (0.851) |
| Joint encounter GLMM | -0.047 (0.191) | -0.026 (0.709) | -0.041 (0.304) |
| Archived N-mixture | 0.068 (0.0025) | 0.032 (0.0256) | 0.087 (0.0007) |

Entries are inverse-distance two-sided permutation results (9,999 draws).
The N-mixture residual is the total observed count minus the posterior-mean
marginal expected total; the GLMM residual is the within-camera mean
conditional Pearson residual. These are **not equivalent** diagnostics:
conditioning on camera and polygon effects can absorb spatial structure.
With four nearest neighbors, the N-mixture signal persisted for juveniles
and males (Holm P = 0.013 and 0.018), not adult females (0.152). The joint
encounter model across all classes gave I = -0.053, P = 0.134. No analogous
encounter distance-band test passed Holm correction.

The triggered exponential sensitivity replaced the independent camera
intercept in the separate encounter GLMMs and retained the polygon effect.
Interaction estimates remained nearly unchanged: juvenile 0.425
[-0.171, 1.021], female 0.519 [0.117, 0.921], male 0.419 [0.075, 0.763]
(Wald intervals); matched nonspatial estimates were 0.425, 0.509, and
0.428. These are encounter-rate results, not spatially adjusted latent
state estimates. See [Table S19](spatial/table_S19_spatial_dependence.csv)
and [refit coefficients](spatial/spatial_refits.csv).

Both exponential spatial N-mixture fits finished in roughly 20 minutes
per class, within the pilot-based two-hour budget. Female and male focal
interactions were 0.59 [0.11, 1.08] and 0.49 [0.10, 0.87] (95% CrIs),
versus 0.52 [0.04, 1.02] and 0.39 [0.03, 0.77] without spatial effects.
Both spatial fits failed the joint convergence gate: maximum R-hat /
minimum bulk ESS 1.464 / 5.9 and 1.118 / 21.0. The detection intercept
was the worst-mixing parameter in each. Their intervals are diagnostic,
not validated spatially adjusted inference. See the
[spatial N-mixture comparison](spatial/spatial_nmix_slope_comparison.csv).

**Reviewer wording:** “Camera-level residuals showed no supported global
autocorrelation in the conditional encounter models, but marginal residuals
from the archived N-mixture models were spatially autocorrelated in all
three classes under inverse-distance weighting. An exponential covariance
in the encounter GLMMs left the adult interaction estimates nearly
unchanged. Spatial N-mixture fits retained positive adult interactions but
did not resolve poor joint mixing (maximum R-hat 1.46 for females and 1.12
for males). The encounter fits do not validate the N-mixture results.”

## Bayesian convergence

The archived draws fail the prespecified rank-normalized convergence
screen. Maximum R-hat / minimum bulk ESS were 1.164 / 13.5 (juvenile),
1.790 / 4.4 (adult female), and 1.739 / 4.6 (adult male). These are a
different diagnostic from the older classical R-hat upper limits in
Table S2. State/detection intercept correlations were -0.940, -0.910,
and -0.915. Correlations of either intercept with kappa were below 0.074
in magnitude, and those with the focal slopes were at most 0.096 over
pooled draws. This supports an abundance–detection trade-off rather than
a dominant trade-off with overdispersion, but weak slope correlations
are not a substitute for valid joint sampling.

The V1 negative-binomial refit with tighter abundance priors improved
mixing but failed the all-parameter gate in all three classes. All nine
focal coefficients retained their signs and whether their intervals exclude
zero, both relative to the archive and to the matched maximum-likelihood
results in Table S4. This does not establish that the Bayesian results are
robust to latent distribution or that the joint posterior is reliable.

The V2 Poisson distribution cleared both convergence gates for all three
classes, with the same nine signs and interval classifications. But zero
of 24,000 predictive discrepancies exceeded the observed value, for every
class, both with and without grouping by camera. The narrower intervals
are not a reason to prefer this model. Its interactions were also much
smaller. V3 was not triggered, because V2 passed the convergence gate for
every class.

| Class | V1 max R-hat / min bulk ESS | V2 max R-hat / min bulk ESS | Archived interaction (95% CrI) | V1 interaction (95% CrI) | V2 interaction (95% CrI) |
|---|---:|---:|---:|---:|---:|
| Juvenile | 1.011 / 165 | 1.00045 / 7,356 | 0.50 [-0.21, 1.30] | 0.44 [-0.22, 1.16] | 0.15 [-0.07, 0.36] |
| Adult female | 1.076 / 43 | 1.00119 / 8,076 | 0.52 [0.04, 1.02] | 0.49 [0.02, 0.96] | 0.29 [0.21, 0.37] |
| Adult male | 1.150 / 24 | 1.00052 / 5,210 | 0.39 [0.03, 0.77] | 0.38 [0.02, 0.74] | 0.14 [0.07, 0.21] |

At mean wolf activity, V2 predicted ratios of 0.67, 0.61 and 0.65 per 1 SD
increase in jackal activity for juvenile, female and male gazelles.
Expressed as reciprocals, these were 1.48 to 1.64 rather than the
archived 1.8 to 2.2.
At +/-0.45 SD, V2 jackal-weakening ratios of ratios were 1.13, 1.27 and
1.12 versus the archived 1.48, 1.52 and 1.38. See the [decision note](convergence/decision.md),
[Table S18](convergence/table_S18_convergence.csv) and
[matched ML comparison](convergence/slope_comparison_including_ml.csv)
([interval figure](convergence/interaction_interval_comparison.pdf)).

**Reviewer wording:** "The archived abundance and detection intercepts
were strongly inversely correlated (r = -0.94 to -0.91); their correlations
with focal slopes were weak (absolute r <= 0.096), which does not establish
joint convergence. Tighter priors improved mixing without changing the
focal slope signs or interval classifications, but no negative-binomial
refit met the prespecified mixing criteria. The Poisson refits converged
(maximum rank-normalized R-hat = 1.0012; minimum bulk ESS = 5,210), but
failed both posterior predictive checks in every class and attenuated the
adult interactions (female: 0.29 vs 0.52; male: 0.14 vs 0.39). We therefore
do not treat the Poisson refits as a replacement or the archived Bayesian
intervals as definitive; we distinguish corroborating results from the
matched maximum-likelihood and encounter models."

The N-mixture sampler itself does not truncate latent abundance at a fixed
integration ceiling. In the separate site-marginal WAIC calculation, doubling
the upper summation limit changed total WAIC by at most 0.03 despite larger
changes in a few draw-by-site contributions. Poisson WAIC was markedly
higher than the archived NB WAIC (818 vs 649, 3,953 vs 2,272, and 3,471 vs
2,350 for juvenile, female, and male). WAIC from nonconverged draws is
diagnostic, not grounds for selecting a primary model.

Do not use V2 to replace Table 1 or describe Bayesian convergence as
resolved for the NB model. The temporal and spatial results above were
saved before the long convergence fits began.

## Suggested changes to the manuscript

- **Methods:** “We assessed centered baseline demographic diel contrasts
  under two working-AR(1) sensitivities and screened camera-level model
  residuals using inverse-distance permutation Moran tests.”
- **Results / Table 2:** Add separate rows for baseline curve contrasts
  (juvenile–male supported under both working AR settings; juvenile–female
  not supported) and for residual spatial dependence (detected in the
  N-mixture models; spatial encounter slopes broadly unchanged; adult
  spatial N-mixtures did not converge jointly).
- **Table 2, Bayesian convergence:** "NB refits improved mixing but failed the
  joint gate; the well-mixed Poisson variant failed posterior predictive
  checks. Direction and interval classifications agreed with Table S4, but
  latent-state magnitudes and uncertainty remain model-dependent."
- **Bayesian spatial results:** "The archived class-specific posterior
  distributions did not pass joint convergence checks. The qualitative
  signs of the focal slopes and exclusion of zero by their intervals agreed
  with matched maximum-likelihood models, but the Bayesian estimates should
  be interpreted cautiously."
- **Abstract:** Retain the observed direction of the night-detection
  fractions, but do not state that both direct juvenile–adult baseline GAM
  contrasts were robust to residual dependence.
