# Decision on the spatial inference

**Outcome A on the prespecified sign/interval criterion, but no defensible
replacement for Table 1.** V2 converged in every class and retained all
nine focal slope signs and interval exclusion decisions. It failed both
posterior predictive checks in every class. Good mixing is not good fit.
The archive and V1 both fail the joint mixing gate; switching from
classical to rank-normalized R-hat does not change that diagnosis.

The archived draws exhibit a strong inverse abundance/detection intercept
relationship (r = -0.940, -0.910, -0.915). The maximum pooled absolute
intercept-to-slope correlation is 0.096. All nine archived focal slopes
agree with the Table S4 matched maximum-likelihood slopes in sign and
whether their respective 95% intervals exclude zero. This is supportive
cross-framework evidence about the slopes, not evidence that the joint
posterior was explored. The camera-level marginal residual checks also
identify spatial structure in the archived models.

## Prespecified gate

- V1: NB and Normal(0, variance 2.72) state coefficients.
- V2: the same state priors with a Poisson abundance distribution.
- V3: V1 plus Normal(0, variance 1) detection intercept, only in classes
  where both V1 and V2 fail the all-parameter gate. It is a prior sensitivity,
  not a calibration: at mean covariates it places about 95% prior mass for
  detection between 0.12 and 0.88, with no independent detection experiment
  to establish that range.

Each run starts four dispersed chains at fixed seeds, retains 180,000
post-burn-in iterations per chain before thinning, and evaluates R-hat and ESS
for all model parameters including sampled latent site counts. The scale
parameter in each Normal prior above is a variance, not an SD. The NMix
sampler updates each latent N directly, without an N.max integration
ceiling. The ceiling check applies to the separate site-marginal WAIC
calculation, not to the fitted chains.

V1 failed the gate in every class (maximum R-hat
1.011, 1.076, 1.150; minimum bulk ESS 165, 43, 24 for juvenile, female,
and male). Nevertheless, all nine focal slopes agreed with the archived
and matched ML estimates in sign and interval exclusion of zero. V2 passed
the stricter gate in every class (overall maximum R-hat 1.0012; minimum
bulk ESS 5,210) but every predictive test had 0 of 24,000 simulated
discrepancies larger than observed. V3 was therefore not triggered under
the prespecified convergence rule. Positive adult interactions were
smaller under V2: female 0.29 vs 0.52 archived; male 0.14 vs 0.39.

The [Table 1 coefficient candidates](replacement_table1_candidates.csv)
and [conditional contrasts](replacement_contrast_candidates.csv) are
provided as diagnostics only. Do not adopt V2 or change the abstract to
its fold changes. Treat the matched maximum-likelihood and spatial
encounter fits as corroboration of the qualitative pattern, not a
repair of the original Bayesian intervals. Encounter fits have a different
estimand. The [adult spatial NB fits](../spatial/spatial_nmix_slope_comparison.csv)
also did not meet the joint convergence gate. Give those limitations
explicitly in the reviewer response.
