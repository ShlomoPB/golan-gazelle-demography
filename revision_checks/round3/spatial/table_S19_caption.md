**Table S19. Camera-level residual spatial dependence.** Moran's I on 60
stations projected to EPSG:2039. Tests use row-standardized inverse distance,
symmetric four-nearest-neighbor weights, or the indicated distance band
(pairs with distance greater than the lower and at most the upper bound).
P values are two-sided randomization probabilities centered on -1/59
(9,999 permutations, plus-one correction). The CSV gives Holm adjustment over
class/pooled rows within a model and weight scheme, and over distance bands
within a class and model. Encounter residuals are mean conditional Pearson
residuals; N-mixture residuals subtract the posterior-mean marginal
predicted total from each observed camera total. The two residual definitions
answer different diagnostic questions. See `spatial_refits.csv` for
exponential-covariance encounter estimates and
`spatial_nmix_slope_comparison.csv` for adult spatial N-mixture sensitivity
estimates. Neither adult spatial N-mixture met the joint convergence gate.
