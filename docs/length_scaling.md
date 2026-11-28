# Regional length scaling

Regress log rarity against log assayed region length for positive-rarity observations. Repeated observations receive inverse within-protein weights and interval estimation resamples protein clusters. Compare an intercept-only model (constant rarity) and exponent one (proportional accumulation). The zero-rarity case remains in the descriptive cohort.

The stability calibration comprises 66 references covering 37–174 residues. Its power-law and proportional coefficients and paired bootstrap draws are in [data/calibration](../data/calibration). Use the same draw for both lengths when calculating uncertainty in projected differences. Intervals from the draws quantify parameter uncertainty, conditional on the fitted relationship and input lengths.

For user data, `protein_rarity.scaling.fit` supplies a cluster-weighted power law. `fit_proportional` and `fit_constant_density` fit constrained log-scale models. `models` compares the six candidate curves and reports study-held-out errors where fold sizes permit. `paired_length_change` evaluates the same bootstrap draw at two lengths and reports the resulting contrast.
