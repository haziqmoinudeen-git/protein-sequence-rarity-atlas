# Multisubstitution retention

The predicted retention at substitution depth k is a product of positional tolerances at the k mutated sites. The predictor uses each site's average tolerance across alternatives. Predicted and observed retention are averaged across the sampled records, which can include repeated measurements.

A positive additional rarity, log₁₀(predicted/observed), denotes a restrictive departure. Differences across consecutive sampled depths define marginal departures. The directional classification uses a neutral band and propagates unresolved signs when zero observed retention gives only a bound. Fixed-cohort comparisons address changing assay composition with depth. See [the depth and directional data](../supplementary/README.md) for Supplementary Tables S13 and S20. The software exposes per-depth grouping and the original directional observation, classification and paired contrast kernels.
