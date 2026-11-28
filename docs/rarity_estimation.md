# Functional sequence rarity

For position i, let qᵢ denote tolerance among the 19 alternative residues. Complete sites use the observed passing fraction, and partially measured sites use the beta-binomial posterior mean. Including the reference gives pᵢ = (1 + 19qᵢ)/20. The product-model exponent is R = −Σ log₁₀ pᵢ. Unmeasured positions are imputed from the measured positions of the appropriate region. Report full-reference and regional estimates with their corresponding lengths and coverage.

Primary classes use the supplied binary labels. The q10, q25, q50 and q75 analyses use strict score cutoffs with representative selection fixed. The assay adapter exposes the original fit and conditional bootstrap. For a user-defined functional criterion, classify the records first and pass the resulting binary labels.

```python
import pandas as pd
from protein_rarity import estimate_rarity

variants = pd.DataFrame({"mutant": ["A1C", "A1D", "C2A"], "functional": [1, 0, 1]})
result = estimate_rarity(variants, "ACDE")
print(result["rarity"], result["confidence_interval"])
```

The uncertainty interval propagates assay estimation and positional imputation. Large rarity values should stay in log space. See [Supplementary Methods](../supplementary/Supplementary_Methods.pdf).
