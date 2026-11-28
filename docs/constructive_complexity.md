# Exact constructive complexity

The grammar starts from available amino-acid letters and permits exact reuse of previously constructed fragments. Re-Pair produces a verified upper bound on the number of binary joins. The distinct-substring lower bound counts unique k-mers for k = 2, 3, 4, 5, 8 and 16. One join creates at most k − 1 new k-mers. The longest reused fragment and grammar reconstruction describe the recovered grammar.

```python
from protein_rarity.assembly import constructive_complexity

sequence = "ACDEFGHIKACDEFGHIK"
result = constructive_complexity(sequence)
assert result.reconstruct() == sequence
print(result.lower_bound, result.upper_bound)
```

The wrapper exports the grammar with terminal IDs starting at zero and parent IDs above their children. For screening large cohorts the [original C++ screen](../src/protein_rarity/repair_core.cpp) supplies summary counts. It can be compiled with `g++ -O3 -std=c++17 -shared -fPIC src/protein_rarity/repair_core.cpp -o src/protein_rarity/repair_core.so`. Constructive operations are computational joins.
