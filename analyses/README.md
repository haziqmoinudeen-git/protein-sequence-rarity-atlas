# Publication analysis workflows

The source renderers read the frozen input tables in data/figure_inputs. The public entry point is [scripts/reproduce_figures.py](../scripts/reproduce_figures.py). Main numbering follows the final manuscript.

| Final figures | Implementation |
|---|---|
| 1–4 | Merged opening renderer and the retained publication panels from the original assay renderer |
| 5 | Signed cumulative and marginal departures, with assay and protein weighting |
| 6 | Regional rarity scatter panels, length contrasts and exponent intervals |
| 7–8 | Comprehensive assembly, selected five-null retention and structural rarity renderers |

The figure 05 pipeline uses the archived analysis source labels for its input columns. The comparative renderer keeps historical code identifiers for internal panel functions. Each public output is named for its final manuscript figure number.

[Input and execution guide](../docs/reproducibility.md) · [Publication figures](../figures/main)
