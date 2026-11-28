# Annotation-informed architecture

Domain-family order can recur even when the exact amino-acid sequences have diverged. Compare the same phase across copies with alternative positions from the same domain family. The reported metric weights aligned identity by the minimum bilateral alignment coverage. Phase permutations respect the relevant blocks. The coordinate partitions, phase statistics and annotations are in Supplementary Table S19.

The selected Titin sequence-only catalogue retains 26,569 residues. A separate annotation-informed sensitivity credits homologous full modules and retains 7,615 residues in Titin and 1,381 in nebulin. The two estimates answer different questions about what is credited. See [the reuse methods](molecular_reuse.md) and [Figure 8](../figures/main/Figure_08.pdf).

The Python `annotation_catalogue` interface accepts a canonical sequence and a nonoverlapping domain table. Module coordinates are zero-based half-open. The table needs unique module IDs, family and topology labels, and the exact sequence for each interval. `phase_contrast` runs the original within-family and within-copy-family permutation kernels from square identity and minimum-coverage matrices.
