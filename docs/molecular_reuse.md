# Composition-aware molecular reuse

The exact backbone uses suffix-array matches. Approximate discovery uses reduced-alphabet seeds at several scales, local alignments and a composition-adjusted score. Candidate tail probabilities compare to within-protein maxima from composition, 64- and 256-residue block, directed-dipeptide and recurrent-motif-preserving shuffles. For the last null, coordinates covered by six-mers with at least four occurrences stay in place and the remaining positions are permuted within 128-residue blocks.

The final policies are canonical, exact-only, strong, permissive and composition-aware. The approximate cutoffs are 0.05, 0.10 and 0.20 on the largest of the null tail probabilities. Each credited interval links directly to its retained representative. The assignments are nonoverlapping and the catalogue is checked by lossless reconstruction. Only a certified solver status establishes optimality on the candidate graph.

The held-out earlier four-null comparison and the independent fifth-null selection experiment are separately identified in [the benchmark resources](../data/benchmarks). Short motifs can create spurious credit, and at giant scale repeat-rich natural backgrounds can prevent recovery of planted pairs after successful discovery.

### Replay a frozen synthetic control

Use a new output path. This command applies the final five-null cohort configuration to one frozen motif-negative control and reports the accepted and assigned stages.

```bash
python scripts/reproduce_repeat_case.py \
  --manifest data/benchmarks/motif_independent_manifest.json \
  --key M/negative-motif/0 --output motif-control.json
```

The original four-null rates and giant-effort sensitivities remain available in their own frozen tables.
