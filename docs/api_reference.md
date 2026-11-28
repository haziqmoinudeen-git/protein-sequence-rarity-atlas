# Python interface

| Import | Supported interface | Input and output |
|---|---|---|
| `protein_rarity.estimate` | Single-assay publication adapter | ProteinGym-style substitution CSV, one metadata CSV, output directory, definitions, replicates and seed. Returns a pandas table and writes `assay_rarity.csv`. |
| `protein_rarity.estimate_rarity` | Single-assay binary labels in memory | DataFrame with `mutant` and `functional`, canonical reference string. Returns measured-site coordinates and estimates, full rarity, log density and interval. |
| `protein_rarity.multisubstitution.retention_by_depth` | Measured and predicted fractions per depth | DataFrame with colon-delimited mutations and binary labels, reference sequence and one tolerance per site. |
| `protein_rarity.scaling.fit` | Cluster-weighted log-power fit | DataFrame with positive length and rarity, protein identifiers and cluster keys. Returns estimates, paired draws and fitted observations. Requires the analysis extra. |
| `protein_rarity.assembly.constructive_complexity` | Verified exact grammar | Canonical sequence. Returns a Construction with integer bounds, terminal symbols, binary rules and a reconstruction method. |
| `protein_rarity.reuse.analyse_reuse` | Five-null sequence-only catalogue | Canonical sequence, policy and representative or detailed-cohort settings. Returns JSON-compatible counts, coordinates, null maxima and solver status. |
| `protein_rarity.architecture.superrepeats` | Repeated family patterns | Nonoverlapping annotated modules with start, end, family and sequence. Output summaries report one-based inclusive spans. |
| `protein_rarity.projection.stability_projection` | Conditional stability projection | Positive effective length and model name. Returns rarity, log density and an extrapolation flag. |
| `protein_rarity.sequence_space` | Sequence-space counts | Integer Hamming shell and ball sizes, log space size and uniform-distance moments. |

Variant records use one-based reference positions (`A17V`). Dataframe site arrays follow zero-based Python indexing unless an API returns a field labelled as a position. Reuse spans use zero-based half-open coordinates. The publication renderer also has a one-based inclusive partition. See the worksheet-specific definitions before joining intervals.

[CLI examples](getting_started.md) · [Field definitions for publication datasets](../supplementary/DATA_DICTIONARY.tsv)
