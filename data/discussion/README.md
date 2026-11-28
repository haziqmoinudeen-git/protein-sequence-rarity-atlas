# Frozen supplementary source tables

These compact inputs preserve information needed for regeneration from a clean checkout. The primary atlas and archived estimator outputs remain separate. The S9–S12 generator performs all reporting joins, differences, projections and summary calculations.

| File | Source and extraction |
| --- | --- |
| `assay_metadata.csv` | Select identifiers, construct/readout descriptions and resolved publication/accession fields from ProteinGym metadata, UniProt and publication metadata for S9 representatives and S10 pair members. The archived original phenotype, authors and title in generated tables come independently from S2. |
| `paired_overlap.csv` | Take the frozen 34 pair keys, measured overlap counts, shared positional sums and available binary contingency cells from matched assay rows, exact frozen target sequence hashes and parsed checkpoints. Checkpoints use zero-based coordinates and the positional table uses one-based coordinates. The generator can check the contingency and overlap against the archived checkpoints. Assay-level-only pairs preserve blank overlap fields. |
| `gb1_positions.csv` | In-region rows for `SPG1_STRSG_Olson_2014` from `outputs/tables/position_tolerance.csv`. The other focal positions are already committed under S7. |
| `position_rank_inputs.csv` | Group the archived position table by assay ID after filtering `in_region`. Sort by descending `R_position`. Retain site count, sum, and for each cutoff k of 5, 10, 20 and 50 retain the sum of the first floor(kn/100) sites and the next ranked value. The generator adds the fractional boundary weight and divides by the observed sum. This suffices to reproduce the requested summaries without distributing a second atlas-wide site table. |
| `validation_multimutant.csv`, `validation_multimutant_by_depth.csv`, `validation_multimutant_calibration.csv` | Exact archived files from `outputs/tables/`. The generator checks the 67-assay eligibility screen, aggregates depth rows and checks agreement with the archived per-assay and pooled means. |
| `gfp_double_counts.csv` | Summary cells from the GFP member of the frozen ProteinGym substitution ZIP. Match the two double-mutant tokens to exact observed single-mutant tokens, then group by number of passing singles and the supplied double label. The discordant subset can be recovered from the [source assay](../../docs/recovering_assay_extracts.md). The complete raw assay is not bundled. |

The assay metadata label and accession fields were recorded from the source metadata and publication records. No new publication metadata review was undertaken. The original archive versions and checksum policy are documented in [data provenance](../../docs/data_provenance.md).
