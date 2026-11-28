# Estimate rarity for a substitution assay

The [synthetic input](../examples/example_input.csv) and [metadata](../examples/example_metadata.csv) demonstrate a four-residue reference and two measured sites.

| File | Required columns |
|---|---|
| Input CSV | mutant (one-based annotation such as A1C), DMS_score (finite numeric, increasing with function), DMS_score_bin (0 or 1) |
| One-row metadata CSV | DMS_id, UniProt_ID, target_seq (20-letter canonical alphabet), optional region_mutated (inclusive start-end) |

The parser checks coordinates and reference letters. It retains the first valid observation for each alternate letter at a position. Wild-type single rows are skipped. Multiple substitutions may be present, with single substitutions supplying the product estimator.

Primary uses the binary column. Percentile definitions classify measured single-substitution scores strictly above the requested quantile as functional. Missing alternate letters at observed positions use the existing beta-binomial smoothing. Gap contributions use the same replicate's observed sites. [Model details](methodology.md)

~~~sh
protein-rarity estimate --input examples/example_input.csv \
  --metadata examples/example_metadata.csv --output results/custom_example \
  --definitions primary q10 q25 q50 q75 --replicates 200 --seed 20261111
~~~

The output assay_rarity.csv has one row per requested definition, including full-length and regional rarity, confidence bounds, observed counts and R/L. One unit of R represents a tenfold reduction in the estimated sequence fraction. R/L is the full-length rarity divided by reference length. [Python example](../examples/run_custom_dataset.py)

### Output fields

| Field | Type and meaning |
|---|---|
| assay_id, uniprot_id | Text copied from the supplied metadata |
| definition | primary, q10, q25, q50 or q75 |
| score_cutoff | Score units, blank for supplied-label primary classification |
| length_full, region_start, region_end | Residue count and inclusive one-based bounds |
| replicate_count, seed | Positive draw count and nonnegative random seed |
| R_full, R_region, R_per_residue | Full and regional median assay rarity and R per reference residue |
| R_full_ci_lower, R_full_ci_upper, R_region_ci_lower, R_region_ci_upper | 95% assay uncertainty endpoints in R units |
| n_positions, n_unmeasured_full | Counts of observed and unmeasured full-length sites |

Use the same interface in Python with the public estimate function in protein_rarity. The example script passes the CSV paths, output directory and requested definitions and returns a pandas DataFrame.
