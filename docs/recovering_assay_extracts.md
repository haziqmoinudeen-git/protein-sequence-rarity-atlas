# Recovering measured assay extracts from their sources

The selected raw-measurement or classification examples below are held separately from the redistributable workbook. The workbook's remaining scientific worksheets preserve their original names and exact values.

| Table | Held dataset | Reconstruction source |
|---|---|---|
| S12 | GFP discordant variants | Filter the avGFP assay records in the frozen ProteinGym v1.1 substitution ZIP to two distinct substitutions. Use constituent single labels and the observed double label to reproduce the discordance strata. Run `python scripts/generate_discussion_supplement.py --gfp-archive data/downloads/DMS_ProteinGym_substitutions.zip --output-dir local-assay-tables` to regenerate the S12 export locally. |
| S13 | Multisubstitution examples | Use the frozen ProteinGym data and phase-2 assay checkpoints with `scripts/analyse_multisubstitution.py`. |
| S14 | Quantitative epistasis examples | Use the same assay snapshot and `scripts/analyse_quantitative_epistasis.py`. |

The matched archive downloads, metadata versions, expected checksum and checkpoint workflow are in the [data provenance](data_provenance.md) and [reproducibility guide](reproducibility.md). Underlying assay sources and identifiers are recorded in the [assay atlas](../data/atlas/assay_rarity_atlas.csv). For avGFP and CreiLOV, consult the original [Sarkisyan et al. study](https://www.nature.com/articles/nature17995) and [Chen et al. study](https://pubs.acs.org/doi/10.1021/acssynbio.2c00662). The S12 counts, S13 retention summaries and S14 epistasis summaries remain in the redistributed workbook.

The public S16 ProteinGym assay-provenance worksheet preserves each row and its schema. The archived source values in its `target_seq` column are omitted. Recover them by joining the assay identifier to `DMS_id` in the checksum-verified v1.3 `DMS_substitutions.csv`. The accompanying provenance keys identify the relevant assay and reference.
