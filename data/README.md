# Data

[atlas/](atlas/) contains the downloadable tables. [processed/](processed/) contains the reports' source tables, with a blank inventory sequence field and only the three observed in-region positional examples. Source archives belong in data/downloads/. [Provenance](../docs/data_provenance.md) · [Snapshot checksums](input_checksums.sha256)

The [input manifest](provenance/phase5_manifest.json) records the archive checksums and the original pipeline version, seed and bootstrap count.

## Licensing

The project's original derived data are dedicated under [CC0 1.0 Universal](../LICENSE-DATA). This covers the project-owned estimates, summary statistics and original metadata in the atlas and processed tables. Imported ProteinGym metadata and other third-party material retain their source terms, including in mixed tables. The project dedication makes no grant for those components or the upstream source archives. [Upstream data provenance and terms](../docs/data_provenance.md#redistribution)

[Companion assay metadata](atlas/assay_reference_metadata.csv) records resolved accessions, publication identifiers and assay annotations where available. [Additional positional profiles](atlas/additional_positional_profiles.csv) preserve five representative assays with site-level data beyond the four focal S7/S11 profiles. These profiles use the same archived primary positional estimates. Columns and missing-value conventions are described in the [data dictionary](../docs/data_dictionary.md).
