# Comparative input and provenance manifests

RefSeq release 238 sampling is recorded by stratum, assembly and accession. Use the versioned assembly accessions in `screened_assemblies.csv` to retrieve their protein records through NCBI. The verification tables record selected accessions and canonical sequence hashes. `principal_grammar_metrics.csv` supplies the exact assembly results and substring lower bounds.

The [release inventory](release_manifest.tsv) identifies the checksummed public files. The original assay inputs are checked separately by the [ProteinGym snapshot manifest](../input_checksums.sha256).
