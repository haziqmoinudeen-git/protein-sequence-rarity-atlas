# Data provenance

Cite Notin et al. (2023), *ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design*, Advances in Neural Information Processing Systems 36, and the original assay studies. [Paper](https://proceedings.neurips.cc/paper_files/paper/2023/hash/cac723e5ff29f65e3fcbb0739ae91bee-Abstract-Datasets_and_Benchmarks.html) · [Project](https://proteingym.org/) · [Official downloads](https://proteingym.org/download) · [Source and download instructions](https://github.com/OATML-Markslab/ProteinGym#resources)

The substitution inventory has 217 assays and 2,465,767 records. Tiers A–C retain 207 assays and 2,301,718 records. One representative per UniProt identifier yields 179 proteins. The 66 indel assays and 287,207 records are separate diagnostics. The raw substitution archive supports the raw-versus-processed score audit. [Inclusion and exclusions](methodology.md)

## Recovering the frozen inputs

The original analysis did not record upstream URLs. For this release, both processed archives served by ProteinGym v1.1 were streamed through SHA-256 and matched the local archives byte for byte. Both metadata files match the copies served from v1.3 and the upstream reference_files directory. None of the versioned v1.0–v1.3 raw audit archives checked matched the local raw audit ZIP. The [SHA-256 manifest](../data/input_checksums.sha256) identifies the archived five-file snapshot.

| Expected filename | Role |
|---|---|
| DMS_ProteinGym_substitutions.zip | Processed substitutions, [verified v1.1 source](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.1/DMS_ProteinGym_substitutions.zip) |
| DMS_ProteinGym_indels.zip | Processed indels, [verified v1.1 source](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.1/DMS_ProteinGym_indels.zip) |
| substitutions_raw_DMS.zip | Raw substitution audit |
| DMS_substitutions.csv | [Hash-matched substitution metadata](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_substitutions.csv) |
| DMS_indels.csv | [Hash-matched indel metadata](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_indels.csv) |

Use the [official portal](https://proteingym.org/download) or [official release archives](https://github.com/OATML-Markslab/ProteinGym#releases) to obtain candidate inputs and their matching metadata. Place them in data/downloads/ without extracting the ZIP files. The shell checksum check expects CSV names. The wrapper also accepts the original local TXT aliases. Obtain the frozen inputs from the study owner if upstream downloads do not match.

~~~sh
(cd data/downloads && sha256sum -c ../../data/input_checksums.sha256)
python run_analysis.py --help
~~~

## Redistribution

The [licensing policy](../LICENSING.md), [third-party notices](../THIRD_PARTY_NOTICES.md) and [dataset-level manifest](../data/manifests/data_licensing.tsv) define the scope of each licence. Individual source records held from redistribution have [reconstruction instructions](recovering_assay_extracts.md).

The current ProteinGym upstream repository includes an MIT software licence. Its AWS dataset distribution lists MIT, and the original assay studies are independently attributed. Recover the exact source snapshots using the hashes above. [ProteinGym downloads](https://proteingym.org/download) · [AWS Open Data distribution](https://aws.amazon.com/marketplace/pp/prodview-r3zgbi5ra5aze)

RefSeq sequence records and annotations retain their original attribution and version identifiers. NCBI distinguishes government works from third-party material hosted on its sites. UniProt supplies its copyright and attribution terms separately. Local raw FASTA archives, external experimental inputs and compiled binaries are outside the publication tree. [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) · [UniProt terms](https://www.uniprot.org/help/license)
