# Functional sparsity in protein sequence space across scales of molecular organisation

The computational and data resource accompanying this study. The repository brings together a protein sequence rarity atlas, the processed inputs for all eight manuscript figures, and Python tools for estimating rarity, measuring constructive complexity and analysing molecular reuse.

**Haziq Moinudeen¹˒*, Alp Duygu², Abdurrahman Naeemi³**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24634371.svg)](https://doi.org/10.5281/zenodo.24634371)

¹ UCL Elizabeth Garrett Anderson Institute for Women's Health, 84–86 Chenies Mews, London WC1E 6HU, United Kingdom.

² UCL Department of Chemistry, Christopher Ingold Building, 20 Gordon Street, London WC1H 0AJ, United Kingdom.

³ Independent researcher.

\* Correspondence: haziq.moinudeen.25@ucl.ac.uk

![Python 3.11 or later](https://img.shields.io/badge/Python-%E2%89%A53.11-28445b) [![Documentation](https://img.shields.io/badge/Documentation-Guides-287c79)](docs/index.md)

[![MIT software](https://img.shields.io/badge/software-MIT-28445b)](LICENSES/MIT.txt) [![CC0 original data](https://img.shields.io/badge/original%20data-CC0%201.0-287c79)](LICENSES/CC0-1.0.txt) [![CC BY original figures and docs](https://img.shields.io/badge/docs%20and%20figures-CC%20BY%204.0-28445b)](LICENSES/CC-BY-4.0.txt)

This project is developed as an open scientific resource. Original software is distributed under the MIT License, original data and synthetic benchmarks are dedicated to the public domain under CC0 1.0, and original documentation and scientific figures are distributed under CC BY 4.0. These terms permit academic and commercial reuse, modification and redistribution. Third-party resources retain their respective licences and attribution requirements. [Licence scope](LICENSING.md) · [Third-party notices](THIRD_PARTY_NOTICES.md)

The manuscript is in preparation for submission to *Scientific Reports* and dissemination through bioRxiv. [Read the abstract](docs/abstract.md).

## Functional rarity across scales

A protein sequence can retain activity, binding, stability, expression or fitness under a particular assay and functional criterion. Rarity expresses the estimated fraction of sequences retaining that phenotype as `R = −log₁₀(fraction)`. Each unit corresponds to a tenfold change. The atlas uses experimentally sampled substitutions to estimate positional tolerance and applies a product model across sites. The multisubstitution analysis tests departures from that model, while naturally derived assayed regions let us estimate how rarity scales with length. The giant-protein survey asks how much sequence specification remains after repeated segments receive reuse credit.

| ProteinGym atlas | Length and molecular organisation | Released evidence |
|---|---|---|
| 179 representative proteins across five phenotypes | 1,000 surveyed species | Eight principal figures |
| 2,301,718 eligible-assay records | 216,262 exact-unique giant sequences | 30 supplementary figure groups |
| 1,612,330 multisubstitution records | 115 detailed giants | 216 redistributed supplementary datasets |

[![Phenotype distributions and extreme rarity](figures/previews/Figure_01.png)](figures/main/Figure_01.pdf)

## Results and data

| Figure | Result | Supporting data and workflow |
|---|---|---|
| [1 · Atlas](figures/main/Figure_01.pdf) | 79 of 179 proteins (44.1%) reach R ≥ 77. Median full-reference rarity is 45.65. | [Atlas and positions](supplementary/data/Supplementary_Data_01_Atlas_and_Positions.xlsx) · [Estimator](docs/rarity_estimation.md) |
| [2 · Thresholds](figures/main/Figure_02.pdf) | Median rarity increases across progressively stricter percentile criteria, with the same representatives. | [Threshold data](supplementary/data/Supplementary_Data_01_Atlas_and_Positions.xlsx) · [Estimator](docs/rarity_estimation.md) |
| [3 · β-lactamase](figures/main/Figure_03.pdf) | Independent TEM-1 and VIM-2 assays yield high rarity across experiments. | [Assays and projections](supplementary/data/Supplementary_Data_01_Atlas_and_Positions.xlsx) · [Figure guide](docs/figure_guide.md) |
| [4 · Positional constraints](figures/main/Figure_04.pdf) | Rare phenotypes can have heterogeneous positional constraints, as in TEM-1, GFP and ubiquitin. | [Position table](supplementary/data/Supplementary_Data_02_Position_Data.csv) · [Positional constraints](docs/positional_constraints.md) |
| [5 · Multisubstitution](figures/main/Figure_05.pdf) | Restrictive marginal departures predominate across sampled consecutive depths. | [Directional results](supplementary/data/Supplementary_Data_09_Directional_Departures.xlsx) · [Multisubstitution](docs/multisubstitution.md) |
| [6 · Scaling](figures/main/Figure_06.pdf) | Rarity scales approximately proportionally with assayed length, with an exponent of 1.014 (95% CI 0.917–1.108). | [Regional scaling](supplementary/data/Supplementary_Data_04_Regional_Scaling.xlsx) · [Scaling](docs/length_scaling.md) |
| [7 · Giant proteins](figures/main/Figure_07.pdf) | Exact assembly and calibrated sequence reuse quantify retained specification in giant proteins. | [Comparative data](supplementary/data/Supplementary_Data_07_Comparative_and_Calibration.xlsx) · [Assembly](docs/constructive_complexity.md) |
| [8 · Residual rarity](figures/main/Figure_08.pdf) | Effective catalogue lengths support conditional projections under the fitted structural stability relationship. | [Calibration data](supplementary/data/Supplementary_Data_07_Comparative_and_Calibration.xlsx) · [Architecture and phase](docs/architecture_aware_analysis.md) |

[Full figure legends](figures/main/FIGURE_CAPTIONS.md) · [All figure previews and rendering commands](docs/figure_guide.md) · [Supplementary Information](supplementary/Supplementary_Information.pdf) · [Supplementary Methods](supplementary/Supplementary_Methods.pdf) · [Data and worksheet index](supplementary/README.md)

### Human Titin

Titin spans **34,350 residues**. The verified Re-Pair grammar uses **14,812 binary concatenations**, with a mathematical lower bound of **7,285**. The selected five-null sequence-only assignment retains **26,569 residues**. The separate architecture-aware analysis, which credits homologous domains, retains **7,615**. The proportional stability fit gives **R = 7,773.01** at the selected effective length, conditional on extrapolating the empirical stability relationship beyond its measured range. [Molecular reuse and validation](docs/molecular_reuse.md)

## Run a small example

```bash
python -m pip install .
protein-rarity estimate --input examples/example_input.csv \
  --metadata examples/example_metadata.csv --output example-output
protein-rarity assembly --fasta examples/repeat.fasta --output repeat-grammar.json
protein-rarity project --effective-length 26569 --calibration stability-proportional
```

For approximate repeat analysis, install `.[reuse]` and run `protein-rarity reuse --fasta examples/repeat.fasta --output repeat-catalogue.json`. [Getting started](docs/getting_started.md) · [Python interface](docs/api_reference.md) · [Reproducibility](docs/reproducibility.md)

## Cite and navigate

[Protein atlas](data/atlas/protein_rarity_atlas.csv) · [Benchmark tables and manifests](data/benchmarks) · [Supplementary figures and tables](supplementary/FINAL_SUPPLEMENTARY_INDEX.md) · [Machine-readable citation](CITATION.cff) · [BibTeX](CITATION.bib)

Moinudeen, H., Duygu, A. & Naeemi, A. *Functional sparsity in protein sequence space across scales of molecular organisation*. Unpublished manuscript. Cite the specific commit when using the software or frozen outputs.
