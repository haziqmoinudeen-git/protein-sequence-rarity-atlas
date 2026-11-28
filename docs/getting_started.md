# Getting started

Use Python 3.11 or later. The publication environment is specified for Python 3.12 in [requirements.lock](../requirements.lock). In a virtual environment, run `python -m pip install .` from the repository. Install `.[reuse]` for suffix arrays, local alignments and catalogue optimisation, or `.[analysis,visualisation]` for user scaling fits and figure rendering.

```bash
protein-rarity estimate --input examples/example_input.csv --metadata examples/example_metadata.csv --output example-output
protein-rarity atlas --category Binding --min-r 77
protein-rarity assembly --fasta examples/repeat.fasta --output grammar.json
protein-rarity project --effective-length 26569 --calibration stability-power
```

Use new output locations for repeat runs. Each command provides `--help`. The assay example is synthetic. The repeat demonstration uses a short synthetic sequence with two related segments. After installing the reuse extra, run `protein-rarity reuse --fasta examples/repeat.fasta --output catalogue.json`. The output records the accepted links, assigned spans and reconstruction status for the sequence supplied.

[Input schemas and Python interfaces](api_reference.md)
