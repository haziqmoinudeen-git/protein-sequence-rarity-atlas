# Reproducibility

## Level A · figures from frozen tables

Install the publication environment for Python 3.12 with `python -m pip install -r requirements.lock` and `python -m pip install --no-deps .`. Then run:

```bash
python scripts/verify_release.py
python scripts/reproduce_figures.py --figure 6 --output reproduced
python scripts/reproduce_figures.py --all --output reproduced-all
```

Rendering reads the frozen publication inputs in [data/figure_inputs](../data/figure_inputs). The output directory must have no requested figure files. The reduced exact screen archive retains all rows and only the five plotted columns. No original ProteinGym or RefSeq downloads are needed for this workflow. Fonts and rendering libraries can produce differences in drawing and PDF metadata. Use the locked [vector figures](../figures/main) for publication.

## Level B · original inputs and scientific kernels

The original ProteinGym reconstruction uses a checksummed substitution and indel snapshot. The archives and metadata are versioned separately. Obtain the four matching upstream files using:

```bash
python scripts/fetch_proteingym.py --output data/downloads
```

The original raw-score audit input has its own SHA-256 entry and requires that exact snapshot. Once all files match, `python run_analysis.py --help` lists the original staged atlas pipeline. The reproducible assay-level interface and [small examples](getting_started.md) use the same estimator. The supplied processed tables preserve the full multisubstitution, scaling and validation outputs.

For a single verified RefSeq release 238 input, run `python scripts/fetch_refseq.py --assembly GCF_055392855.1 --output data/downloads/refseq`. For the full set, use the explicit `--all` flag. The downloader resumes partial files, verifies archived hashes and processes one assembly at a time.

Use [assembly sampling and accession manifests](../data/manifests) with the original NCBI release resources. Resolve versioned accessions against the sample and verification tables and check canonical sequence hashes before rerunning sequence-level methods. The compiled Re-Pair source is provided for the exact screen. The representative reuse policy uses 99 draws per null and MILP attempts, while the detailed-cohort settings use 19 and heuristic assignments. See [configuration](../src/protein_rarity/reuse_configuration.json), [reuse](molecular_reuse.md), and [benchmark manifests](../data/benchmarks). Run small inputs before scheduling survey-scale jobs. The processed rendering workflow does not run the full RefSeq acquisition, survey or benchmark orchestration.

## Documentation

Run `python scripts/build_docs.py --output site` to check Markdown link targets and build local HTML previews.

The snapshot-only raw atlas wrapper also runs the original staged analysis in an isolated directory:

```bash
python scripts/reproduce_all.py --mode raw --raw-dir data/downloads --output reproduced-raw
```
