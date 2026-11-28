# SPDX-License-Identifier: MIT
"""Command-line access to stored atlas estimates and the original estimator."""
import argparse
from dataclasses import asdict
import time
import json
from pathlib import Path
import sys

import pandas as pd

from .estimation import N_BOOT, QUANTILES, SEED, estimate

CATEGORIES = ('Activity', 'Binding', 'Fitness', 'Expression', 'Stability')
ATLAS_RELATIVE = Path('data/atlas/protein_rarity_atlas.csv')


def atlas_path(explicit):
    if explicit:
        return explicit
    for root in (Path.cwd(), *Path.cwd().parents, *Path(__file__).resolve().parents):
        path = root / ATLAS_RELATIVE
        if path.is_file():
            return path
    raise ValueError('Atlas not found. Run from the repository or supply --atlas FILE.')


def lookup(args):
    frame = pd.read_csv(atlas_path(args.atlas), float_precision="round_trip")
    if args.uniprot:
        frame = frame[frame.uniprot_id.str.casefold().eq(args.uniprot.casefold())]
    if args.protein:
        frame = frame[frame.protein_name.str.contains(args.protein, case=False, regex=False, na=False)]
    if args.category:
        frame = frame[frame.assay_type.eq(args.category)]
    if args.min_r is not None:
        frame = frame[frame.R_full.ge(args.min_r)]
    if args.max_r is not None:
        frame = frame[frame.R_full.le(args.max_r)]
    if args.threshold:
        frame = frame.loc[frame.R_ge_77]
    if args.format == 'json':
        records = frame.astype(object).where(frame.notna(), None).to_dict(orient="records")
        print(json.dumps(records, ensure_ascii=False, allow_nan=False))
    else:
        frame.to_csv(sys.stdout, index=False)


def fasta(path: Path) -> str:
    """Read a single FASTA record."""
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if not lines or not lines[0].startswith('>') or any(line.startswith('>') for line in lines[1:]):
        raise ValueError('Supply a FASTA file with exactly one record.')
    return ''.join(lines[1:])


def save_json(path: Path, result: dict) -> None:
    encoded = json.dumps(result, indent=2, allow_nan=False, default=lambda value: value.item())
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x') as f:
        f.write(encoded+'\n')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    e = commands.add_parser('estimate', help='Estimate assay-level rarity from one substitution CSV.')
    for field in ('input', 'metadata', 'output'):
        e.add_argument('--'+field, type=Path, required=True)
    e.add_argument('--definitions', nargs='+', choices=['primary', *QUANTILES], default=['primary'],
                   help='Report primary, any percentile definitions, or both.')
    e.add_argument('--replicates', type=int, default=N_BOOT, help='Uncertainty replicates (default: %(default)s).')
    e.add_argument('--seed', type=int, default=SEED, help='Random seed (default: %(default)s).')
    q = commands.add_parser('lookup', aliases=['atlas'], help='Filter the committed atlas by metadata or rarity.')
    q.add_argument('--atlas', type=Path)
    q.add_argument('--uniprot', help='Exact UniProt identifier, case-insensitive.')
    q.add_argument('--protein', help='Protein-name substring, case-insensitive.')
    q.add_argument('--category', choices=CATEGORIES)
    q.add_argument('--min-r', type=float, help='Inclusive minimum primary full-length R.')
    q.add_argument('--max-r', type=float, help='Inclusive maximum primary full-length R.')
    q.add_argument('--threshold', action='store_true', help='Keep R ≥ 77 proteins.')
    q.add_argument('--format', choices=['csv','json'], default='csv')
    from .reuse import POLICIES
    for name,help_text in [('assembly','Construct and verify an exact sequence grammar.'),
                           ('reuse','Estimate a five-null sequence-only repeat catalogue.')]:
        p = commands.add_parser(name,help=help_text)
        p.add_argument('--fasta',type=Path,required=True)
        p.add_argument('--output',type=Path,required=True,help='New JSON output file.')
        if name=='reuse':
            p.add_argument('--policy',choices=POLICIES,default='composition-aware')
            p.add_argument('--cohort-settings',action='store_true',help='Use the 19-draw detailed cohort settings.')
    p = commands.add_parser('project',help='Project conditional rarity in log10 units.')
    p.add_argument('--effective-length',type=float,required=True)
    p.add_argument('--calibration',choices=['stability-power','stability-proportional'],default='stability-proportional')
    p.add_argument('--output',type=Path,help='New JSON file. Defaults to standard output.')
    args = parser.parse_args(argv)
    try:
        if args.command == 'estimate':
            if (args.output/'assay_rarity.csv').exists():
                raise ValueError('Choose an output directory without assay_rarity.csv.')
            estimate(args.input,args.metadata,args.output,args.definitions,args.replicates,args.seed)
        elif args.command in ('lookup','atlas'):
            lookup(args)
        elif args.command == 'project':
            from .projection import stability_projection
            result=stability_projection(args.effective_length,args.calibration.removeprefix('stability-'))
            if args.output:save_json(args.output,result)
            else:print(json.dumps(result,allow_nan=False))
        else:
            if args.output.exists():
                raise ValueError('Choose a new output file.')
            sequence=fasta(args.fasta)
            before=time.perf_counter()
            print(f'Starting {args.command} for {len(sequence)} residues',file=sys.stderr,flush=True)
            if args.command=='assembly':
                from .assembly import constructive_complexity
                result=asdict(constructive_complexity(sequence))
            else:
                from .reuse import analyse_reuse
                result=analyse_reuse(sequence,args.policy,representative=not args.cohort_settings)
            save_json(args.output,result)
            print(f'Saved {args.output} after {time.perf_counter()-before:.2f} seconds',file=sys.stderr)
    except ModuleNotFoundError as exc:
        parser.error(f'{exc}. Install the optional reuse dependencies with pip install .[reuse].')
    except (ValueError,OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
