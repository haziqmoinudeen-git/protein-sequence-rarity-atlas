# SPDX-License-Identifier: MIT
"""Evaluate a selected frozen synthetic case with the five-null cohort configuration."""
import argparse
import json
from pathlib import Path

from protein_rarity.cli import fasta, save_json
from protein_rarity.reuse import analyse_reuse
from protein_rarity.benchmark import generate, metrics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--key',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--natural-fasta',type=Path)
    a=parser.parse_args()
    runs=json.loads(a.manifest.read_text())
    matches=[row for row in runs if row['key']==a.key]
    if len(matches)!=1 or a.output.exists():
        parser.error('Select a unique manifest key and a new output file.')
    row=matches[0]
    if row.get('suite')=='giant':
        parser.error('The independent giant suite uses a separate high-effort assignment setup.')
    print(f"Generating {a.key} with frozen seed {row['seed']}",flush=True)
    seq,truth,mappings,identity,_=generate(row,natural_sequence=fasta(a.natural_fasta) if a.natural_fasta else None)
    result=analyse_reuse(seq,representative=False)
    groups={}
    for x in result['coordinates']:
        ref=(x['rep_start'],x['rep_end'])
        groups.setdefault(ref,[ref])
        if x['kind']=='credited':groups[ref].append((x['start'],x['end']))
    accepted=[((x['a'],x['b']),(x['c'],x['d'])) for x in result['accepted_candidates']]
    # Candidate-stage statistics require the full unfiltered discovery ledger.
    # Score the shipped runner's accepted and assigned stages explicitly.
    score=metrics(seq,truth,accepted,accepted,list(groups.values()),mappings)
    for field in ('discovered_pairs','n_candidates','n_matching_candidates','first_failure'):
        score.pop(field)
    save_json(a.output,dict(key=a.key,configuration='five-null detailed cohort',
                           identity=float(identity) if identity==identity else None,
                           metrics=score, catalogue=result))
    print(f'Wrote {a.output}',flush=True)


if __name__=='__main__':
    main()
