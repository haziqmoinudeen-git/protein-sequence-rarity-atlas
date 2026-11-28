"""Paths to the exact screen display fields and frozen comparative results."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT/'data/figure_inputs'
COMP = INPUT/'comparative'
ARCH = INPUT/'architecture'
GRAPH = INPUT/'grammars'
POLICIES = ['None','Exact','Strong','Permissive','Near-null']
PROTEIN_NAMES = {'TTN':'Human Titin','NEB':'Human Nebulin','AHNAK':'Human AHNAK',
                 'Butterfly Fibroin':'Butterfly fibroin','Lokiarchaeal LamG-like':'Archaeal LamG-like'}
