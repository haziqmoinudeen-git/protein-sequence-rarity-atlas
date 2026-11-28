# SPDX-License-Identifier: MIT
"""Project-wide paths, constants and reproducibility settings."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "downloads"
OUT = ROOT / "outputs"
TABLES = OUT / "tables"
FIGURES = OUT / "figures"
DIAGNOSTICS = FIGURES / "diagnostics"
REPORTS = OUT / "reports"
INTERACTIVE = OUT / "interactive"
CHECKPOINTS = OUT / "checkpoints"
ARCHIVE = ROOT / "archive"

# Deterministic master seed.  Per-assay seeds are derived deterministically.
SEED = 20261111
N_BOOT = 200

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {a: i for i, a in enumerate(AA)}

# Five predefined functional thresholds.  The supplied ProteinGym label is primary.
THRESHOLDS = [
    ("primary", "Supplied ProteinGym binary classification"),
    ("q10", "10th percentile of experimental score distribution"),
    ("q25", "25th percentile of experimental score distribution"),
    ("q50", "50th percentile of experimental score distribution"),
    ("q75", "75th percentile of experimental score distribution"),
]

ASSAY_CATEGORY_ORDER = ["Activity", "Binding", "Stability", "Expression", "Fitness"]
ASSAY_CATEGORY_MAP = {
    "Activity": "Activity",
    "Binding": "Binding",
    "Stability": "Stability",
    "Expression": "Expression",
    "OrganismalFitness": "Fitness",
}
TIER_ORDER = {"A": 0, "B": 1, "C": 2, "D": 3}

PIPELINE_VERSION = "1.0.0"
CHECKPOINT_VERSION = "rarity-atlas-1.0"

COLORS = {
    "Activity": "#22d3ee",
    "Binding": "#a78bfa",
    "Stability": "#fbbf24",
    "Expression": "#fb7185",
    "Fitness": "#2dd4bf",
    "Other": "#94a3b8",
}
TIER_COLORS = {"A": "#22d3ee", "B": "#a78bfa", "C": "#fbbf24", "D": "#64748b"}
TIER_MARKERS = {"A": "o", "B": "s", "C": "^", "D": "x"}

# Dark atlas theme
DARK_BG = "#07111f"
DARK_PANEL = "#0d1b2e"
DARK_GRID = "#1e3a5f"
TEXT = "#e6f1ff"
MUTED = "#8aa4c0"
CYAN = "#22d3ee"
VIOLET = "#a78bfa"
AMBER = "#fbbf24"
CORAL = "#fb7185"
TEAL = "#2dd4bf"
AXE_COLOR = "#fb7185"


def ensure_dirs():
    for d in (TABLES, FIGURES, DIAGNOSTICS, REPORTS, INTERACTIVE, CHECKPOINTS):
        d.mkdir(parents=True, exist_ok=True)
