# SPDX-License-Identifier: MIT
"""Small shared helpers: file discovery, checksums, serialisation and formatting."""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .config import ROOT, DATA, TABLES, REPORTS, FIGURES


def locate(name: str) -> Path:
    """Locate an input either in data/downloads, the project root, or as .txt."""
    candidates = [DATA / name, ROOT / name]
    if name.endswith(".csv"):
        candidates.append(ROOT / name.replace(".csv", ".txt"))
        candidates.append(DATA / name.replace(".csv", ".txt"))
    for p in candidates:
        if p.exists():
            return p
    raise FileNotFoundError(f"Could not locate input {name!r}. Searched: {candidates}")


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def save_csv(df: pd.DataFrame, path: Path, **kwargs) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, **kwargs)


def save_json(obj: Any, path: Path, indent: int = 2) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=indent, default=_json_default) + "\n")


def load_json(path: Path) -> Any:
    return json.loads(path.read_text())


def _json_default(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    if isinstance(x, set):
        return sorted(x)
    raise TypeError(f"Object of type {type(x)} is not JSON serialisable")


def md_table(df: pd.DataFrame, float_fmt: str = "{:.3f}", max_rows: int = 60) -> str:
    """Render a compact GitHub-flavoured markdown table."""
    if df is None or len(df) == 0:
        return "_No rows._"
    d = df.head(max_rows).copy()
    for c in d.columns:
        if pd.api.types.is_float_dtype(d[c]):
            d[c] = d[c].map(lambda v: float_fmt.format(v) if pd.notna(v) else "NA")
        else:
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else str(v).replace("|", "\\|"))
    header = "| " + " | ".join(str(c).replace("|", "\\|") for c in d.columns) + " |"
    sep = "|" + "|".join(["---"] * len(d.columns)) + "|"
    rows = ["| " + " | ".join(map(str, r)) + " |" for r in d.itertuples(index=False, name=None)]
    out = "\n".join([header, sep] + rows)
    if len(df) > max_rows:
        out += f"\n\n_Showing {max_rows} of {len(df)} rows._"
    return out


def fmt(x: float, nd: int = 2) -> str:
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "NA"
    return f"{x:.{nd}f}"


def pct(x: float, nd: int = 1) -> str:
    return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{100*x:.{nd}f}%"


def bootstrap_ci(values, level: float = 0.95):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return (np.nan, np.nan)
    lo = (1 - level) / 2
    return (float(np.quantile(v, lo)), float(np.quantile(v, 1 - lo)))


def safe_div(a, b, default=np.nan):
    try:
        if b == 0 or not np.isfinite(b):
            return default
        return a / b
    except Exception:
        return default


def slugify(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")


def configure_matplotlib(dark: bool = True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .config import DARK_BG, DARK_PANEL, DARK_GRID, TEXT, MUTED

    if dark:
        plt.rcParams.update({
            "figure.facecolor": DARK_BG,
            "savefig.facecolor": DARK_BG,
            "axes.facecolor": DARK_PANEL,
            "axes.edgecolor": DARK_GRID,
            "axes.labelcolor": TEXT,
            "axes.titlecolor": TEXT,
            "text.color": TEXT,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "grid.color": DARK_GRID,
            "grid.alpha": 0.35,
            "legend.facecolor": DARK_PANEL,
            "legend.edgecolor": DARK_GRID,
            "legend.labelcolor": TEXT,
            "figure.dpi": 120,
        })
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.grid": True,
        "grid.alpha": 0.22,
        "legend.frameon": False,
    })
    return plt


def save_figure(fig, name: str, caption: str = "", tight: bool = True):
    from .config import FIGURES, DARK_BG
    import matplotlib.pyplot as plt

    if caption:
        fig.text(0.012, -0.012, caption, fontsize=6.6, color="#9fb3c8", va="top", ha="left")
    kwargs = dict(bbox_inches="tight", facecolor=DARK_BG) if tight else dict(facecolor=DARK_BG)
    fig.savefig(FIGURES / f"{name}.png", dpi=300, **kwargs)
    fig.savefig(FIGURES / f"{name}.pdf", **kwargs)
    fig.savefig(FIGURES / f"{name}.svg", **kwargs)
    plt.close(fig)
