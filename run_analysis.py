#!/usr/bin/env python3
"""Reproducible five-phase rarity-exponent pipeline.

Examples
--------
    python run_analysis.py --all
    python run_analysis.py --resume
    python run_analysis.py --phase 4
    python run_analysis.py --all --force
"""
from __future__ import annotations

import argparse
import importlib
import json
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

from src.config import OUT, REPORTS, TABLES, FIGURES, INTERACTIVE, SEED, N_BOOT, PIPELINE_VERSION

PHASE_NAMES = {
    1: "Inventory and eligibility audit",
    2: "Position tolerance and empirical landscape",
    3: "Rarity extrapolation and model comparison",
    4: "Statistics, figures and interactive atlas",
    5: "Validation, acceptance checks and final report",
}

# A phase is considered complete for --resume only when every marker exists.
PHASE_MARKERS = {
    1: [
        REPORTS / "phase1_stats.json",
        TABLES / "dataset_inventory.csv",
        TABLES / "assay_eligibility.csv",
    ],
    2: [
        REPORTS / "phase2_stats.json",
        TABLES / "assay_tolerance_summary.csv",
        TABLES / "position_tolerance.parquet",
    ],
    3: [
        REPORTS / "phase3_stats.json",
        TABLES / "rarity_exponents_protein_level.csv",
        TABLES / "rarity_exponents_assay_level.csv",
    ],
    4: [
        REPORTS / "phase4_findings.json",
        TABLES / "threshold_proportions.csv",
        TABLES / "beta_lactamase_comparison.csv",
        INTERACTIVE / "rarity_atlas.html",
    ],
    5: [
        REPORTS / "acceptance_checks.json",
        REPORTS / "FINAL_REPORT.md",
        REPORTS / "HEADLINE_FINDINGS.md",
        OUT / "manifest.json",
    ],
}


def phase_done(n: int) -> bool:
    return all(p.exists() and p.stat().st_size > 0 for p in PHASE_MARKERS[n])


def _run_phase(n: int, force: bool, verbose: bool) -> dict:
    module = importlib.import_module(f"src.phase{n}")
    return module.run(force=force, verbose=verbose)


def _phase_failures(n: int, result: dict) -> list[dict]:
    failures = list(result.get("failures", []) or [])
    if n == 5 and not result.get("all_passed", False):
        failed = [c for c in result.get("checks", []) if not c.get("passed")]
        failures.extend({"stage": "acceptance", "error": c.get("check"), "detail": c.get("detail")}
                        for c in failed)
    return failures


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="run_analysis.py",
        description="Axe-style protein rarity exponents from ProteinGym.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--all", action="store_true", help="run all five phases (default)")
    mode.add_argument("--resume", action="store_true",
                      help="run only phases whose completion markers are missing")
    mode.add_argument("--phase", type=int, choices=range(1, 6), metavar="N",
                      help="run one phase (1-5)")
    p.add_argument("--force", action="store_true",
                   help="ignore cached checkpoints and existing completion markers")
    p.add_argument("--verbose", action=argparse.BooleanOptionalAction, default=True,
                   help="print progress and phase summaries (default: on)")
    p.add_argument("--version", action="version",
                   version=f"%(prog)s {PIPELINE_VERSION} (seed {SEED}, {N_BOOT} bootstraps)")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    if args.phase is not None:
        selected = [args.phase]
    elif args.resume and not args.force:
        selected = [n for n in range(1, 6) if not phase_done(n)]
        if not selected:
            print("All five phases are already complete; nothing to resume.")
            print("Use --force to rerun, or --phase N to rerun one phase.")
            return 0
    else:
        selected = [1, 2, 3, 4, 5]

    started = datetime.now(timezone.utc)
    t_start = time.time()
    statuses = {}
    failure_log = []
    phase5_checks = None
    print(f"Pipeline {PIPELINE_VERSION}; seed {SEED}; {N_BOOT} bootstrap replicates")
    print(f"Phases to run: {', '.join(map(str, selected))}")
    print("")

    for n in selected:
        print(f"=== Phase {n}: {PHASE_NAMES[n]} ===", flush=True)
        t0 = time.time()
        try:
            result = _run_phase(n, force=args.force, verbose=args.verbose)
        except Exception as e:
            elapsed = time.time() - t0
            statuses[n] = {"status": "error", "seconds": round(elapsed, 2), "error": repr(e)}
            failure_log.append({"phase": n, "stage": "exception", "error": repr(e),
                                "traceback": traceback.format_exc()})
            print(f"[phase{n}] FAILED after {elapsed:.1f}s: {e}", file=sys.stderr, flush=True)
            if args.verbose:
                traceback.print_exc()
            break
        elapsed = time.time() - t0
        failures = _phase_failures(n, result)
        status = "ok" if not failures else "completed_with_failures"
        statuses[n] = {"status": status, "seconds": round(elapsed, 2),
                       "n_failures": len(failures)}
        if n == 5:
            phase5_checks = result.get("checks")
        if failures:
            failure_log.extend({"phase": n, **f} for f in failures)
        if args.verbose:
            extra = f"; {len(failures)} recorded failure(s)" if failures else ""
            print(f"[phase{n}] {status} in {elapsed:.1f}s{extra}", flush=True)
        print("", flush=True)
        if status == "completed_with_failures" and n == 5:
            break

    total = time.time() - t_start
    ok = all(s["status"] == "ok" for s in statuses.values()) and len(statuses) == len(selected)
    summary = {
        "started_utc": started.isoformat(),
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "seconds": round(total, 2),
        "pipeline_version": PIPELINE_VERSION,
        "seed": SEED,
        "bootstrap_replicates": N_BOOT,
        "requested_phases": selected,
        "force": bool(args.force),
        "statuses": statuses,
        "failures": failure_log,
        "success": bool(ok),
    }
    log_dir = OUT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / "run_summary.json"
    log_path.write_text(json.dumps(summary, indent=2) + "\n")

    # Phase 5 builds the manifest before this log exists; refresh it now so the
    # manifest covers every output, including the run summary.
    if phase5_checks is not None:
        try:
            from src.phase5 import build_manifest
            build_manifest(acceptance=phase5_checks)
        except Exception as e:
            print(f"Warning: could not refresh manifest with run log: {e}", file=sys.stderr)

    print(f"Finished in {total:.1f}s; status: {'SUCCESS' if ok else 'FAILED'}")
    print(f"Run summary: {log_path}")
    if failure_log:
        print(f"Recorded failures: {len(failure_log)} (see {log_path})")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
