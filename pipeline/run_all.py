"""Drive one dataset through every stage 00 -> 06, in order, with no manual steps.

Each stage is idempotent (skips if its output exists), so re-running this resumes
rather than recomputes. `--force` recomputes stages 01-06 (never silently re-downloads;
pass --refetch to force stage 00).

Usage:
    python pipeline/run_all.py --dataset GSE150949 [--subsample N] [--force] [--refetch]
"""
from __future__ import annotations
import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
STAGES = ["00_fetch", "01_qc", "02_integrate", "03_annotate", "04_analysis",
          "04b_mechanism", "04c_convergence", "04d_bulk_vs_sc", "05_multimodal", "06_export"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--subsample", type=int, default=None)
    ap.add_argument("--force", action="store_true", help="recompute stages 01-06")
    ap.add_argument("--refetch", action="store_true", help="also force stage 00 download")
    args = ap.parse_args()

    for stage in STAGES:
        cmd = [sys.executable, str(ROOT / "pipeline" / stage / "run.py"), "--dataset", args.dataset]
        if stage == "01_qc" and args.subsample is not None:
            cmd += ["--subsample", str(args.subsample)]
        if args.force and stage != "00_fetch":
            cmd += ["--force"]
        if args.refetch and stage == "00_fetch":
            cmd += ["--force"]
        print(f"\n===== {stage} =====", flush=True)
        r = subprocess.run(cmd)
        if r.returncode != 0:
            print(f"\n!! stage {stage} failed (exit {r.returncode}); stopping.", flush=True)
            sys.exit(r.returncode)

    print("\n===== pipeline complete =====", flush=True)


if __name__ == "__main__":
    main()
