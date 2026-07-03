"""Shared helpers for the ESCAPE offline pipeline.

Every stage script (pipeline/NN_*/run.py) adds the `pipeline/` dir to sys.path and
imports this module. Keeping paths + config loading here is the only shared state;
stages otherwise communicate strictly through files in data/interim and data/derived
(guardrail: each stage reads from disk, writes to disk, releases memory).
"""
from __future__ import annotations
import datetime
import pathlib

import yaml

# repo root: this file is pipeline/escape_lib.py  ->  parents[1] == repo root
ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / "pipeline" / "config"
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"
DERIVED = ROOT / "data" / "derived"


def log(stage: str, msg: str) -> None:
    ts = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{ts}] [{stage}] {msg}", flush=True)


def load_yaml(path) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def dataset_cfg(accession: str) -> dict:
    return load_yaml(CONFIG_DIR / f"dataset.{accession}.yaml")


def system_cfg(system: str) -> dict:
    return load_yaml(CONFIG_DIR / f"system.{system}.yaml")


def raw_dir(accession: str) -> pathlib.Path:
    d = RAW / accession
    d.mkdir(parents=True, exist_ok=True)
    return d


def interim_dir(accession: str) -> pathlib.Path:
    d = INTERIM / accession
    d.mkdir(parents=True, exist_ok=True)
    return d


def derived_system_dir(system: str) -> pathlib.Path:
    d = DERIVED / system
    d.mkdir(parents=True, exist_ok=True)
    return d


def derived_dataset_dir(system: str, accession: str) -> pathlib.Path:
    """Per-dataset derived dir: derived/<system>/<accession>/.

    Per-dataset analysis/mechanism artifacts (markers, DE, GSEA, programs, scorecard, this
    dataset's cells) live here so multiple datasets in the same system never collide.
    """
    d = DERIVED / system / accession
    d.mkdir(parents=True, exist_ok=True)
    return d


def need_run(out_path, force: bool) -> bool:
    """Idempotency gate: True if the stage must (re)run."""
    return bool(force) or not pathlib.Path(out_path).exists()
