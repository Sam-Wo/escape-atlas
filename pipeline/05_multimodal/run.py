"""Stage 05_multimodal -- CITE-seq / spatial alignment onto the RNA spine.

No-op for Phase 1: the chosen dataset (GSE150949, PC9) is RNA-only. The stage exists so
the pipeline shape is complete and idempotent; the real multimodal work (totalVI for
CITE-seq, squidpy for spatial) lands in Phase 5 on the melanoma-ICB showcase data.
A dataset declaring more than scRNA-seq in its config would be handled here.
"""
from __future__ import annotations
import argparse
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "05_multimodal"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    extra = [m for m in cfg.get("modalities", []) if m != "scRNA-seq"]
    if extra:
        L.log(STAGE, f"NOTE: dataset declares non-RNA modalities {extra}; "
                     f"multimodal handling is Phase 5 -- skipping in Phase 1.")
    else:
        L.log(STAGE, "RNA-only dataset; nothing to do (no-op).")


if __name__ == "__main__":
    main()
