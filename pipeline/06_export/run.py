"""Stage 06_export -- write the committed derived artifacts (the ONLY thing the app reads).

Per-DATASET partitioning: everything for one dataset lives in data/derived/<system>/<accession>/
so multiple datasets in the same system never collide. A cross-dataset programs_all.parquet
(every dataset's origin call) is rebuilt at the derived root for the divergence view.

Reads:  data/interim/<accession>/03_annotated.h5ad
        data/interim/<accession>/04*.parquet            (markers, DE, GSEA, cluster summary, resistance)
        data/derived/<system>/<accession>/{clones,programs,origin_scorecard}  (from stage 04b)
Writes: data/derived/<system>/<accession>/cells.parquet  (+ copied analysis tables)
        data/derived/programs_all.parquet                (cross-dataset / cross-indication)
        updates data/derived/manifest.json
"""
from __future__ import annotations
import argparse
import json
import pathlib
import sys

import pandas as pd
import scanpy as sc

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "06_export"

ANALYSIS_FILES = {
    "04_markers.parquet": "markers.parquet",
    "04b_de_phase.parquet": "de_persister_vs_sensitive.parquet",
    "04c_gsea.parquet": "gsea_persister_vs_sensitive.parquet",
    "04d_cluster_summary.parquet": "cluster_summary.parquet",
    "04e_resistance.parquet": "resistance_markers_by_phase.parquet",
}


def build_cells(adata, accession, system, parse, mech=None) -> pd.DataFrame:
    umap = adata.obsm["X_umap"]
    o = adata.obs
    barcodes = adata.obs_names.astype(str)
    df = pd.DataFrame({
        "cell_id": [f"{accession}:{b}" for b in barcodes],
        "dataset_id": accession,
        "system": system,
        "emb_x": umap[:, 0].astype("float32"),
        "emb_y": umap[:, 1].astype("float32"),
        "cluster": o["leiden"].astype(str).values,
        "cell_type": o["cell_type"].astype(str).values,
        "condition": o["condition"].astype(str).values,
        "phase_label": o["phase_label"].astype(str).values,
        "patient_id": str(parse.get("patient_id", "")) or None,
        "sample_id": o[parse["sample_col"]].astype(str).values,
        "modality": str(parse.get("modality", "RNA")),
        "S_score": o["S_score"].astype("float32").values,
        "G2M_score": o["G2M_score"].astype("float32").values,
        "cc_phase": o["cc_phase"].astype(str).values,
    })
    if mech is not None:
        m = mech.set_index("cell_barcode")
        df["persister_score"] = m["persister_score"].reindex(barcodes).to_numpy(dtype="float32")
        df["dpt_pseudotime"] = m["dpt_pseudotime"].reindex(barcodes).to_numpy(dtype="float32")
        cid = m["clone_id"].reindex(barcodes).astype(str)
        df["clone_id"] = cid.replace({"nan": "NA", "None": "NA", "": "NA", "0": "NA", "NaN": "NA"}).values
        df["clone_fitness"] = m["clone_fitness"].reindex(barcodes).to_numpy(dtype="float32")
    return df


def rebuild_programs_all() -> int:
    """Concatenate every dataset's programs.parquet -> derived/programs_all.parquet (divergence view)."""
    rows = [pd.read_parquet(p) for p in sorted(L.DERIVED.glob("*/*/programs.parquet"))]
    if not rows:
        return 0
    allp = pd.concat(rows, ignore_index=True)
    allp.to_parquet(L.DERIVED / "programs_all.parquet", index=False)
    return len(allp)


def update_manifest(accession, system, n_cells, derived_map, cfg):
    mpath = L.DERIVED / "manifest.json"
    man = json.loads(mpath.read_text(encoding="utf-8"))
    entry = next((d for d in man.get("datasets", []) if d.get("accession") == accession), None)
    if entry is None:  # new dataset (not a Phase-0 candidate) -> register from config provenance fields
        entry = {"accession": accession, "system": system,
                 "modalities": cfg.get("modalities", ["scRNA-seq"]), "conditions": cfg.get("conditions", []),
                 "platform": cfg.get("platform", ""), "license": cfg.get("license", ""),
                 "source_url": cfg.get("source_url", f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}"),
                 "verification_status": cfg.get("verification_status", "verified"), "notes": cfg.get("notes", "")}
        man.setdefault("datasets", []).append(entry)
    for d in [entry]:
        if d.get("accession") == accession:
            d["n_cells"] = int(n_cells)
            d["has_derived"] = True
            d["derived"] = {k: f"{system}/{accession}/{v}" for k, v in derived_map.items()}
            # keep processed-data provenance in sync with the config (e.g. arms added later);
            # curated fields (license, verification_status, source_url) are left as-is
            for k in ("conditions", "modalities", "platform", "notes"):
                if cfg.get(k) is not None:
                    d[k] = cfg[k]
    swd = set(man.get("systems_with_data", []))
    swd.add(system)
    man["systems_with_data"] = sorted(swd)
    man["programs_all"] = "programs_all.parquet"
    mpath.write_text(json.dumps(man, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    return mpath


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    system = cfg["system"]
    interim = L.interim_dir(args.dataset)
    derived = L.derived_dataset_dir(system, args.dataset)

    adata = sc.read_h5ad(interim / "03_annotated.h5ad")
    mech_path = interim / "04b_mechanism_cells.parquet"
    mech = pd.read_parquet(mech_path) if mech_path.exists() else None
    cells = build_cells(adata, args.dataset, system, cfg["parse"], mech)
    cells.to_parquet(derived / "cells.parquet", index=False)
    L.log(STAGE, f"wrote cells.parquet ({len(cells):,} cells, {cells['cluster'].nunique()} clusters, "
                 f"cc {dict(cells['cc_phase'].value_counts())}{', +mechanism scores' if mech is not None else ''})")

    derived_map = {"cells": "cells.parquet"}
    for src, dst in ANALYSIS_FILES.items():
        p = interim / src
        if p.exists():
            pd.read_parquet(p).to_parquet(derived / dst, index=False)
            derived_map[dst.replace(".parquet", "")] = dst
            L.log(STAGE, f"wrote {dst}")
        else:
            L.log(STAGE, f"(absent, skipped) {src}")
    # mechanism (04b) + convergence (04c) + bulk-vs-sc (04d) artifacts share this dir -- register if present
    for f in ("clones.parquet", "programs.parquet", "origin_scorecard.json",
              "convergence.parquet", "convergence_scorecard.json", "bulk_vs_sc.json"):
        if (derived / f).exists():
            derived_map[f.split(".")[0]] = f

    mpath = update_manifest(args.dataset, system, len(cells), derived_map, cfg)
    n_all = rebuild_programs_all()
    L.log(STAGE, f"updated {mpath.name} (n_cells={len(cells):,}, system '{system}'); "
                 f"programs_all.parquet now {n_all} program(s)")


if __name__ == "__main__":
    main()
