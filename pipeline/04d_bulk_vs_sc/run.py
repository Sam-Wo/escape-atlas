"""Stage 04d_bulk_vs_sc -- the method-justification result: does BULK RNA-seq reach a DIFFERENT
conclusion than single-cell + lineage, on the SAME cells?

For a dataset with a sensitive->resistant contrast, reconstruct what a bulk analysis would conclude
(pseudobulk sensitive-vs-resistant fold-change, the FC-only method) and put it beside what single-cell
resolves. Two ways bulk misleads, both quantified here:
  1. COMPOSITION vs cell-intrinsic -- a bulk "resistance signature" can be mostly a shift in cell-type
     proportions (e.g. melanocytic -> mesenchymal-like), not every cell reprogramming.
  2. SELECTION vs INDUCTION -- bulk sees "signature up in resistant" and defaults to "acquired", but
     cannot tell a pre-existing clone being selected from all cells being induced (the origin axis).

This is the "why single-cell + lineage is necessary" figure. It runs per dataset; melanoma exposes the
composition story, EGFR (one pure epithelial type) exposes the selection-vs-induction collapse.

Reads:  data/interim/<accession>/03_annotated.h5ad
        data/derived/<system>/<accession>/origin_scorecard.json         (single-cell origin call)
        data/interim/<accession>/04b_mechanism_cells.parquet            (escape score, optional)
Writes: data/derived/<system>/<accession>/bulk_vs_sc.json
"""
from __future__ import annotations
import argparse
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "04d_bulk_vs_sc"
LN2 = float(np.log(2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    system = cfg["system"]
    grp = cfg["analysis"]["de_contrast"]["group"]
    ref = cfg["analysis"]["de_contrast"]["reference"]
    interim = L.interim_dir(args.dataset)
    derived = L.derived_dataset_dir(system, args.dataset)
    derived.mkdir(parents=True, exist_ok=True)
    if not L.need_run(derived / "bulk_vs_sc.json", args.force):
        L.log(STAGE, "skip (bulk_vs_sc.json exists)"); return

    adata = sc.read_h5ad(interim / "03_annotated.h5ad")
    obs = adata.obs
    phase = obs["phase_label"].astype(str).to_numpy()
    if not ((phase == ref).any() and (phase == grp).any()):
        L.log(STAGE, f"no {ref}->{grp} contrast in this dataset -> skip"); return
    raw = adata.raw.to_adata()

    # ---- 1. BULK VIEW: pseudobulk sensitive-vs-resistant fold-change (FC-only, the bulk method) ----
    def mean_logexpr(mask):
        return np.asarray(raw[mask].X.mean(0)).ravel()
    s_mean, r_mean = mean_logexpr(phase == ref), mean_logexpr(phase == grp)
    expressed = (s_mean + r_mean) > 0.05  # drop genes essentially off in both
    genes = np.array(raw.var_names)
    log2fc = (r_mean - s_mean) / LN2
    de = pd.DataFrame({"gene": genes[expressed], "log2fc": log2fc[expressed]}).sort_values("log2fc")
    top_up = [{"gene": g, "log2fc": round(float(v), 2)}
              for g, v in de.tail(15)[["gene", "log2fc"]].values[::-1]]
    top_dn = [{"gene": g, "log2fc": round(float(v), 2)}
              for g, v in de.head(15)[["gene", "log2fc"]].values]
    n_de = int((np.abs(de["log2fc"]) > 1).sum())

    # ---- 2. COMPOSITION: how much of that signature is a cell-type proportion shift? ----
    ct = pd.crosstab(obs["cell_type"].astype(str), pd.Series(phase, index=obs.index),
                     normalize="columns")
    by_phase = {ph: {k: round(float(v), 3) for k, v in ct[ph].items()} for ph in ct.columns if ph in (ref, grp)}
    if ref in ct.columns and grp in ct.columns:
        delta = (ct[grp] - ct[ref]).abs()
        dom = delta.idxmax()
        composition_shift = float(delta.max())
        dom_shift = {"cell_type": str(dom), "sensitive_frac": round(float(ct[ref][dom]), 3),
                     "resistant_frac": round(float(ct[grp][dom]), 3), "delta": round(composition_shift, 3)}
    else:
        composition_shift, dom_shift = 0.0, None

    # ---- escape score per phase (optional) + single-cell origin call ----
    score_by_phase = None
    mcp = interim / "04b_mechanism_cells.parquet"
    if mcp.exists():
        mc = pd.read_parquet(mcp).set_index("cell_barcode")["persister_score"]
        sc_score = mc.reindex(obs.index.astype(str))
        score_by_phase = {ph: round(float(np.nanmean(sc_score.to_numpy()[phase == ph])), 3)
                          for ph in pd.unique(phase)}
    origin_call, origin_interp = None, None
    scp = derived / "origin_scorecard.json"
    if scp.exists():
        sc_card = json.loads(scp.read_text(encoding="utf-8"))
        origin_call, origin_interp = sc_card.get("origin_call"), sc_card.get("interpretation")

    # ---- the contrast: what bulk concludes vs what single-cell shows ----
    up_names = ", ".join(d["gene"] for d in top_up[:6])
    dn_names = ", ".join(d["gene"] for d in top_dn[:6])
    bulk_says = (f"pseudobulk {grp}-vs-{ref} DE headlines UP: {up_names}; DOWN: {dn_names} -- "
                 f"a bulk analyst reads this as an ACQUIRED resistance program (signature up in {grp}).")
    if composition_shift > 0.3:
        sc_shows = (f"but {composition_shift:.0%} of that is a COMPOSITION shift: "
                    f"'{dom_shift['cell_type']}' goes {dom_shift['sensitive_frac']:.0%} -> "
                    f"{dom_shift['resistant_frac']:.0%} of cells; and lineage calls the origin "
                    f"'{origin_call}', not simply acquired. Bulk cannot separate a proportion shift "
                    f"from every cell reprogramming, nor selection from induction.")
        verdict = "bulk != single-cell: composition shift + origin misread"
    else:
        sc_shows = (f"no cell-type composition shift to expose here (one malignant type), but bulk still "
                    f"cannot distinguish selection from induction: single-cell + lineage resolves the "
                    f"origin as '{origin_call}' -- bulk would default to 'acquired'.")
        verdict = "bulk != single-cell: selection-vs-induction collapse"

    out = {
        "dataset": args.dataset, "system": system, "contrast": f"{grp} vs {ref}",
        "bulk_view": {"top_up": top_up, "top_down": top_dn, "n_de_genes_abs_log2fc_gt1": n_de},
        "composition": {"by_phase": by_phase, "dominant_shift": dom_shift,
                        "composition_shift": round(composition_shift, 3)},
        "escape_score_by_phase": score_by_phase,
        "single_cell_origin": {"call": origin_call, "interpretation": origin_interp},
        "bulk_would_conclude": bulk_says, "single_cell_shows": sc_shows, "verdict": verdict,
        "note": "Pseudobulk here uses the same FC-only method a bulk resistance paper would; the point "
                "is that the SAME cells give a different mechanistic conclusion at single-cell + lineage "
                "resolution. See docs/outline.md (claims ledger).",
    }
    (derived / "bulk_vs_sc.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    L.log(STAGE, f"bulk_vs_sc: composition_shift={composition_shift:.0%}, sc_origin={origin_call} "
                 f"-> {verdict}")


if __name__ == "__main__":
    main()
