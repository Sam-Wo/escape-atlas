"""Stage 04c_convergence -- cross-drug-class convergence within one barcoded dataset.

Runs ONLY when a dataset declares a `convergence` config block with >=2 drug CLASSES over a
shared barcoded baseline (e.g. GSE279162 WM989: targeted BRAFi/MEKi vs chemo cisplatin/doxorubicin,
one barcoded naive population split across drugs). Asks whether resistance to different drug
classes draws on (a) a shared PRE-EXISTING clonal reservoir and (b) a shared resistant STATE.

Two rigor points, learned the hard way:
  - Reservoir sharing uses a sampling-robust HYPERGEOMETRIC overlap of survivor clone sets
    (presence-based). Clone-fate correlation is reported ONLY over clones OBSERVED IN BOTH arms --
    a zero-filled enrichment correlation manufactures spurious negatives from non-overlapping
    DETECTION (it once made doxorubicin look like a distinct reservoir; it isn't).
  - Arms are separate 10x runs, so STATE convergence is judged relative to within-class similarity:
    cross-class < within-class means class structure is preserved => biology, not shared batch.

Reads:  data/interim/<accession>/03_annotated.h5ad
Writes: data/derived/<system>/<accession>/{convergence.parquet, convergence_scorecard.json}
"""
from __future__ import annotations
import argparse
import itertools
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr, hypergeom

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "04c_convergence"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    conv = cfg.get("convergence")
    system = cfg["system"]
    derived = L.derived_dataset_dir(system, args.dataset)
    derived.mkdir(parents=True, exist_ok=True)
    if not conv:
        L.log(STAGE, "no `convergence` config block -> skip (single-arm / no cross-class design)")
        return
    if not L.need_run(derived / "convergence_scorecard.json", args.force):
        L.log(STAGE, "skip (convergence outputs exist)"); return

    adata = sc.read_h5ad(L.interim_dir(args.dataset) / "03_annotated.h5ad")
    obs = adata.obs
    clone_col = conv.get("clone_col", "lineage_barcode")
    na = set(conv.get("na_tokens", ["NA", "nan", "0", "", "None"]))
    smin = int(conv.get("survivor_min_cells", 1))       # clone "survives" an arm at >= this many cells
    wmin = int(conv.get("wellsampled_min_cells", 1))    # clone-fate corr over clones with >= this in BOTH arms
    fcmin = float(conv.get("state_fc_min", 0.5))        # gene is a state-DE gene if |logFC vs naive| > this here
    baseline = conv.get("baseline", "sensitive")        # phase_label of the naive/baseline cells
    classes = conv["drug_classes"]                      # {class_name: [condition, ...]}
    arm_class = {arm: cl for cl, arms in classes.items() for arm in arms}
    arms = [a for a in arm_class if (obs["condition"].astype(str) == a).any()]
    if len(arms) < 2 or len({arm_class[a] for a in arms}) < 2:
        L.log(STAGE, f"fewer than 2 drug classes present ({arms}) -> skip"); return

    clone = obs[clone_col].astype(str)
    cond = obs["condition"].astype(str)
    is_clone = (~clone.isin(na)).to_numpy()
    base_mask = (obs["phase_label"].astype(str).to_numpy() == baseline)

    naive_counts = clone[base_mask & is_clone].value_counts()
    naive_clones = set(naive_counts.index)
    N = len(naive_clones)
    naive_freq = naive_counts / naive_counts.sum()

    df = pd.DataFrame({"clone": clone.to_numpy()[is_clone], "cond": cond.to_numpy()[is_clone]})
    CNT = (df[df["cond"].isin(arms)].groupby(["clone", "cond"]).size()
           .unstack(fill_value=0).reindex(columns=arms, fill_value=0))
    freq = {a: CNT[a] / max(int(CNT[a].sum()), 1) for a in arms}
    nf = naive_freq.reindex(CNT.index).fillna(0.0)
    eps = 1e-4
    enr = {a: np.log2((freq[a] + eps) / (nf + eps)) for a in arms}
    survivor = {a: set(CNT.index[CNT[a] >= smin]) & naive_clones for a in arms}
    depth = {a: {"clone_called_cells": int(CNT[a].sum()), "survivor_clones": len(survivor[a]),
                 "clones_ge3_cells": int((CNT[a] >= 3).sum())} for a in arms}

    # ---- resistant STATE per arm: mean log-expr shift vs naive, over state-DE genes ----
    raw = adata.raw.to_adata()
    condv = cond.to_numpy()
    nv = np.asarray(raw[base_mask].X.mean(0)).ravel()
    fc = {a: np.asarray(raw[condv == a].X.mean(0)).ravel() - nv for a in arms}
    hv = np.abs(np.vstack([fc[a] for a in arms])).max(0) > fcmin
    fcd = {a: fc[a][hv] for a in arms}
    L.log(STAGE, f"{len(arms)} arms, {len({arm_class[a] for a in arms})} classes; "
                 f"N_naive_clones={N}; state-DE genes={int(hv.sum())}")

    # ---- pairwise ----
    rows = []
    for a, b in itertools.combinations(arms, 2):
        Sa, Sb = survivor[a], survivor[b]
        ov = len(Sa & Sb)
        exp = (len(Sa) * len(Sb) / N) if N else np.nan
        hp = float(hypergeom.sf(ov - 1, N, len(Sa), len(Sb))) if (N and len(Sa) and len(Sb)) else np.nan
        jac = ov / len(Sa | Sb) if (Sa | Sb) else np.nan
        idx = CNT.index[(CNT[a] >= wmin) & (CNT[b] >= wmin) & CNT.index.isin(naive_clones)]
        if len(idx) >= 8:
            cf_rho, cf_p = spearmanr(enr[a].loc[idx], enr[b].loc[idx])
        else:
            cf_rho, cf_p = np.nan, np.nan
        st_rho = float(spearmanr(fcd[a], fcd[b]).statistic) if hv.sum() >= 10 else np.nan
        rows.append({
            "dataset_id": args.dataset, "system": system,
            "arm_a": a, "arm_b": b, "class_a": arm_class[a], "class_b": arm_class[b],
            "pair_type": "within_class" if arm_class[a] == arm_class[b] else "cross_class",
            "survivors_a": len(Sa), "survivors_b": len(Sb),
            "reservoir_overlap": ov, "reservoir_expected": float(exp),
            "reservoir_overlap_ratio": float(ov / exp) if exp else np.nan,
            "reservoir_hypergeom_p": hp, "reservoir_jaccard": float(jac),
            "clonefate_rho": float(cf_rho) if cf_rho == cf_rho else np.nan,
            "clonefate_p": float(cf_p) if cf_p == cf_p else np.nan,
            "clonefate_n_both": int(len(idx)), "state_fc_rho": st_rho})
    cdf = pd.DataFrame(rows)
    cdf.to_parquet(derived / "convergence.parquet", index=False)

    # ---- class-level summary + honest verdict ----
    cross, within = cdf[cdf.pair_type == "cross_class"], cdf[cdf.pair_type == "within_class"]
    def m(s):  # nan-safe mean -> plain float
        v = pd.to_numeric(s, errors="coerce").dropna()
        return float(v.mean()) if len(v) else None
    x_overlap = m(cross.reservoir_overlap_ratio)
    x_pmax = float(pd.to_numeric(cross.reservoir_hypergeom_p, errors="coerce").max())
    x_cf = m(cross.clonefate_rho)
    x_state, w_state = m(cross.state_fc_rho), m(within.state_fc_rho)
    reservoir_shared = bool(x_overlap and x_overlap > 1.2 and x_pmax < 0.05 and (x_cf or 0) > 0)
    state_shared = bool(x_state and x_state > 0.3 and (w_state is None or x_state <= w_state + 1e-9))
    if reservoir_shared and state_shared:
        verdict = "convergent (shared pre-existing reservoir + shared resistant state)"
    elif state_shared and not reservoir_shared:
        verdict = "state-convergent, reservoir drug-specific"
    elif reservoir_shared and not state_shared:
        verdict = "reservoir-convergent, state drug-specific"
    else:
        verdict = "divergent / inconclusive"
    interp = (f"across drug classes ({'/'.join(classes)}): survivor clones overlap "
              f"{x_overlap:.2f}x above chance (max p={x_pmax:.1e}), per-clone fate correlates "
              f"rho={x_cf:+.2f} (clones seen in both arms); resistant-state correlation "
              f"cross-class={x_state:+.2f} vs within-class={w_state:+.2f}. => {verdict}.")

    scorecard = {
        "dataset": args.dataset, "system": system,
        "drug_classes": classes, "n_naive_clones": N, "arms_depth": depth,
        "cross_class": {"overlap_ratio_mean": x_overlap, "overlap_hypergeom_p_max": x_pmax,
                        "clonefate_rho_mean": x_cf, "state_fc_rho_mean": x_state},
        "within_class": {"state_fc_rho_mean": w_state},
        "reservoir_shared": reservoir_shared, "state_shared": state_shared,
        "verdict": verdict, "interpretation": interp,
        "controls": ["hypergeometric overlap vs chance (sampling-robust, presence-based)",
                     "clone-fate correlation restricted to clones observed in BOTH arms",
                     "cross-class vs within-class state similarity (batch-structure check)"],
        "caveats": ["drug arms bottleneck clones hard -> clone-fate reads are sampling-limited "
                    "(rely on the observed-in-both correlation, not zero-filled enrichment)",
                    "arms are separate 10x runs -> state similarity carries a batch component; "
                    "judged credible because cross-class < within-class (structure preserved)"]}
    (derived / "convergence_scorecard.json").write_text(json.dumps(scorecard, indent=2), encoding="utf-8")
    L.log(STAGE, f"convergence: {verdict}  ->  convergence.parquet ({len(cdf)} pairs) + scorecard")


if __name__ == "__main__":
    main()
