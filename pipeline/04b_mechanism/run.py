"""Stage 04b_mechanism -- decompose escape into PRE-EXISTING vs INDUCED (portable across datasets).

Implements the mechanism-origin module (docs/mechanisms.md). It adapts to the evidence a dataset
can support, and is explicit about what it CANNOT test:

  ALWAYS (any dataset with a baseline arm):
    - PRE-EXISTING (back-projection): score the escape signature on treatment-naive cells; is there
      a primed tail beyond random equal-size gene sets?  (permutation/binomial control)
    - INDUCED (pseudotime): DPT rooted in baseline; correlate with real time IF a time course exists.

  ONLY with lineage barcodes (e.g. GSE150949 Watermelon):
    - PRE-EXISTING (survivor-priming): does day-0 score predict clonal survival?  (Mann-Whitney)
    - PRE-EXISTING (heritability): clone identity explains late-cell variance?  (R^2 vs permuted null, gate-controlled)
    - INDUCED (within-clone drift): same lineage rises in score day-0 -> late?  (Wilcoxon)

Reads:  data/interim/<accession>/03_annotated.h5ad ; data/derived/<system>/de_persister_vs_sensitive.parquet
Writes: data/derived/<system>/{programs.parquet, origin_scorecard.json[, clones.parquet]}
        data/interim/<accession>/04b_mechanism_cells.parquet
"""
from __future__ import annotations
import argparse
import json
import pathlib
import re
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "04b_mechanism"

# mitochondrial / ribosomal / housekeeping genes -- depth & quality artifacts, never escape biology
JUNK = re.compile(r"^(MT-|MTRNR|RP[LS]\d|RPLP\d|RPSA|MRP[LS]|MALAT1|NEAT1|EEF1|EEF2|ACTB|GAPDH|"
                  r"B2M|TMSB|FTL|FTH1|TPT1|UBA52|FAU|XIST)")


def variance_explained(values, labels):
    df = pd.DataFrame({"v": np.asarray(values, float), "g": np.asarray(labels)})
    grand = df["v"].mean(); ss_tot = float(((df["v"] - grand) ** 2).sum())
    if ss_tot == 0:
        return 0.0
    ss_between = float(df.groupby("g")["v"].apply(lambda x: len(x) * (x.mean() - grand) ** 2).sum())
    return ss_between / ss_tot


def _tail_fraction(v, z):
    """Fraction of cells that are high-scoring outliers WITHIN the given population (z-scored)."""
    s = v.std()
    return float((((v - v.mean()) / s) > z).mean()) if s > 0 else 0.0


def backprojection(adata, sig, base_idx, n_null, z, rng):
    """Pre-existing primed-subpopulation test.

    Asks whether treatment-naive cells contain an EXCESS high-scoring tail (a rare primed
    subpopulation) relative to random equal-size gene sets. Z-scoring WITHIN baseline makes
    this immune to bulk depth / normalization shifts between conditions -- it tests for
    structure inside the naive population, not its mean level. Expected null tail ~ 2.3% (z=2).
    """
    if len(base_idx) < 20:
        return {"note": "too few baseline cells"}
    pool = [g for g in adata.raw.var_names if g not in set(sig)]
    real_tail = _tail_fraction(adata.obs["persister_score"].to_numpy()[base_idx], z)
    null = np.empty(n_null)
    for i in range(n_null):
        sc.tl.score_genes(adata, list(rng.choice(pool, size=len(sig), replace=False)),
                          score_name="_null", use_raw=True)
        null[i] = _tail_fraction(adata.obs["_null"].to_numpy()[base_idx], z)
    if "_null" in adata.obs:
        del adata.obs["_null"]
    null_mean = float(null.mean())
    return {"n_baseline": int(len(base_idx)), "tail_fraction": real_tail, "z": float(z),
            "null_tail_mean": null_mean, "enrichment": float(real_tail / null_mean) if null_mean else None,
            "p_value": float((null >= real_tail).mean()), "n_null_genesets": int(n_null)}


def backprojection_batched(adata, sig, base_mask, sample_labels, n_null, z, rng, min_cells=40):
    """Back-projection, batch-controlled. When the baseline spans multiple samples (e.g. two cell
    lines), a primed subpopulation must show up WITHIN a sample, not just pooled. Runs the test
    per sample and reports the strongest, so a dominant batch axis can't mask (or fake) priming.
    """
    res = backprojection(adata, sig, np.where(base_mask)[0], n_null, z, rng)
    samples = pd.unique(sample_labels[base_mask])
    if len(samples) > 1:
        per = []
        for s in samples:
            idx = np.where(base_mask & (sample_labels == s))[0]
            if len(idx) >= min_cells:
                r = backprojection(adata, sig, idx, n_null, z, rng)
                r["sample"] = str(s)
                per.append(r)
        if per:
            best = min(per, key=lambda r: r.get("p_value", 1.0))
            res["per_sample"] = per
            res["batch_controlled"] = {"sample": best["sample"], "enrichment": best.get("enrichment"),
                                       "tail_fraction": best.get("tail_fraction"), "p_value": best.get("p_value")}
    return res


def clonal_tests(cdf, mc, rng, system, accession, derived, has_gate):
    """Clone-controlled pre-existing/induced tests on a barcoded dataset.

    cdf columns: clone, stage (baseline|late|mid), score, cc, cluster, gate. Staging is generic:
    a real time course gives baseline=day0/late=last-timepoint; a phase contrast gives
    baseline=naive/late=treated. Heritability is gate-controlled (FACS gate or drug/sample batch).
    """
    out = {}
    freq = (cdf.groupby(["stage", "clone"]).size() / cdf.groupby("stage").size()).rename("freq").reset_index()
    fp = freq.pivot(index="clone", columns="stage", values="freq").fillna(0.0)
    fitness = ((fp["late"] / fp["baseline"]).where(fp["baseline"] > 0).replace([np.inf, -np.inf], np.nan)
               if ("baseline" in fp.columns and "late" in fp.columns) else pd.Series(dtype=float))
    rows = []
    for clone, g in cdf.groupby("clone"):
        b, l = g[g["stage"] == "baseline"], g[g["stage"] == "late"]
        rows.append({"clone_id": clone, "dataset_id": accession, "system": system,
                     "n_cells": int(len(g)), "n_stages": int(g["stage"].nunique()),
                     "present_baseline": bool(len(b) > 0), "present_late": bool(len(l) > 0),
                     "fitness": float(fitness.get(clone, np.nan)) if len(fitness) else np.nan,
                     "baseline_score": float(b["score"].mean()) if len(b) else np.nan,
                     "late_score": float(l["score"].mean()) if len(l) else np.nan,
                     "late_cycling_frac": float((l["cc"] != "G1").mean()) if len(l) else np.nan,
                     "dominant_cluster": g["cluster"].mode().iloc[0]})
    clones = pd.DataFrame(rows)
    clones = clones[clones["n_cells"] >= mc["clone_min_cells"]].reset_index(drop=True)
    clones.to_parquet(derived / "clones.parquet", index=False)

    survivors = set(cdf[cdf["stage"] == "late"]["clone"].unique())
    bc = cdf[cdf["stage"] == "baseline"].copy(); bc["survives"] = bc["clone"].isin(survivors)
    a, b = bc.loc[bc["survives"], "score"], bc.loc[~bc["survives"], "score"]
    if len(a) > 10 and len(b) > 10:
        U, p = stats.mannwhitneyu(a, b, alternative="greater")
        out["survivor_priming"] = {"n_baseline_survivor": int(len(a)), "n_baseline_nonsurvivor": int(len(b)),
                                   "median_survivor": float(a.median()), "median_nonsurvivor": float(b.median()),
                                   "effect_cles": float(U / (len(a) * len(b))), "p_value": float(p)}
    late_cells = cdf[cdf["stage"] == "late"]
    big = late_cells.groupby("clone").filter(lambda x: len(x) >= mc["heritability_min_clone"])
    if big["clone"].nunique() >= 5:
        sc_v, cl_v = big["score"].to_numpy(), big["clone"].to_numpy()
        r2 = variance_explained(sc_v, cl_v)
        null = np.array([variance_explained(sc_v, rng.permutation(cl_v)) for _ in range(mc["n_permutations"])])
        out["heritability"] = {"r2_clone": float(r2), "p_value": float((null >= r2).mean()),
                               "null_mean": float(null.mean()), "n_clones": int(big["clone"].nunique()),
                               "n_cells": int(len(big))}
        if has_gate and big["gate"].nunique() > 1:
            resid = sc_v - big.groupby("gate")["score"].transform("mean").to_numpy()
            r2g = variance_explained(resid, cl_v)
            nullg = np.array([variance_explained(resid, rng.permutation(cl_v)) for _ in range(mc["n_permutations"])])
            out["heritability"]["r2_clone_gate_ctrl"] = float(r2g)
            out["heritability"]["p_value_gate_ctrl"] = float((nullg >= r2g).mean())
    shared = clones[(clones["present_baseline"]) & (clones["present_late"])].dropna(
        subset=["baseline_score", "late_score"])
    if len(shared) >= 10:
        d = shared["late_score"].values - shared["baseline_score"].values
        _, p = stats.wilcoxon(d, alternative="greater")
        out["within_clone_drift"] = {"n_shared_clones": int(len(shared)), "median_drift": float(np.median(d)),
                                     "frac_up": float((d > 0).mean()), "p_value": float(p)}
    return out, clones, fitness


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    system, mc = cfg["system"], cfg["mechanism"]
    grp = cfg["analysis"]["de_contrast"]["group"]
    interim, derived = L.interim_dir(args.dataset), L.derived_dataset_dir(system, args.dataset)
    if not L.need_run(derived / "origin_scorecard.json", args.force):
        L.log(STAGE, "skip (mechanism outputs exist)"); return

    rng = np.random.default_rng(mc["random_state"])
    adata = sc.read_h5ad(interim / "03_annotated.h5ad")
    obs = adata.obs
    base, late = mc["baseline_phase"], str(mc["late_timepoint"])
    tp = obs["time_point"].astype(str) if "time_point" in obs else None

    # ---- escape signature -> score all cells (read DE straight from this dataset's interim) ----
    # Take a generous candidate pool, strip mito/ribo/housekeeping, then keep top-N -> a clean,
    # non-artifactual escape signature (the raw self-DE can be dominated by depth-correlated genes).
    de = pd.read_parquet(interim / "04b_de_phase.parquet")
    cand = de[de["direction"].str.startswith("up")].nlargest(mc["signature_top_n"] * 3, "score")["gene"].tolist()
    cand = [g for g in cand if g in adata.raw.var_names and not JUNK.match(g)]
    sig = cand[:mc["signature_top_n"]]
    sc.tl.score_genes(adata, sig, score_name="persister_score", use_raw=True)
    score = adata.obs["persister_score"].to_numpy()
    L.log(STAGE, f"escape signature: {len(sig)} genes (mito/ribo/HK stripped) scored on {adata.n_obs:,} cells")

    # ---- INDUCED: pseudotime ----
    rho_time = rho_score = None
    try:
        sc.tl.diffmap(adata)
        sens_idx = np.where(obs["phase_label"].to_numpy() == base)[0]
        adata.uns["iroot"] = int(sens_idx[np.argmin(score[sens_idx])])
        sc.tl.dpt(adata)
        pseudotime = adata.obs["dpt_pseudotime"].to_numpy()
        rho_score = float(stats.spearmanr(pseudotime, score, nan_policy="omit").statistic)
        if tp is not None:
            rho_time = float(stats.spearmanr(pseudotime, pd.to_numeric(tp, errors="coerce"),
                                             nan_policy="omit").statistic)
    except Exception as e:  # noqa: BLE001
        L.log(STAGE, f"pseudotime unavailable ({e})"); pseudotime = np.full(adata.n_obs, np.nan)
    L.log(STAGE, f"pseudotime: rho(time)={rho_time}, rho(score)={rho_score}")

    # ---- PRE-EXISTING: back-projection on baseline cells (within-baseline tail excess, batch-controlled) ----
    base_mask = obs["phase_label"].to_numpy() == base
    sample_labels = obs[cfg["parse"]["sample_col"]].astype(str).to_numpy()
    primed = backprojection_batched(adata, sig, base_mask, sample_labels,
                                    mc.get("n_null_genesets", 50), mc.get("primed_tail_z", 2.0), rng)
    L.log(STAGE, f"back-projection (primed tail): {primed}")

    caveats = []
    # depth-confound guard: if naive cells are sequenced very differently from treated cells,
    # the self-derived pre-existing test is untrustworthy -> exclude it from the origin call.
    if "total_counts" in obs:
        med = obs.groupby("phase_label", observed=True)["total_counts"].median()
        others = med.drop(index=base, errors="ignore")
        if base in med.index and len(others):
            ratio = float(med[base] / others.mean())
            if ratio < 0.7 or ratio > 1.4:
                caveats.append(f"baseline depth is {ratio:.2f}x treated-cell median; self-signature "
                               f"pre-existing (back-projection) test is depth-confounded and is NOT used "
                               f"for the origin call -- induced/clonal evidence is relied on instead")
    # endpoint-only design guard: no time course and no lineage -> induction cannot be tested
    if rho_time is None:
        caveats.append("no real treatment time course -> INDUCTION is not independently testable "
                       "(within-clone drift along the defining contrast would be circular); this design "
                       "resolves the pre-existing / heritable axis, not induction")
    if len(pd.unique(sample_labels[base_mask])) > 1:
        caveats.append("baseline spans multiple samples (cell lines); pre-existing test is reported "
                       "batch-controlled (strongest within-sample result)")
    bp_trustworthy = not any("depth-confounded" in c for c in caveats)

    # ---- lineage arm (only if barcodes present) ----
    lin_col = mc["lineage_barcode_col"]
    has_lin = lin_col in obs.columns and (~obs[lin_col].astype(str).isin(mc["na_tokens"])).sum() >= 100
    clonal, fitness = {}, pd.Series(dtype=float)
    if has_lin:
        bc = obs[lin_col].astype(str); is_bc = ~bc.isin(mc["na_tokens"])
        # generic staging: real time course (day0 vs last timepoint) else phase (naive vs treated group)
        if tp is not None:
            stage = np.where(tp.values == late, "late", np.where(tp.values == "0", "baseline", "mid"))
        else:
            pl = obs["phase_label"].astype(str).values
            stage = np.where(pl == grp, "late", np.where(pl == base, "baseline", "mid"))
        gate_col = mc.get("gate_col") or ("sample_type" if "sample_type" in obs.columns else cfg["parse"]["sample_col"])
        has_gate = gate_col in obs.columns
        cdf = pd.DataFrame({"clone": bc.values, "stage": stage, "score": score,
                            "cc": obs["cc_phase"].astype(str).values, "cluster": obs["leiden"].astype(str).values,
                            "gate": obs[gate_col].astype(str).values if has_gate else "NA"})[is_bc.values]
        clonal, _, fitness = clonal_tests(cdf, mc, rng, system, args.dataset, derived, has_gate)
        L.log(STAGE, f"lineage arm: {int(is_bc.sum()):,} barcoded ({gate_col} gate); tests={list(clonal)}")
    else:
        L.log(STAGE, "no usable lineage barcodes -> no-lineage arm only")

    # ---- origin call (from available, testable evidence) ----
    herit = clonal.get("heritability", {})
    surv = clonal.get("survivor_priming", {})
    drift = clonal.get("within_clone_drift", {})
    bp = primed.get("batch_controlled", primed)  # use strongest within-sample result when batched
    bp_ok = bp_trustworthy and bp.get("p_value", 1) < 0.05 and (bp.get("enrichment") or 0) > 1.5
    herit_r2 = herit.get("r2_clone_gate_ctrl", herit.get("r2_clone"))   # gate-controlled if available
    herit_p = herit.get("p_value_gate_ctrl", herit.get("p_value", 1))
    pre_ok = (herit_p < 0.05 or surv.get("p_value", 1) < 0.05 or bp_ok)
    ind_testable = rho_time is not None
    ind_ok = rho_time is not None and rho_time > 0.2   # independent induced evidence only; drift is circular
    origin = ("mixed (pre-existing + induced)" if pre_ok and ind_ok
              else "pre_existing" if pre_ok and not ind_ok
              else "induced" if ind_ok and not pre_ok else "unresolved")
    interp_bits = []
    if has_lin and herit_p < 0.05:
        gated = "r2_clone_gate_ctrl" in herit
        interp_bits.append(f"escape FATE is heritable (clone R2={herit_r2:.0%}"
                           f"{' after gate control' if gated else ''}, p={herit_p:.2g})")
    if not bp_trustworthy:
        interp_bits.append("pre-existing back-projection withheld (depth-confounded baseline)")
    elif bp_ok:
        interp_bits.append(f"a rare PRIMED naive subpopulation exists ({bp['tail_fraction']:.1%} high-scoring "
                           f"outliers vs {bp.get('null_tail_mean', primed.get('null_tail_mean')):.1%} null, "
                           f"{bp['enrichment']:.1f}x, p={bp['p_value']:.2g})")
    elif "tail_fraction" in primed:
        interp_bits.append(f"NO excess primed naive cells ({bp.get('tail_fraction', primed['tail_fraction']):.1%} vs "
                           f"{primed['null_tail_mean']:.1%} null, batch-controlled) -> program not pre-encoded")
    if rho_time is not None:
        interp_bits.append(f"program rises along pseudotime with real time (rho={rho_time:.2f}) -> induced")
    else:
        interp_bits.append("induction NOT independently testable (no real time course)")
    interp = "; ".join(interp_bits) + f".  => origin: {origin}."

    scorecard = {"dataset": args.dataset, "system": system, "n_cells": int(adata.n_obs),
                 "has_lineage": bool(has_lin), "origin_call": origin, "interpretation": interp,
                 "caveats": caveats,
                 "pre_existing": {"back_projection": primed, **({"survivor_priming": surv, "heritability": herit} if has_lin else {})},
                 "induced": {"pseudotime_spearman_time": rho_time, "pseudotime_spearman_score": rho_score,
                             **({"within_clone_drift": drift} if has_lin else {})},
                 "controls": ["back-projection vs random equal-size gene sets",
                              "heritability vs label-permuted null (gate-controlled)" if has_lin else "n/a"]}
    (derived / "origin_scorecard.json").write_text(json.dumps(scorecard, indent=2), encoding="utf-8")

    programs = pd.DataFrame([{
        "program_id": f"{system}__{grp}", "system": system, "dataset_id": args.dataset,
        "description": f"{cfg.get('therapeutic_axis','')} escape ({grp}) program — {cfg.get('platform','')[:40]}",
        "origin": origin, "origin_confidence": "clone-controlled" if has_lin else "back-projection + pseudotime",
        "evidence_preexisting": json.dumps({"primed_fraction": primed.get("primed_fraction"),
                                            "primed_p": primed.get("p_value"),
                                            "heritability_r2_gate": herit.get("r2_clone_gate_ctrl")}),
        "evidence_induced": json.dumps({"pseudotime_rho_time": rho_time, "within_clone_drift_p": drift.get("p_value")}),
        "n_genes": len(sig), "top_genes": ", ".join(sig[:12]),
        "controls": "permutation / random-geneset nulls", "notes": "see docs/mechanisms.md"}])
    programs.to_parquet(derived / "programs.parquet", index=False)
    L.log(STAGE, f"origin: {origin}  ->  programs.parquet + origin_scorecard.json")

    bc_all = obs[lin_col].astype(str).values if lin_col in obs.columns else np.array(["NA"] * adata.n_obs)
    pd.DataFrame({"cell_barcode": adata.obs_names.astype(str), "persister_score": score.astype("float32"),
                  "dpt_pseudotime": pseudotime.astype("float32"), "clone_id": bc_all,
                  "clone_fitness": [float(fitness.get(c, np.nan)) if len(fitness) else np.nan for c in bc_all]
                  }).to_parquet(interim / "04b_mechanism_cells.parquet", index=False)
    L.log(STAGE, f"wrote per-cell mechanism scores ({adata.n_obs:,})")


if __name__ == "__main__":
    main()
