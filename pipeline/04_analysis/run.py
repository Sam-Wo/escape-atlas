"""Stage 04_analysis -- the analytical layer on the slice.

Produces (to data/interim/<accession>/):
  04_markers.parquet         per-cluster markers (Wilcoxon)         [cluster,gene,log2fc,pval,padj,pct_in,pct_out]
  04b_de_phase.parquet       escape-axis DE (persister vs sensitive)[gene,log2fc,score,pval,padj,pct_<grp>,pct_<ref>,direction]
  04c_gsea.parquet           GSEA (Hallmark) on the DE ranking      [pathway,nes,pval,padj,direction,collection]
  04d_cluster_summary.parquet per-cluster identity card            [cluster,n_cells,pct_*,dominant_time_point,mean_S/G2M,pct_cycling,cell_type,top_markers]
  04e_resistance.parquet     resistance/bypass panel by phase       [gene,mean_<ref>,mean_<grp>,delta,pct_<ref>,pct_<grp>]

Single dataset, exploratory: single-cell Wilcoxon DE is descriptive (effect sizes are
meaningful; per-cell p-values are optimistic -- pseudoreplication). Cross-replicate /
cross-study rigour is Phase 2/4. This is NOT a re-run of the paper's cycling-persister
analysis; it characterises cluster structure and the sensitive->persister contrast.
"""
from __future__ import annotations
import argparse
import pathlib
import sys
import urllib.request

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
import decoupler as dc

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "04_analysis"
TOP_PER_CLUSTER = 50


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def parse_gmt(path):
    """Tab-delimited GMT -> long net (source, target). Robust to spaced set names."""
    rows = []
    for line in open(path, encoding="utf-8"):
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        name = parts[0].strip()
        for g in parts[2:]:
            if g.strip():
                rows.append((name, g.strip()))
    return pd.DataFrame(rows, columns=["source", "target"])


def fraction_expressed(raw, mask):
    sub = raw.X[mask]
    return np.asarray((sub > 0).mean(axis=0)).ravel()


def cluster_markers(adata, out):
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=True, pts=True)
    res = adata.uns["rank_genes_groups"]
    groups = list(res["names"].dtype.names)
    pts, pts_rest = res.get("pts"), res.get("pts_rest")
    rows = []
    for g in groups:
        for i in range(min(TOP_PER_CLUSTER, len(res["names"][g]))):
            gene = res["names"][g][i]
            rows.append({"cluster": str(g), "gene": str(gene),
                         "log2fc": float(res["logfoldchanges"][g][i]),
                         "pval": float(res["pvals"][g][i]), "padj": float(res["pvals_adj"][g][i]),
                         "pct_in": float(pts.loc[gene, g]) if pts is not None else None,
                         "pct_out": float(pts_rest.loc[gene, g]) if pts_rest is not None else None})
    df = pd.DataFrame(rows)
    df.to_parquet(out, index=False)
    L.log(STAGE, f"markers: {len(df)} rows, {len(groups)} clusters -> {out.name}")
    return df


def phase_de(adata, raw, grp, ref, out):
    sc.tl.rank_genes_groups(adata, "phase_label", groups=[grp], reference=ref,
                            method="wilcoxon", use_raw=True, pts=True)
    de = sc.get.rank_genes_groups_df(adata, group=grp).rename(
        columns={"names": "gene", "scores": "score", "logfoldchanges": "log2fc",
                 "pvals": "pval", "pvals_adj": "padj"})
    pe = adata.obs["phase_label"].values
    pct_g = pd.Series(fraction_expressed(raw, pe == grp), index=raw.var_names)
    pct_r = pd.Series(fraction_expressed(raw, pe == ref), index=raw.var_names)
    de[f"pct_{grp}"] = de["gene"].map(pct_g).astype("float32")
    de[f"pct_{ref}"] = de["gene"].map(pct_r).astype("float32")
    de["direction"] = np.where(de["score"] >= 0, f"up_in_{grp}", f"down_in_{grp}")
    de = de[["gene", "log2fc", "score", "pval", "padj", f"pct_{grp}", f"pct_{ref}", "direction"]]
    de.to_parquet(out, index=False)
    n_up = int((de["score"] > 0).sum())
    L.log(STAGE, f"phase DE {grp} vs {ref}: {len(de)} genes ({n_up} up in {grp}) -> {out.name}")
    return de


def run_gsea(de, gmt_path, collection, out):
    net = parse_gmt(gmt_path)
    rnk = de.set_index("gene")["score"].astype(float)
    mat = pd.DataFrame([rnk.values], columns=rnk.index, index=["contrast"])
    es, pv = dc.mt.gsea(mat, net, tmin=5)
    g = pd.DataFrame({"pathway": list(es.columns),
                      "nes": es.iloc[0].to_numpy(dtype=float),
                      "pval": pv.iloc[0].to_numpy(dtype=float)})
    g = g.dropna(subset=["nes"]).reset_index(drop=True)
    g["padj"] = bh(g["pval"].values)
    g["direction"] = np.where(g["nes"] >= 0, "up_in_persister", "down_in_persister")
    g["collection"] = collection
    g = g.sort_values("nes", ascending=False).reset_index(drop=True)
    g.to_parquet(out, index=False)
    sig = int((g["padj"] < 0.05).sum())
    L.log(STAGE, f"GSEA: {len(g)} pathways ({sig} padj<0.05) -> {out.name}")
    return g


def cluster_summary(adata, markers, out):
    obs = adata.obs
    top = (markers.sort_values(["cluster"]).groupby("cluster")["gene"]
           .apply(lambda s: ", ".join(s.head(6))))
    rows = []
    for cl, idx in obs.groupby("leiden", observed=True).groups.items():
        sub = obs.loc[idx]
        ph = sub["phase_label"].value_counts(normalize=True)
        rows.append({
            "cluster": str(cl), "n_cells": int(len(sub)),
            "pct_sensitive": round(float(ph.get("sensitive", 0.0)), 3),
            "pct_persister": round(float(ph.get("persister", 0.0)), 3),
            "dominant_time_point": str(sub["time_point"].mode().iloc[0]) if "time_point" in sub else "",
            "mean_S_score": round(float(sub["S_score"].mean()), 3),
            "mean_G2M_score": round(float(sub["G2M_score"].mean()), 3),
            "pct_cycling": round(float((sub["cc_phase"] != "G1").mean()), 3),
            "cell_type": str(sub["cell_type"].mode().iloc[0]),
            "top_markers": top.get(str(cl), ""),
        })
    df = pd.DataFrame(rows).sort_values("cluster", key=lambda s: s.astype(int)).reset_index(drop=True)
    df.to_parquet(out, index=False)
    L.log(STAGE, f"cluster summary: {len(df)} clusters -> {out.name}")
    return df


def resistance_panel(adata, raw, panel, grp, ref, out):
    genes = [g for g in panel if g in raw.var_names]
    pe = adata.obs["phase_label"].values
    Xg = raw[:, genes].X
    Xg = Xg.toarray() if sparse.issparse(Xg) else np.asarray(Xg)
    df = pd.DataFrame(Xg, columns=genes)
    df["_p"] = pe
    means = df.groupby("_p")[genes].mean()
    pe_g, pe_r = (pe == grp), (pe == ref)
    rows = []
    for gene in genes:
        gi = genes.index(gene)
        rows.append({
            "gene": gene,
            f"mean_{ref}": round(float(means.loc[ref, gene]), 3) if ref in means.index else None,
            f"mean_{grp}": round(float(means.loc[grp, gene]), 3) if grp in means.index else None,
            "delta": round(float(means.loc[grp, gene] - means.loc[ref, gene]), 3),
            f"pct_{ref}": round(float((Xg[pe_r, gi] > 0).mean()), 3),
            f"pct_{grp}": round(float((Xg[pe_g, gi] > 0).mean()), 3),
        })
    pd.DataFrame(rows).to_parquet(out, index=False)
    L.log(STAGE, f"resistance panel: {len(rows)}/{len(panel)} genes present -> {out.name}")


def ensure_gmt(cfg_an):
    path = L.ROOT / cfg_an["hallmark_gmt"]
    if not path.exists() or path.stat().st_size == 0:
        path.parent.mkdir(parents=True, exist_ok=True)
        L.log(STAGE, f"fetching gene sets: {cfg_an['geneset_collection']}")
        urllib.request.urlretrieve(cfg_an["hallmark_url"], path)
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    an = cfg["analysis"]
    interim = L.interim_dir(args.dataset)
    out_m = interim / "04_markers.parquet"
    if not L.need_run(out_m, args.force) and (interim / "04c_gsea.parquet").exists():
        L.log(STAGE, "skip (analysis outputs exist)")
        return

    adata = sc.read_h5ad(interim / "03_annotated.h5ad")
    raw = adata.raw.to_adata()

    markers = cluster_markers(adata, out_m)
    cluster_summary(adata, markers, interim / "04d_cluster_summary.parquet")

    grp, ref = an["de_contrast"]["group"], an["de_contrast"]["reference"]
    phases = set(adata.obs["phase_label"].unique())
    if {grp, ref} <= phases:
        de = phase_de(adata, raw, grp, ref, interim / "04b_de_phase.parquet")
        gmt = ensure_gmt(an)
        run_gsea(de, gmt, an["geneset_collection"], interim / "04c_gsea.parquet")
        resistance_panel(adata, raw, an["resistance_panel"], grp, ref, interim / "04e_resistance.parquet")
    else:
        L.log(STAGE, f"phase contrast {grp} vs {ref} not both present {phases}; skipping DE/GSEA")


if __name__ == "__main__":
    main()
