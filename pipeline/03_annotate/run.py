"""Stage 03_annotate -- Leiden clusters + basic cell-type annotation + escape-axis phase labels
+ expression-derived cell-cycle state.

Reads:  data/interim/<accession>/02_embed.h5ad
Writes: data/interim/<accession>/03_annotated.h5ad
        (obs: leiden, cell_type, condition, phase_label, S_score, G2M_score, cc_phase)

Cell-type annotation is intentionally basic (Phase 1): per-cluster argmax over a few
canonical lineage marker panels, scored on the log-normalised full-gene matrix (.raw).
For a pure tumour line (PC9) this resolves to malignant epithelial -- the biology of
interest lives in the clusters (states), the phase_label, and the cell-cycle state.
Cell-cycle is scored from expression (Tirosh/Regev gene lists), deliberately INDEPENDENT
of the Watermelon proliferation reporter the original study used.
phase_label comes straight from the dataset config's phase_map (config over code).
"""
from __future__ import annotations
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "03_annotate"

PANELS = {
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1"],
    "melanocytic":["MLANA", "PMEL", "MITF", "TYR", "DCT", "SOX10", "TYRP1"],
    "immune":     ["PTPRC", "CD3D", "CD3E", "CD68", "LYZ", "CD79A", "NKG7"],
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB"],
    "endothelial":["PECAM1", "VWF", "CLDN5", "CDH5"],
}
LINEAGE_LABEL = {
    "epithelial": "Malignant (epithelial)", "melanocytic": "Malignant (melanocytic)",
    "immune": "Immune", "fibroblast": "Fibroblast", "endothelial": "Endothelial",
}
# pure_line: true (a cell line, no stroma) -> a 'fibroblast' argmax is dedifferentiated/mesenchymal
# malignant cells, NOT stroma; never call immune/endothelial. Keeps the label honest for cell lines.
MALIG_LABEL = {
    "epithelial": "Malignant (epithelial)", "melanocytic": "Malignant (melanocytic)",
    "fibroblast": "Malignant (mesenchymal-like)", "immune": "Malignant", "endothelial": "Malignant",
}
# Tirosh et al. 2016 / Regev-lab standard cell-cycle gene sets (reference lists)
S_GENES = ("MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 HELLS RFC2 "
           "RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 "
           "EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8").split()
G2M_GENES = ("HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 "
             "FAM64A SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 "
             "HN1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA "
             "PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA").split()


def panel_mean(raw, genes):
    g = [x for x in genes if x in raw.var_names]
    if not g:
        return np.zeros(raw.n_obs, dtype="float32")
    sub = raw[:, g].X
    sub = sub.toarray() if sparse.issparse(sub) else np.asarray(sub)
    return np.asarray(sub).mean(axis=1).ravel()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    emb, parse, phase_map = cfg["embed"], cfg["parse"], cfg["phase_map"]
    interim = L.interim_dir(args.dataset)
    inp, out = interim / "02_embed.h5ad", interim / "03_annotated.h5ad"
    if not L.need_run(out, args.force):
        L.log(STAGE, f"skip (exists): {out}")
        return

    adata = sc.read_h5ad(inp)

    sc.tl.leiden(adata, resolution=emb["leiden_resolution"], random_state=emb["random_state"],
                 flavor="igraph", n_iterations=2, directed=False)
    L.log(STAGE, f"leiden: {adata.obs['leiden'].nunique()} clusters (resolution={emb['leiden_resolution']})")

    # per-cluster cell-type by argmax lineage-panel mean (on .raw log-norm)
    raw = adata.raw.to_adata()
    scores = pd.DataFrame({n: panel_mean(raw, g) for n, g in PANELS.items()}, index=adata.obs_names)
    label_map = MALIG_LABEL if cfg.get("pure_line", False) else LINEAGE_LABEL
    cluster_to_type = {cl: label_map[scores.loc[idx].mean().idxmax()]
                       for cl, idx in adata.obs.groupby("leiden", observed=True).groups.items()}
    adata.obs["cell_type"] = adata.obs["leiden"].map(cluster_to_type).astype(str)
    L.log(STAGE, f"cell types: {dict(adata.obs['cell_type'].value_counts())}")

    # escape-axis labels from config
    cond_col = parse["condition_col"]
    adata.obs["condition"] = adata.obs[cond_col].astype(str)
    adata.obs["phase_label"] = adata.obs["condition"].map(lambda c: phase_map.get(str(c), "unknown"))
    if (adata.obs["phase_label"] == "unknown").any():
        L.log(STAGE, f"WARNING: {(adata.obs['phase_label']=='unknown').sum()} cells unmapped by phase_map")
    L.log(STAGE, f"phase_label: {dict(adata.obs['phase_label'].value_counts())}")

    # cell-cycle state from expression (independent of the Watermelon reporter)
    s_in = [g for g in S_GENES if g in raw.var_names]
    g2_in = [g for g in G2M_GENES if g in raw.var_names]
    sc.tl.score_genes_cell_cycle(raw, s_genes=s_in, g2m_genes=g2_in)
    adata.obs["S_score"] = raw.obs["S_score"].astype("float32").values
    adata.obs["G2M_score"] = raw.obs["G2M_score"].astype("float32").values
    adata.obs["cc_phase"] = raw.obs["phase"].astype(str).values
    L.log(STAGE, f"cell cycle: {dict(adata.obs['cc_phase'].value_counts())} "
                 f"(S {len(s_in)}/{len(S_GENES)}, G2M {len(g2_in)}/{len(G2M_GENES)})")

    adata.uns.setdefault("escape", {})["stage"] = STAGE
    adata.write_h5ad(out)
    L.log(STAGE, f"wrote {out}")


if __name__ == "__main__":
    main()
