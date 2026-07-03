"""Stage 02_integrate -- normalize, HVG, PCA, neighbors, UMAP.

Phase 1 is a SINGLE dataset, so there is no cross-dataset batch integration here
(that arrives in Phase 2 via scVI, keyed on dataset_id). For one dataset this stage
is just normalization + the embedding the app will render.

Reads:  data/interim/<accession>/01_qc.h5ad
Writes: data/interim/<accession>/02_embed.h5ad
        (.raw = log-normalised full-gene matrix; .X = scaled HVG; obsm['X_umap','X_pca'])
"""
from __future__ import annotations
import argparse
import pathlib
import sys

import scanpy as sc

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "02_integrate"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    emb = cfg["embed"]
    interim = L.interim_dir(args.dataset)
    inp, out = interim / "01_qc.h5ad", interim / "02_embed.h5ad"
    if not L.need_run(out, args.force):
        L.log(STAGE, f"skip (exists): {out}")
        return

    adata = sc.read_h5ad(inp)
    L.log(STAGE, f"loaded {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=emb["n_top_genes"], flavor="seurat")
    adata.raw = adata  # log-normalised full-gene snapshot for DE / marker scoring

    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=emb["n_pcs"], svd_solver="arpack", random_state=emb["random_state"])
    sc.pp.neighbors(adata, n_neighbors=emb["n_neighbors"], n_pcs=emb["n_pcs"],
                    random_state=emb["random_state"])
    sc.tl.umap(adata, random_state=emb["random_state"])
    L.log(STAGE, f"HVG={adata.n_vars} | PCA={emb['n_pcs']} | UMAP done")

    adata.uns.setdefault("escape", {})["stage"] = STAGE
    adata.write_h5ad(out)
    L.log(STAGE, f"wrote {out}")


if __name__ == "__main__":
    main()
