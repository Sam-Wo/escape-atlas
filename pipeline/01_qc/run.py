"""Stage 01_qc -- load raw counts via a config-selected loader, QC-filter, write an AnnData.

Loaders (parse.loader), each returns a cells x genes AnnData with raw per-cell metadata in obs:
  matrix_with_metadata : one genes x cells CSV + a separate per-cell metadata file (GSE150949)
  multi_matrix         : several genes x cells matrices, one per sample/timepoint (GSE149383)
  colname_conditions   : one genes x cells matrix; per-cell conditions parsed from column names (GSE108383)
  tenx_mtx             : 10x MTX triplets per sample; clones split from Custom barcode features (GSE279162)
  tenx_h5_calls        : 10x CellRanger .h5 per sample + a separate per-cell clone-call file (GSE260499)

Memory discipline: for the large matrix_with_metadata case we pick kept cells first and stream
only those columns in row-chunks. The multi_matrix / colname datasets are small and read whole.
"""
from __future__ import annotations
import argparse
import pathlib
import re
import sys

import gzip

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "01_qc"


# ----- matrix_with_metadata (large; streamed subset) -----
def read_metadata(path, sep) -> pd.DataFrame:
    meta = pd.read_csv(path, sep=sep, compression="gzip", index_col=0)
    meta.index = meta.index.astype(str); meta.index.name = "cell_barcode"
    return meta


def stratified_barcodes(meta, n, strat_col, seed):
    if not n or n >= len(meta):
        return list(meta.index)
    rng = np.random.default_rng(seed); frac = n / len(meta); chosen = []
    for _, grp in meta.groupby(strat_col):
        k = min(len(grp), max(1, round(len(grp) * frac)))
        chosen.extend(rng.choice(grp.index.to_numpy(), size=k, replace=False).tolist())
    return chosen


def load_counts_subset(path, keep_barcodes, chunksize=2000):
    keep = set(keep_barcodes)
    cols = list(pd.read_csv(path, nrows=0, compression="gzip").columns)
    positions = [0] + [i for i in range(1, len(cols)) if cols[i] in keep]
    genes, blocks, bc_order = [], [], None
    for ch in pd.read_csv(path, usecols=positions, compression="gzip", chunksize=chunksize):
        gene_col = ch.columns[0]
        if bc_order is None:
            bc_order = [c for c in ch.columns if c != gene_col]
        genes.extend(ch[gene_col].astype(str).tolist())
        blocks.append(sparse.csr_matrix(ch.drop(columns=[gene_col]).to_numpy(dtype="float32")))
    return sparse.vstack(blocks).T.tocsr(), bc_order, genes


def load_matrix_with_metadata(cfg, rd, n, seed):
    parse = cfg["parse"]
    meta = read_metadata(rd / cfg["download"]["metadata_file"], parse["metadata_sep"])
    L.log(STAGE, f"metadata: {len(meta):,} cells x {meta.shape[1]} cols")
    strat = "time_point" if "time_point" in meta.columns else parse["condition_col"]
    keep = stratified_barcodes(meta, n, strat, seed)
    L.log(STAGE, f"loading {len(keep):,} cells"
                 f"{' (stratified subsample)' if n and n < len(meta) else ' (full)'} ...")
    X, barcodes, genes = load_counts_subset(rd / cfg["download"]["counts_file"], keep)
    adata = ad.AnnData(X=X, obs=pd.DataFrame(index=pd.Index(barcodes, name="cell_barcode")),
                       var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.var_names_make_unique()
    m = meta.reindex(adata.obs_names)
    for col in meta.columns:
        adata.obs[col] = m[col].values
    return adata


# ----- small whole-matrix loaders -----
def _adata_from_gxc(df):
    df = df[~df.index.duplicated(keep="first")]
    X = sparse.csr_matrix(df.T.to_numpy(dtype="float32"))
    return ad.AnnData(X=X, obs=pd.DataFrame(index=df.columns.astype(str)),
                      var=pd.DataFrame(index=df.index.astype(str)))


def load_multi_matrix(cfg, rd):
    sep = cfg["parse"].get("matrix_sep", "\t")
    parts = []
    for f in cfg["download"]["files"]:
        df = pd.read_csv(rd / f["name"], sep=sep, compression="gzip", index_col=0)
        a = _adata_from_gxc(df)
        tag = str(f.get("sample_name", f["name"]))
        a.obs_names = [f"{tag}|{b}" for b in a.obs_names]
        for k, v in f.items():
            if k not in ("name", "url"):
                a.obs[k] = str(v)
        L.log(STAGE, f"  {f['name']}: {a.n_obs} cells x {a.n_vars} genes")
        parts.append(a)
    adata = ad.concat(parts, join="outer", fill_value=0)
    adata.var_names_make_unique()
    return adata


def load_colname_conditions(cfg, rd):
    parse = cfg["parse"]; sep = parse.get("matrix_sep", "\t")
    f = cfg["download"]["files"][0]
    df = pd.read_csv(rd / f["name"], sep=sep, compression="gzip", index_col=0)
    adata = _adata_from_gxc(df)
    rgx = re.compile(parse["colname_regex"])
    cols = {}
    for c in adata.obs_names:
        gd = (rgx.match(c).groupdict() if rgx.match(c) else {})
        for k in set(list(cols.keys()) + list(gd.keys())):
            cols.setdefault(k, []).append(gd.get(k) or "unknown")
    for k, vals in cols.items():
        adata.obs[k] = vals
    return adata


def _call_clones(Xlin, lin_ids, min_count, min_frac):
    """Assign each cell its dominant lineage barcode (argmax over Custom 'Lin' features)."""
    Xlin = Xlin.tocsr()
    rowmax = np.asarray(Xlin.max(axis=1).todense()).ravel()
    rowsum = np.asarray(Xlin.sum(axis=1)).ravel()
    idx = np.asarray(Xlin.argmax(axis=1)).ravel()
    clone = np.array(lin_ids, dtype=object)[idx]
    frac = np.divide(rowmax, rowsum, out=np.zeros_like(rowmax), where=rowsum > 0)
    keep = (rowmax >= min_count) & (frac >= min_frac)
    clone[~keep] = "NA"
    return clone.astype(str)


def load_10x_mtx(cfg, rd):
    """10x CellRanger MTX triplets, one (barcodes,features,matrix) set per sample/condition.

    Splits feature types: 'Gene Expression' -> the transcriptome (X); an optional lineage feature
    type (e.g. FateMap 'Custom' Lin barcodes) -> a per-cell clone call in obs['lineage_barcode'].
    """
    parse = cfg["parse"]; gcol = int(parse.get("gene_col", 2)) - 1
    lin_type = parse.get("lineage_feature_type")
    min_count = parse.get("lineage_min_count", 2); min_frac = parse.get("lineage_min_frac", 0.5)
    infix = cfg["download"].get("mtx_infix", "_filtered_")  # "_filtered_" (GSE279162) or "_" (GSE233203)
    parts = []
    for s in cfg["download"]["samples"]:
        stem = s["stem"]
        X = mmread(gzip.open(rd / f"{stem}{infix}matrix.mtx.gz", "rb")).T.tocsr().astype("float32")
        feats = pd.read_csv(rd / f"{stem}{infix}features.tsv.gz", sep="\t", header=None, compression="gzip")
        bcs = pd.read_csv(rd / f"{stem}{infix}barcodes.tsv.gz", sep="\t", header=None, compression="gzip")[0].astype(str)
        types = feats[2].astype(str).values if feats.shape[1] > 2 else np.array(["Gene Expression"] * len(feats))
        ge = types == "Gene Expression"
        a = ad.AnnData(X=X[:, ge].tocsr(), obs=pd.DataFrame(index=[f"{s['sample_name']}|{b}" for b in bcs]),
                       var=pd.DataFrame(index=feats[gcol].astype(str).values[ge]))
        a.var_names_make_unique()
        for k, v in s.items():
            if k not in ("stem", "gsm"):
                a.obs[k] = str(v)
        msg = f"  {stem}: {a.n_obs} cells x {a.n_vars} genes"
        if lin_type and (types == lin_type).sum() > 0:
            lin = types == lin_type
            clones = _call_clones(X[:, lin], feats[gcol].astype(str).values[lin], min_count, min_frac)
            a.obs["lineage_barcode"] = clones
            msg += f" | {(clones != 'NA').sum()}/{a.n_obs} clone-called ({(types==lin_type).sum()} {lin_type} barcodes)"
        L.log(STAGE, msg)
        parts.append(a)
    adata = ad.concat(parts, join="outer", fill_value=0)
    adata.var_names_make_unique()
    return adata


def load_10x_h5_calls(cfg, rd):
    """10x CellRanger .h5 (Gene Expression) per sample + a separate per-cell clone-call file.

    GSE260499 layout per sample: {stem}.matrix.h5 (filtered CellRanger HDF5, GEX only) and
    {stem}_calls.tsv.gz (rows = cell barcode WITHOUT the 10x '-1' suffix; 'call' = dominant FateMap
    clone, 'sig' = call confidence). The clone -> obs['lineage_barcode'] for cells whose sig passes
    lineage_sig_min; everything else is 'NA'. (Unlike tenx_mtx the barcodes are supplied separately,
    not as Custom matrix features, so there is no feature-type split here.)
    """
    parse = cfg["parse"]; sig_min = float(parse.get("lineage_sig_min", 0.5))
    parts = []
    for s in cfg["download"]["samples"]:
        stem = s["stem"]
        a = sc.read_10x_h5(rd / f"{stem}.matrix.h5")  # cells x genes, Gene Expression only
        a.var_names_make_unique()
        bc = [b.rsplit("-", 1)[0] for b in a.obs_names]            # strip 10x '-1' gem suffix
        a.obs_names = [f"{s['sample_name']}|{b}" for b in bc]
        calls = pd.read_csv(rd / f"{stem}_calls.tsv.gz", sep="\t", index_col=0)
        sig = pd.to_numeric(calls["sig"], errors="coerce").fillna(0.0)
        clone = calls["call"].astype(str).where(sig >= sig_min, other="NA")
        clone.index = [f"{s['sample_name']}|{b}" for b in clone.index.astype(str)]
        a.obs["lineage_barcode"] = clone.reindex(a.obs_names).fillna("NA").astype(str).values
        for k, v in s.items():
            if k not in ("stem", "gsm"):
                a.obs[k] = str(v)
        ncl = int((a.obs["lineage_barcode"] != "NA").sum())
        L.log(STAGE, f"  {stem}: {a.n_obs} cells x {a.n_vars} genes | {ncl}/{a.n_obs} clone-called (sig>={sig_min})")
        parts.append(a)
    adata = ad.concat(parts, join="outer", fill_value=0)
    adata.var_names_make_unique()
    return adata


LOADERS = {"matrix_with_metadata": None, "multi_matrix": load_multi_matrix,
           "colname_conditions": load_colname_conditions, "tenx_mtx": load_10x_mtx,
           "tenx_h5_calls": load_10x_h5_calls}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--subsample", type=int, default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    parse, qc = cfg["parse"], cfg["qc"]
    rd = L.raw_dir(args.dataset)
    out = L.interim_dir(args.dataset) / "01_qc.h5ad"
    if not L.need_run(out, args.force):
        L.log(STAGE, f"skip (exists): {out}"); return

    loader = parse.get("loader", "matrix_with_metadata")
    if loader == "matrix_with_metadata":
        n = args.subsample if args.subsample is not None else int(cfg.get("dev_subsample", 0))
        adata = load_matrix_with_metadata(cfg, rd, n, cfg["embed"]["random_state"])
    else:
        adata = LOADERS[loader](cfg, rd)
        # generic post-load dev subsample (the whole-matrix loaders read everything, then thin)
        n = args.subsample if args.subsample is not None else int(cfg.get("dev_subsample", 0))
        if n and n < adata.n_obs:
            strat = parse.get("condition_col", "condition")
            keep = stratified_barcodes(adata.obs, n, strat, cfg["embed"]["random_state"])
            adata = adata[keep].copy()
            L.log(STAGE, f"dev subsample -> {adata.n_obs:,} cells (stratified by {strat})")
    n0 = adata.n_obs
    L.log(STAGE, f"loaded [{loader}]: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)
    if int(adata.var["mt"].sum()) == 0 and "percent.mito" in adata.obs:
        adata.obs["pct_counts_mt"] = pd.to_numeric(adata.obs["percent.mito"], errors="coerce").fillna(0) * 100.0

    sc.pp.filter_cells(adata, min_genes=qc["min_genes_per_cell"])
    sc.pp.filter_cells(adata, min_counts=qc["min_counts_per_cell"])
    adata = adata[adata.obs["pct_counts_mt"] <= qc["max_pct_mito"]].copy()
    sc.pp.filter_genes(adata, min_cells=qc["min_cells_per_gene"])
    L.log(STAGE, f"QC: {n0:,} -> {adata.n_obs:,} cells ({adata.n_vars:,} genes)")

    adata.layers["counts"] = adata.X.copy()
    adata.uns["escape"] = {"dataset": args.dataset, "system": cfg["system"], "stage": STAGE,
                           "loader": loader, "n_before_qc": int(n0)}
    adata.write_h5ad(out)
    L.log(STAGE, f"wrote {out}")


if __name__ == "__main__":
    main()
