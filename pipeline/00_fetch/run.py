"""Stage 00_fetch -- download a dataset's raw single-cell files into data/raw/<accession>/.

Idempotent: skips a file that already exists and matches the remote Content-Length.
No parsing/analysis here -- just verified retrieval of what the dataset config declares.
"""
from __future__ import annotations
import argparse
import pathlib
import sys
import urllib.request

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import escape_lib as L  # noqa: E402

STAGE = "00_fetch"


def remote_size(url: str):
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            cl = r.headers.get("Content-Length")
            return int(cl) if cl else None
    except Exception as e:  # noqa: BLE001
        L.log(STAGE, f"HEAD failed for {url} ({e}); proceeding without size check")
        return None


def download(url: str, dest: pathlib.Path, force: bool) -> None:
    rs = remote_size(url)
    if dest.exists() and not force:
        sz = dest.stat().st_size
        if rs is None or sz == rs:
            L.log(STAGE, f"skip (present): {dest.name} ({sz:,} bytes)")
            return
        L.log(STAGE, f"size mismatch for {dest.name} ({sz:,} != {rs:,}); re-downloading")
    L.log(STAGE, f"downloading {dest.name} ({'?' if rs is None else f'{rs:,}'} bytes) ...")
    tmp = dest.with_suffix(dest.suffix + ".part")
    urllib.request.urlretrieve(url, tmp)
    tmp.replace(dest)
    L.log(STAGE, f"done: {dest.name} ({dest.stat().st_size:,} bytes)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True, help="accession, e.g. GSE150949")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    cfg = L.dataset_cfg(args.dataset)
    dl = cfg["download"]
    rd = L.raw_dir(args.dataset)

    if "samples" in dl:  # per-sample 10x files (tenx_mtx / tenx_h5_calls loaders)
        base = dl.get("tenx_base", "https://ftp.ncbi.nlm.nih.gov/geo/samples").rstrip("/")
        fmt = dl.get("format", "mtx_triplet")
        for s in dl["samples"]:
            gsm = s["gsm"]; pre = f"{gsm[:7]}nnn"
            if fmt == "h5_calls":  # CellRanger .h5 + barcodes + per-cell clone-call file (GSE260499)
                fns = [f"{s['stem']}.matrix.h5", f"{s['stem']}.barcodes.tsv.gz", f"{s['stem']}_calls.tsv.gz"]
            else:                  # MTX triplet; infix "_filtered_" (GSE279162) or "_" (GSE233203)
                infix = dl.get("mtx_infix", "_filtered_")
                fns = [f"{s['stem']}{infix}{k}.{e}.gz"
                       for k, e in (("barcodes", "tsv"), ("features", "tsv"), ("matrix", "mtx"))]
            for fn in fns:
                download(f"{base}/{pre}/{gsm}/suppl/{fn}", rd / fn, args.force)
    elif "files" in dl:  # explicit per-file URLs (multi_matrix / colname loaders)
        for f in dl["files"]:
            download(f["url"], rd / f["name"], args.force)
    else:              # base_url + named counts/metadata (matrix_with_metadata)
        base = dl["base_url"].rstrip("/")
        for key in ("counts_file", "metadata_file"):
            download(f"{base}/{dl[key]}", rd / dl[key], args.force)

    L.log(STAGE, f"raw ready in {rd}")


if __name__ == "__main__":
    main()
