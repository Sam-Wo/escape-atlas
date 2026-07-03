# ESCAPE app (`app/`) — static viewer

Client-side viewer for the ESCAPE escape-state atlas. **Reads only `data/derived/` committed
artifacts; no backend, no live compute, no build step.** Enforces the pipeline→app contract:
everything shown is precomputed and committed.

## What it renders

- **Embedding** (deck.gl `ScatterplotLayer`, 100k+ points) — recolorable by cluster, escape phase,
  cell-cycle, sample/cell-line, condition, and continuous scores (escape signature, pseudotime,
  clone fitness, S/G2M).
- **cross-indication divergence** — every dataset's origin call side by side (the divergence result).
- **escape mechanism** — the origin decomposition (pre-existing vs induced) with the controlled tests
  (heritability, survivor-priming, back-projection, pseudotime↔real-time) and their p-values.
- **why single-cell + lineage** — the bulk-vs-single-cell method figure: what a bulk pseudobulk analysis
  would conclude vs what single-cell + lineage resolves (composition shift + selection-vs-induction).
- **cross-drug-class convergence** — barcoded targeted-vs-chemo reservoir/state sharing (where computed).
- **cluster identities · escape-vs-sensitive DE · Hallmark GSEA · resistance program** (expression, not mutations).

Data flow: `manifest.json` → per-dataset `derived` map → `cells.parquet` (parsed in-browser with
[hyparquet](https://github.com/hyparam/hyparquet)) + per-panel parquet/JSON. A system→dataset picker
switches datasets; the divergence panel reads the cross-dataset `programs_all.parquet`.

## Run locally

```bash
# from the repo root (NOT app/) — the app reads ../data/derived/
python -m http.server 8765 --bind 127.0.0.1
# open http://127.0.0.1:8765/app/   (or http://127.0.0.1:8765/ which redirects here)
```

Serve over `http://`, not `file://` (browsers block `fetch()` on `file://`). deck.gl and hyparquet
load from CDN, so first load needs network access.

## Deploy

Static, zero build — see the root `README.md`. Serve the repo root on GitHub Pages / Cloudflare Pages;
the root `index.html` redirects to `app/` and the committed `data/derived/` artifacts are fetched client-side.
