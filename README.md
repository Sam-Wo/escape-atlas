# ESCAPE — Escape States in Cancer After Pressure of Exposure

A public, precomputed, **static** single-cell resource on how tumors survive and escape therapy.

> Existing portals catalogue **which genes** are up in resistance, organized **by cancer type**.
> ESCAPE decomposes resistance **by origin** — *where the resistant state comes from*:
> **pre-existing selection** ⟷ **induced plasticity** (+ genetic, + microenvironmental) — **lineage-resolved,
> with the controls to defend each call** — and asks how that origin-mix varies across the
> treatment × indication grid. The unit of the atlas is an **escape program with an origin call**, not a gene.

Everything heavy is computed **offline, once**; only lightweight derived artifacts (parquet/JSON) are
committed and served. The site is client-side only — **no backend, no live compute, no hosting cost.**

---

## What's here now

| Treatment class | Indication | Origin result | Status |
|---|---|---|---|
| **Targeted** (EGFR-TKI) | EGFR-NSCLC | induced program on a heritable substrate | ✅ solid (GSE150949 + GSE149383, replicated) |
| **Targeted** (BRAF/MEK) | BRAF-melanoma | pre-existing (heritable + primed) | ✅ solid (GSE279162 FateMap barcodes) |
| **Chemo** (cisplatin/doxorubicin) | via melanoma | shares the targeted reservoir + resistant state | ✅ cross-class convergence (GSE279162 5-arm) |
| **Immunotherapy** (anti-PD-L1 combo) | NSCLC | pre-existing tumor-intrinsic immune-evasion (MHC-II/IFN↓, EMT↑) | ◑ exploratory (GSE233203, n=3v4) |

**Method result (why single-cell + lineage):** the same cells give a *different* mechanistic conclusion at
single-cell + lineage resolution than a bulk RNA-seq analysis would — bulk conflates a **cell-type composition
shift** with cell-intrinsic reprogramming, and cannot separate **selection from induction**. Quantified per
dataset in the `bulk-vs-single-cell` panel (e.g. GSE279162: 41% of the bulk "acquired EMT" signal is a
melanocytic→mesenchymal composition shift; lineage calls the origin pre-existing).

**Scientific guardrail:** every convergence/origin claim ships with negative controls and integration
diagnostics; the central risk is mistaking batch effects for biology, and the UI communicates uncertainty
rather than overclaiming. See `docs/outline.md` (living claims ledger) and `docs/mechanisms.md` (origin
framework + results).

---

## Run it locally

Any static file server rooted at the **repo root** works (the app reads `../data/derived/`):

```bash
# from the repo root
python -m http.server 8765 --bind 127.0.0.1
# then open http://127.0.0.1:8765/   (redirects to /app/)
```

Open it over `http://`, not `file://` (browsers block `fetch()` on `file://`). deck.gl and hyparquet load
from CDN, so first load needs network access.

## Deploy (GitHub Pages / Cloudflare Pages)

Zero build. Serve the **repo root** as a static site; the root `index.html` redirects to `app/`, and the
committed `data/derived/` artifacts are fetched client-side. Nothing runs server-side.

- **GitHub Pages:** Settings → Pages → deploy from branch, root (`/`). Visit the Pages URL (auto-redirects to `/app/`).
- **Cloudflare Pages:** connect the repo, no build command, output directory `/`.

---

## Repo layout

```
escape/
├── pipeline/     OFFLINE, homelab-only — 00_fetch → 06_export (+ 04b mechanism, 04c convergence, 04d bulk-vs-sc)
├── data/derived/ COMMITTED lightweight artifacts — the ONLY thing the app reads (per-dataset partitions)
├── app/          static client-side viewer (deck.gl + hyparquet)
├── docs/         rationale.md (the why) · mechanisms.md (origin framework) · outline.md (narrative + claims ledger)
└── env/          pinned environment (uv lockfile)
```

`CLAUDE.md` = operational rules + status log. `PLAN.md` = phased task sequence.

## Data provenance & licensing

Derived artifacts are lightweight, non-redistributable transforms. **Raw and patient-level data are never
committed** (`data/raw/`, `data/interim/` are gitignored). Each dataset links to its originating GEO/EGA
deposit and cites the originators; per-dataset licenses are respected (several are CC BY-NC-ND). See
`data/derived/manifest.json` for accessions, licenses, and verification status.
