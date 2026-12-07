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

![Visual abstract: pre-existing selection vs. induced plasticity, and what the atlas shows](docs/img/visual_abstract.svg)

## Key findings

**1 · A shared, pre-existing, *heritable* substrate for resistance — across drugs and cancers.**
In lineage-barcoded experiments, a cell's **clonal identity predicts whether its descendants survive
therapy** — in *both* EGFR-mutant lung cancer and BRAF-mutant melanoma. Resistance is not purely
acquired under drug pressure; a heritable predisposition is already present in the untreated population.
*(Solid: clone-fate heritability, gate-controlled, p≈0, replicated in two independent systems.)*

**2 · Cross-drug-class convergence — different drugs, the same escapees.** *(the standout result)*
In barcoded melanoma exposed to four drugs across two mechanistic classes (targeted BRAF/MEK inhibition
vs. cisplatin/doxorubicin chemotherapy), the surviving cells **draw from the same pre-existing clonal
reservoir** (survivor-clone overlap **1.7×**, hypergeometric p≈0) and **converge on a shared resistant
state** (state correlation **ρ=0.60 across drug classes** vs. 0.83 within a class — the structure is
preserved, so this is biology, not a batch artifact). A large part of "resistance" looks like a general
survivor program that pre-exists and is selected by many stressors, not a drug-specific adaptation.

**3 · Whether escape is "pre-existing" or "induced" *diverges* — and the atlas says which, where.**
EGFR-TKI persistence is an **induced** program riding on that heritable substrate (a real treatment
time-course shows induction; pseudotime↔real-time ρ≈0.3–0.5, replicated across two datasets/platforms).
Melanoma resistance resolves as **pre-existing** (barcodes show heritable priming of survivors). The
honest answer to the field's pre-existing-vs-induced debate is *"both, in proportions that depend on the
drug and on what the experiment can resolve"* — which is exactly what an origin atlas should quantify.

**4 · Immunotherapy resistance also looks pre-existing (exploratory).**
In NSCLC patients who did **not** respond to an anti-PD-L1 combination, the *malignant* cells carry a
coherent pre-existing immune-evasion program at baseline — reduced MHC-II antigen presentation
(CD74/HLA-DR), reduced interferon response (IRF1, JAK2), increased EMT (VIM/AXL). This extends the
shared-pre-existing-substrate theme into immunotherapy. *(Exploratory: 3 vs 4 patients, combo regimen.)*

**5 · Bulk RNA-seq reaches the *wrong mechanism* on the same cells — the method result.**
Run a conventional bulk-style analysis on the melanoma data and it concludes "acquired EMT-driven
resistance." But **41% of that signature is a cell-type composition shift** (melanocytic cells falling
from ~100% to ~59% of the sample), and lineage tracing shows the origin is **pre-existing selection, not
induction**. Bulk cannot separate a change in *which cells are present* from *cells reprogramming*, nor
selection from induction. That is why this atlas is built on single-cell + lineage — and the same trap
fired live in the ICB analysis, where a naïve whole-sample signal turned out to be a stromal/immune
composition artifact (caught and corrected).

**6 · The controls are the point — two publication-grade errors caught before they became claims.**
(a) A deposited per-cell "clone-call" file turned out to be cell-*hashing* demultiplexing, **not** lineage
barcodes; treated as clones it manufactured a spurious pre-existing result — rejected. (b) A zero-filled
correlation made one chemo drug look like a *distinct* reservoir; restricting to clones actually observed
in both arms flipped the sign (it shares the reservoir). Every origin/convergence claim ships with negative
controls and batch diagnostics — not mistaking batch effects for biology is the hard part, handled visibly.

---

## What's here now

![App screenshot: barcoded melanoma dataset coloured by escape phase](docs/img/app_screenshot.png)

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
