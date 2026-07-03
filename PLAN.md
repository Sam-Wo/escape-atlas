# PLAN.md — ESCAPE build sequence

> The **how**. `CLAUDE.md` is the why + rules; this is the ordered work.
> **One phase per session.** Mark status as you go. Do not start a phase until its preconditions are met.
> When a phase changes the derived schema, update the schema in `CLAUDE.md` in the same commit.

## Status

| Phase | Title | Status |
|---|---|---|
| 0 | Scaffold + accession verification | ✅ done (2026-06-30) |
| 1 | Thin vertical slice (1 system, 1 dataset, RNA → app) | ✅ done (2026-06-30) — GSE150949 |
| 2 | Scale RNA spine — EGFR NSCLC system | ◐ in progress (2026-06-30) — +GSE149383 (erlotinib/Drop-seq) ingested & origin=`induced`; replicates the induced program. More EGFR datasets still to add. |
| 3 | Replicate — BRAF melanoma system | ◐ started (2026-06-30) — GSE108383 ingested; origin `unresolved` (endpoint-only design can't decompose). **Needs a BRAFi persister time-course / barcoded dataset** to make the real cross-indication call. |
| 4 | Cross-study signature concordance | ☐ |
| 5 | Multimodal layer (CITE-seq + spatial) | ☐ |
| 6 | Front-end build-out + deploy | ☐ |

## Scoping notes (read once)

- **Two cancer-anchored systems:** `egfr_nsclc` and `braf_melanoma`. Built as one parameterized pipeline run twice — see CLAUDE.md.
- **Therapeutic axes differ.** EGFR NSCLC and BRAF melanoma both have a *targeted-therapy* escape axis (`sensitive → persister → resistant`). Melanoma **also** has an *immunotherapy* axis (`pre → on → post`), and the richest **multimodal** data (CITE-seq + spatial) lives in the melanoma-ICB setting. The `condition` / `phase_label` / `modality` schema fields already accommodate both; do not conflate the two axes when labeling cells. The multimodal showcase (Phase 5) rides on melanoma-ICB data — same cancer, different therapeutic pressure.
- **Candidate datasets** are listed in `docs/rationale.md`. They are **unverified** until Phase 0 confirms them on GEO. Treat that list as a lead sheet, not ground truth.
- **The scientific spine is `docs/mechanisms.md`** — escape is decomposed by *origin* (pre-existing selection | induced plasticity | genetic | microenvironmental/clonal). The portable **mechanism-origin module** (`pipeline/04b_mechanism/`, proven on GSE150949) runs per system in Phases 2–3 and emits `programs.parquet`; comparing those **across indications** is the Phase-4 result. Aiming at a platform+review preprint.

---

## Phase 0 — Scaffold + accession verification

**Goal:** stand up the repo skeleton and confirm what each candidate accession actually contains. **No ingestion code, no analysis.**

**Preconditions:** none.

**Tasks**
1. Create the repo layout from CLAUDE.md (`pipeline/…`, `data/{raw,interim,derived}`, `app/`, `env/`, `docs/`). Add `.gitignore` ignoring `data/raw/` and `data/interim/`.
2. Pin the environment in `env/` with a lockfile (scanpy, anndata, scvi-tools, harmonypy, decoupler, milopy/scCODA, pertpy, squidpy, pyarrow). Confirm it installs clean.
3. Write `pipeline/config/` templates: one `system.<name>.yaml` per system, one `dataset.<accession>.yaml` per dataset (fields: accession, system, therapeutic_axis, modalities, conditions, platform, license, source_url).
4. Create `data/derived/manifest.json` skeleton matching the CLAUDE.md schema.
5. **Verify each candidate accession on GEO** — for every accession in `docs/rationale.md`, confirm: modality (is it actually scRNA / CITE-seq / spatial?), the conditions present, approximate cell/sample counts, platform, and license. Record findings and set `verification_status` to `verified` or `rejected` with a `notes` field. Pay special attention to ones flagged as possibly microarray/bulk rather than single-cell.

**Done when**
- Repo installs from the lockfile in a clean env.
- `manifest.json` has an entry for every candidate dataset, each marked `verified` or `rejected` with notes and license.
- At least 2 verified scRNA datasets exist for `egfr_nsclc` and at least 1 for `braf_melanoma`, plus ≥1 verified multimodal melanoma-ICB dataset.

**Do NOT** write download/ingestion logic or touch analysis. This phase is reconnaissance only.

---

## Phase 1 — Thin vertical slice

**Goal:** drive **one** verified EGFR dataset end-to-end (raw → derived artifacts → a minimal rendered embedding) to validate the whole pipeline-to-app contract before scaling. Deliberately minimal.

**Preconditions:** Phase 0 done; ≥1 verified EGFR scRNA dataset.

**Tasks**
1. Implement pipeline stages `00_fetch` → `06_export` as parameterized scripts, but **run on this single dataset only**. Download → QC → normalize → cluster → basic cell-type annotation → export.
2. Write `cells.parquet` and `markers.parquet` for this dataset and add its `manifest.json` entry per the schema contract.
3. Build a **minimal** `app/` page (deck.gl) that reads `data/derived/` and renders the embedding colored by cluster. No styling polish — this is a contract test, expect to rebuild it in Phase 6.
4. Confirm the dev workflow: a downsampled subsample runs fast end-to-end.

**Done when**
- One dataset flows raw → derived with no manual steps, idempotently (re-running a stage doesn't require re-running earlier stages).
- The minimal app renders that dataset's embedding from committed derived artifacts, with no live data calls.
- Derived artifacts validate against the CLAUDE.md schema.

**Do NOT** add a second dataset, integration, or differential abundance yet. The point is the vertical slice.

---

## Phase 2 — Scale the RNA spine: EGFR NSCLC

**Goal:** bring the full `egfr_nsclc` system up — all verified datasets, integrated within system, escape axis labeled, differential abundance computed.

**Preconditions:** Phase 1 done.

**Tasks**
1. Ingest remaining verified EGFR datasets **one at a time**, writing intermediates to `interim/` and releasing memory between datasets.
2. Within-system integration (scVI primary, harmony as fallback). Diagnose batch correction quality; record diagnostics.
3. Annotate the escape axis (`sensitive → persister → resistant`) using the conditions captured in config — do not hand-wave the persister label; tie it to the study's actual design.
4. Differential abundance (Milo and/or scCODA): "which states expand under treatment." Write `abundance.parquet`.
5. Refresh `cells.parquet`, `markers.parquet`, `manifest.json` for the integrated system.

**Done when**
- All verified EGFR datasets are integrated into one within-system embedding with batch diagnostics recorded.
- Escape-axis labels are present and justified per dataset.
- `abundance.parquet` holds at least one treatment contrast with FDR.

**Do NOT** start melanoma or concordance. Keep memory discipline: never hold all datasets in memory at once.

---

## Phase 3 — Replicate: BRAF melanoma

**Goal:** bring `braf_melanoma` (targeted-therapy axis, BRAFi persister) to parity with EGFR — **mostly config + data, minimal new code.**

**Preconditions:** Phase 2 done.

**Tasks**
1. Add melanoma `system` + `dataset` configs. If you need new *code* (not config) to handle melanoma, stop and reconsider — system differences belong in config.
2. Run the same pipeline on verified melanoma BRAFi datasets, one at a time.
3. Within-system integration + diagnostics; escape-axis annotation; differential abundance.
4. Update derived artifacts partitioned under `braf_melanoma`.

**Done when**
- `braf_melanoma` reaches the same artifact completeness as `egfr_nsclc` (cells, markers, abundance, manifest).
- The amount of melanoma-specific *code* added is near zero; differences are in config. (If not, refactor before proceeding — this is the test that the parallel-instance design held.)

**Do NOT** pull in the melanoma-ICB / multimodal datasets here — those are Phase 5.

---

## Phase 4 — Cross-study signature concordance

**Goal:** the scientific backbone — test whether escape signatures reproduce across studies, with honest controls.

**Preconditions:** Phases 2–3 done.

**Tasks**
1. Derive per-study escape/persister signatures (e.g. via decoupler / cNMF-style programs).
2. Score each study's signature against the **other** studies' cells within a system. Write `signatures.parquet` (per-cell scores) and `concordance.parquet` (signature × study score matrix).
3. **Negative controls + batch diagnostics** — explicitly test the "shared state vs residual batch artifact" alternative. A concordance result without controls does not count as done.
4. Pseudobulk DE per system to connect single-cell findings back to the bulk world; write `pseudobulk_de.parquet`.

**Done when**
- ≥1 cross-study concordance test per system, each shipped **with** negative controls and batch diagnostics.
- The UI/data clearly distinguish a defended convergence claim from an undefended one.

**Do NOT** overclaim convergence. If the controls undercut a "shared state," that negative result is itself a legitimate and reportable outcome.

---

## Phase 5 — Multimodal layer

**Goal:** layer CITE-seq surface protein and spatial onto the RNA spine, using the melanoma-ICB showcase data.

**Preconditions:** Phase 4 done (RNA spine + concordance stable).

**Tasks**
1. Ingest verified melanoma-ICB multimodal datasets. Label with the **ICB axis** (`pre → on → post`), not the targeted axis.
2. CITE-seq: integrate RNA + protein (totalVI). Validate that RNA-defined states are recoverable at the protein level. Write `protein.parquet`.
3. Spatial: process with squidpy, annotate niches, test whether resistant states are spatially organized (e.g. immune-excluded). Write `spatial.parquet`.
4. Cross-modal concordance: is a state defined in one modality recoverable in another? Record as a result, not just plumbing.

**Done when**
- `protein.parquet` and `spatial.parquet` exist for the melanoma-ICB showcase.
- At least one cross-modal concordance result is computed and stored.

**Do NOT** attempt multimodal for every dataset — only those that actually carry the modalities. One strong showcase beats broad thin coverage.

---

## Phase 6 — Front-end build-out + deploy

**Goal:** replace the Phase 1 stub with the real static app and ship it.

**Preconditions:** Phases 2–5 done (or the subset you're shipping in v0).

**Tasks**
1. Build the full client-side app: per-system embeddings (deck.gl), differential abundance and concordance views (Observable Plot / Vega-Lite), multimodal/spatial views (Vitessce optional).
2. System switcher (`egfr_nsclc` / `braf_melanoma`) and axis awareness (targeted vs ICB).
3. Surface uncertainty honestly in the concordance UI (per the CLAUDE.md scientific guardrail).
4. Deploy to GitHub Pages or Cloudflare Pages. Add a `CNAME` if a custom domain is chosen (e.g. `escapeatlas.org`).
5. Write `README.md` for visitors: what ESCAPE is, the question, how to read it, data provenance + licenses, link to `docs/rationale.md`.

**Done when** — the MVP definition-of-done in CLAUDE.md is fully met and the site is live.

**Do NOT** add live compute or any backend. Everything stays client-side over committed derived artifacts.

---

## After MVP (parking lot — do not build yet)

- More datasets within each system → a third system → the cross-cancer convergence question.
- Additional spatial cohorts (Visium HD, GeoMx) for the architecture story.
- scTCR clonal-dynamics module where paired data exists (replacement vs revival).
