# CLAUDE.md — ESCAPE

> Persistent project context for Claude Code. Read this first, every session.
> This file is the **why** and the **rules**. The **how** (task sequence) lives in `PLAN.md`.
> Work one `PLAN.md` phase per session. Do not exceed the current phase.

---

## What this project is

**ESCAPE** (Escape States in Cancer After Pressure of Exposure) is a public, GitHub-hosted, **precomputed** analytical resource on how tumors survive and escape therapy at single-cell resolution.

The product is a **question, not a viewer**: across cancers and drugs, do surviving tumor cells converge on shared escape states (sensitive → drug-tolerant persister → resistant), or is every resistance story idiosyncratic? Existing portals organize by cancer type or cell type; perturbation databases organize by cell-line experiment. ESCAPE organizes around the **biology of escape itself**, with cross-study concordance testing and a multimodal (RNA + protein + spatial) layer.

Full clinical/competitive rationale: see `docs/rationale.md` (the rationale document). Don't restate it here; this file is operational.

---

## Locked decisions (do not relitigate without an explicit instruction)

1. **Two anchor systems, built as parallel instances of one pipeline:**
   - **EGFR-mutant NSCLC** under EGFR-TKI (erlotinib / osimertinib) — cleanest sensitive→persister→resistant axis.
   - **BRAF V600 melanoma** under BRAF+MEK inhibition — best non-genetic persister/plasticity story; richest multimodal data.
2. **Multimodal from the start:** scRNA-seq spine + scTCR-seq (where paired) + CITE-seq surface protein + spatial (Visium/GeoMx/CODEX). RNA is the backbone; other modalities layer onto it per study.
3. **Precompute-and-serve-static architecture.** All heavy computation runs **offline, once**, in the homelab. Only lightweight derived artifacts are committed and served. **Zero live server compute. Zero ongoing hosting cost.**
4. **Public + reproducible.** The pipeline is part of the deliverable, not just the result.

### The decision that makes "two systems" safe
Define the pipeline **once**, parameterized by `system`, and run it twice. The two systems are **parallel data products that share all code and one schema** — never a single mono-build that interleaves them. If you find yourself writing system-specific logic, push it into config, not code.

---

## Architecture & repo layout

```
escape/
├── CLAUDE.md                  # this file
├── PLAN.md                    # phased task sequence — the driver
├── README.md
├── docs/
│   └── rationale.md           # the why-document
├── pipeline/                  # OFFLINE, homelab-only, heavy
│   ├── config/                # per-system + per-dataset YAML (all system-specific knobs live here)
│   ├── 00_fetch/              # accession verification + download
│   ├── 01_qc/
│   ├── 02_integrate/          # within-system batch correction / integration
│   ├── 03_annotate/          # cell types + escape-axis phase labels
│   ├── 04_analysis/           # differential abundance, trajectory, signatures, pseudobulk DE
│   ├── 05_multimodal/         # CITE-seq + spatial alignment onto the RNA spine
│   └── 06_export/             # write derived artifacts (the only thing the app consumes)
├── data/
│   ├── raw/                   # GITIGNORED — homelab only, never committed
│   ├── interim/               # GITIGNORED — staged intermediates
│   └── derived/               # COMMITTED — lightweight artifacts (parquet / arrow / json)
├── app/                       # static front end (client-side only)
└── env/                       # environment specs (lockfiles)
```

**Hard boundary:** `app/` may only read from `data/derived/`. It must never touch raw data, never call a live API for core data, and never depend on `localStorage` for primary data. Everything the site needs is in the committed derived artifacts.

---

## Derived artifact schema (the contract between pipeline and app)

Everything in `data/derived/`. **Partition per dataset: `data/derived/<system>/<accession>/`** (each dataset's `cells`, `markers`, `de_*`, `gsea_*`, `cluster_summary`, `resistance_*`, mechanism, and cross-class `convergence` artifacts live in its own subdir — multiple datasets in one system never collide). The app discovers datasets via `manifest.json` (a per-dataset `derived` map of subdir-relative paths) and offers a system→dataset picker. Two **cross-dataset** files sit at the derived root: `manifest.json` and **`programs_all.parquet`** (every dataset's origin call — the divergence view). Format: parquet (via pyarrow) for tables, JSON for manifests/scorecards. Keep per-file size modest; downsample embeddings for the served layer if needed.

- **`manifest.json`** — dataset registry. Per dataset: `accession`, `system`, `modalities[]`, `n_cells`, `conditions[]`, `platform`, `license`, `source_url`, `verification_status` (`unverified` | `verified` | `rejected`), `notes`.
- **`cells.parquet`** — one row per cell: `cell_id`, `dataset_id`, `system`, `emb_x`, `emb_y`, `cluster`, `cell_type`, `condition`, `phase_label` (sensitive | persister | resistant, or pre | on | post), `patient_id`, `sample_id`, `modality`; plus Phase-1 cell-cycle fields `S_score`, `G2M_score`, `cc_phase` (G1|S|G2M); and lineage/mechanism fields `persister_score`, `dpt_pseudotime`, `clone_id`, `clone_fitness`.
- **`markers.parquet`** — `cluster`, `gene`, `log2fc`, `pval`, `padj`, `pct_in`, `pct_out`.
- **Phase-1 per-system analysis tables (added 2026-06-30, under `data/derived/<system>/`):** `de_persister_vs_sensitive.parquet` (`gene`, `log2fc`, `score`, `pval`, `padj`, `pct_persister`, `pct_sensitive`, `direction`); `gsea_persister_vs_sensitive.parquet` (`pathway`, `nes`, `pval`, `padj`, `direction`, `collection`); `cluster_summary.parquet` (per-cluster identity card: counts, phase %, cell-cycle, `top_markers`); `resistance_markers_by_phase.parquet` (expression-proxy panel — NOT mutation calls).
- **Mechanism-origin module (`pipeline/04b_mechanism/`; see `docs/mechanisms.md`):** `clones.parquet` (per-clone fate/fitness across timepoints); `programs.parquet` (per escape program: `origin` ∈ pre_existing | induced | genetic | microenvironmental | mixed, with `evidence_preexisting` / `evidence_induced`); `origin_scorecard.json` (the pre-existing-vs-induced decomposition + controls). Comparing `programs.parquet` **across systems** is the Phase-4 convergence result.
- **Cross-class convergence module (`pipeline/04c_convergence/`):** for a single **barcoded** dataset whose one naive population is split across drug **classes** (config `convergence` block, ≥2 classes), `convergence.parquet` — per drug-pair: `pair_type` (within_class | cross_class), `reservoir_overlap_ratio` + `reservoir_hypergeom_p` (shared pre-existing survivor clones), `clonefate_rho` (per-clone fate correlation over clones observed in **both** arms only — never zero-filled; a zero-filled enrichment corr manufactures spurious negatives from non-overlapping detection), `state_fc_rho` (resistant-state correlation) — plus `convergence_scorecard.json` (verdict + cross-vs-within-class contrast + controls). This is the within-dataset **cross-drug-class** convergence test, complementary to the cross-*indication* `programs_all` divergence view.
- **`abundance.parquet`** — differential-abundance results: `unit` (cluster/neighborhood), `contrast`, `log2fc`, `fdr`, `method` (milo | sccoda).
- **`signatures.parquet`** — per-cell signature scores; plus a separate **`concordance.parquet`** holding the cross-study signature-vs-cells score matrix (the scientific backbone).
- **`pseudobulk_de.parquet`** — `gene`, `contrast`, `log2fc`, `padj`.
- **Multimodal:** **`protein.parquet`** (CITE-seq ADT per cell: `cell_id`, `marker`, `value`), **`spatial.parquet`** (`cell_id` or spot id, `x`, `y`, `niche`, `sample_id`).

If the schema needs to change, update it **here** and in `PLAN.md` in the same commit. The app reads this contract; drift breaks it silently.

---

## Tech stack

**Offline pipeline (Python):** `scanpy` + `anndata` core; `scvi-tools` for integration (and `totalVI` for CITE-seq RNA+protein); `harmonypy` as a lighter integration option; `decoupler` for signatures/pathways; `milopy` and/or `scCODA` for differential abundance; `pertpy` for perturbation-style analysis; `squidpy` for spatial. Environment pinned in `env/` (use a lockfile; reproducibility is part of the deliverable).

**Derived format:** parquet via `pyarrow`; JSON manifests.

**Front end (static, client-side):** `deck.gl` for embeddings (handles 100k+ points); Observable Plot / Vega-Lite for charts; optionally Vitessce for the multimodal/spatial views. Deploy via GitHub Pages or Cloudflare Pages. No build server, no backend.

---

## Guardrails (these exist because past large single-session builds have crashed)

1. **One `PLAN.md` phase per session.** Never combine ingestion + integration + front-end in a single run. If a phase feels large, split it further before starting.
2. **Process datasets one at a time.** Never hold all datasets' AnnData in memory at once. Each stage reads from disk, processes, writes to disk, and releases memory.
3. **Every pipeline stage is idempotent and resumable.** Reads `interim/`, writes `interim/` or `derived/`. Re-running a stage must not require re-running prior stages.
4. **Develop on downsampled data.** Use a small cell subsample for iteration; only run full datasets in deliberate, isolated runs.
5. **Only derived artifacts are committed.** `data/raw/` and `data/interim/` are gitignored. Never commit raw matrices or patient-level raw data.
6. **Do not redistribute curated or patient raw data.** Link to originating deposits, cite originators prominently, and respect per-dataset licenses (several are CC BY-NC-ND — non-commercial, no-derivatives). When in doubt, link rather than host.
7. **Verify before you ingest.** No ingestion code is written against an accession until its contents are confirmed on GEO (Phase 0). Accessions in the rationale doc are from secondary literature and are `unverified` until checked.
8. **Config over code for system differences.** System- and dataset-specific knobs live in `pipeline/config/*.yaml`, not in branching logic.

---

## Definition of done (MVP)

- Both systems ingested, QC'd, and integrated **within system**.
- Escape axis (sensitive → persister → resistant, or pre → on → post) annotated for each system.
- At least **one cross-study signature-concordance test** per system, with negative controls / batch diagnostics.
- Multimodal layer realized for at least the **melanoma ICB CITE-seq + spatial** showcase.
- Static site deployed, rendering: per-system embeddings, differential abundance, and the concordance result.
- `manifest.json` complete with verified accessions and licenses.

---

## Scientific guardrail (don't skip)

The central risk is mistaking **batch effects for biology**. A "shared persister state" must be defended against the alternative that it's a residual cross-study artifact. Every convergence/concordance claim must ship with negative controls and integration diagnostics, and the UI must communicate uncertainty rather than overclaim. This difficulty is the moat — handling it visibly well is what makes the project credible.

---

## Status & decisions log

- *(keep a short running log here as phases complete — date, phase, what landed, any schema/decision changes)*
- 2026-06-30 — **Phase 0 complete.** Scaffolded repo per layout; relocated the rationale to `docs/rationale.md`; pinned the env with **uv** (Python 3.11, `env/uv.lock`, 211 pkgs, Linux-homelab target — full GPU `uv sync` is a homelab step). Wrote 13 dataset configs + `data/derived/manifest.json` (schema-conformant). Verified candidate accessions on GEO via E-utilities: **7 verified** (2 EGFR scRNA, 3 BRAF-melanoma scRNA, 2 ICB references), **2 rejected** (GSE153183 = bulk RNA-seq; GSE198672 = microarray + bulk), **4 unverified** needing human eyes (Bassez/EGA, Cell Reports 2024 multimodal showcase, Boe/Raj spatial, ESCC Visium).
- Schema note (Phase 0): `manifest.json` gained a top-level wrapper (`schema_version`, `served_systems`, `datasets[]`); per-dataset fields are unchanged from the contract. Introduced `system: "reference"` for non-anchor external datasets (different cancer or unverifiable deposit) — these are **not** served-layer partitions. Dataset configs additionally carry `therapeutic_axis` + `role` (per PLAN task 3). Differential-abundance tooling decision: use **Milo + scCODA via `pertpy`** (numpyro/jax) rather than the standalone `sccoda` package (avoids a TensorFlow/torch+jax collision).
- **Open blocker for MVP Done-when:** no *verified* multimodal melanoma-ICB dataset yet. The Cell Reports 2024 showcase (PMID 38944836) is identified and modality-confirmed (CITE-seq + 40-plex PhenoCycler) but its data deposit is paywalled / not on GEO — a human must read its Data Availability section to confirm the accession + license. Next session: Phase 1 (thin vertical slice on one verified EGFR dataset).
- 2026-06-30 — **Phase 1 complete (thin vertical slice).** Drove **GSE150949** (Watermelon PC9 / osimertinib; EGFR NSCLC) end-to-end raw→derived→app on a 10k stratified subsample. Parameterized, idempotent stages `00_fetch`→`06_export` + `pipeline/run_all.py`; all dataset-specific knobs (download URLs, `condition→phase_map`, QC, embed params, `dev_subsample`) live in `dataset.GSE150949.yaml` (config over code). Output `data/derived/egfr_nsclc/{cells,markers}.parquet` — 9,999 cells, 14 Leiden clusters, phase split sensitive 1,201 / persister 8,798 (no resistant arm: 14-day persister time-course), all malignant epithelial (pure line); both validate exactly against the schema. Minimal deck.gl app (`app/index.html`) reads the committed parquet client-side via hyparquet (cross-checked with the same library under Node) — renders the UMAP, no live compute.
- Schema/layout realized in Phase 1: derived tables partition under `data/derived/<system>/{cells,markers}.parquet`; each `manifest.json` dataset entry gains `has_derived: true` + `derived: {cells, markers}`, and a new top-level `systems_with_data: [...]` tells the app what to load. Stage `06_export` now owns manifest updates (the Phase 0 scratchpad generator is superseded for processed datasets).
- Env refinement: `pyproject.toml` marks jax/torch-bound deps (`scvi-tools`, `pertpy`, `squidpy`, `scikit-misc`) `; sys_platform == 'linux'`, so the SAME `uv.lock` yields an installable Windows **core** (scanpy/leiden/pyarrow) for local downsampled dev — `uv sync` verified on Windows; full GPU stack still installs on the homelab. Next: Phase 2 (scale the EGFR RNA spine: remaining verified datasets one at a time, scVI integration + diagnostics, escape-axis labels, differential abundance).
- 2026-06-30 — **Phase 1 analysis layer added** (on request; pulls some Phase 2/4 analysis forward onto the single slice — complementary to Oren et al., not a re-run of it). Stage 03 scores cell cycle from expression: **sensitive 85% cycling vs persister 14%** (recovered independently of the Watermelon reporter; cluster 0 = sensitive-cycling, cluster 1 = the cycling-persister subset, clusters 3–13 = non-cycling persisters). Stage 04 adds escape-axis DE (persister vs sensitive, Wilcoxon), Hallmark **GSEA** via decoupler 2.x (↑ IFN-α/γ, EMT, apoptosis, MHC-I/B2M; ↓ E2F/Myc/G2-M), a per-cluster identity table, and an expression-proxy resistance panel (**EGFR↓, AXL↓, VIM↑** in persisters). New derived tables + `cells.parquet` cell-cycle cols (schema section updated). App rebuilt to surface clusters/DE/GSEA/resistance + cell-cycle coloring. **Mutations** (T790M/C797S/MET-amp) flagged NOT callable from a processed count matrix (needs raw reads/DNA). Caveats recorded: single-cell p-values optimistic (pseudoreplication); 1 sensitive sample precludes proper pseudobulk replication — cross-replicate/cross-study rigour stays Phase 2/4.
- 2026-06-30 — **Mechanism-origin module (`pipeline/04b_mechanism/`) + `docs/mechanisms.md`.** Decomposes escape into **pre-existing vs induced** using GSE150949's lineage barcodes (full 56,419-cell run; 35,792 barcoded, 2,939 clones, **1,340 spanning day0↔day14**). Result: **mixed — an induced program on a heritable substrate.** *Induced:* survivor-priming **negative** (persister signature NOT pre-expressed in surviving day-0 clones, CLES 0.44 n.s.), pseudotime↔treatment-time ρ=0.31, same 1,340 lineages span sensitive→persister. *Pre-existing:* clone identity explains 56% (33% after FACS-gate control) of late-cell persister-score variance vs 8% permuted null, p≈0 (heritable fate). Artifacts `clones`/`programs`/`origin_scorecard` + `cells.parquet` mechanism cols (schema updated above); app surfaces the pre-existing-vs-induced panel. **Direction set:** this is now aimed at a **platform+review preprint (bioRxiv)** — rigor bar raised; the module is portable (run per system in Phase 2/3, compare `programs.parquet` across indications in Phase 4 — divergence is the result).
- 2026-06-30 — **Phase 2 + 3: second EGFR dataset + BRAF-melanoma anchor; portable mechanism module; per-dataset derived layout.** Generalized ingestion to config-selected loaders (`matrix_with_metadata` | `multi_matrix` | `colname_conditions`); added a `melanocytic` cell-type panel; **rewrote `04b_mechanism` to be portable** — runs the no-lineage arm (signature back-projection for pre-existing + pseudotime for induced) when barcodes are absent, with a **cleaned signature** (mito/ribo/HK stripped), a **within-baseline tail-excess** back-projection (z-scored within naïve cells; random-geneset null; batch-controlled per sample), a **depth-confound guard** (withholds the back-projection from the origin call when baseline depth differs >~1.4×), and an **endpoint-only guard** (no time course + no lineage → induction untestable). Repartitioned derived to `derived/<system>/<accession>/` + cross-dataset `programs_all.parquet`; **rebuilt the app multi-dataset** (system→dataset picker + cross-indication divergence panel + generic renderers). Results: **GSE149383** (erlotinib/Drop-seq, 2,275 cells) → **`induced`** (pseudotime↔time ρ=0.49; back-projection withheld, naïve depth 0.42×) — within-indication replication of the induced program. **GSE108383** (BRAF-melanoma, 451Lu+A375 par vs stable-resistant, 327 Fluidigm) → **`unresolved`** — endpoint-only (induction untestable) + cell-line batch (per-line back-projection null) + depth confound; honest "design cannot decompose origin." **Schema change:** per-dataset derived dirs + `programs_all.parquet` (see schema section). **Next (Phase 3):** a BRAFi *persister time-course* / barcoded melanoma dataset to make the real cross-indication origin comparison.
- 2026-06-30 — **Barcoded melanoma anchor (GSE279162) → the cross-indication divergence is real.** Two GEO-verified scout sweeps (EGFR + melanoma) shortlisted barcoded/time-course datasets; user chose "barcoded melanoma + EGFR replication." Built a **`tenx_mtx` loader** (10x CellRanger MTX triplets) that **splits feature types**: 36,601 `Gene Expression` → transcriptome, 153,055 `Custom` FateMap `Lin` barcodes → per-cell clone call by argmax (caught that the barcodes were hidden in the matrix — would have corrupted normalisation). Added a **`pure_line`** flag (cell lines have no stroma → a 'fibroblast' argmax = dedifferentiated/mesenchymal malignant, relabelled honestly), and **generalized the clonal arm** of `04b_mechanism` to **phase staging** (naïve↔resistant) with a generic gate-control (FACS gate for GSE150949, drug/replicate batch for melanoma); induced evidence now requires a **real** time course (within-clone drift is circular and is no longer counted). `06_export` auto-registers new (non-Phase-0) datasets in the manifest. **Result — GSE279162** (WM989 dab/tram + 3 naïve reps, 29,488 cells, 14,840 barcoded, 345 clones span naïve↔resistant) → **`pre_existing`**: heritable fate (clone R²=0.14 gate-ctrl, p≈0) + survivor-priming (CLES 0.52, p=0.01); back-projection withheld (naïve 3.1× deeper); induction untestable (no time course). **Divergence (`programs_all`, 4 programs):** EGFR `mixed`/`induced`, melanoma `pre_existing`/`unresolved` — honest read = a **shared heritable substrate** (clone explains fate in BOTH) with **induced** contributions demonstrated where a time course exists (EGFR) and **pre-existing** priming where the design resolves it (melanoma). **Still open from the user's pick:** GSE260499 (2nd barcoded osimertinib time course, EGFR replication) — pooled `.h5` batches + `_calls.tsv.gz` clone calls; needs a `.h5` loader + a recon of how timepoint/condition is demultiplexed per cell.
- 2026-07-02 — **GSE260499 REJECTED (hashing≠lineage, caught pre-commit) + cross-class convergence module (`04c`).** Built a generic `tenx_h5_calls` loader (`.h5` GEX + join `_calls.tsv.gz`) + `h5_calls` fetch branch + a generic dev-subsample (all kept — harmless). But GSE260499's `_calls` are **TotalSeq-A cell-HASH demultiplexing** (14 fixed tags, identical across every batch; GEO `extract_protocol`/`data_processing` confirm scEasyMode hashing), **not** lineage clones — treating hashtags as clones produced a spurious `pre_existing` (heritability R²=0.61, survivor-priming CLES 0.82 = "hashtag predicts score", circular). **Purged** the invalid program (programs_all back to 4) + dropped interim/raw/config. Its true design is a hashed osimertinib kinetic course (0.5h→9d); real genomic barcodes need the authors' bulk↔sc mapping (not cleanly deposited). Lesson saved to memory (`verify-calls-are-lineage-not-hashing`). — **GSE279162 re-ingested WITH the cisplatin + doxorubicin CHEMO arms** (5 arms: naïve×3 + dab + tram + cisplatin + doxorubicin; CoCl2/Acid excluded as non-drug stressors; 57,017→48,808 cells). Origin call holds **`pre_existing`**, now a *multi-drug* statement (back-projection primed tail 4.8% vs 2.8% null, 1.69×, p≈0, batch-ctrl over 3 naïve reps). — **New stage `04c_convergence` + `convergence.parquet`/`convergence_scorecard.json` schema (added above).** Result — **convergent (shared pre-existing reservoir + shared resistant state)**: cross-drug-class survivor-clone reservoir overlap **1.7×** (all hypergeom p≈0), per-clone fate ρ=**+0.65** (observed-in-both), resistant-state ρ=**0.60 cross-class vs 0.83 within-class** (structure preserved → biology, not batch). **Corrected a first-pass artifact:** a zero-filled enrichment corr had made doxorubicin look like a *distinct/anti-correlated* reservoir (ρ≈−0.2); restricting to clones observed in both arms flips it to +0.6–0.7 (doxo shares the reservoir like cisplatin) — 04c enforces the observed-in-both rule. — **Also landed:** `docs/outline.md` (narrative/structure map + living **claims ledger**; organize by ORIGIN, section by TREATMENT class, indication as within-class contrast); a **bulk-vs-single-cell** demonstration on GSE279162 (pseudobulk calls resistance "acquired EMT"; lineage+composition shows 80% composition shift + pre-existing origin → the method-justification figure); chemo scout (platinum/topo: the only barcoded origin-decomposable data are Raj WM989 lines = same as our melanoma anchor; patient chemo is induced-test-only, GSE165897 HGSOC platinum pre/post); **scBaseCount** assessed = concordance/discovery layer only (uniform STARsolo strips lineage barcodes + weak perturbation metadata), never a mechanism source. **App panel for 04c still to wire.**
- 2026-07-03 — **ICB row opened (GSE233203, new `icb_nsclc` system) — composition confound CAUGHT + quarantined; consolidation into the shareable deliverable.** Format-aware ICB scout (hard-filtering Seurat-RDS/Smart-seq2/per-GSM-NONE) established that **melanoma tumor-ICB is entirely format-hostile** → a format-clean tumor-intrinsic ICB entry is **NSCLC only**; also confirmed GSE179994 (T-cell RDS) + GSE159251 (RDS) are traps (lesson → memory `verify-deposit-format-before-committing`). Chose **GSE233203** (7 NSCLC malignant-pleural-effusion scRNA, plain 10x MTX, baseline R-vs-NR to ABCP). Generalized the MTX loader/fetch with a config `mtx_infix` (`_filtered_` vs `_`). Ingested end-to-end (49,303→40,144 cells). **The bulk-vs-sc lesson fired live:** responders are 46% immune/19% fibroblast, non-responders 3%/48% — the escape signature scored Fibroblast 0.63 > Malignant 0.43 > Immune −0.45, so the naive whole-sample `pre_existing` call was a **stromal/immune composition artifact**. Quarantined it (deleted `programs.parquet` → programs_all back to 4; honest exploratory `origin_scorecard`; retracted in the ledger). **The real finding** (malignant-only, per-patient pseudobulk, honest 3-vs-4): a **coherent pre-existing tumor-intrinsic immune-evasion program** in non-responders — MHC-II/antigen-presentation ↓ (CD74/HLA-DRA/DRB1/DQA1), IFN response ↓ (IRF1 p=0.02, JAK2 p=0.00), EMT ↑ (VIM +0.73, AXL) — **extending the "shared pre-existing substrate" theme into immunotherapy** (exploratory; n=3v4, ABCP combo ≠ pure anti-PD-L1; role `exploratory`, out of the divergence view). Established that **patient tumor data needs a dedicated mode** (malignant-restriction + pseudobulk, ideally CNV) the cell-line pipeline lacks. — **Decision (user): consolidate, don't keep expanding into weak data.** **Wired the parked `04d_bulk_vs_sc`** into `run_all` + `06_export` (+ `bulk_vs_sc.json` registration) and ran it across all 5 processed datasets: GSE279162 41% + GSE233203 43% dominant composition shift (bulk="acquired", lineage/pseudobulk="pre-existing"); pure-epithelial EGFR (0% shift) exposes the orthogonal selection-vs-induction collapse. Added the **bulk-vs-sc app panel** ("why single-cell + lineage"). **Consolidated the static site to shareable/deployable:** thesis framing in the app, root `index.html` (redirect → `app/`), front-door root `README.md`, refreshed `app/README.md`; verified end-to-end serve (all routes 200, root→app redirect, `renderBulkVsSc` in the served page). Zero-build GitHub/Cloudflare Pages ready (repo root as static site) — **note: not yet a git repo**. Ledger + coverage grid updated. **Git repo initialized + pushed** — private `Sam-Wo/escape-atlas` (main, 104 files; 20G raw/interim + 615M venv excluded; `.gitattributes` LF-normalized). **Still open:** flip to public + enable Pages to go live (free Pages needs public; site = repo-root → `/app/`); patient-tumor analysis mode (deferred until a stronger ICB dataset); the multimodal melanoma-ICB showcase (PMID 38944836, off-GEO/paywalled — needs a human).
