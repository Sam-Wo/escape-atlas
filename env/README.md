# ESCAPE environment (`env/`)

Reproducible Python environment for the **offline, homelab-only** ESCAPE pipeline.
Reproducibility is part of the deliverable — the pinned `uv.lock` is the source of truth.

## Tooling: `uv`

We use [`uv`](https://docs.astral.sh/uv/) (not conda). Rationale:

- The whole stack (`scanpy`, `scvi-tools`, `harmonypy`, `decoupler`, `pertpy`,
  `squidpy`, `pyarrow`) is PyPI-resolvable — no conda-only dependencies.
- `uv` produces a fast, fully hash-pinned, deterministic `uv.lock`.
- `uv` manages its own interpreter, so the env pins **Python 3.11** (the stable
  target for this scientific stack) regardless of the machine's system Python.

## Target platform

`pyproject.toml` restricts the resolution to **Linux** (`tool.uv.environments`).
That is deliberate: the heavy compute (scVI / totalVI / GPU) runs on the Linux
homelab, and `jax`/`jaxlib` do not resolve cleanly on Windows. The lock is
therefore authoritative for the homelab. This repo's host machine (Windows) is
dev-only and installs just a light subset (see below).

## Install (on the Linux homelab)

```bash
cd env
uv sync            # creates .venv from the pinned uv.lock
uv run python -c "import scanpy, anndata, scvi, squidpy, pertpy, decoupler, pyarrow; print('env OK')"
```

To regenerate the lock after editing `pyproject.toml`:

```bash
cd env && uv lock
```

## Notes on specific dependencies

- **Differential abundance:** Milo and scCODA are used via **`pertpy`** reimplementations
  (numpyro/jax-backed). We deliberately avoid the standalone `sccoda` package because it
  still pulls TensorFlow, which would collide with the torch+jax stack.
- **`scvi-tools`** pulls `torch` + `jax`. On Linux, the default PyPI `torch` wheel is
  CUDA-enabled. If the homelab needs a specific CUDA version, point `torch` at the
  PyTorch index in `pyproject.toml` before locking.
- **GPU is optional** for development but expected for the full integration runs.

## Phase 0 verification status of this env

- `uv.lock` is generated and resolves for the Linux target.
- A full `uv sync` of the GPU stack is a **homelab (Linux)** step and was not run on the
  Windows dev host. On the dev host, only a light core subset (`pyarrow`, `pyyaml`) was
  installed to confirm the toolchain. See the Phase 0 report.
