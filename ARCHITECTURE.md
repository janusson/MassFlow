# Architecture map for incoming agents

This dated map describes the checked-out `ffef50b` working tree audited 2026-11-10; it supplements the existing published [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), which contains known worker-flow drift. Confirm behavior in code before changing contracts.

## Main annotation path

```mermaid
flowchart TD
    A[CLI: massflow annotate] --> B[YAML and MassFlowConfig]
    B --> C[Preflight inputs and engines]
    C --> D[Prepare or reuse reference store]
    D --> E[Discover input files]
    E --> F[Load and process query spectra]
    F --> G[Search reference chunks and decoys]
    G --> H[Per-file query-level calibration and filtering]
    H --> I[CSV or mzTab-M and YAML provenance]
    F --> J[Explicit per-file failure report]
    G --> J
```

`src/MassFlow/cli.py` dispatches; `config.py` validates settings; `workflow.py` handles preflight, library preparation, discovery, per-file execution and result outcomes. Multiple files may use process workers; they open the prepared library store rather than relying on a parent-only shared-memory library. `io.py` handles loaders and exporters; `processing.py` and `models.py` perform normalization and conditional chemical integrity checks. `similarity.py` iterates reference chunks, generates/searches decoys and calibrates. `library.py` prepares or opens stores; `database.py` owns SQLite SQL/schema; `storage.py` and `zarr_store.py` provide backend interfaces. File failures are explicit and cause a nonzero CLI exit; degradation can still exit successfully and must be checked in reports.

Reference chunking does not guarantee bounded total memory: query files are materialized, scoring matrices depend on query and chunk sizes, and hits accumulate. Experimental routing can materialize the entire reference library. Prebuilt stores are opened directly, so their processing/integrity depends on their creation history. Freshness checks use source metadata, processing fingerprint and backend, not a full content hash.

## Confidence and physical checks

Calibration aggregates per-query best target and best decoy scores; the implementation does not select only one target-or-decoy winner per query before aggregate threshold estimation. Query-best q-values are attached to candidate rows, not independently calibrated per candidate. A missing competitive decoy null produces an explicitly uncalibrated fallback, not evidence of controlled FDR. Thresholding, pooled engines and null assumptions need independent validation. The 5 ppm integrity check needs sufficient chemical and ion context; missing context, optional chemistry tooling, and already prepared stores limit coverage. A spectrum that passes through is not necessarily verified.

## Integrations and dependency boundaries

- `matchms.Spectrum` and NumPy float64 arrays carry scientific data; Pydantic validates configuration; pyteomics and related readers handle open formats.
- SQLite is the default library backend; Zarr/hybrid are additional paths with different operational/atomicity tradeoffs. `massflow db` supports build, inspect and merge; build lineage and report sidecars support reproducibility.
- `convert.py` wraps external ProteoWizard `msconvert`, not a bundled vendor parser.
- Experimental `similarity.py` engines, `hnsw.py`, `ml_client.py`, `protocols.py`, and `examples/massflow-ml-satellite/` implement optional local/remote ML and retrieval; optional extras are in `pyproject.toml`.
- `streaming/`, protobuf definitions in `protos/`, generated stubs, `tui/`, and watch mode are separate experimental surfaces. Remote deployment requires explicit security design; non-loopback plaintext is refused by default unless deliberately permitted.

## Build, quality and release

Hatch builds the package defined by `pyproject.toml`; `uv.lock` pins the repository environment. `.github/workflows/ci.yml` runs locked checks, Linux/macOS test jobs, scientific/optional selections and a core smoke job. Default pytest excludes marked benchmark, slow and optional tests; inspect actual collection rather than assuming directory-wide marks work. `.github/workflows/docs.yml` builds/deploys docs on main; `.github/workflows/release.yml` builds and uploads artifacts on tags independently of an explicit in-workflow CI dependency. External branch/release protections are unknown. See [START_HERE.md](START_HERE.md) for commands and [PROJECT_STATE.md](PROJECT_STATE.md) for caveats.
