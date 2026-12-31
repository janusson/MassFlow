# AGENTS.md: MassFlow

The one instruction file for coding agents in this repository. `CLAUDE.md` and `.github/copilot-instructions.md` only point here. Read a linked document when the task needs it, not by default.

## 0. Owner-approved product vision and completion boundary (2026-12-08)

**MassFlow is a local, chemically informed, information-theoretic MS/MS spectral library-search engine, with reproducible and inspectable analytical data.** It serves small-molecule tandem mass spectrometry: spectral library searching, comparison and reporting. It is not general metabolomics, autonomous identification or an open-ended research platform.

**Scientific language**

- Measurements, spectra, peak arrays and metadata are **data**. Calculated quantities are scores, matches, diagnostics, candidate rankings or results. Provenance is input, processing and execution history.
- Do not frame data or results as "evidence" for a predetermined conclusion. Keep observations, calculations, assumptions and chemical interpretations distinct. Verification evidence and test results remain legitimate terms. Do not mechanically rewrite historical records or public schema fields.
- Similarity is not chemical identity or identification probability. Do not imply calibrated FDR, universal instrument performance or confirmed structures. Preserve uncertainty, exclusions, ambiguity and missingness.

**Frozen 1.0 scope**

- Local, deterministic open-format MS/MS ingestion, processing, SQLite library management, exhaustive scoring within declared eligibility constraints, CSV results and reproducible provenance.
- Modified cosine is the intended default, subject to qualification; cosine stays as a supported baseline. Qualify weighted and unweighted spectral entropy as the advanced method. Keep identity and hybrid search semantics explicit; never silently broaden precursor eligibility.
- Compare greedy and optimal peak assignment with existing implementations; keep the simpler one unless the complexity is justified. Report attributable fragment matches, intensity coverage, mass errors and acquisition metadata; distinguish spectrum, ion and compound-level ranking where qualified. No arbitrary score fusion or unvalidated identification claims.
- Finish the existing convergence candidate and reconcile the actual documentation and packaging. Freeze a rights-cleared validation corpus and protocol, benchmark and independently review the exact candidate, and complete installed wheel/sdist, CLI tutorial, CI, reproducibility and manual release approval gates.
- Not 1.0 work: experimental ML, HNSW, networking, streaming, alternative storage, TUI expansion, vendor conversion, calibrated FDR, prospective mixture studies. No new algorithms, infrastructure, interfaces, dependencies or research tracks without explicit owner authorization.

**Definition of done, then stop**

One sequential integration candidate, not parallel feature PRs; preserve existing owner work and coordinate with active implementers. Fix demonstrated blockers; do not manufacture tasks, audits or optimization targets. Final independent review is tied to the exact candidate and limited to release-blocking defects and the frozen contract. 1.0 is complete with required tests, installed-artifact qualification, accepted benchmark results and limitations, accurate documentation and explicit owner release approval. After publication only owner-authorized maintenance or security fixes are in scope; start no 1.1 roadmap.

The alpha capability matrix and historical qualification records describe shipped behavior, not the 1.0 vision. Do not advertise entropy search or a changed default as implemented before qualification.

**Maintenance mode (owner directive, 2026-12-27)**

Active development has concluded. `main` is the sole permanent branch; use a short-lived branch only to isolate or verify a change, then merge and delete it. Future work is limited to demonstrated correctness defects, security issues, necessary compatibility changes and essential documentation corrections. No speculative scientific audits, feature expansion or architectural refactoring. The 1.0 gates above that are not met remain documented limitations and release gates; maintenance mode does not mark them complete or authorize a release.

## 1. Correctness and precision

- Code must be mathematically defensible. No placeholder data, mock algorithms or approximate heuristics in production paths. Cite a reference for a scientific claim; never invent numbers.
- m/z and intensity arrays are `float64`, never lower. Missing scientific values are `NaN`, never `0`. Retention-time names carry units (`retention_time_seconds`).
- PPM error is `|measured - theoretical| / theoretical × 1e6`.
- Check similarity scores against hand-computed values, as `tests/test_mathematical_proof.py` does.

## 2. Tests

Before a change is complete, this must pass with at least 80% coverage:

```bash
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v
```

- Every feature, fix or behavior change needs deterministic unit tests, boundary and failure-mode tests (`tests/test_scientific_boundaries.py`, `tests/test_scientific_failures.py`) and, where matching is affected, physics tests (`tests/test_precursor_physics.py`).
- Never mock physical chemistry: use real `pyteomics` calculations and the real 5 ppm validators in `models.py` and `cheminformatics.py`. Standard molecules: caffeine `C8H10N4O2`, aspirin `C9H8O4`, benzene `C6H6`, hexachlorobenzene `C6Cl6`.
- Tests needing RDKit skip when it is absent. Where a formula fallback exists, test both a SMILES variant and a formula variant.
- Never regenerate the golden scientific fixtures to make a failure pass; see `CONTRIBUTING.md`.

### 2.5 Pytest markers

`core` marks the stable v0.1 contract (`cosine`, `modified_cosine`, CSV export, SQLite workflows). Never put it on experimental features. The other markers are in `CONTRIBUTING.md`.

## 3. Dependencies

- Add no required core dependency for an optional feature. MassFlow declares RDKit only in the `chem` extra, although the locked `matchms` brings it in transitively ([core installation contract](docs/getting-started/installation.md#core-installation-contract)). `ml` covers torch, spec2vec, ms2deepscore and gensim; `watch` covers watchfiles.
- Guard every optional import with `try/except ImportError`, a `_HAS_<NAME>` flag and an info log naming the extra, as `src/MassFlow/cheminformatics.py` does. Never import RDKit unguarded at module level.
- Every guarded path needs a working fallback: log at debug level, return `None`, `[]` or skip the check, and never raise `ImportError` or `AttributeError`. Without RDKit, mass validation falls back to `pyteomics` formulas. Without ML packages, classical scoring stays available.

## 4. Code style

- Complete type hints on all functions and Pydantic fields; `from __future__ import annotations` in every module.
- No Python loops over spectral arrays in performance-sensitive paths: use NumPy, and Polars for metadata tables. If a loop is unavoidable, document why.
- Explicit names (`precursor_mz`, `matched_peak_count`), not `rt` or `mz_val`; only domain-standard abbreviations. One function does one thing.
- NumPy-style docstrings with `Parameters`, `Returns` and a short `Examples` on public functions; a one-line summary on private helpers.

## 5. Scientific and data integrity

- The in-memory spectrum is `matchms.Spectrum`. Never strip `precursor_mz`, `retention_time` (seconds), `adduct` or `compound_name`. The object is mutable: document any in-place change and prefer functional transformations.

### 5.2 5 ppm rule and candidate search window

- The 5 ppm tolerance is fixed and not configurable for **chemical metadata consistency**: declared precursor m/z against the adduct m/z from the formula, and declared exact mass against the formula mass. It is enforced in `SpectrumMetadata.validate_precursor_mass_logic()` and `MolecularStructure.validate_and_compute_mass()` in `models.py`. It is not a universal instrument tolerance.
- Adducts are registered in `cheminformatics.py:compute_adduct_offset()`. An unknown adduct or a deviation above 5 ppm correctly sets `is_physically_valid = False`.
- The **candidate window** is separate: `similarity.ms1_tolerance` (default 0.02 Da; `resolution_ppm` overrides it when set) covers instrument tolerance when pairing queries with references.

### 5.3 Isotopic envelopes

Compute them with `pyteomics.mass.isotopologues`. For highly halogenated molecules the most abundant isotopologue is often not M; check that the base peak shifts correctly.

### 5.4 Formats

- Inputs: mzML, mzXML, MGF, MSP, SQLite. Vendor raw formats (`.raw`, `.d`, `.wiff`, `.lcd`, `.t2d`, `.baf`) are rejected; add no internal conversion.
- Stable output: CSV with YAML provenance. `mztab` is experimental and non-conformant, not mzTab-M. FBMN `consensus_spectra.mgf` is **not implemented**; never describe it as shipped.

## 6. Architecture boundaries

### 6.1 Stable and experimental

- **Stable, must not regress:** `cosine`, `modified_cosine`, `massflow annotate`, `massflow db`, CSV export, SQLite libraries. All `core` tests pass.
- **Experimental, frozen outside the 1.0 scope:** `spec2vec`, `ms2deepscore`, HNSW, `consensus`, `cascade`, GraphML networking, terminal browser. They must not break stable paths. Shipped status: [`docs/CAPABILITY_MATRIX.md`](docs/CAPABILITY_MATRIX.md).

### 6.2 Modules

- `database.py` holds all raw SQL and schema changes, with migration notes at its top. `io.py` holds all file I/O. `config.py` holds configuration as Pydantic models: no hardcoded paths or magic numbers. `workflow.py` orchestrates; modules do not call each other's internals. Details: [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md).

### 6.3 Multiprocessing

The parent prepares the reference store once. Only the compact `LibrarySpec` crosses the process boundary, never spectral arrays or a full library. Workers stream bounded reference chunks. Decoys are deterministic per chunk, and candidate and confidence aggregation must stay chunk-invariant. Module-level state is copied into every worker.

## 7. Commands

```bash
uv python pin 3.13 && uv sync        # --all-extras adds experimental backends
uv run pytest tests/test_workflow.py -v
uv run pytest -m core -v
uv run ruff check .
uv run mypy .
pre-commit run --all-files
uv run massflow init --output test_config.yaml
uv run massflow annotate --config massflow_config.yaml
uv run massflow db build --input <library> --output <out.db> --config <cfg> --category library
uv run massflow db inspect <out.db>
uv run massflow db merge --inputs <a.db> --inputs <b.db> --output merged.db
```

## 8. Working rules

- One canonical checkout. Add a worktree only when a task needs one, and remove it when the task ends. One implementation owner per task and one branch per coherent change. Clean up a completed branch promptly once its merge is approved and done.
- Start a new conversation per task. Read the files the task names and filter long logs instead of loading them whole.
- GitHub is the authoritative record. Check open issues, PRs and recent commits before starting. Executable behavior and passing tests outrank prose; when docs, tests and code disagree, report it instead of guessing.
- Preserve uncommitted user work and keep it distinct from yours. Prefer small, tested changes. Remove your own scratch files.

**Never without explicit owner instruction:** merge or close PRs or issues; publish packages, release artifacts or deploy; create or push release tags; rewrite published history, reset shared branches or force-push; discard uncommitted changes; delete stashes, backups, recovery branches, tags or remote branches with uncertain or unique work; contact external people or call external services; spend money or change cloud infrastructure.

## Local-first qualification and CI

- Run the documented local tests and checks before integration; hosted CI mirrors them and does not replace local verification.
- Qualification evidence must be tied to the exact candidate commit and the relevant dependency/build versions. Report local verification as local; a missing, skipped or incomplete run is not a pass.
- This is a public repository: eligible free automatic GitHub Actions CI on standard hosted runners is retained for push and pull requests. Do not add paid or larger runners.
- The GitHub Actions additional spending budget is $0. Do not enable paid features or dispatch hosted workflows without explicit owner authorization.
- The automatic `ci.yml` and `docs.yml` workflows remain enabled. `docs.yml` is a production documentation deployment and keeps `cancel-in-progress: false`; `release.yml` remains manual (`workflow_dispatch`) with `cancel-in-progress: false` and its tag, version, evidence and environment safeguards.
- Manual release qualification dispatch: `gh workflow run release.yml --repo janusson/MassFlow --ref main -f action=qualify -f candidate_sha=<40-char-sha> -f version=<version> -f evidence_url=<https-url-or-docs-path>`.
- Workflows keep `concurrency` configured. Build, test and check workflows cancel superseded runs (`cancel-in-progress: true`); release, publish and production-deploy workflows keep `cancel-in-progress: false` and their existing serialization and approval safeguards.
- Never weaken tests, tolerances, scientific-validation requirements, branch protections, rulesets or release safeguards to reduce CI usage.
