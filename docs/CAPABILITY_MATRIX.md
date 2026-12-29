# MassFlow Product Contract & Capability Matrix

> **STATUS: AUTHORITATIVE — single source of truth for what MassFlow is, what it ships, and what it must not be mistaken for.**
>
> This document is the result of a full repository reconciliation audit (2026-08-25).
> Where this document conflicts with `README.md`, `ARCHITECTURE.md`, `AGENTS.md`,
> `.github/copilot-instructions.md`, `docs/index.md`, `docs/CHANGELOG.md`, or the
> external research specification, **this document governs** until those files are
> updated to match it.

---

## 1. Authoritative product scope (the contract)

**MassFlow is a local, chemically informed, information-theoretic MS/MS spectral library-search engine, with reproducible and inspectable analytical data.**

MassFlow is specifically for small-molecule tandem mass spectrometry. The owner-approved 1.0 direction (2026-12-08) is modified cosine as intended default subject to qualification (the owner confirmed modified cosine as the default on 2026-12-16, with hybrid as its default search domain), cosine as baseline, and weighted/unweighted spectral entropy similarity, with explicit identity/hybrid search semantics and inspectable analytical results. See [AGENTS.md on GitHub](https://github.com/janusson/MassFlow/blob/main/AGENTS.md#0-owner-approved-product-vision-and-completion-boundary-2026-12-08) for the completion boundary. This direction supersedes older future-feature plans; the capability tables describe the current alpha unless explicitly qualified otherwise. The 1.0 convergence candidate additions are listed separately in §2.1a and are not published-release claims until review and approval.

The current alpha ingests open-format spectra, applies transparent processing, ranks local-library candidates with classical similarity scores, and exports source-linked tabular data. Numerical target/decoy estimates are explicitly uncalibrated; this software does not establish chemical identity or controlled FDR.

The proposed supported candidate-release surface (subject to the evidence gates below):

| Surface | Detail |
| --- | --- |
| CLI commands | `massflow init`, `annotate`, `db build`, `db inspect`, `db merge` |
| Configuration | YAML → `MassFlowConfig` (`project`, `input`, `processing`, `similarity`, `export`) |
| Ingestion | `mzML`, `mzXML`, `MGF`, `MSP`, MassFlow SQLite (`.db`/`.sqlite`); vendor raw formats rejected with `UnsupportedVendorFormatError` |
| Processing | `matchms`-based metadata cleaning, RT extraction, intensity/m/z filters, top-N reduction, normalization |
| Similarity | `cosine`, `modified_cosine` (always available); 1.0 candidate adds weighted/unweighted `spectral_entropy` and explicit `search_domain: identity|hybrid` |
| Confidence | Pooled per-query target/decoy numerical diagnostics with explicit estimated_uncalibrated/unavailable/invalid states; no calibrated-FDR claim (see the [confidence contract](user-guide/confidence-semantics.md)) |
| Storage | SQLite libraries (`massflow db build/inspect/merge`) with persisted build lineage; Zarr/hybrid and migration utilities are experimental |
| Exports | Per-input CSV tables (stable) and experimental mzTab-shaped tables, with YAML provenance and source-record metadata. The `mztab` format is not mzTab-M standards-conformant; its stable conformance claim is withdrawn. The 1.0 candidate adds query and reference acquisition metadata (`query_metadata`/`reference_metadata`), bounded verified `peak_assignments` and `search_semantics` provenance |
| Metadata checks | Recognized declared adduct/charge pairs must agree in signed charge; fixed 5 ppm precursor checks require structural and precursor context. These checks do not confirm identity or establish universal instrument/adduct validity |
| Python API | `MassFlow.config`, `io`, `processing`, `similarity`, `database`, `storage`, `zarr_store`, `workflow`, `models`, `cheminformatics`, `protocols`, `ml_client` |

**Excluded from the proposed 1.0 support promise:**

- Peptide/proteomics search of any kind (see §6).
- TIIP indexing, O(1) peptide retrieval, BIN/BEST consensus spectra (see §6).
- The synthetic tutorial generator is a source-checkout-only repository script; the unsupported `massflow tutorial` CLI command has been removed and is not part of the installed wheel/sdist support promise.
- SIRIUS / MS-GF+ / MaRaCluster / FragPipe interoperability (see §6).
- FBMN export, GraphML molecular networking, `massflow visualize` — **not
  implemented**. `docs/index.md` now marks them "not shipped" / "Planned" and
  `docs/user-guide/results.md` / `annotation.md` carry explicit warnings (§4.4).
- ML engines (`spec2vec`, `ms2deepscore`), meta-engines (`consensus`, `cascade`),
  routing, streaming, TUI, HNSW, and `watch` — all **experimental**, not part of
  the support promise (§4.2).

---

## 2. Capability matrix

Status legend: **✅ Stable** (implemented and tested within the supported candidate scope) ·
**🧪 Experimental** (implemented and tested, outside the support promise) ·
**🟡 Partial** (implemented for a subset of the documented surface) ·
**📕 Missing** (documented somewhere in-repo, no code) · **📋 Planned** (roadmap/research only).

### 2.1 Implemented and tested — stable core (✅)

| Capability | Where | Test evidence |
| --- | --- | --- |
| `massflow annotate` config-driven pipeline | `cli.py`, `workflow.py` (`FileExecutionResult` per-file failure model) | `test_workflow.py`, `test_cli.py`, `test_end_to_end_mvp.py`, `test_pipeline_integrity.py`, `test_annotation_coverage.py`, `test_failure_model.py` |
| Pre-flight validation: `annotate`/`db build`/`db merge` fail fast with actionable errors before any library-store build or search (missing files, vendor raw / unsupported inputs, similarity engines whose optional extras are absent; plain-English `fix:` hints at the CLI; optional-extras degradations warned up-front) | `workflow.py` (`preflight_annotation_run`, `optional_extra_warnings`), `cli.py`, `io.py` (`is_vendor_raw`/`is_loadable_spectral_input`/`is_store_input`), `tui/diagnostics.py` | `test_preflight.py`, `test_cli_db.py`, `test_cli.py`, `test_failure_model.py`, `test_tui_diagnostics.py` |
| `massflow init` (the synthetic tutorial generator is a source-checkout-only script, not a CLI command) | `cli.py`, `scripts/generate_tutorial_data.py` | `test_cli.py` |
| YAML config schema + validation with line numbers | `config.py` | `test_config.py`, `test_core_edge_cases.py` |
| mzML / mzXML / MGF / MSP ingestion; vendor rejection; quarantine log | `io.py` | `test_io.py`, `test_io_validation_layer.py`, `test_validation_scenarios.py` |
| `matchms` processing pipeline | `processing.py` | `test_processing.py` |
| `cosine`, `modified_cosine` scoring | `similarity.py` | `test_mathematical_proof.py`, `test_similarity.py`, `test_ms1_prefilter.py` |
| MS1 prefilter (Da and ppm modes) | `similarity.py` | `test_ms1_prefilter.py` |
| Precursor-preserving synthetic decoys + uncalibrated pooled query-maxima diagnostics + diagnostic p-values | `similarity.py` (`generate_decoys`, `calculate_fdr`, `calibrate_query_level_fdr`), `workflow.py` | `test_decoy_generation.py`, `test_fdr.py`, `test_fdr_statistics.py` (contract tests) |
| SQLite library build / inspect / merge (incl. lineage: `db inspect` reports build history, processing parameters & target-decoy configuration; annotation sidecars link to the exact build row) | `database.py`, `cli.py`, `library.py`, `workflow.py` | `test_database.py`, `test_cli_db.py`, `test_db_lineage.py` |
| CSV, experimental mzTab-shaped, YAML report, MSP/MGF export | `io.py`, `workflow.py` | `test_io.py`, `test_workflow.py`, `test_cli.py` |
| 5 ppm precursor validation + isotopic envelopes (model layer and annotate-path gate) | `models.py`, `cheminformatics.py`, `processing.py` (`physical_integrity_reason`, `process_spectra[_batch]` gate), `library.py` (`prepare_library` strict raw-library abort), `workflow.py` | `test_precursor_physics.py`, `test_scientific_boundaries.py`, `test_cheminformatics.py`, `test_isotopic_distribution.py`, `test_adduct_validation.py`, `test_adduct_registry.py`, `test_physics_gate.py` |

### 2.1a 1.0 convergence candidate additions (merged baseline, not yet published)

These rows are implemented and tested in the consolidated baseline merged via
PR #168 to `main` at `cd1bbc81cfedfcd39a4da714faf499f6c8004303`; current `main`
is `e751a1e35bddc1240f25fa2f00c671ebe97ad85f` (2026-12-24; package still
`0.1.0a1`; no publication). The historical preparation candidate was
`release/1.0-convergence` PR #163 at code head `65a06a7`. They are not part of
a published release and remain subject to the frozen 1.0 gates in
[`docs/release/1.0-preparation.md`](release/1.0-preparation.md): independent
review, accepted benchmark results/limitations and explicit owner approval.

| Capability | Where | Test evidence |
| --- | --- | --- |
| Weighted and unweighted `spectral_entropy` similarity (Li et al. 2021), float64, explicit noise threshold, deterministic maximum-cardinality one-to-one matching, undefined-pair accounting | `spectral_entropy.py`, `similarity.py`, `config.py` | `test_spectral_entropy.py`, `test_entropy_similarity_engine.py`, `test_entropy_workflow.py` |
| Explicit `search_domain` (`identity`/`hybrid`) with legacy compatibility policy; exhaustive scoring of the declared domain; experimental Numba prefilter skipped when a domain is stated | `config.py`, `similarity.py` | `test_entropy_similarity_engine.py`, `test_ms1_prefilter.py` |
| Bounded, verified `peak_assignments` for retained results; explicit unavailable/not-generated states; score and matched-peak reproduction | `peak_assignment.py`, `similarity.py`, `spectral_entropy.py` | `test_peak_assignment.py`, `test_entropy_similarity_engine.py`, `test_entropy_workflow.py` |
| Effective search semantics and entropy parameters in run and per-file provenance | `workflow.py`, `config.py` | `test_entropy_workflow.py`, `test_provenance.py` |

### 2.2 Implemented and tested — experimental (🧪)

| Capability | Where | Notes |
| --- | --- | --- |
| Numba peak/neutral-loss prefilter for `modified_cosine` | `acceleration.py` | Experimental, opt-in (`enable_numba_prefilter: false` by default); full scoring is the supported default. No general candidate-recall guarantee |
| HNSW two-channel candidate index (`[binned m/z, binned neutral losses]`) | `hnsw.py` | Requires `[hnsw]` extra (`hnswlib`); opt-in via `hnsw_enabled` (default **false**). Float32 conversion is isolated at the hnswlib boundary with cache keying by exact vectors; measured recall on the frozen MassBank diagnostic cohort at production defaults is incomplete (cosine micro 0.955 / top-1 0.945; modified cosine micro 0.360 / top-1 0.620). No recall guarantee; exact rescoring applies only to retrieved candidates; issue #130 is suspended pending an owner-accepted recall criterion and scope. See [HNSW docs](api/hnsw.md) |
| `cascade` meta-engine (HNSW → prefilter → exact rescoring) | `similarity.py` | Experimental; `[ml]`-free classical stages work, full mode needs extras |
| `consensus` meta-engine | `similarity.py` | Experimental; classical sub-engines always available |
| `spec2vec`, `ms2deepscore` (local) | `similarity.py` | Not usable with the locked dependencies: `spec2vec` 0.9.1 fails to import with `matchms` 0.33.1, so both engines refuse to run even with the `[ml]` extra installed |
| Remote ML boundary (REST/gRPC + circuit breaker) | `ml_client.py`, `protocols.py`, `protos/massflow/v1/ml.proto` | Works without heavy deps; satellite reference server in `examples/massflow-ml-satellite/` |
| ML routing of "easy"/"hard" spectra | `similarity.py` (`MLRouter`), `workflow.py` | Opt-in via `enable_routing` (default **false**); triage flags stored by `database.py` |
| Hybrid SQLite+Zarr storage + standalone Zarr backend | `storage.py`, `zarr_store.py`, `database.py` | `input.storage_backend: sqlite|zarr|hybrid` (default **sqlite**); migrations `scripts/migrations/0001_*.py`, `0002_*.py` |
| gRPC streaming server (`stream-server`; `serve` deprecated alias) | `streaming/` | `StreamSpectra` + `GetStatus`; bounded queue with high-water-mark shedding |
| TUI (`massflow tui`) | `tui/` | Requires `[tui]` extra |
| `massflow watch` | `cli.py` | Requires `[watch]` extra |
| `massflow convert` (ProteoWizard `msconvert` wrapper) | `convert.py`, `cli.py` | External binary required; see contradiction C-6 |

### 2.3 Partially implemented (🟡)

| Capability | Reality | Gap |
| --- | --- | --- |
| `@pytest.mark.core` stable-contract gate | Marker defined in `pyproject.toml` and described in `AGENTS.md` | Applied across stable scoring, processing, export and SQLite tests; `pytest -m core` is a subset, not a substitute for the full coverage gate |
| Triage bitmask flags | `database.py` computes and stores `triage_flags` JSON on insert; consumed by `MLRouter` thresholds | Only meaningful with `enable_routing: true` (default false); no standalone user surface |

> **D-8 executed (2026-09-06):** the 5 ppm scientific-validation row that previously
> lived here was promoted to ✅ §2.1 — the classical `annotate`/`db build` paths now
> enforce `SpectrumMetadata`/`MolecularStructure` on every spectrum with a declared
> structural claim (formula/SMILES/InChI). See §4 C-11 and the new
> `test_physics_gate.py`.

### 2.4 Documented but missing (📕)

> **Status 2026-12:** the documentation side of every row below has been
> corrected. What remains is the implementation gap: these capabilities are
> still absent from `src/`, and the pages that used to claim them now say so
> explicitly. Re-check the "Claimed in" column before trusting it.

| Capability | Originally claimed in | Reality |
| --- | --- | --- |
| FBMN export (`consensus_spectra.mgf` + CSV pair) | `AGENTS.md` §5.4, `docs/index.md`, `docs/user-guide/results.md`, `.github/copilot-instructions.md` | **No code anywhere in `src/`**. Docs now warn "not shipped" (`docs/index.md:35`, `docs/user-guide/results.md:5,27`) and `AGENTS.md` §5.4 says not implemented. Export surface is CSV plus an experimental, non-conformant mzTab-shaped table only |
| GraphML molecular networking + `massflow visualize` + `viz` extra | `docs/user-guide/annotation.md` (§Network Visualization), `docs/index.md`, `AGENTS.md` §6.1 | **No `visualize` command in `cli.py`, no graphml code in `src/`, no `viz` extra in `pyproject.toml`**. `docs/index.md:42` now says "Planned"; `docs/user-guide/annotation.md:130` carries a "Not implemented" warning |
| LSP language server | `docs/index.md` | Removed; `docs/api/server.md` documents the removal and `docs/index.md:43` now says "Removed". No live claim remains |
| `core`-marked stable test suite as the CI gate | `AGENTS.md` §2.5/§6.1 | Core selection is implemented across stable paths; full coverage and scientific groups remain separate gates |

### 2.5 Planned only (📋)

| Item | Status |
| --- | --- |
| Generative spectral augmentation (ML) | `docs/post-v0.1-roadmap.md` — research only |
| Differentiable physics-informed neural networks (PINNs) | `docs/post-v0.1-roadmap.md` — research only |
| Satellite repo split (`massflow-ml`), Zarr storage, gRPC streaming | **Roadmap items already implemented in-tree** — roadmap is stale, not planned |
| TIIP peptide indexing, O(1) peptide retrieval, BIN/BEST consensus, SIRIUS/MS-GF+/MaRaCluster interop, proteomics peptide search | External research specification only — **not implemented, not planned for v0.x** (§6) |

---

## 3. Test ↔ contract mapping

The stable contract is covered by these test files (they must keep passing on every
change; they are the executable form of §1):

- `test_workflow.py`, `test_cli.py`, `test_cli_db.py`, `test_config.py`, `test_physics_gate.py`, `test_db_lineage.py`
- `test_io.py`, `test_io_validation_layer.py`, `test_validation_scenarios.py`
- `test_processing.py`, `test_similarity.py`, `test_mathematical_proof.py`,
  `test_ms1_prefilter.py`, `test_decoy_generation.py`, `test_fdr.py`
- `test_spectral_entropy.py`, `test_entropy_similarity_engine.py`,
  `test_entropy_workflow.py`, `test_peak_assignment.py` (1.0 candidate
  scientific/reporting contract; see §2.1a)
- `test_database.py`, `test_precursor_physics.py`, `test_cheminformatics.py`,
  `test_isotopic_distribution.py`, `test_adduct_validation.py`,
  `test_adduct_registry.py`
- `test_end_to_end_mvp.py`, `test_pipeline_integrity.py`, `test_annotation_coverage.py`

Experimental/optional surfaces are covered by: `test_ml_boundary.py`,
`test_ml_guards.py`, `test_acceleration.py`, `test_hnsw_recall.py`, `test_streaming.py`,
`test_tui_*.py`, `test_zarr_hybrid.py`, `test_zarr_store.py`, `test_migrations.py`,
`test_convert.py`. These may evolve without expanding the v0.1 support promise.

**Known gap:** the `core` pytest marker should be applied to the stable test set
above so `uv run pytest -m core` runs exactly the contract. This is a test-only
change, deliberately deferred (no refactoring in this audit).

---

## 4. Contradiction log (as of 2026-08-25)

Each row: the conflicting claims, where they live, the verified reality, and the
resolution this document mandates. Rows marked **✓ resolved** were acted on by
the complexity-audit pass (2026-08-25); the others remain open until the
referenced files are updated.

| # | Conflict | Sources | Verified reality | Resolution |
| --- | --- | --- | --- | --- |
| C-1 | **Version identity**: docs reference a "v0.2-era Orchestrator API" and a "v1.0 engine lockdown"; package is 0.1.0a1 | `docs/ARCHITECTURE.md` §Data models; `docs/api/consensus.md`; `docs/api/server.md` vs `pyproject.toml` (`version = "0.1.0a1"`), `src/MassFlow/__init__.py` (`"0.1.0a1"`), `docs/CHANGELOG.md` (`[0.1.0a1] - 2026-11-17`) | v0.2-era modules (`MassFlow.consensus`, `MassFlow.server`) were removed at some point, but **no v1.0 (or 0.2.0) release exists** | **✓ resolved** — ghost-version references rewritten in `docs/ARCHITECTURE.md`, `docs/api/consensus.md`, `docs/api/server.md`, `docs/index.md`, and `docs/user-guide/validation.md`; the removed modules are now described without version qualifiers against the shipped v0.1 baseline. Forward-looking "v0.2 schema bump" mentions in `docs/COMPLEXITY_AUDIT.md` remain as deferred plans (R-1) |
| C-2 | `consensus`/`cascade` labeled **Stable** vs **Experimental** | `README.md` (Similarity engines table) vs `ARCHITECTURE.md`, `AGENTS.md` §6.1, `docs/index.md` | Meta-engines are implemented, tested, but outside the support promise (they degrade to classical when `[ml]` is absent) | **✓ resolved** — README engines table now marks cascade/consensus/spec2vec/ms2deepscore Experimental; the CLI and workflow flag experimental surfaces at run start |
| C-3 | HNSW presented as a **core engineering pillar** vs an **experimental pre-stage**; sample config enables it (`hnsw_enabled: true`) vs default `false` | `README.md` (§Performance architecture) vs `config.py` (default), `ARCHITECTURE.md`, `AGENTS.md` | HNSW requires the `[hnsw]` extra and is only used by the experimental `cascade` engine; default config leaves it off | **✓ resolved** — README pillars reframed as experimental/optional; pipeline-diagram note added; `hnsw_enabled` remains default-false and cascade-only |
| C-4 | **FBMN export claimed stable**; no implementation | `AGENTS.md` §5.4, `docs/index.md`, `docs/user-guide/results.md`, `.github/copilot-instructions.md` | Zero FBMN/`consensus_spectra` code in `src/` | **Missing, not stable.** Documentation corrected: `AGENTS.md` §5.4, `docs/index.md:35`, `docs/user-guide/results.md:5,27` and `.github/copilot-instructions.md` all state it is not shipped. Implementation remains open (D-3) |
| C-5 | **GraphML networking + `visualize` documented**; no implementation, no `viz` extra | `docs/user-guide/annotation.md`, `docs/index.md`, `AGENTS.md` §6.1 | No `visualize` command, no graphml code, no `viz` extra in `pyproject.toml` | **Missing.** Documentation corrected: `docs/index.md:42` says "Planned", `docs/user-guide/annotation.md:130` carries a "Not implemented" warning. Implementation remains open (D-3) |
| C-6 | **Vendor conversion**: "intentionally does not perform vendor raw conversion internally" / "Do not add internal conversion logic" vs shipped `massflow convert` command (and `docs/index.md` calling it Stable) | `docs/ARCHITECTURE.md` §Unsupported formats; `AGENTS.md` §5.4 vs `cli.py`, `convert.py`, `docs/user-guide/annotation.md` | `convert.py` shells out to the **external** ProteoWizard `msconvert` binary; no in-house conversion code. The annotate pipeline itself still rejects vendor formats | The **annotate path** rejects vendor formats; `convert` is an optional external-tool wrapper. Classified **experimental** (§2.2) until the docs decide otherwise (open decision D-5) |
| C-7 | `massflow watch` labeled **Stable** vs experimental | `docs/index.md` vs `AGENTS.md` §6.1, `pyproject.toml` (`[watch]` extra) | Implemented, requires `watchfiles`, long-running interactive loop, not covered by the v0.1 support promise | **✓ resolved** — `docs/index.md` row now Experimental; CLI help marks it EXPERIMENTAL |
| C-8 | **Duplicate architecture sources of truth**: byte-identical `ARCHITECTURE.md` at repo root and `docs/ARCHITECTURE.md`; different files point at each | `ARCHITECTURE.md` (root), `docs/ARCHITECTURE.md`, `README.md`, `AGENTS.md`, `.github/copilot-instructions.md`, `mkdocs.yml` | Root copy is an exact byte-identical duplicate (diff: empty) of `docs/ARCHITECTURE.md`; mkdocs serves only `docs/ARCHITECTURE.md` | **✓ resolved (D-2 executed)** — root duplicate deleted; `docs.yml` copy step removed; AGENTS/CONTRIBUTING repointed at `docs/ARCHITECTURE.md`; `docs/ARCHITECTURE.md` is a superset of the deleted copy |
| C-9 | `zarr` is both a **core dependency and an optional extra**; README instructs `uv sync --extra zarr` | `pyproject.toml` (`zarr>=3.2.1` in `dependencies` **and** `[zarr]` extra), `README.md` §Installation | Zarr is always installed | **✓ resolved (D-6 executed)** — `[zarr]` extra removed from `pyproject.toml`; README + installation docs updated |
| C-10 | **`core` marker gate documented but unapplied** | `AGENTS.md` §2.5/§6.1, `pyproject.toml` vs test suite | Stable scoring, export, annotation, and SQLite workflows now carry `@pytest.mark.core` | **✓ resolved** — stable contract coverage is selected by `uv run pytest -m core`; the full suite and `-m scientific` remain separate gates |
| C-11 | **5 ppm "built-in strict physical integrity checks"** (Stable) vs enforcement surface | `docs/index.md`, `docs/ARCHITECTURE.md` §Scientific Data Integrity vs `models.py`, `workflow.py`, `streaming/engine.py` | Validators are real and tested, but only enforced as a gate in the **streaming** path; the classical annotate path does not construct `SpectrumMetadata` | **✓ resolved (D-8 executed 2026-09-06)** — the classical `annotate`/`db build` paths now run the models through a processing gate (`processing.physical_integrity_reason`) on every spectrum with a declared structural claim (formula/SMILES/InChI): query rejections are counted per file with human-readable reasons, raw reference-library violations abort `annotate` with `PhysicalIntegrityError` (never a silently shrunk FDR pool), `db build` quarantines them, and spectra without structural claims are exempt. Docs (`docs/index.md`, `docs/ARCHITECTURE.md`, `docs/user-guide/validation.md`, `docs/user-guide/data-requirements.md`, `docs/user-guide/annotation.md`) updated to the enforced behavior; tests in `tests/test_physics_gate.py` |
| C-12 | **Roadmap lists as future work what is already implemented** | `docs/post-v0.1-roadmap.md` (§1 satellite repo, §2 Zarr, §3 gRPC streaming) | All three exist in-tree (`ml_client.py` + `examples/massflow-ml-satellite/`, `zarr_store.py`, `streaming/`) | Roadmap is stale; remaining items are only §4 (generative augmentation, PINNs) |
| C-13 | `docs/index.md` lists **LSP as current experimental** while the module is removed | `docs/index.md` vs `docs/api/server.md` | `MassFlow.server` (LSP) does not exist | **✓ resolved** — `docs/index.md` row now says "Removed" and points at `docs/api/server.md` |
| C-14 | Broken version probe pattern | `src/MassFlow/__init__.py` | `try: __version__ = "0.1.0a1" except PackageNotFoundError` can never raise; `importlib.metadata` imported but unused | **✓ resolved** — probe removed; plain `__version__ = "0.1.0a1"` |
| C-15 | README's `storage_backend: "hybrid"` example and hybrid-first narrative vs default `"sqlite"` | `README.md` §Performance architecture/§Quickstart config vs `config.py` (`storage_backend` default `"sqlite"`) | Default DB builds are BLOB SQLite; hybrid is opt-in | **✓ resolved** — README pillar framing now states sqlite is the default and hybrid/Zarr is optional |

---

## 5. External research specification — explicit non-contract status

A technical specification/research document exists **outside this repository**
describing a substantially different architecture:

> TIIP peptide indexing, O(1) peptide retrieval, BIN/BEST consensus generation,
> SIRIUS / MS-GF+ / MaRaCluster interoperability, and proteomics-oriented peptide
> search.

**Verified status (full-text search of this repository, 2026-08-25):**

- `TIIP`, `BIN/BEST`, `MaRaCluster`, `MS-GF`, `SIRIUS`, `FragPipe`, and
  peptide-indexing terms appear **nowhere** in `src/`, `tests/`, `pyproject.toml`,
  configuration files, or documentation.
- No config schema, CLI command, module, test, or data contract relates to
  peptide search.
- The repository's "consensus" vocabulary refers to `ConsensusEngine` weighted
  spectral scoring — **not** BIN/BEST consensus-spectrum generation.

**Mandate for all future agents:**

1. The research specification is **research context only**. It is not a
   requirement, a roadmap item, or a description of the current product.
2. Do **not** implement TIIP, peptide indexing, BIN/BEST, or
   SIRIUS/MS-GF+/MaRaCluster interop as part of MassFlow v0.x work.
3. If work on the research vision begins, it must start with a new product
   contract (a successor document to this one), not by extending the v0.1
   surfaces.
4. Any file that describes MassFlow (README, ARCHITECTURE, AGENTS,
   copilot-instructions, mkdocs docs) must be written from §1 of this document.

---

## 6. Core product vs experimental extensions vs future research (one-glance)

| Tier | Contents | Change discipline |
| --- | --- | --- |
| **Core (v0.1 contract, §1)** | `annotate`/`init`/`db *` CLI; YAML config; mzML/mzXML/MGF/MSP/SQLite ingestion; `matchms` processing; `cosine`/`modified_cosine`; entropy decoys + explicit uncalibrated/unavailable target-decoy diagnostics (no calibrated-FDR claim); CSV + YAML exports (experimental mzTab-shaped output is outside the stable core); 5 ppm/isotopic validation enforced on the classical annotate/db-build processing path (structural claims only) + streaming gate; SQLite storage | Must not regress; full test suite + coverage gate; extra scrutiny on changes |
| **Experimental (§2.2)** | HNSW, cascade, consensus, spec2vec/ms2deepscore, remote ML boundary + satellite, MLRouter, streaming server, TUI, `watch`, Numba prefilter, hybrid/Zarr storage, `convert` | May evolve freely; must not break the core; guards and fallbacks required |
| **Future research** | Generative spectral augmentation, PINNs (in-repo roadmap); TIIP peptide indexing, O(1) peptide retrieval, BIN/BEST consensus, SIRIUS/MS-GF+/MaRaCluster interop, proteomics peptide search (external spec) | Do not implement as v0.x requirements; requires a new contract first |

---

## 7. Open architectural decisions (unresolved)

| ID | Decision | Options | Impact |
| --- | --- | --- | --- |
| D-1 | Version identity | Keep the 0.1.0a1 baseline and purge "v0.2/v1.0" doc language, or release 0.2.0 and rename the contract | Affects every doc and the changelog; contract text assumes the 0.1 series |
| D-2 | Duplicate `ARCHITECTURE.md` at repo root | Delete root copy (mkdocs already serves `docs/ARCHITECTURE.md`) or keep synced | **✓ executed (complexity-audit pass)** — root copy deleted; `docs.yml` copy step removed; references repointed |
| D-3 | FBMN export and GraphML/`visualize` (both documented, neither implemented) | Implement them as experimental, or de-document them | Directly determines whether §2.4 rows become 🧪 or disappear |
| D-4 | `core` marker discipline | Apply `@pytest.mark.core` to the §3 test set and gate CI on it, or drop the marker machinery | **✓ executed** — stable scoring, exports, annotation, and SQLite workflows are selected by `uv run pytest -m core`; this supplements the full suite |
| D-5 | `massflow convert` status | Promote to stable (with `msconvert` prerequisite documented) or keep experimental | Affects §2.2/§4 C-6 |
| D-6 | Redundant `[zarr]` extra | Remove the extra (zarr is core) or demote zarr to the extra | **✓ executed (complexity-audit pass)** — extra removed; zarr stays a core dependency |
| D-7 | Research spec custody | Keep the TIIP/BIN/BEST specification external, or add it to the repo under an explicit `research/` (non-product) path | Future agents need a guaranteed-visible "research only" marker |
| D-8 | 5 ppm enforcement in the annotate path | Enforce `SpectrumMetadata` validation on library spectra during `annotate`, or narrow the docs to match the current streaming-only gate | Scientific-integrity claim vs runtime behavior | **✓ executed (2026-09-06)** — enforcement wired through `processing.py` (`physical_integrity_reason` + `process_spectra[_batch]` gate), `library.py` (`prepare_library` strict raw-library abort), `workflow.py` (per-file query rejection visibility); semantics + tests in `tests/test_physics_gate.py`; docs updated (§1, §2.1, §2.3, §3, §4 C-11, §6) |

---

*Generated by the 2026-08-25 architecture reconciliation audit. No functional
code was changed during that audit; this document is the only deliverable that
declares product scope. **D-8 was executed on 2026-09-06** (see §2.1, §2.3
note, §4 C-11, §6, §7) — the classical annotation paths now enforce the model
layer's 5 ppm physical-integrity validation; this update is the record of that
change.*
