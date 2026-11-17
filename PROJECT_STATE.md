# Project state and audit

Snapshot 2026-11-10, checkout `ffef50b` plus pre-existing dirty work. Status is an assessment, not a percentage completion or independent validation. [AGENT_HANDOFF.md](AGENT_HANDOFF.md) explains branch divergence and preservation; [BACKLOG.md](BACKLOG.md) prioritizes actions.

## Purpose and maturity

MassFlow is a local-first, YAML-configured Python engine for small-molecule/metabolomics MS/MS spectral-library annotation. It helps researchers process open-format spectra, compare against local libraries, export candidate annotations and retain provenance. It is an early `0.1.0` project with substantial classical workflow and tests, not a demonstrated clinically validated identification system. Experimental services and acceleration widen its scope beyond the supported core. Exact user deployment, external adoption and maintainers' future product decisions are unknown.

## Subsystems

| Area | Observed status and issue | Next step / blocker |
| --- | --- | --- |
| CLI/config | Implemented Typer entry point, Pydantic YAML, preflight; root config uses external paths and README wizard flow can collide with it. | Verify a self-contained clean-checkout quickstart. |
| Ingestion/processing | Open formats and matchms processing implemented; vendor raw requires external conversion. Conditional chemical checks cannot verify every spectrum. | Clearly report checked vs uncheckable; retain metadata and float64. |
| Search/scoring | Classical cosine and modified cosine implemented; reference chunks do not bound all memory. | Profile realistic query counts and retained hits; validate thresholds. |
| Confidence | Query-level target/decoy score calibration and explicit degradation exist; empty-null numeric values are not calibrated FDR. Best-query values propagate to all candidate rows. | Independent statistical review and negative controls; specify the unit of inference. No empirical FDR-control evidence established here. |
| Stores/database | SQLite default, reusable stores and lineage; Zarr/hybrid implemented as optional modes. Cache freshness uses metadata and a processing fingerprint, not source-content hashing. | Verify rebuild behavior after semantic changes; consider reproducibility tradeoff. |
| Export/provenance | CSV and mzTab-M plus YAML per-file outcomes; errors reported separately; degraded runs may exit successfully. | Clarify automation contract and consider opt-in strict degradation policy. |
| ML/routing/HNSW | Implemented experimental paths; optional dependencies; routing can materialize the full reference library and engine fallback changes the algorithm. | Validate recall, resource usage, model provenance and fallback reporting before promotion. |
| Streaming | Experimental gRPC service with queue and non-loopback plaintext safeguards. `streaming/engine.py` uses `value or np.nan` for fields, potentially losing legitimate zero values. | Test and correct None-vs-zero behavior, separately verify intended streaming confidence semantics. |
| TUI/watch/conversion | Optional or external integrations; not part of classical support promise. | Exercise clean missing-extra paths and document external `msconvert` dependency. |
| Benchmarks | Active uncommitted reporting work; LTQ zero calls conflict with earlier reported observation. | Follow BENCHMARK_HANDOFF; reproduce from exact inputs or preserve uncertainty. |
| Tests/CI/release | Broad suite, scientific fixtures and Linux/macOS CI; full all-extras tests, core-only smoke. Default selection excludes marked slow/optional/benchmark; five benchmark-directory tests still collected. | Add clean no-extras suite, check selection intent and test built artifacts before release. |
| Documentation | Extensive but overlapping and historically layered; matrix itself includes stale claims. | Reconcile with code and dated evidence; avoid destructive reorganization until ownership is clear. |

## Important contradictions and risks

- `README.md` describes universal 5 ppm verification and reliable q-values; `processing.py`, `models.py`, `similarity.py` and `workflow.py` show conditional chemistry checks and an explicit empty-null degradation. Same-pipeline processing alone does not prove exchangeability or FDR control; `docs/user-guide/scoring_logic.md` contains stronger claims requiring review.
- `AGENTS.md` and `docs/ARCHITECTURE.md` describe shared-memory/parent-generated decoy orchestration; current `workflow.py` prepares a worker-openable store and scoring generates decoys by chunk. `AGENTS.md` also calls FBMN output stable; `docs/CAPABILITY_MATRIX.md` and actual export configuration say it is not implemented. Do not infer intended support from a single document.
- The capability matrix calls itself authoritative but mixes current state with historical audit entries, contains stale core-marker assertions, and places hybrid storage in both stable and experimental contexts. Treat it as useful intent, not a substitute for code.
- `README.md` and other guides say Python 3.13+; `pyproject.toml` requires `>=3.13,<3.14`. `docs/getting-started/installation.md` contains a placeholder clone URL and an incomplete pip development-install description.
- `tests/benchmarks/conftest.py` sets a module-level `pytestmark` that does not mark other modules; audit collection found five benchmark-directory tests in default selection. Some tests skip when absent `tests/data/minimal_test_library.db`; this is a coverage gap, not evidence all DB testing is absent.
- Release tags build/upload artifacts independently in `.github/workflows/release.yml`; an external branch protection or release policy may exist, but was not verified. Docs deployment runs on main rather than PRs.

## Local materials and historical context

Tracked source/tests/docs, the tutorial fixtures, active untracked drafts and benchmark work should be preserved. Ignored `.coverage`, `coverage.xml`, `htmlcov/`, `site/`, caches and `.DS_Store` are generated-looking; `massflow_workspace/`, `results/`, `data/`, `.benchmarks/`, `massflow_quarantine.log` and `repomix-output.xml` may contain useful or sensitive run data. Do not infer disposability from `.gitignore`. `src/MassFlow/network/` contained only ignored bytecode at audit. Inspect provenance and obtain approval before cleaning. Numerous worktrees may contain unique changes.

Local history records prior cleanup of duplicate root architecture documentation; this new root map is an explicitly dated handoff supplement, while `docs/ARCHITECTURE.md` remains the existing published guide. No claim is made about earlier rejected designs beyond recorded evidence. See [DECISIONS_AND_RATIONALE.md](DECISIONS_AND_RATIONALE.md).
