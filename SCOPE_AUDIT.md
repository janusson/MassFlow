# MassFlow Scope Audit

Date: 2026-11-28
Branch inspected: fix-ms1-prefilter-ppm-boundary (HEAD c681adb)

## Stable scientific core
- config, models, io, processing, similarity (cosine/modified_cosine), cheminformatics
- database, library, workflow, cli core commands
Evidence: AGENTS.md section 6.1, RELEASE_READINESS.md, tests/test_mathematical_proof.py, pytest -m core

## Required infrastructure
- diagnostics, retention, protocols, log_config
- acceleration (optional Numba, guarded)
- zarr_store, storage (prepared caches)
- generated protobuf stubs (streaming only)

## Optional but production-worthy
- chem extra (RDKit, guarded)
- hnsw extra (opt-in, experimental recall unquantified #130)
- ml extra (spec2vec, ms2deepscore, consensus, cascade; experimental)

## Experimental / research
- tui, streaming, network (source absent, bytecode only), fast_search (empty), redundancy (empty)
- scripts/benchmark_*, tests/benchmarks
- ml_client, wizard, convert (peripheral/unclear)

## Generated artefacts
- tests/fixtures and tests/data: keep (canonical fixtures)
- benchmarks/massbank-v1/manifest.json and result JSONs: reproducible output; candidate for removal
- coverage.xml: generated; removed
- gitignored logs/workspace/htmlcov/site: not source

## Dead/obsolete
- Empty dirs fast_search/, redundancy/ (removed)
- network/ bytecode-only (removed)
- revert_test.py scratch (removed)

## Dependency contract
Core declares matchms, which transitively requires rdkit; CI asserts RDKit imports in wheel install without extras. "RDKit optional under chem extra" is an import/usage boundary, not an install boundary. Contract tension #108.

## Issue triage
P0: #132, #108, verify #95
P1: #124, #122, #123, remove generated artefacts, remove dead dirs
Research: #60-68, #70, #71, #75, #81, #82, #90, #91, #97, #109, #125-130
Close/archive: #118 superseded, duplicate tqdm/RT-filter branches, Yogimass scaffold PRs #3/#4

## Branch recommendations
- fix-ms1-prefilter-ppm-boundary: merge after verification
- codex/red-team-*: extract only missing pieces
- codex/issue-132-raw-provenance: valuable but not safe wholesale
- Do not delete branches; archive stale ones

## Unresolved questions
- Are convert.py/wizard.py/ml_client.py reachable from shipped CLI?
- Should streaming stay in core given protobuf dependency?
- Who owns storage.py/zarr_store.py cache invalidation?
