# `massflow-msms` `0.1.0a1` — consolidated candidate qualification manifest

Date: 2026-12-14
Target: `0.1.0a1` exploratory alpha only (not stable `0.1.0` and not `1.0`)
Candidate branch: `release/1.0-convergence` (draft PR #163)
Verified code head: `65a06a78d9b62930ac5a9c06e551f6a86baf18f1`
Verified code tree: `3a0ea3378d3d37226e434c61bb555b6137bb60ee`
Evidence/docs base commit: `a1cf3ba41798310e6b85ca178168ccf971da70d3`

Commits after code head `65a06a7` are documentation/evidence only and do not
modify source, tests, configuration, lockfile or package metadata.

## 1. Qualification gate results

| Gate | Result |
| --- | --- |
| Hosted CI on code head `65a06a7` | 13/13 checks completed successfully (Linux/macOS tests, lockfile/lint, smoke, installed-wheel contract, CodeQL) |
| Local full suite on `65a06a7` | `2064 passed, 8 skipped, 35 deselected`; coverage `85.34%` |
| Local core lane | `503 passed, 1604 deselected` |
| Local scientific lane | `532 passed, 1575 deselected` |
| Ruff check / format | clean / 189 files formatted |
| mypy | no issues in 198 source files |
| `uv lock --check` | in sync |
| `mkdocs build --strict` | built |
| Frozen MassBank benchmark on `65a06a7` | 0 per-query differences from committed baseline across all four arms |
| Installed wheel and sdist smoke | both passed outside checkout in fresh Python 3.13.18 environments |

Detailed gate logs and benchmark comparison:

- `docs/validation/release-0.1.0a1/logs/65a06a7/gates.txt`
- `docs/validation/release-0.1.0a1/benchmark/comparison-65a06a7.json`

Benchmark counts (descriptive cohort evidence only; uncalibrated confidence):

| Arm | Exact top-1 | Exact top-5 | Candidate calls | Absent-truth calls |
| --- | --- | --- | --- | --- |
| Present cosine | 52/99 | 53/99 | 55 | — |
| Present modified cosine | 27/99 | 46/99 | 92 | — |
| Mixed cosine | 26/49 | 27/49 | 29 | 2/50 |
| Mixed modified cosine | 16/49 | 21/49 | 91 | 46/50 |

Accounting unchanged: 100 attempted, 8 minimum-peak processing drops, 1
predeclared leakage exclusion, 92 scored. No identification-validation or
calibrated-FDR claim is made.

## 2. Source, lock, configuration and data hashes

All hashes are SHA-256 over file bytes unless marked canonical JSON.

### Source and packaging

- Code head commit: `65a06a78d9b62930ac5a9c06e551f6a86baf18f1`
- Code head tree: `3a0ea3378d3d37226e434c61bb555b6137bb60ee`
- `pyproject.toml`: `46aee0ab55b0c17358197e01be701a80e22709cd5d70250b758c796285bf520b`
- `uv.lock`: `7dc60a115a6b27d6e1f7c6873eee6284e356aa2894918d4255350f60a4ed3123`

### Configuration

- `massflow_config.yaml`: `f96f9340bd28fc95082f7ebd9ed7297836da0a826bdf6d0426ecf7607b047136`
- `tutorial/tutorial_config.yaml`: `2329864e5d87e4a866e47ea5fb3fa33bb595221e2f15605f228f19aaeaae251a`
- `benchmarks/massbank-v1/parameters.json`: `9ed43a87727b05847d145791a70cf634365bc647ef2e52f83ff207619e90d74d`
- `benchmarks/massbank-v1/parameters-scoring-identity.json`: `b0b98370c4f59915233840e33adf5700c07c8b7237b0f83927fb790f216be070`
- `benchmarks/massbank-v1/parameters-scoring-hybrid.json`: `872150a6206d684e3b432a7d953ff483c758c2ab96141f6dc98bd9c4f983aac7`

### Frozen diagnostic data

- MassBank archive (external cache, not committed):
  `cb30a4aab9d06dc5978c08e73397106a104955f1c31a57671ee5c15025985529`
  (`massbank-705afb7bccc3b2c42410a744eef73674716a60ef.tar.gz`)
- `benchmarks/massbank-v1/manifest.json` canonical pin:
  `66e27364488feb3e4dc74a452d964d0240d2763e1d1dd40c94ff33c400410b49`
  (file bytes: `62cab3bafd38d585aae7db8f072440e7568dd530e86d2a134ddd52b66b808f1b`)
- `benchmarks/massbank-v1/parameters.json` canonical pin:
  `096a6ea137ec010d28c5b657a7225bf57c274cc15fa0e3125166b0b5dd446738`
- Committed baseline outcome files:
  - `present-cosine-outcomes.jsonl`: `7fe37c715f7873a60f86ffb5342d03bc60f892c9cb080ba81af2236fb74f7e63`
  - `present-modified_cosine-outcomes.jsonl`: `99f106e8020bd1d5ba94ba4ccf261fdcf308e002bec28cf7e2c83aef42122a56`
  - `mixed-cosine-outcomes.jsonl`: `79d792cb57b899d8d2df4a5ded55d4e39b07bce6a61f1a56a392645fb41a509c`
  - `mixed-modified_cosine-outcomes.jsonl`: `e984a963ccb7360260698341ee2e72e8f6be4cdbf27a88c8f313ec6ca9d84128`

## 3. Locally built artifacts (code head `65a06a7`)

Built outside the checkout with `uv build --out-dir <tmp>/massflow-65a06a7/dist`,
then installed separately into fresh Python 3.13.18 virtual environments with
lock-exported runtime requirements (`uv export --frozen --no-dev
--no-emit-project`) and `uv pip install --no-deps <artifact>`.

- Wheel: `massflow_msms-0.1.0a1-py3-none-any.whl`
  `a206567592cdbaf1d9ff3cb4bd18c61bc560041751a175d3b6695ab3abc2f611`
- Sdist: `massflow_msms-0.1.0a1.tar.gz`
  `226fa20fca495e707b0c9ab7551ac43e2ce34c1532cef3324348f165c9bf5de4`

Both passed `uv pip check` (60 packages compatible), imported `MassFlow` from
isolated site-packages as version `0.1.0a1`, imported the generated streaming
protobuf modules, passed `massflow --help` and `massflow init`, rejected the
removed `massflow tutorial` command, completed `massflow annotate` with CSV,
report and `run_provenance.json` outputs (including `query_source_id`), and
passed `massflow db build`, `db inspect` and `db merge` smoke checks. The
synthetic annotation produced the expected `degraded` report
(`decoy_null_empty`, `fdr_uncalibrated`).

These artifacts were built from the verified code head before the docs-only
evidence commits. The official qualification run must rebuild and qualify the
exact merged SHA.

## 4. Migration notes — `0.1.0a1` consolidated candidate

- **Managed library generations.** Raw libraries prepared by `annotate` are now
  written to immutable generations at
  `<output>/libraries/<generation id>/<stem>_library.db|.zarr` (plus
  `generation.json`) instead of overwriting `<output>/<stem>_library.db|.zarr`.
  The generation id binds resolved source path, source content SHA-256,
  processing fingerprint (processing-semantics revision 7), and storage
  backend. Old prepared-cache paths are not reused; they are left on disk and
  may be deleted manually once no run uses them. A rebuild, source edit or
  backend switch publishes a new generation; superseded generations are not
  deleted automatically.
- **Explicit user stores are not migrated.** User-supplied `.db`, `.sqlite` and
  `.zarr` libraries are opened in place (`managed_generation: null`) and their
  records are not reprocessed or rewritten. SQLite opening applies MassFlow's
  additive schema/index upgrade in place, so a read-only store must be writable
  or copied first. Stores built under an earlier processing-semantics revision
  (or with no attributable build provenance) warn on use; rebuild from the raw
  source into a new destination, inspect record identity and metadata, then
  switch `library_path`. Do not append corrected records to an old invalid
  store and call it migration.
- **Record identity and atomic merge.** `db merge` builds SQLite output in a
  staging file beside the destination, snapshots existing WAL content via
  SQLite backup, and publishes with one atomic rename after lineage is recorded;
  failures preserve any existing destination. Duplicate record IDs affected by
  merge/append are disambiguated; unrelated IDs are not rewritten. Legacy stores
  with duplicate non-empty IDs fail closed on lookup/iteration and require
  explicit `disambiguate_record_ids()`. Empty/absent identifiers are not
  identities. Hybrid SQLite/Zarr append is logically consistent but not
  physically atomic across both stores; Zarr output keeps direct-write behavior.
- **Configuration validation.** Non-finite or negative mass tolerances and
  non-finite or negative `resolution_ppm` are now rejected; supported zero and
  positive ppm windows are unchanged. Explicitly set inert settings
  (`streaming_threshold_mb`, `analog_search`) now log warnings instead of being
  silently ignored; existing configuration files remain accepted.
- **Additive result fields.** CSV output includes `query_source_id`,
  `query_source_index`, `similarity_algorithm`, resolved `search_domain`,
  `query_metadata` and `peak_assignments`; report sidecars include per-category
  `rejection_counts`; managed library provenance names the exact generation.
  Consumers should tolerate additive columns/fields.
- **Scope boundary.** This remains an exploratory candidate-retrieval alpha.
  Statistical FDR calibration, confirmed chemical identification, conformant
  mzTab-M, optional extras and Windows support are unchanged and out of scope.

## 5. Rollback procedure

### Local/pre-publication rollback

- Before publication, no package registry or GitHub release has been mutated.
  Abandon or revert the draft branch/merge commit; the previous qualified
  `0.1.0a1` / earlier release state remains unchanged.
- Local annotations do not rewrite explicit user stores. To roll back a local
  run, point configuration back to the prior library path/output directory.
  Immutable managed generations may be left in place or removed manually only
  when no active run references them.
- If an existing SQLite output was replaced by a merge, use the preserved
  pre-merge backup/copy of the destination (the workflow's staging publication
  preserves the old destination on failure). Do not attempt to append to a
  legacy store with duplicate IDs.

### Publication rollback (if a published release is faulty)

1. Delete the faulty GitHub release; do not move or reuse the published tag.
2. Yank the affected files on PyPI (do not delete or reuse the version).
3. Keep release notes pointing to the yank reason and restore the previous
   qualified release as the supported version.
4. Fix forward with a new patch/pre-release version and new annotated tag.
5. Re-run qualification and publication through `release.yml` with explicit
   owner approval; if a GitHub release exists but PyPI upload failed, review the
   existing release and artifact hashes before owner-approved recovery.

## 6. Owner-only gates remaining (not performed)

1. Review and merge authorization for PR #163; source PRs #137, #154, #156,
   #157, #158 and #164 remain open for owner closure/redirection.
2. Hosted CI on the exact merged SHA.
3. `release.yml` `qualify` run on the exact merged SHA with `version=0.1.0a1`
   and a durable `evidence_url`.
4. PyPI pending publisher for `massflow-msms`, protected `release` environment
   and reviewer/approval model, explicit approval record, annotated `v0.1.0a1`
   tag, and `publish` dispatch with confirmation `PUBLISH 0.1.0a1`.

No merge, tag, PyPI/GitHub environment configuration, or publish dispatch has
been performed.
