# MassFlow Release Readiness — massflow-msms 0.1.0a1

**Assessment date:** 2026-11-17
**Target version:** `0.1.0a1` (exploratory alpha pre-release; not stable `0.1.0` and not `1.0`)
**Verified `main` baseline prior to release-prep PR:** `fd36a149433fd2ddc058b03698412d2ccd04bf53` (includes `#144`, `#145`, `#146`, `#147`, `#148`)
**Assessment:** Exploratory scope defined. Alpha release qualification is pending hosted CI and a successful `release.yml` qualification run on the exact merged SHA. Tagging and publication require separate owner approval.

---

## 1. Supported exploratory release scope (`0.1.0a1`)

MassFlow `0.1.0a1` is **exploratory MS/MS candidate-retrieval software**, **not validated identification software**. It retrieves and ranks library candidates, reports spectral similarity and provenance, and exposes explicit confidence states. **Statistical FDR calibration and optional experimental capabilities remain outside the qualified release.**

**Qualified core surface**

- `massflow init`, `massflow annotate`, `massflow db build`, `massflow db inspect`, `massflow db merge`.
- mzML, mzXML, MGF, MSP, and MassFlow SQLite inputs. Vendor raw formats are rejected with an actionable error.
- `matchms` metadata/peak processing with float64 m/z and intensities, explicit missingness, and fragment-only m/z windows.
- Classical `cosine` and `modified_cosine` candidate ranking under declared tolerances.
- SQLite library stores with build lineage.
- CSV results plus YAML provenance/report sidecars and `run_provenance.json` with resolved core dependency versions.
- Explicit confidence states (`estimated_uncalibrated`, `unavailable`, `invalid`): when `confidence.state == "unavailable"` (empty decoy null), eligible candidates are retained uncalibrated and explicitly marked as **not confidence-filtered** in CSV/reports/CLI warnings rather than discarded via legacy `1/N`; neither state implies calibrated FDR control.
- Source-record identity and acquisition provenance, separate from chemical identity.

**Explicitly excluded from the qualified `0.1.0a1` release**

- Statistical FDR calibration, calibrated q-values, or validated identification accuracy.
- Confirmed molecular identity from spectral similarity or retention-time matching alone.
- Standards-conformant mzTab-M output (`format: mztab` writes an experimental non-conformant table; CSV is the supported export).
- Optional extras (`[chem]`, `[ml]`, `[hnsw]`, `[watch]`, `[tui]`), ML/meta scoring (`spec2vec`, `ms2deepscore`, `consensus`, `cascade`, routing), Numba prefiltering, HNSW indexing, Zarr/hybrid stores, and gRPC streaming.

Independent identification validation and calibrated FDR are **deferred scientific research**. They are prerequisites for stronger identification/FDR claims and for stable releases, not prerequisites for publishing this exploratory candidate-retrieval alpha.

The synthetic tutorial generator remains a source-checkout-only script; the unsupported `massflow tutorial` CLI command has been removed. Release qualification installs only the core dependency set without optional extras.

---

## 2. Integrated work and deferred work

Integration was by merge/cherry-pick onto a clean branch. Source PRs remain open; no GitHub PR was merged.

| Work | Disposition | Evidence |
| --- | --- | --- |
| #116 scientific stabilization | Integrated | Merge `88b3a13`; includes #101/#103–#107, #110, #111/#112 content and processing-semantics revision 4 |
| #117 retrieval diagnostics | Integrated | Stacked commits through `83f4e9e`, merged in `88b3a13` |
| #131 retention-time units | Integrated | Merge `88b3a13` from `5068de3` |
| #133 non-finite raw precursor m/z | Integrated | `46a02b5` |
| #118 NaN MS1-prefilter fix | **Superseded** | Replaced by the complete unified object/array prefilter in `abc331f` |
| #119 certifi security update | Integrated | `df92472` |
| #120 guarded release workflow | Integrated | `8c41221`; extended with lock-pinned qualification and OIDC PyPI publication |
| #121 RDKit install contract | Integrated | `5ce07f6` |
| #114 Pillow security update | Integrated | `97014ba`; Pillow 12.3.0 → 13.0.0 |
| #123 mzTab-M compliance | **Stable claim withdrawn** | `561f9f3`; experimental non-conformant table only |
| Tutorial command removal | Resolved | `31e3ee2`; source-checkout generator retained, installed command removed |
| Core-only qualification + OIDC PyPI | Resolved | `31e3ee2`; provenance fix in `1d0cdeb` |

**Deferred**

- #115 filelock and #113 setuptools: optional-ML/dev-only advisories; core runtime audit is clean.
- #92 advisory preflight: feature work, outside the frozen release scope.
- #112/#111/#110/#107/#106/#105/#104/#103/#101: content already integrated through #116; keep PRs open to avoid double-merging.
- #89/#88/#86/#80 network-aware annotation stack: experimental molecular networking, explicitly out of scope.
- Windows and optional-ML/HNSW qualification: not exercised and not claimed.

---

## 3. Historical `0.1.0` candidate and qualification run

- **Qualified code/artifact SHA:** `1d0cdeb1a972b269f3187b4a3950a6d23ecf9c44`
- **PR branch:** `codex/final-release-candidate`
- **Release-candidate branch:** `release/0.1.0-candidate` at the same SHA
- **PR:** https://github.com/janusson/MassFlow/pull/134
- **Qualification run:** https://github.com/janusson/MassFlow/actions/runs/40439344703 — `success`; publish job correctly skipped.
- The run and artifacts below are historical evidence for `0.1.0` at `1d0cdeb`. The alpha requires fresh evidence tied to its exact merged SHA.

---

## 4. Historical verification evidence

### 4.1 Guarded non-publishing qualification (exact SHA `1d0cdeb`)

The guarded `release.yml` workflow was dispatched in `qualify` mode on `release/0.1.0-candidate`. It checked out the exact SHA, verified version/lock/tag inputs, installed the **core** dependency set with `uv sync --frozen`, and passed:

- full release suite with coverage: **1,696 passed, 7 skipped, 35 deselected; 83.56% coverage**
- scientific-validation: **388 passed**
- core-contract: **291 passed**
- Ruff format/lint, mypy, and `uv lock --check`
- wheel/sdist build, lock-exported installed-wheel smoke, `uv pip check`, CLI/init/annotation smoke
- provenance, artifact hashing, and artifact upload

Provenance recorded:

- `candidate_sha = 1d0cdeb1a972b269f3187b4a3950a6d23ecf9c44`
- `version = 0.1.0`, `action = qualify`
- `python = 3.13.18`, `platform = Linux-6.17.0-1022-azure-x86_64-with-glibc2.39`
- `lock_sha256 = bf227f487dba380428fbc8b05820ea902953a0ab8aace721fc2c5530b04d1497`
- `pyproject_sha256 = c976926c4be25bead911f3c0f2ab2d8150d6e8648fcaba9d99be50aa080c14c2`

Hosted PR/release-branch CI also passed: CodeQL (actions/python), smoke, lockfile/lint, installed-wheel-contract, Linux tests, and macOS tests.

Local macOS 27.0.1 arm64/Python 3.13.12 gates also passed: 1,696 tests, 83.56% coverage; 388 scientific; 291 core; 13 optional skipped; Ruff, mypy, lock check, and strict MkDocs. One streaming-security test failed transiently on the first local full-suite run and passed on the focused rerun and the next full run; it is not reproducible. The hosted qualification run passed the suite.

### 4.2 Qualified artifacts

Built by the qualification workflow from `1d0cdeb`:

| Artifact | SHA-256 |
| --- | --- |
| `massflow_msms-0.1.0-py3-none-any.whl` | `b376a304d80ae8c7e195d21b0cba5cbe432ef556b3672c64196d055c1c27049a` |
| `massflow_msms-0.1.0.tar.gz` | `6e0635ed88a8d3d779168c5d1113b1afa7eb18b3edfdde3b854609375c24c11f` |
| `SHA256SUMS` | `c32d6837e1fc8e73bbe68bf4cb132ee09e26e4951dc2b43e36c53f260c5c7c92` |

The qualified artifact set contains exactly the wheel, sdist, and `SHA256SUMS`; hidden build housekeeping files are excluded.

### 4.3 Isolated installed-artifact tests

The downloaded qualified wheel and sdist were installed separately into fresh Python 3.13.12 environments outside the checkout using the lock-exported runtime requirements (`--no-deps` for the project artifact). For both:

- `MassFlow.__file__` resolved from the isolated `site-packages`.
- `uv pip check` reported all packages compatible.
- `massflow --help` no longer advertises `tutorial`; `massflow tutorial` exits nonzero with `No such command 'tutorial'`.
- `massflow init`, `massflow db build`, `massflow db inspect`, and `massflow annotate` passed.
- CSV output, `run_provenance.json`, and `massflow_version=0.1.0` passed.
- Experimental mzTab-shaped output was written, contained no `mzTab-version` header, and contained the explicit non-conformance notice.
- `MassFlow.generated` and `MassFlow.streaming.generated.massflow.v1.streaming_pb2` imported.
- Core-only `pip-audit --path` reported **no known vulnerabilities**.

Dependency contract: core includes `matchms`, `grpcio`, and `protobuf>=7.35.0,<8`; RDKit is transitive through `matchms`, not a direct core requirement; no-extra core install imports and `_HAS_RDKIT` is true. The qualified environments used Pillow 13.0.0, protobuf 7.35.1, RDKit 2026.3.1, and matchms 0.33.1.

### 4.4 Frozen benchmark (unchanged definition)

The frozen MassBank diagnostic was run on `97014ba54e16cf2e495e32116888fe532e4aae2b` with the committed manifest and parameters unchanged. The post-benchmark diff to `1d0cdeb` touches only `src/MassFlow/cli.py` (tutorial removal), tests, documentation, and release workflows; it does **not** touch scoring, preprocessing, retrieval, ranking, confidence, or metric code.

| Arm | Exact top-1 | Exact top-5 | Candidate calls | Absent-truth calls | Confidence state | Surviving decoy competitions |
| --- | --- | --- | --- | --- | --- | --- |
| Present cosine | 52/99 | 53/99 | 55 | — | `unavailable` | 0 |
| Present modified cosine | 27/99 | 46/99 | 92 | — | `estimated_uncalibrated` | 1 |
| Mixed cosine | 26/49 | 27/49 | 29 | 2/50 | `unavailable` | 0 |
| Mixed modified cosine | 16/49 | 21/49 | 91 | 46/50 | `estimated_uncalibrated` | 1 |

Positive: the candidate reproduces the frozen #116/#117 counts exactly; cosine remains the stronger candidate ranker. Negative findings are preserved: modified cosine calls 46/50 absent truths in the mixed arm and 75/91 calls are wrong at legacy q ≤ 0.05; confidence is not calibrated (0 or 1 decoy competition); eight minimum-peak drops and one prespecified leakage exclusion remain in accounting; the Numba prefilter is disabled in the frozen parameters, so this cohort does not qualify the mixed-frame pruning fix; deposited labels are not independently authenticated.

Benchmark result hashes remain those recorded for `97014ba` in the PR evidence. For alpha qualification, refresh the frozen diagnostic to cover the intervening retrieval, confidence, and reporting changes and include its result in the durable evidence. This is descriptive cohort evidence, not a deployment error rate or calibrated-FDR certificate.

---

## 5. Remaining real blockers and qualification limits

1. **PyPI ownership/pending publisher (owner action).** `massflow` on PyPI is owned by an unrelated GPL-3.0 project. `massflow-msms` is unregistered. The owner must create a pending publisher for `massflow-msms` (owner `janusson`, repo `MassFlow`, workflow `release.yml`, environment `release`) as described in [`.github/PYPI_TRUSTED_PUBLISHING.md`](.github/PYPI_TRUSTED_PUBLISHING.md). No API token is used.
2. **Release approval model (owner decision).** The `release` environment must have a required reviewer. Option A is an independent reviewer with `prevent_self_review: true` (preferred). Option B is a solo-maintainer auditable approval: record the SHA, version, tag, qualification run URL, artifact hashes, evidence URL, notes, and an explicit approval statement in a GitHub issue/PR comment or committed approval record. Option B is auditable but **not independent**; release notes must say so.
3. **Optional extras are unqualified.** ML/HNSW/TUI/watch/chem are experimental. `[ml]` still resolves a filelock advisory that is outside the qualified core; `setuptools` has a low-severity dev/build advisory. Do not advertise `--all-extras` as supported functionality.
4. **mzTab-M conformance.** The stable claim is withdrawn; no standards-valid exporter is claimed. CSV is the only stable export.
5. **Mandatory cache/store migrations.** Managed caches rebuild automatically under processing-semantics revision 7, which includes stabilization revision 4, retention-time normalization and source-unit evidence (5), duplicate-fragment quarantine (6), and mzML native IDs/scan polarity (7). Explicit `.db`, `.sqlite`, and `.zarr` stores are not rewritten; rebuild from raw sources into a new destination, inspect record identity/metadata, then switch paths. Do not append corrected records to an old invalid store and call it migration. See `docs/user-guide/processing.md`.
6. **Platform limits.** Hosted Linux and macOS CI pass; local evidence is macOS arm64. Windows and other platforms/architectures are not qualified and are not claimed.
7. **Default-branch alert dashboard.** GitHub showed 5 critical/24 high/13 medium/3 low open pip alerts via API at inspection (push banner showed 6 critical). The candidate upgrades Pillow and certifi; the qualified core install audits clean. Re-check after merge; remaining advisories are expected to be dev/optional-only.

Independent identification validation and calibrated FDR are **not** in this blocker list; they are deferred research and stronger-claim prerequisites (§1).

---

## 6. Package/version metadata

```toml
[project]
name = "massflow-msms"
version = "0.1.0a1"
requires-python = ">=3.13,<3.14"
license = {text = "MIT"}
```

- **Distribution:** `massflow-msms` (pending publisher not yet created).
- **Import package:** `MassFlow`; **CLI:** `massflow` (unchanged).
- **Version:** `0.1.0a1`, exploratory alpha pre-release. No stable `0.1.0` or `1.0` claim; statistical FDR calibration and optional experimental capabilities remain excluded.
- **Alternative:** `massflow-ms` is also unregistered; changing it is packaging metadata only.
- **Never use:** `massflow` — owned by an unrelated project.

---

## 7. Qualification and owner-approved publication

1. Merge the approved release-preparation PR via GitHub PR review.
2. Run `.github/workflows/release.yml` in `qualify` mode on the exact merged `main` SHA with `action=qualify`, the full merged `candidate_sha`, `version=0.1.0a1`, and a durable `evidence_url` (HTTPS URL or committed `docs/` path). Omit the tag. The workflow requires `allow_prerelease=true` only in publish mode. Review the full suite, scientific/core tests, lock-pinned installed smoke, `dist/SHA256SUMS`, and `release-provenance.json`.
3. Before tagging or publishing, confirm the PyPI pending publisher and GitHub `release` environment and reviewer policy as described in `.github/PYPI_TRUSTED_PUBLISHING.md`. These settings are publication prerequisites.
4. Only after qualification and review are accepted and the owner approves proceeding, create an annotated tag `v0.1.0a1` on that same qualified SHA.
5. Run `publish` mode with `version="0.1.0a1"`, `tag="v0.1.0a1"`, `allow_prerelease=true`, `confirmation="PUBLISH 0.1.0a1"`, the exact SHA, evidence URL, and migration/rollback notes. The protected `release` environment must approve.
6. Publish mode runs qualification again on the same SHA. The protected publish job verifies that run’s wheel/sdist against `SHA256SUMS` and provenance, creates the GitHub release, stages only those two files, and uploads them to PyPI with OIDC Trusted Publishing and PEP 740 attestations without rebuilding.
7. Verify from a clean environment outside the checkout: `pip install --pre massflow-msms==0.1.0a1`, `massflow --help`, `massflow init`, and a small CSV annotation. Compare PyPI file hashes with the GitHub release `SHA256SUMS`/provenance.
8. Rollback: yank affected PyPI files (do not delete/reuse the version), delete the GitHub release, fix forward with a new pre-release/patch version/tag, and requalify.

---

## 8. GO / NO-GO

**Publication is pending.** Record the exact merged SHA, hosted CI, qualification run URL, artifact hashes, and provenance. Complete owner setup and record explicit approval before tagging or publishing. Keep the release claim limited to exploratory candidate retrieval.

---

## 9. Release-convergence verification addendum (2026-11-29)

**Integration candidate:** branch `claude/charming-thompson-mwwpck` (draft
integration PR). It combines remote `main@90335f3`, PR #149 (`9eb59cd`, version
`0.1.0a1`), PR #150 (`6aea3d1`, claim corrections), and PR #152 (`a293d1a`,
including the independently reviewed `ea64a55`), merged unedited, plus the
verification corrections below. No PR was merged into `main`, no tag was created,
nothing was published. Evidence and reproduction commands are in
`docs/validation/release-0.1.0a1/`.

**Owner decisions applied (2026-11-29):** include #152; disable absolute intensity
filtering in the `massflow init` template; keep the matchms cap and the input
provenance fixes, subject to independent review; **do not waive** the frozen
MassBank benchmark; no publish, tag or merge yet.

**Corrections on this branch (each with regression tests):**

- mzML scan polarity and native spectrum IDs were discarded by the matchms
  importer; a negative-scan query without a signed charge matched a positive
  `[M+H]+` reference (cosine 1.0). Fixed by a pyteomics-based reader in `io.py`
  (processing-semantics revision 7). Tests: `tests/test_query_input_provenance.py`,
  differential `tests/test_mzml_reader_fidelity.py`. **Flagged for independent
  review** (see below).
- Fallback query labels were numbered after quarantine. They now use the source
  ordinal. Same test file.
- Spectra emptied by peak processing were silent. They now raise a warning, the
  `empty_query_spectra_after_processing` flag, and `empty_references_after_processing`
  in build provenance. Tests: `tests/test_empty_spectra_observability.py`.
- The `massflow init` template now sets `filter_by_intensity: false`, the model
  default. Tests: `tests/test_cli.py`, `tests/test_empty_spectra_observability.py`.
- An unpinned `pip install` resolved matchms 1.0.0 and every `annotate` run failed.
  The requirement is now `matchms>=0.27.0,<1.0`; no locked version changed.
- Da-window zero-gate leak: with `min_score=0` and `min_matched_peaks=0`, cosine
  returned references outside `ms1_tolerance` as score-0 rows. #152's mask now also
  covers the Da window for user-facing searches. This reverses the previously
  documented "preserved for compatibility" behaviour. Four known-answer tests
  (`test_mathematical_proof.py` ×2, `test_scientific_validation.py` ×2) that read
  the unscored 0.0 cell as a cosine score were updated. The experimental
  consensus/cascade engines keep their pinned Da-mode MS1-gate sentinel through an
  internal sub-engine opt-in (`emit_da_ms1_gate_sentinels`); their golden outputs
  are unchanged. In ppm mode, #152 already removed the sentinel for them.
  **Flagged for independent review** as a stable-contract change.
  Tests: `tests/test_da_window_zero_gate_eligibility.py`, the updated
  `tests/test_retrieval_diagnostics.py`.

**Independent review requested for the mzML reader replacement**
(`io._mzml_spectra_with_native_identity`). Areas:

- metadata fidelity: differential tests show bit-identical peaks and identical
  matchms metadata on five encodings;
- native IDs as `query_id`/library record IDs;
- polarity precedence over an unsigned `charge state`;
- compressed inputs: zlib is tested; MS-Numpress depends on optional
  `pynumpress`, exactly as before, and is untested;
- supported formats: unchanged; `.mzML.gz` is still rejected;
- cache compatibility: revision 7 rebuilds managed caches, but explicit `.db`
  stores built from mzML under the old reader keep generated IDs and no polarity.
  Rebuild them from raw files.

**Frozen MassBank benchmark (§4.4): outstanding, not waived.** The archive could
not be fetched from the verification environment. Rerun on the exact integration
SHA, from a clean checkout with network access to `codeload.github.com`:

```bash
git checkout <integration-sha> && uv sync --locked
```

```bash
uv run python -m scripts.validation_benchmark.runner run --cache "$HOME/.cache/massflow-validation" --output "$HOME/.cache/massflow-validation/runs/ae-v1-0.1.0a1-<short-sha>" --manifest benchmarks/massbank-v1/manifest.json --manifest-sha256 66e27364488feb3e4dc74a452d964d0240d2763e1d1dd40c94ff33c400410b49 --parameters benchmarks/massbank-v1/parameters.json --parameters-sha256 096a6ea137ec010d28c5b657a7225bf57c274cc15fa0e3125166b0b5dd446738
```

- Use a new output path (runs never overwrite). The archive SHA-256
  `cb30a4aa…5529` is verified before parsing. Both pins were re-verified on
  this candidate.
- Confirm that every run-provenance record names the integration SHA with a
  clean tree.
- Compare against the frozen table in §4.4 / `benchmarks/massbank-v1/INTEGRATION.md`.
  The frozen settings (0.02 Da window, score ≥0.6, ≥3 matched peaks, MGF/MSP
  inputs with explicit query IDs, Numba off) do not exercise the ppm path (#152),
  the zero-gate mask, the mzML reader, the fallback labels or the template.
  The candidate changes they *can* reach since `97014ba` are duplicate-fragment
  quarantine (#136), the adduct/ionmode/charge polarity gate (#141) and the
  confidence-unavailable bypass (#146; no effect at the frozen q = 1.0).
- Explain any per-query difference before qualification. Record the result
  hashes and the comparison JSON as durable evidence, following
  `integrated-candidate-comparison.json`.

**Remaining qualification gates:** independent review of this branch, especially the
mzML reader; the MassBank rerun above; hosted CI and a `release.yml` qualify run
on the exact merged SHA; then the owner steps in §5 and §7 (PyPI pending publisher,
approval model, tag, publish).
