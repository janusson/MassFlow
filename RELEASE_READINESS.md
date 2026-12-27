# MassFlow Release Readiness — massflow-msms 0.1.0a1

**Assessment date:** 2026-11-17
**Target version:** `0.1.0a1` (exploratory alpha pre-release; not stable `0.1.0` and not `1.0`)
**Verified `main` baseline prior to release-prep PR:** `fd36a149433fd2ddc058b03698412d2ccd04bf53` (includes `#144`, `#145`, `#146`, `#147`, `#148`)
**Assessment:** Exploratory scope defined. Alpha release qualification is pending hosted CI and a successful `release.yml` qualification run on the exact merged SHA. Tagging and publication require separate owner approval.

> **Current status (2026-12-14).** Sections 1–10 are the historical `0.1.0a1`
> qualification record and the post-merge review reconciliation; they describe
> their own SHAs and are not evidence for the present candidate. The
> engineering-convergence record is [§11](#11-engineering-convergence-candidate-2026-12-08).
> The sequential scientific-convergence record — entropy similarity, explicit
> search domains, verified peak assignments, query acquisition metadata,
> reference-software cross-check and extended frozen-benchmark analysis — is
> `release/1.0-scientific-convergence` at code head `0b20f33`, recorded in
> [§12](#12-scientific-convergence-successor-to-pr-163-2026-12-12). The
> consolidated `0.1.0a1` candidate is PR #163 (`release/1.0-convergence`) at
> code head `65a06a7`, with combined gates, frozen-benchmark reproduction and
> installed wheel/sdist verification recorded in
> [§13](#13-consolidated-1-0-convergence-candidate-2026-12-14). No section
> changes the production default or confidence semantics; no merge, tag or
> publication has been performed.
>
> **Update (2026-12-17):** PR #168 merged the consolidated baseline to `main` at
> `cd1bbc81cfedfcd39a4da714faf499f6c8004303` (tree identical to qualified
> candidate `82c31ca`). Keep this file as historical evidence; the current
> software-baseline assessment and remaining release blockers are in
> [`docs/release/2026-12-17-convergence-readiness.md`](docs/release/2026-12-17-convergence-readiness.md).
> No tag or package publication is authorized.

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

## 9. Release-convergence verification addendum (2026-11-29 / 2026-11-30)

**Integration candidate:** branch `claude/charming-thompson-mwwpck`, draft PR #153.
It combines remote `main@90335f3`, PR #149 (`9eb59cd`, version `0.1.0a1`), PR #150
(`6aea3d1`, claim corrections) and PR #152 (`a293d1a`, including the independently
reviewed `ea64a55`), merged unedited, plus the corrections below. No PR was merged
into `main`, no tag was created, nothing was published. Evidence, probes and
reproduction commands are in `docs/validation/release-0.1.0a1/`.

**Owner decisions applied:**

- Include #152.
- Disable absolute intensity filtering in the `massflow init` template.
- Keep the matchms cap and the input-provenance fixes, subject to review.
- Remove unscored zero rows from cosine results.
- Make eligibility explicit and Da/ppm-consistent instead of keeping a sentinel
  contract for the experimental engines.
- **Do not waive** the frozen MassBank benchmark.
- No publish, tag or merge.

### Scientific decisions: eligibility and missing scores

A computed zero similarity, a precursor-ineligible pair and an unevaluated pair
are distinct states.

- **Classical cosine (every caller).** Results contain only pairs that the MS1
  window (Da `ms1_tolerance` or `resolution_ppm`) submitted to scoring, identically
  in both modes. A computed 0.0 is returned at zero gates; a prefilter-rejected pair
  is never returned and is counted as `prefilter_rejected`.
- **Consensus (experimental).** A pair is a candidate only when every participating
  sub-engine evaluated it, and the score is the weight-normalized mean of those
  computed scores.
  - Rationale: consensus asserts agreement of scores for one identity hypothesis.
    An engine whose own gate excluded the pair has not supplied a 0.0 similarity.
    Averaging in an invented 0.0 manufactures intermediate confidence (the old Da
    result, 0.5). Renormalizing away that engine's exclusion drops a precursor
    constraint (the old ppm result, 1.0).
  - A failed sub-engine is excluded from participation and flagged
    (`consensus_subengine_failed:<engine>`). Modified cosine's freedom from a
    precursor window is legitimate on its own; inside consensus with cosine, the
    precursor window applies.
- **Cascade (experimental).** Survival is per (query, reference) pair, so results
  no longer depend on batch composition on the exact path. HNSW retrieval and the
  stage-failure fallback are documented exceptions.
- **Effect on the golden fixture.** These entries were regenerated through the
  independent reference implementation; no other golden entry changed:
  - consensus 36 → 25 rows, competing queries 6 → 5 (the +100 Da shifted query has
    no consensus-eligible pair);
  - decoys symmetric 5/5, with computed 0.0 scores;
  - cascade equals the cosine-eligible subset (here identical to the cosine export).

### Corrections on this branch (each with regression tests)

- **mzML reader** (`io._mzml_spectra_with_native_identity`). It keeps the scan
  polarity as `ionmode` (precedence over an unsigned charge) and the native ID as
  the query label (processing-semantics revision 7).
  - Native IDs are file-local and are **not** library record IDs (independent
    review finding 1: merged mzML libraries crashed `annotate`).
  - Differential tests against matchms on five encodings.
- **Fallback query labels** use the source ordinal and go through the same dedup
  loop as real IDs.
- **Empty spectra.** Spectra emptied by peak processing produce a warning. The file
  is flagged `degraded` only when every query is empty. Emptied references are
  recorded in build provenance.
- **`massflow init`** template: `filter_by_intensity: false`.
- **Dependencies:** `matchms>=0.33.1,<1.0`.
  - matchms 1.0.0 broke every `annotate` run.
  - Below 0.33.1, `sparse_array(progress_bar=...)` fails and psims (needed by
    pyteomics >= 5 for mzML) is absent.
  - No locked version changed.
- **Explicit `.db`/`.sqlite` stores** holding records built under an earlier
  processing-semantics revision, or with no attributable build provenance, now
  produce a warning naming the oldest revision. `db merge` records each input's
  revision; re-review findings A and B were fixed with tests.
  Pre-revision-7 mzML stores may hold negative-mode records labelled positive and
  must be rebuilt.
- **Decoy diagnostics** count only scored decoy pairs.
- **Eligibility policy** as above. Tests: `tests/test_eligibility_states.py`,
  `tests/test_da_window_zero_gate_eligibility.py`, and the rewritten contract tests
  in `test_scientific_validation.py`, `test_mathematical_proof.py`,
  `test_retrieval_diagnostics.py` and `test_record_identity_consensus.py`.

### Independent review

A separate reviewer agent reviewed `abe0b60` against `90335f3`.

| Finding | Disposition |
| --- | --- |
| 1. BLOCKER: mzML native IDs collide as library record IDs | Fixed, with a test |
| 2. BLOCKER: stale sentinel claims in docs | Fixed |
| 3. MAJOR: legacy mzML stores silently lose matches | Warning plus corrected changelog wording |
| 4. MAJOR: matchms floor too low | Raised to 0.33.1 |
| 6. MINOR: charge re-signing undocumented | Docs fixed |
| 7. MINOR: decoy diagnostics counted unscored cells | Fixed, with a test |
| 8. MINOR: cascade batch claim overstated | Qualified |
| 9, 10. NIT: one empty scan degraded the whole file; fallback labels bypassed dedup | Fixed |
| 5. MINOR: conflicting polarity terms resolved silently | Documented; **deferred** |
| 11. NIT: dense-mask memory | No action; measured |
| 12. NIT: lock header revision | No action; `uv lock --check` passes |

For finding 5, the resolution is deterministic (scan term wins; with both terms,
the charge decides) and fails closed only for adduct-vs-ionmode conflicts.

### Eligibility-mask overhead

The dense boolean mask is allocated only when both gates are zero. At 10k
references × 100 queries the candidate's zero-gate search takes 0.08 s with a
24 MiB peak (mask 1 MiB). `main` takes 124.7 s with a 716 MiB peak, because it
returned every unscored cell. See
`docs/validation/release-0.1.0a1/benchmark/eligibility-overhead-results.txt`.

### Frozen MassBank benchmark (§4.4)

The pinned archive (`cb30a4aa…5529`) is not reachable through this environment's
codeload proxy, but it is reproduced **byte-identically** from the pinned commit:

```bash
git init mb && cd mb && git remote add origin https://github.com/MassBank/MassBank-data && git fetch --depth 1 origin 705afb7bccc3b2c42410a744eef73674716a60ef
```

```bash
git archive --format=tar --prefix=MassBank-data-705afb7bccc3b2c42410a744eef73674716a60ef/ 705afb7bccc3b2c42410a744eef73674716a60ef | gzip -cn > "$HOME/.cache/massflow-validation/massbank-705afb7bccc3b2c42410a744eef73674716a60ef.tar.gz"
```

The runner re-verifies the SHA-256 before parsing. The run uses the unchanged
manifest and parameter pins (see the command in `benchmarks/massbank-v1/README.md`).
Per-query comparison: `docs/validation/release-0.1.0a1/benchmark/compare_frozen.py`.

**Result on the final candidate `c32a4fe` (clean tree; matchms 0.33.1, numpy
2.2.6, pyteomics 4.7.5; 172 s):** it reproduces the frozen table exactly, with
**zero per-query differences** in state, call, top-1 correctness, true-structure
rank, top structure, distinct structures and best score (|Δ| ≤ 2.2e-16) on all
four arms. The same zero-difference result was obtained on `6b59fab` and `100516e`.

| Arm | Exact top-1 | Exact top-5 | Candidate calls | Absent-truth calls |
| --- | --- | --- | --- | --- |
| Present cosine | 52/99 | 53/99 | 55 | — |
| Present modified cosine | 27/99 | 46/99 | 92 | — |
| Mixed cosine | 26/49 | 27/49 | 29 | 2/50 |
| Mixed modified cosine | 16/49 | 21/49 | 91 | 46/50 |

Accounting is unchanged: 100 attempted, 8 minimum-peak drops, 1 prespecified
leakage exclusion, 92 scored. Confidence remains uncalibrated: cosine
`unavailable` (0 decoy competitions), modified cosine `estimated_uncalibrated`.
This is descriptive cohort evidence with depositor labels, not identification
validation. Evidence: `docs/validation/release-0.1.0a1/benchmark/run-c32a4fe/`
(per-arm outcomes and metrics, an artifact SHA-256 index, `leakage.json`) and
`comparison-c32a4fe.json`.

**Final gates on `c32a4fe` (Linux x86_64, Python 3.13.18):**

- Full suite: 1872 passed, 7 skipped (4 need ML extras; 3 need a minimal-DB
  fixture that is never generated, also skipped in CI); 84.06 % coverage.
- Core: 412 passed. Scientific: 484 passed.
- ruff, format, mypy, `uv lock --check` and strict MkDocs are clean.
- Wheel `8c2d7777…1614` and sdist `0dff67ed…ee13` built.
- Installed outside the repository, lock-pinned and unpinned (matchms 0.34.0,
  numpy 2.5.5, polars 2.2.0, pyteomics 5.0.2): `pip check` clean, and the evidence
  workflows give identical outcomes in both. The unpinned installed package passes
  741 core/scientific tests.
- Hosted CI: see PR #153.

Details: `docs/validation/release-0.1.0a1/logs/c32a4fe/`.

**Remaining qualification gates:** hosted CI on the final head, a `release.yml`
qualify run on the exact merged SHA, then the owner steps in §5 and §7 (PyPI
pending publisher, approval model, tag, publish).

## 10. Post-merge reconciliation of the Gemini swarm review (2026-11-30)

PR #153 was merged by the owner as `a47feb7` (candidate `676e075`). An
independent Gemini/Antigravity review of `6b59fab` was reconciled afterwards on
branch `claude/charming-thompson-mwwpck`, commits `1767792`…`7b8aa6a` on top of
`a47feb7`. These corrections are **not in `a47feb7`**.

- **B-01, mzML polarity.**
  - The PSI mzML 1.1 mapping allows scan polarity only on the spectrum (directly or
    via referenceable parameter groups). Genuine ProteoWizard output was already
    handled.
  - Pre-1.0 and non-conformant writers put polarity on the nested `scan`; that case
    produced a cross-polarity match end to end (reproduced).
  - Fixed: polarity is read at both levels, and contradictions are quarantined.
- **B-03, query identity.**
  - The reported label collision was fixed earlier (`100516e`).
  - A remaining attribution hazard is fixed: the CSV now carries `query_source_id`
    and `query_source_index`, independent of display labels.
- **C-01, docs.** Six invalid configuration examples were corrected, and a schema
  test now covers every documentation block.
- **C-03, wizard.** Filters are applied only when explicitly enabled, the q-value
  cutoff is described as uncalibrated, and the default algorithm is `cosine`, as in
  the model and `init`.
- **B-02 (#132).** Per-category `rejection_counts` are now in the report sidecar.
  #137 is not merged.
- **D-01, memory.** Measured peak RSS is documented. It scales at about 0.5 MiB per
  MS2 spectrum in a query file (10k queries ≈ 5.1 GiB); split large files. Query
  batching is deferred.
- **D-03.** matchms `parsing_utils` imports verified on 0.33.1 (lock) and 0.34.0
  (unpinned). No vendoring.
- **A-04.** Already resolved in `abe0b60`. Consensus and cascade are symmetric
  between Da and ppm, and documented as experimental.

**Verification on `7b8aa6a`:** see `docs/validation/release-0.1.0a1/logs/7b8aa6a/gates.txt`.

- Full suite: 1910 passed, 84.53 % coverage. Core: 426 passed. Scientific: 495 passed.
- Static checks and strict MkDocs are clean.
- Frozen MassBank benchmark: zero per-query differences.
- Installed wheel: lock-pinned and unpinned outcomes are identical, and the unpinned
  install passes 755 core and scientific tests.

**Not reconciled:**

- The Gemini report and its benchmark artifacts were not available to this session
  (they were not on the PR, in the repository, Drive or Notion). Only findings
  described in the owner's instructions were assessed.
- Gemini's benchmark run is **not verified**.

## 11. Engineering-convergence candidate (2026-12-08)

Consolidated review candidate for the next release step. It integrates the
outstanding engineering corrections and closes issue #159. It does **not**
change scoring mathematics, scientific thresholds, FDR or confidence semantics,
or the fixed 5 ppm chemical-consistency policy. The pipeline's default algorithm
is unchanged; the interactive wizard now defaults to the same `cosine` value as
`SimilarityConfig` (it previously disagreed with the pipeline default).

- **Base (`origin/main` at the start, verified by `git ls-remote`):**
  `a685b859b6190cfb6f85fb1dd074c5ce255d757e` (merge of PR #162).
- **Current `origin/main` merged in:** `431c146a29087d67050da642a8685f2c88183269`
  (owner 1.0 vision and terminology; documentation and the `pyproject.toml`
  description only, no source changes), merged at `bd9f8f3`.
- **Code head verified below:** `bd9f8f3c2d9fcc319c9c2019836b413c66341bd6`.
- **Candidate tip:** branch `release/1.0-convergence`. The commits above the
  verified code head change documentation and validation logs only; they do not
  alter code.
- **No PR was merged, no tag was created, and nothing was published.**

### 11.1 Integrated work

| Source | Disposition | Notes |
| --- | --- | --- |
| PR #155 (polarity, query identity, rejection counts, release corrections) | Integrated in full | mzML polarity read at spectrum and scan level with contradictions quarantined; `query_source_id`/`query_source_index` exported independently of display labels; per-category `rejection_counts`; corrected docs/config examples and wizard defaults |
| PR #156 (inert configuration warnings) | Integrated in full | Inert settings are reported instead of silently ignored |
| PR #157 (SQLite record identity, transaction ownership, legacy ambiguity) | Integrated, reconciled with #162 | `original_id` index, append/merge disambiguation, explicit `disambiguate_record_ids()`, `AmbiguousSpectrumIdError`, transaction-owning write methods. Only the two documentation files conflicted with #162; both descriptions were kept |
| PR #137 + issue #132 (raw precursor rejection categories and provenance) | Integrated, refined | Distinct `precursor_nan`, `precursor_positive_infinity`, `precursor_negative_infinity`, `precursor_non_positive`, `precursor_non_numeric`; bounded category counts, source-identified JSONL ledger, reference quarantine counts in build lineage. The merged taxonomy replaced main's coarser `precursor_nonfinite`/`nonpositive`/`nonnumeric` |
| PR #154 (post-alpha maintenance) | Applicable parts integrated | Partial-processing-drop warning + tests, release-process acceptance evidence, historical labelling of `docs/release/1.0-readiness.md`, installed-package tutorial that removes the overstated FDR claim. Applied on top of the merged stack, not cherry-picked verbatim |
| PR #158 (repository hygiene) | Integrated in full | `.gitignore`/`.repomixignore` for local agent worktrees and dated exports; AGENTS.md corrections |
| PR #161 (filelock 4.2.1 → 4.3.0) | Deferred | Only `uv.lock` changes, and `filelock` is required solely by the optional `[ml]` (`torch`) extra. The bump is unrelated dependency churn for this candidate and does not touch the core/qualified surface. Its own CI run passed on its base |
| PR #92, #89, #88, #86, #80 | Unchanged | Advisory preflight and the experimental network stack stay out of scope |
| Issue #160 | Preserved | #162's staging-file merge, WAL-snapshot publication, and rollback behaviour are retained; the combined tests below re-verify them alongside record identity |

### 11.2 Issue #159 — prepared-library generations

`prepare_library` previously normalized a raw library into
`<output>/<stem>_library.db|.zarr` and replaced it in place on every rebuild.
Two sources named `library.msp` collided, and a rebuild could change the rows a
worker read after run provenance recorded the old library.

A raw library is now normalized into an immutable generation,
`<output>/libraries/<generation id>/<stem>_library.db|.zarr`, where the id
hashes:

- the resolved source path,
- the source content SHA-256,
- the processing fingerprint (processing semantics revision 7), and
- the storage backend.

Details:

- Builds stage inside the generation root and publish with one atomic directory
  rename after the store is validated and the source is re-hashed. The source
  changing mid-build raises `LibrarySourceChangedError` and publishes nothing.
- A generation is never replaced. A concurrent build of the same id validates
  and reuses the published generation; a different id is a different directory,
  so an active run's `LibrarySpec` keeps reading its own data.
- Superseded generations are retained. There is no automatic deletion; remove a
  generation directory only when no run uses it.
- `LibrarySpec` carries `managed_generation` and the generation's source
  `managed_source_sha256`. The per-file sidecar
  (`library.store.managed_generation` / `source_sha256`), `run_provenance.json`
  (`prepared_library`), and `library_builds.details` name the same generation and
  source digest that the workers opened.
- A published generation is validated against the manifest it was published
  with: the manifest's `spectrum_count` must match the store, and a missing,
  truncated, or empty store is reported instead of being opened (opening would
  create a SQLite schema or Zarr group inside the immutable directory).
- User-supplied `.db`/`.sqlite`/`.zarr` stores are still opened where the user
  put them, their records are never reprocessed or rewritten, and they report
  `managed_generation: null`. Opening a SQLite store still applies MassFlow's
  own additive schema/index upgrade in place (as documented at the top of
  `database.py`), so a read-only library file must be writable or copied first.
- Zarr and hybrid generations keep their companion arrays inside the same
  immutable directory. No new storage architecture or cleanup policy was added.

Behaviour change to note for users: prepared caches written by earlier versions
at the old `<stem>_library.*` paths are no longer reused. They are left on disk
and can be deleted manually.

### 11.3 Regression tests added

- `tests/test_library.py`: same-basename sources in one output directory get
  distinct generations and read their own data; processing changes and source
  edits publish new generations while the earlier one stays readable; backend
  switches publish separate SQLite/hybrid/pure-Zarr generations; a failed or
  interrupted publication leaves the previous generation and publishes nothing;
  retry publishes once; a source mutated mid-preparation is rejected; the
  manifest binds source path, content SHA-256, fingerprint, backend, and count;
  reuse does not rewrite generation files; a generation whose store lost rows is
  rejected against its manifest; a zero-byte or empty store is rejected without
  being re-initialized. The old mutable-cache tests (in-place rebuild, promotion
  rollback, companion removal) were replaced, not weakened.
- `tests/test_db_combined_correctness.py`: real SQLite + real CLI — merge with a
  record id shared by two inputs yields unique ids that each resolve to their
  own precursor; a merged store still annotates end to end; `db build` append
  keeps ids unique; a failed identity repair preserves the existing destination
  and records no lineage; an ambiguous legacy store fails annotation closed
  without rewriting it.
- Existing #157/#162 suites (`test_database.py`, `test_db_lineage.py`,
  `test_cli_db_merge_atomicity.py`, `test_zarr_hybrid.py`) were re-run unchanged
  against the combined tree.

### 11.4 Verification actually run on `bd9f8f3`

All commands were run from the candidate worktree on macOS 27 arm64, Python
3.13.18, with `uv sync --all-extras --frozen`.

| Command | Exit | Result |
| --- | --- | --- |
| `uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v` | 0 | 1988 passed, 8 skipped, 35 deselected; coverage 84.89% |
| `uv run pytest -m scientific -v` | 0 | 495 passed |
| `uv run pytest -m core -v` | 0 | 485 passed |
| `uv run ruff check .` | 0 | clean |
| `uv run ruff format --check .` | 0 | 177 files formatted |
| `uv run mypy .` | 0 | no issues in 186 files |
| `uv lock --check` | 0 | lock in sync (unchanged) |
| `uv run mkdocs build --strict` | 0 | built |
| `git diff --check` | 0 | clean on the working tree and on `origin/main...HEAD` |
| targeted storage/backend suites (`test_zarr_hybrid`, `test_zarr_store`, `test_storage_contract`, `test_library`, `test_cli_library_build`, `test_fragment_window`, `test_retention_cache_integration`, `test_charge_adduct_consistency`, `test_spectral_record_provenance`, `test_retention_time_units`, `test_db_combined_correctness`, `test_cli_db_merge_atomicity`, `test_database`) | 0 | 401 passed, 1 deselected |

### 11.5 Installed-artifact verification

`uv build` produced `dist/massflow_msms-0.1.0a1-py3-none-any.whl`
(SHA-256 `d1dbf79b9acf3b1a98fa3fd72fe6b11bdba5a1a486bd45eac68d08bffcd9cad5`) and
the sdist. The wheel was installed without extras into a fresh Python 3.13
virtual environment outside the checkout (`/tmp/massflow-final-venv`):

- the package imported from that environment's `site-packages`; core does not
  require RDKit directly and the streaming protobuf modules imported;
- `massflow --help` and `massflow init` succeeded;
- `massflow db build` produced real stores and `massflow db inspect` reported
  their configuration; `massflow db merge` then merged two stores after a record
  id was forced to collide: the destination held four records with four unique
  ids and each precursor stayed with its own spectrum;
- `massflow annotate` over a raw MSP library published one generation and wrote
  a sidecar and `run_provenance.json` whose `prepared_library` names that
  generation; the report status was the expected `degraded` (`decoy_null_empty`,
  `fdr_uncalibrated`) for a two-spectrum library;
- a second source also named `library.msp`, in a different directory, produced a
  second generation; both specs kept reading their own compound names;
- editing the source produced a third generation with the new record while the
  first generation still read its original two records; rerunning the unchanged
  source left every published manifest byte-identical;
- `storage_backend: hybrid` published a generation containing
  `generation.json`, the SQLite metadata store, and its paired `.zarr`;
- pointing `library_path` at a user-supplied `.db` opened it in place, reported
  `managed_generation: null`, and created no generation directory;
- truncating the published generation's store and rerunning exited 1 with
  `not a usable SQLite database` and left the file at zero bytes (it was not
  re-initialized), and deleting a stored row made the next run exit 1 with
  `manifest records 2 spectra but the store has 1`.

### 11.6 Hosted CI status

- `main` at `a685b85` (run `47852582786`) is reported as a failure because the
  `test (macos-latest, 3.13)` job was **cancelled with zero recorded steps**;
  Linux tests, lint/lockfile, smoke, and the installed-wheel contract all
  passed. A job that never started a step is an infrastructure/queue signal, not
  an application failure. This candidate's local run is macOS arm64, so the
  macOS suite has been exercised here.
- Local failures were fixed rather than retried: the two integration problems
  found on the combined tree were (a) `zarr`/`hybrid` generations being validated
  before their manifest was written, and (b) tests asserting the old mutable
  cache paths, both corrected above.
- **Hosted CI on the candidate head `a395bdc45621a30c723a90f769bc382f1d5bc414`
  (run `48093021030`) passed every job:** `lockfile-and-lint`, `smoke`,
  `installed-wheel-contract`, `test (ubuntu-latest, 3.13)`, and
  `test (macos-latest, 3.13)` (8m13s). That is the first full macOS run on the
  candidate and confirms the earlier macOS cancellations were queue/infrastructure
  rather than application defects. The commit above `a395bdc` updates this file
  only.
- An independent review of the branch found one real defect on the generation
  reuse path (a damaged generation was trusted and a zero-byte store was
  re-opened, re-creating its schema and allowing an all-Unknown success). It is
  fixed and covered by the manifest/completeness checks and tests above.

### 11.7 Remaining blockers (owner action)

1. **Merge/release authorization.** The branch is a draft candidate. No merge,
   tag, publication, or issue closure was performed; PRs #154–#158 and #137
   remain open for the owner to close or redirect after review.
2. **Hosted CI on the pushed head**, including the macOS job. The a685b85 macOS
   cancellation must be re-observed on a run where the job actually starts.
3. **`release.yml` qualification** on the exact merged SHA, then the publication
   prerequisites already listed in §5 and §7 (PyPI trusted publisher, release
   environment reviewer model, tag, publish).
4. **Dependency bump #161** stays a separate, optional-ML-only decision.
5. **Generation retention** is intentionally manual; long-lived output
   directories accumulate one directory per distinct source content,
   processing fingerprint, and backend.

## 12. Scientific-convergence successor to PR #163 (2026-12-12, verified 2026-12-14)

This section records the 1.0 scientific/engineering convergence work on
`release/1.0-scientific-convergence`, a single successor branch to PR #163. It
does not merge, tag, publish or change the production default. Base:
`e164cf89b2c7395f85fa741495e443084867aa77` (PR #163 head). Main at the start:
`431c146a29087d67050da642a8685f2c88183269`.

### 12.1 Recovered versus new work

Recovered from `claude/peak-assignments-on-pin` (`ca3a5fe`) after verifying it
was already numerically synced into the PR branch:

- the published spectral-entropy equations and conventions in
  `src/MassFlow/spectral_entropy.py`;
- the reviewed greedy-assignment reconstruction in
  `src/MassFlow/peak_assignment.py` (matchms source fingerprint, score/match
  equality, tie and duplicate-peak behaviour).

New in this branch:

- `spectral_entropy` as a supported classical engine path, weighted or
  unweighted, with explicit noise filtering, deterministic maximum-cardinality
  one-to-one matching, and undefined-pair accounting. The historical
  within-spectrum >2×tolerance refusal was removed: dense peaks are matched
  deterministically, never silently merged or used to reject a record.
- `search_domain: identity|hybrid`, with omission preserving each algorithm's
  historical effective candidate set. Explicit domains score exhaustively and
  skip the experimental Numba prefilter.
- Bounded, verified `peak_assignments` on retained results, with explicit
  unavailable/not-generated states, plus `search_semantics` provenance.
- Entropy/domain coverage in the frozen benchmark runner (schema 2), two frozen
  parameter files, a per-query comparison builder, and a greedy-versus-optimal
  assignment diagnostic.

### 12.2 Scientific decisions

- Equations follow Li et al., *Nat. Methods* 18, 1524–1531 (2021):
  `S = -Σ I ln I` on sum-normalised peaks; unweighted
  `1 - (2S_AB - S_A - S_B)/ln 4`; weighting `I**(0.25 + 0.25S)` when `S < 3`.
  Tests also evaluate the reference implementation's equivalent
  `f(x)=x log2 x` form.
- Matching is deterministic and one-to-one. Each peak takes the lowest-m/z
  unmatched partner inside the inclusive fragment tolerance; the rule is
  maximum-cardinality and is checked against exhaustive enumeration. The
  authoritative reference implementation (Yuanyue Li, `ms_entropy` 1.6.2) uses
  the same two-pointer one-to-one matching and equations, but its default
  cleaning first centroids peaks within `2×` tolerance. MassFlow deliberately
  does not centroid implicitly: it retains the submitted peak list and applies
  the one-to-one rule directly. On spectra already separated by more than
  `2×` tolerance, weighted and unweighted scores match `ms_entropy` 1.6.2 to its
  float32 precision (see §12.6); on dense lists the difference is the stated
  implicit centroiding, not the equations or matching rule.
- Undefined entropy (no positive intensity, non-finite peak values) is counted
  and excluded, never emitted as `0.0`. A defined disjoint pair can still be a
  computed `0.0`.
- Candidate eligibility (`search_domain`), scoring algorithm and ranking/reporting
  are separate. The fixed 5 ppm chemical-metadata consistency policy is unchanged
  and distinct from configurable precursor search tolerance.
- Greedy peak assignment remains production. On 6,466 measured pairs,
  `CosineHungarian` changed 2 scores (max Δ 0.00524) and 0/100 top-1 chemical
  structures; it was 1.74× slower on the bounded sample. The extra complexity is
  not justified.

### 12.3 Benchmark evidence

- All reported runs were repeated on the clean branch head `7a0fc7f`; the
  benchmark provenance records that commit with `dirty: false`.
- Historical cosine/modified-cosine reproduction on the frozen cohort: all four
  arms matched every committed count and every per-query top-1/top-5/rank/best
  score (zero differences).
- Four-method comparison under explicit identity and hybrid domains is recorded
  in `benchmarks/massbank-v1/SCORING-1.0.md` and the two
  `scoring-*-comparison.json` ledgers.
- Headline diagnostic result: under identity eligibility, entropy unweighted
  reached 28/49 mixed top-1 with 1/50 absent calls, versus cosine 26/49 with 2/50
  and modified cosine 16/49 with 46/50 under its hybrid default. Under hybrid
  eligibility, entropy had fewer wrong top-1 results than cosine or modified
  cosine, but the domain itself increased false calls for every method.
- This cohort does not support changing the default to modified cosine: its
  hybrid all-reference behaviour called 91/99 eligible queries and assigned an
  absent truth in 46/50 removed-truth queries. Suggested default remains cosine
  with the historical per-algorithm domain policy; entropy is the qualified
  advanced method, weighted by default per the publication, with unweighted
  available.

### 12.4 Verification actually run (macOS arm64, Python 3.13.18)

| Command | Result |
| --- | --- |
| `uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v` | 2034 passed, 8 skipped, 35 deselected; coverage 85.26% |
| `uv run pytest -m core -v` | 491 passed |
| `uv run pytest -m scientific -v` | 522 passed |
| `uv run ruff check .` | clean |
| `uv run ruff format --check .` | 185 files formatted |
| `uv run mypy .` | no issues in 194 source files |
| `uv lock --check` | in sync |
| `uv run mkdocs build --strict` | built |
| `git diff --check` | clean |
| Wheel build/install, core `massflow annotate` for cosine/modified_cosine/entropy weighted+unweighted, `db build/inspect/merge` | exit 0; assignments and provenance inspected |
| Sdist build/install, entropy `annotate`, `db build/inspect` | exit 0 |

Artifacts from the final tree: wheel SHA-256
`d09935cfb5da9446797170417d57a59a7548dae52befd3b2fcf4187dcba838d5`;
sdist SHA-256
`8ca30ca3781a400da11c2e71c0bb8885b47a6a3938e5ee0ab6c1437e4a3f78e0`.
Installed CLI workflows ran outside the source checkout in fresh venvs. The
installed runs used dependency ranges rather than the repository lock, so their
scientific output is a plumbing check, not a lock-qualified numerical run.

### 12.5 Remaining blockers and recommendation

Remaining owner/review actions:

1. Independent review of the exact branch tip (scientific and engineering).
2. Hosted CI on the pushed branch, including macOS.
3. Owner decision on the default: this evidence supports keeping cosine rather
   than switching to modified cosine. No default change was made.
4. Owner release authorization and the existing guarded release workflow; no
   merge, tag or publication was performed.

The frozen 1.0 scoring/reporting scope on this branch is complete. The candidate
is **ready for independent 1.0 review**, not for publication. The benchmark
remains a diagnostic cohort, not identification validation or calibrated FDR.

### 12.6 Final scoring/reporting completion and verification (2026-12-14)

Code head: `0b20f334558a1f1b88aa7baa9a195222348f1e58`
(`3ef3cbc` query-metadata/reporting/edge-case changes plus `0b20f33`
normal-range rounding preservation). Base: `1e2a385`. Branch:
`release/1.0-scientific-convergence`, a sequential continuation of the PR #163
branch; PR #163 itself was not modified.

Changes in this pass:

- `query_metadata` is now exported as an additive JSON column beside
  `reference_metadata`, retaining available query acquisition metadata
  (instrument, collision energy, ionmode, source locators) without changing
  reference identity or scoring. Tests verify JSON-safe normalization and the
  golden compatibility allowlist.
- Entropy normalization handles extreme finite intensity ratios without
  `0 * log(0)` NaN or math-domain errors; normalized zero probabilities are
  masked and overflow-safe rescaling is used only when the finite total
  overflows. Normal-range results are bit-identical to the prior module on 800
  random pairs and on all 9,811 frozen-run candidate rows.
- The spectral-entropy documentation now accurately states the `ms_entropy`
  1.6.2 convention (shared equations and two-pointer matching; implicit
  `2×` tolerance centroiding in reference cleaning that MassFlow deliberately
  does not perform).
- New tests cover rescaling, peak-permutation invariance, symmetry, score
  bounds, duplicate m/z peaks, empty/zero/invalid inputs and dense-peak
  stability. The scientific and core lanes gained 5 and 1 tests respectively.
- `scripts/compare_entropy_reference.py` cross-checks against pinned
  `ms_entropy==1.6.2` (PyPI sdist SHA-256
  `e8848a08c1cc54836db9c562de33d1838cf4a7959dda96ea37fd101519a2aafb`): 200
  sparse synthetic pairs had maximum absolute differences 4.65e-08 weighted
  and 4.99e-08 unweighted (acceptance 1e-6, reference float32 arithmetic). A
  dense-peak example records the implicit-centroiding difference
  (reference 0.97156155 vs MassFlow 0.84776538).
- `scripts/validation_benchmark/scoring_1_0_summary.py` and
  `benchmarks/massbank-v1/scoring-1.0-analysis.json` add top-10, MRR,
  connectivity/acquisition-record ranking levels, candidate-pool summaries,
  collision-energy and raw-peak-count strata, and pairwise top-1 disagreement
  counts/examples. All rates retain numerator and denominator. The frozen corpus
  is uniformly positive `LC-ESI-QTOF` `[M+H]+`, so instrument and polarity
  contrasts are not available; ion-level ranking is not separately justified
  because there is no independent ion-species truth.
- Both frozen benchmark parameter sets were rerun on clean HEAD `0b20f33`
  (`ae-v1-scoring-identity-0b20f33`, `ae-v1-scoring-hybrid-0b20f33`) and
  compared with the previous clean head `7a0fc7f`: all 16 method-arm result
  files and all 9,811 candidate rows matched with zero score and zero outcome
  differences. Regenerated comparison ledgers and the extended analysis are
  committed under `benchmarks/massbank-v1/`.
- `scripts/compare_peak_assignment.py` was repeated on the cached frozen corpus:
  2/6,466 pairs differed, maximum Δ 0.005240176809218677, 4/100 acquisition-record
  top-1 changes and 0/100 chemical-structure changes; greedy 0.0775 s vs
  Hungarian 0.1348 s (1.74×). Greedy remains the production scorer.
- No default change was made. The frozen cohort still does not support switching
  the default to modified cosine: hybrid modified cosine called 91/99 eligible
  queries and assigned an absent truth in 46/50 removed-truth queries, with
  15.3–16.9 distinct structures per called query. Cosine remains the default;
  entropy is the qualified advanced method with weighted default and unweighted
  option.

Verification actually run on clean code head `0b20f33` (macOS 27 arm64,
Python 3.13.18, `uv sync --all-extras --frozen` environment):

| Command | Exit | Result |
| --- | --- | --- |
| `uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v` | 0 | 2040 passed, 8 skipped, 35 deselected; coverage 85.22%; 119.48 s |
| `uv run pytest -m core -v` | 0 | 492 passed, 1591 deselected; 13.43 s |
| `uv run pytest -m scientific -v` | 0 | 527 passed, 1556 deselected; 13.09 s |
| `uv run ruff check .` | 0 | clean |
| `uv run ruff format --check .` | 0 | 187 files already formatted |
| `uv run mypy .` | 0 | no issues in 196 source files |
| `uv lock --check` | 0 | in sync |
| `uv run mkdocs build --strict` | 0 | built |
| `git diff --check` | 0 | clean |
| `uv run massflow annotate --config tutorial/tutorial_config.yaml` | 0 | completed; expected degraded decoy-null warning |
| identity frozen benchmark rerun (`scripts.validation_benchmark.runner`) | 0 | 109 s; exact reproduction vs `7a0fc7f` |
| hybrid frozen benchmark rerun (`scripts.validation_benchmark.runner`) | 0 | 280 s; exact reproduction vs `7a0fc7f` |
| `scripts.compare_entropy_reference.py` with `ms_entropy==1.6.2` | 0 | sparse max Δ 4.65e-08 / 4.99e-08; dense difference recorded |
| `scripts.compare_peak_assignment.py` rerun | 0 | exact counts/deltas reproduced; 1.74× runtime ratio |

The prior `7a0fc7f` gate table in §12.4 and artifacts in §12.4 remain historical
evidence for that head. Installed wheel/sdist verification for the current head
is recorded in §12.7.

### 12.7 Installed wheel and sdist verification (2026-12-14)

Built from the clean tree at evidence commit
`3afc9d6ef92fc9153020815a60ec189dc428d888` (code head `0b20f33`; no source
changes after that head):

| Artifact | SHA-256 |
| --- | --- |
| `massflow_msms-0.1.0a1-py3-none-any.whl` | `fa551c081e24ebaa2dfbd47aefe28e8dfd5aedd22be99b28f12eeae20a70831d` |
| `massflow_msms-0.1.0a1.tar.gz` | `545365ac034117912d1820ad1b8a63d407b306df6eb2182cfcec486bbcbd903a` |

Each artifact was installed separately into a fresh Python 3.13.18 virtual
environment outside the checkout (`/tmp/massflow-wheel-3afc9d6`,
`/tmp/massflow-sdist-3afc9d6`) with `uv pip install`; `uv pip check` reported
all packages compatible. Both resolved dependency ranges rather than the
repository lock (matchms 0.34.0, numpy 2.5.5, rdkit 2026.9.3), so the installed
smoke is a plumbing/export check, not a lock-qualified numerical qualification.

Wheel checks: `MassFlow` imported from the isolated site-packages, RDKit and the
generated gRPC/protobuf modules imported, `massflow --help`, `massflow init`,
the removed `massflow tutorial` command exited nonzero, and the installed CLI
ran the tutorial config (exit 0; expected degraded decoy-null warning). On
installed inputs, `massflow annotate` passed for `cosine`,
`modified_cosine`, `spectral_entropy` weighted and unweighted; each CSV carried
`similarity_algorithm`, resolved `search_domain`, `query_metadata` and
`peak_assignments` (`status: available`), and `run_provenance.json` carried
`search_semantics`. `massflow db build`, `db inspect` and `db merge` succeeded.

Sdist checks: `MassFlow` imported from the isolated site-packages, `massflow
--help` and `massflow init` succeeded, the tutorial annotation exited 0, an
unweighted `spectral_entropy` annotation produced an available verified
assignment payload, and `db build` / `db inspect` succeeded.

Both artifacts and the clean-tree build were produced after the full gate run
on `0b20f33`; the docs-only commits after `0b20f33` do not modify source,
tests, configuration, lockfile or package metadata.

## 13. Consolidated 1.0-convergence candidate (2026-12-14)

**Alpha target:** `massflow-msms` `0.1.0a1` exploratory alpha.
**Candidate:** draft PR #163, branch `release/1.0-convergence`, code head
`65a06a78d9b62930ac5a9c06e551f6a86baf18f1`.
This combines the engineering-convergence work, the scientific-convergence
successor, `audit-fixes` (`64cce4f`..`8a3e73b`) and PR #164 (`dd335d1`).
It is not a 1.0 release authorization; the exploratory-alpha scope and claim
boundaries in §1 and §5 still apply.

### 13.1 Verification on 65a06a7

- Hosted CI: 13/13 check runs completed successfully on `65a06a7` (Linux and
  macOS tests, lockfile/lint, smoke, installed-wheel contract, CodeQL).
- Full suite: `2064 passed, 8 skipped, 35 deselected`; coverage 85.34%.
- Core: `503 passed`; scientific: `532 passed`.
- Ruff check/format, mypy (198 source files), `uv lock --check` and
  `mkdocs build --strict` are clean.
- Frozen MassBank diagnostic benchmark rerun on `65a06a7` with the committed
  manifest and parameters: zero per-query differences from the frozen baseline
  in all four arms (present/mixed cosine and modified cosine). The diagnostic
  counts and uncalibrated confidence states are unchanged and remain descriptive
  cohort evidence, not identification validation or calibrated FDR control.
- Wheel and sdist built from `65a06a7` and installed separately into fresh
  Python 3.13.18 environments outside the checkout using lock-exported runtime
  requirements. Both passed `uv pip check`, imported from isolated
  site-packages, and passed CLI `--help`, `init`, `annotate` (CSV, report and
  run provenance), `db build`, `db inspect` and `db merge` smoke checks.
  Artifact SHA-256:
  - wheel `a206567592cdbaf1d9ff3cb4bd18c61bc560041751a175d3b6695ab3abc2f611`
  - sdist `226fa20fca495e707b0c9ab7551ac43e2ce34c1532cef3324348f165c9bf5de4`

Evidence files:
- `docs/validation/release-0.1.0a1/logs/65a06a7/gates.txt`
- `docs/validation/release-0.1.0a1/benchmark/comparison-65a06a7.json`

The local artifact smoke used dependency ranges exported from the committed
lock (matchms 0.33.1, numpy 2.2.6, pyteomics 4.7.5, rdkit 2026.3.1). Windows and
optional extras remain unqualified.

### 13.2 Remaining owner/publication actions

1. Review and merge authorization for PR #163; no merge, tag, publication or
   deployment has been performed. Source PRs #137, #154, #156, #157, #158 and
   #164 remain open to close or redirect after review.
2. Hosted CI on the exact merged SHA.
3. Run `release.yml` in `qualify` mode on the exact merged SHA with
   `version=0.1.0a1` and a durable `evidence_url`.
4. Complete the owner publication prerequisites in §5 and §7 (PyPI pending
   publisher for `massflow-msms`, protected `release` environment with a
   reviewer/approval model, annotated `v0.1.0a1` tag, explicit approval, then
   `publish` mode with confirmation `PUBLISH 0.1.0a1`).

The uncommitted primary-worktree changes on `audit-fixes` (not in PR #163)
were preserved untouched; they are not part of this candidate.

## 14. Current-baseline verification and maintenance disposition (2026-12-27)

**Baseline:** `main` at `e751a1e35bddc1240f25fa2f00c671ebe97ad85f`
(2026-12-24; package version `0.1.0a1`). This section records local verification
only. No merge, tag, release, publication or deployment has been performed, and
this section is not hosted CI or owner approval.

### 14.1 Hosted CI blocker

GitHub Actions on `main` (`e751a1e`) and on draft PR heads #176 (`8b009db`),
#178 (`dbbfc49`), #179 (`7339898`) and #177 (`9ba56f7`) did not execute their
code-check jobs. The check runs report `The job was not started because your
account is locked due to a billing issue.` with no executed steps, so hosted CI
cannot qualify any current candidate. The dependency-graph job on `main`
completed successfully; the test job was skipped.

### 14.2 Local baseline gates (`e751a1e`)

Run in an isolated detached worktree synced with `uv sync --all-extras --frozen`:

| Gate | Result |
| --- | --- |
| `uv lock --check` | Resolved 138 packages |
| `uv run ruff format --check .` | 196 files already formatted |
| `uv run ruff check .` | All checks passed |
| `uv run mypy .` | Success: no issues found in 205 source files |
| `uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -q` | 2190 passed, 8 skipped, 37 deselected; coverage 86.41% |
| `uv run pytest -m optional -q` | 15 passed, 2220 deselected |
| `uv run mkdocs build --strict` | Built successfully (existing Material/MkDocs warning only) |

### 14.3 Clean build, installed-artifact and documentation smoke

A clean archive of `e751a1e` was built with `uv build` on macOS arm64, Python
3.13.18:

- wheel `massflow_msms-0.1.0a1-py3-none-any.whl`
  SHA-256 `7118dff0af2b269c1e9ace27f679fd952dba552430601c66e2cc47f8cff3d91b`
  (52 entries; no `.venv`, `__pycache__`, `tests` or `scripts` entries);
- sdist `massflow_msms-0.1.0a1.tar.gz`
  SHA-256 `e4a94628f348a28e000ac96726101fc432ba643ede38443a3f723bf98293aa21`.

Both artifacts were installed with `--no-deps` into separate fresh Python 3.13.18
venvs outside the checkout after installing the lock-exported core runtime
requirements. `uv pip check`, package/metadata imports from isolated
`site-packages`, `massflow --version`, `--help`, `init`, a synthetic `annotate`
run, and SQLite `db build` / `db inspect` / `db merge` passed for both wheel and
sdist. The installed-wheel run of the documentation tutorial reproduced its
documented synthetic result (query 0 retrieved Synthetic compound A at score
`0.99918` with 4 matched peaks and `unavailable` confidence; query 1 had no
eligible candidate; run reported `decoy_null_empty, fdr_uncalibrated`). That run
also exposed a stale tutorial path for the prepared library: the actual output
is `results/libraries/<generation id>/library_library.db` plus
`generation.json`, which this documentation pass corrected. These are
synthetic plumbing/export checks on macOS only; Windows, optional extras and
scientific validation remain unqualified.

### 14.4 HNSW recall diagnostic (issue #130)

HNSW remains experimental and default-off, with no recall guarantee and exact
rescoring applied only to retrieved candidates. The diagnostic module was run
as `uv run python -m scripts.validation_benchmark.hnsw_recall`:

- Synthetic sweep: every tested bin width, candidate-count and threshold
  combination had micro and top-1 recall `1.0` and zero missed exact hit pairs.
- Frozen MassBank diagnostic cohort (`massbank-ae-diagnostic-v1-measured-test`;
  100 queries, 7530 references; verified input SHA-256 digests) at production
  defaults (`bin_width=1.0`, `candidates_per_query=200`, `ef_search=200`,
  threshold `0.6`):
  - cosine: 247 exact hit pairs, 236 retrieved, 11 missed; micro recall
    `0.9554655870445344`, top-1 recall `0.9454545454545454` (52 of 55);
  - modified cosine: 3490 exact hit pairs, 1255 retrieved, 2235 missed; micro
    recall `0.35959885386819485`, top-1 recall `0.6195652173913043` (57 of 92).

These measurements reproduce the documented recall gap and are diagnostic
evidence only, not identification validation. Issue #130 remains suspended
pending owner acceptance of a recall criterion and scope; no HNSW optimization
track was started.

### 14.5 Draft PR dispositions (owner authorization required; unmerged)

Each PR was verified locally in its own detached worktree synced with
`uv sync --all-extras --frozen`; all listed checks passed (lockfile, Ruff
format/check, mypy, focused tests, full coverage suite, optional tests and
`mkdocs build --strict`):

| PR | Head SHA | Verified local result | Disposition |
| --- | --- | --- | --- |
| #176 | `8b009dbbf33fa55f4569cc5a91dc12b7c16ae895` | Focused 41 passed; full 2192 passed, 8 skipped, 37 deselected; 86.47% coverage; optional 15 passed | Workflow library-size accounting fix; draft, owner authorization required |
| #178 | `dbbfc4960a6f49e201d8dbf50c012e4df23f6344` | Focused 199 passed; full 2225 passed, 8 skipped, 37 deselected; 86.43% coverage; optional 15 passed | Undefined modified-cosine precursor, streamed ordering and decoy eligibility fixes; draft, owner authorization required |
| #179 | `73398988d9603da1cfdaba47ddb9a306c8c21011` | Focused 72 passed; full 2196 passed, 8 skipped, 37 deselected; 86.46% coverage; optional 15 passed | Extreme finite intensity-scale overflow fix; draft; cannot merge standalone safely because its documentation also assumes #178 and the test file conflicts |
| #177 | `9ba56f7f22d38756226a9f8cdfa5857ebb61dba1` | Docs-only agent-instruction consolidation; not code-tested | Draft; owner authorization required |

A temporary uncommitted integration tree combining #179 with a no-commit merge
of #178 (resolving the single conflict in
`tests/test_entropy_similarity_engine.py` by retaining both appended test
blocks) had tree `3f5f6ecab62242a44534a4ea2e3323d3ee94f906` and passed all
listed local checks: focused 115 passed; full 2231 passed, 8 skipped, 37
deselected; 86.49% coverage; optional 15 passed; strict docs build. This was
validation of integration ordering only, not a commit, PR or merge. PR #179
records that direct `centroid_peaks` and `peak_assignment._explained` `math.fsum`
totals remain unchanged.

### 14.6 Disposition and maintenance-only recommendation

- **Local engineering verification:** GO only as evidence for the verified
  baseline and PR heads above on macOS/Python 3.13; all hosted-CI check jobs are
  blocked by the GitHub billing lock.
- **Release/publication:** **HOLD.** 1.0 still requires owner authorization,
  resolution of the pending draft PRs, hosted CI on an exact candidate, the
  rights-cleared corpus/benchmark acceptance, independent review and manual
  release gates. Issue #130 remains suspended and the empty-spectra `0.0` versus
  `NaN` policy decision remains open.
- **Maintenance policy:** after any authorized publication, stop active
  development and limit work to owner-authorized fixes for evidenced defects,
  security vulnerabilities and explicitly supported compatibility breakage as
  specified in [the 1.0 preparation checklist §5](docs/release/1.0-preparation.md#5-proposed-post-release-maintenance-policy).
  No feature, algorithm, interface, optional-extra, dependency or research-track
  work is in scope.

## 15. Final integration and maintenance transition (2026-12-27)

This section supersedes the hosted-CI blocker in §14.1 and the unmerged PR
dispositions in §14.5-14.6. The earlier text is kept as the record of that state.

- The GitHub billing lock cleared; hosted jobs execute again.
- PRs #176, #178, #179 and #177 were integrated together, on owner
  authorization, in that order. The only conflict was two appended test blocks
  in `tests/test_entropy_similarity_engine.py`; both were kept.
- Local gates on the integrated code (macOS arm64, Python 3.13): lockfile, Ruff
  format/check and mypy clean; 2236 passed, 5 skipped, 37 deselected with 86.55%
  coverage; scientific 591, core 536 and optional 15 passed; acceleration and
  HNSW recall tests 54 passed; strict docs build and tutorial smoke run passed.
  Hosted results are recorded on the GitHub checks of the merge commit.
- **Release/publication remains HOLD.** No tag or package was published. The
  rights-cleared corpus, benchmark acceptance, independent review and manual
  release gates (issues #109, #125-#129) are not complete. HNSW recall remains
  incomplete and experimental (#130), and the empty-spectra `0.0` versus `NaN`
  policy is undecided. PR #179 did not change the `math.fsum` totals in
  `centroid_peaks` and `peak_assignment._explained`.
- The repository is in maintenance mode as defined in `AGENTS.md`.
