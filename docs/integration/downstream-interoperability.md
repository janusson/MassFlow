# Downstream interoperability assessment and MassPilot handoff (2026-12-17)

**Status:** read-only assessment of the merged MassFlow baseline
`cd1bbc81cfedfcd39a4da714faf499f6c8004303` against sibling analytical projects. No sibling repository was
modified and no cross-project dependency was added. This is software/contract
evidence, not identification or FDR validation.

## 1. Shared representation and metadata contract

| Contract | MassFlow | MSMCP | ChromaMCP | Required boundary rule |
| --- | --- | --- | --- | --- |
| Spectral representation | mutable `matchms.Spectrum`; float64 `m/z`/intensity arrays; metadata dictionary; canonical in-memory store record | frozen dataclass with read-only float64 arrays; separate MGF/mzML readers | separate independent chromatogram reader; float64 trace arrays | Do not pass mutable MassFlow objects across process/library boundaries without an explicit copy/encode; preserve original arrays and source identity. Keep independent interpreters where needed. |
| Retention time | canonical `retention_time_seconds`; retains source value/unit in `retention_time_source`; legacy unlabelled fields follow documented seconds policy with warning | MGF `RTINSECONDS=120` is reported as 2.0 **minutes**; mzML reader reports its own units | requires explicit time `unitAccession`, normalizes to **minutes**, retains `source_time` and conversion factor | Carry explicit `unit` plus conversion provenance at every exchange; convert exactly once. Never infer minutes/seconds from a bare number. |
| Precursor missingness | raw reader rejects missing/invalid precursor with a counted reason; annotation eligibility is separate | preserves missing precursor as `None`; parsing is not a chemistry check | not a spectrum-search project | Preserve raw acquisition plus downstream rejection separately; never manufacture zero precursor. |
| Zero/non-positive intensity | raw ingestion rejects with `Contains non-positive intensity values`; direct classical scoring treats non-empty no-positive spectra as undefined (not zero); empty classical spectra remain historical zero | preserves zero intensity; `ClassicalScorer` scores empty/all-zero as `0.0`, never NaN | preserves missing intensity as NaN; reads non-finite gaps as refusal | Do not equate MSMCP `0.0` with MassFlow undefined; propagate each project's status/rejection and do not silently filter source peaks. |
| m/z and intensity precision | float64 throughout, explicit 5 ppm chemical metadata check separate from `ms1_tolerance` | float64 canonical; 5 ppm validation is a tool/chemistry contract | float64 arrays, explicit 32/64-bit input precision and read-only buffers | Pin precision and units in exchange schema; no implicit float32 or unit conversion. |
| Provenance | run schema v2: version/git/lock/config digest, input/library SHA-256, backend, processing, seeds, counts | immutable operation provenance with parameters/software/source/parent references; source digest may be absent above 64 MiB | deterministic per-record provenance with input SHA-256, reader/version, parameters, metrics, explicit run timestamp note | Preserve both schemas/versions; absent digest is not proof of identical input; record adapter/scorer identity and conversion history. |
| Security/offline boundary | local Python reader, no universal path sandbox on every API | allowed-root/symlink/resource limits (`SecurityPolicy`); stdio protocol owns stdout | `CHROMAMCP_ALLOWED_ROOT`, symlink-resolved paths, single-read fstat/identity check | A bridge must reapply the consumer's filesystem/policy limits; no runtime downloads or implicit installs. |

## 2. MSMCP (1.0.3 published; 1.0.4 distribution candidate)

**Observed:** MSMCP 1.0.3 is published from source `98b79b2cb5ec74da9596e77c6c8b3745a2642f0c`.
The `1.0.4` candidate at origin/main `106e5ca` changes packaging/distribution
files (`pyproject.toml`, `server.json`, registry manifest, docs, tests,
`uv.lock`) but **no files under `src/` or `validation/contract_probe.py`**;
runtime source fingerprints therefore match the 1.0.3 probe.

**Executable contract:** the existing two-environment probe
(`validation/contract_probe.py` in MSMCP) passed **all 9 checks** against the
merged MassFlow baseline and MSMCP 1.0.3 source:
three MSMCP records preserved; one MassFlow accepted record plus two reported
rejections (`Missing precursor_mz`, `Contains non-positive intensity values`);
shared peaks/precursor unchanged; explicit RT second→minute difference; missing
precursor preserved; zero intensity not erased; float64 arrays; MSMCP arrays
read-only; clean probe stdout. Result receipt:
`notes/cleanup-20261216/final-head-interop.json` (synthetic three-record MGF,
not identification evidence).

**Consistent points:** both are offline/local, deterministic parsing paths,
float64 arrays, explicit rejection/provenance, no invented missing values, and
clean stdout for a stdio transport boundary. Both carry license/reader/version
identity in provenance.

**Known divergences/blockers (must remain visible in any adapter):**

1. **Scoring semantics are not interchangeable.** MSMCP `ClassicalScorer`
   validates positive finite m/z and non-negative finite intensities, scores
   empty/all-zero sides as `0.0`, matches peaks greedily from the query side,
   and normalizes over full intensity norms. MassFlow classical engines use
   matchms greedy matching with configured `ms2_tolerance`, and `modified_cosine`
   additionally matches precursor-shifted fragments (default hybrid domain after
   the owner decision). A pair can receive different scores and rankings.
2. **Undefined/ineligible policy differs.** MSMCP's scorer returns `0.0` for
   empty/all-zero input; MassFlow raw ingestion rejects non-positive peaks and
   direct classical scoring reports non-empty undefined spectra via
   `scoring_failures`/`<algorithm>_undefined_pairs` (omitted from results), with
   `batch_score` returning `NaN`. Adapters must preserve each project's status
   rather than map one into the other.
3. **RT units differ** on the shared MGF fixture: MSMCP reports 2.0 minutes for
   `RTINSECONDS=120`; MassFlow reports 120.0 seconds. Convert once and record
   units.
4. **Distribution naming collision risk.** The lowercase imaging PyPI package
   `massflow` is a different project; analytical MassFlow is `massflow-msms` /
   import package `MassFlow`. Keep separate environments/interpreters and record
   distribution/version/module paths in provenance.
5. **Library identity/provenance differences.** MSMCP's real-library registry is
   not MassFlow's `LibrarySpec`/SQLite/Zarr store; neither digest schema is a
   substitute for the other, and MSMCP/MSMCP-adapted libraries must not silently
   fall back to synthetic data.
6. **FDR/confidence claims must not transfer.** MSMCP's own scoring/significance
   paths and MassFlow's uncalibrated target-decoy q/p values are independent and
   unvalidated. Report scorer, tolerances, algorithm, candidate domain and
   confidence status separately.

**Reusable artifacts:** the three-record synthetic MGF fixture and
`validation/contract_probe.py`; both projects' malformed-input/rejection tests;
shared focus on float64/read-only boundaries. **Next MSMCP step:** after 1.0.4
is tagged, rerun the same probe against the installed 1.0.4 wheel/sdist; keep
the probe's source fingerprints and do not add a MassFlow runtime dependency to
MSMCP core.

## 3. ChromaMCP

**Observed:** the repository is `ChromaMCP` (not `ChromMCP`). Its `origin/main`
at `9cdf6af` (local checkout `90952e7`) is explicitly **specification only**
(`README.md`: no implementation yet); the M1 implementation exists on local
`integration/stack-review`/other worktrees and is not merged to main. There is
no MassFlow reference or runtime dependency in the scaffold.

**Shared contract points once M1 is merged:**

- ChromaMCP measures chromatographic peak geometry/system suitability (USP
  `<621>` formulas, explicit time accessions, minutes output, read-only float64
  arrays, deterministic provenance). MassFlow owns MS/MS library retrieval and
  canonical seconds (`retention_time_seconds`). A future integration should
  exchange retention-time values with an explicit unit plus both source and
  converted values/factor; do not feed ChromaMCP minutes into MassFlow's seconds
  fields or vice versa.
- Both preserve source identity/hashes and distinguish missingness from measured
  zero, but ChromaMCP refuses missing time units while MassFlow's legacy fields
  follow a documented seconds assumption with warning; any cross-tool adapter
  must enforce the stricter ChromaMCP requirement or record the assumption
  explicitly.
- Both use independent mzML readers (ChromaMCP requirements-driven
  chromatogram-only reader; MassFlow matchms spectrum reader); keeping separate
  readers is acceptable for independence, but shared synthetic mzML fixtures
  with explicit second/minute `unitAccession` values and missing-unit/refusal
  cases are reusable conformance tests. Do not introduce a hard dependency
  between the projects before M1's server/API contract is merged and stable.
- Both treat formula `(unit, provenance, deterministic serialization)` as
  first-class; ChromaMCP's `estimator_fixture_tolerance` applicability and
  MassFlow's retrieval diagnostic/confidence limitations should remain separate
  fields rather than collapsed into a generic “confidence”.

**Blockers:** no current executable ChromaMCP MCP surface on main to call; M1
code/contract is unmerged and has local uncommitted changes/worktrees. No
integration blocker for MassFlow itself; defer a formal bridge until M1 is
merged and an owner-approved exchange schema exists.

## 4. MassPilot (evaluation and engineering handoff)

**Observed baseline:** the local MassPilot checkout is on an older divergent
branch (`5f57fb3`, with many untracked owner/audit files and deleted
worktree metadata) while `origin/main` is `e9e3fec` (newer desktop/review/spectra
implementation). Do not overwrite or prune either; the local worktree contains
unique owner material. `origin/main` pins `massflow @ git+…@ca3a5fe` (an early
snapshot containing peak assignment/entropy modules) and `msmcp @ …@6a0a590`.

**Read-only compatibility probe against merged MassFlow source:** using an
archive of MassPilot `origin/main` in scratch (no MassPilot modification),
131 selected tests passed across `test_chemistry.py`,
`test_delegated_adduct_charge.py`, `test_theoretical_mz_reference.py`,
`test_spectra_scorer_contract.py`, `test_reconciled_rt.py`, and `test_spectral.py`.
Nine selected scan tests failed for one concrete contract change:
`src/masspilot/msn_similarity.py` reads `weighted["peaks_a"]`/`weighted["peaks_b"]`,
but merged MassFlow's `entropy_similarity` payload exposes
`peaks_reference`/`peaks_query` (the old `peaks_a`/`peaks_b` aliases were not
retained in the consolidated module). This affects
`tests/test_scan_entropy.py` (3) and `tests/test_scan_assignments.py` (6), all
through `compare_scans`/`entropy_comparison`. MassFlow chemistry, adduct/charge,
theoretical-m/z, RT, and pairwise cosine seams passed.

**Actionable handoff for MassPilot engineering agents:**

1. Preserve the local ungitted/untracked owner material; decide the canonical
   baseline (`origin/main` `e9e3fec` vs local `5f57fb3`) before editing; do not
   delete worktrees or audits. Keep MassFlow analytical and lowercase imaging
   `massflow` in separate interpreters.
2. Re-pin the `spectra` extra from `MassFlow@ca3a5fe` to the merged MassFlow
   commit `cd1bbc81cfedfcd39a4da714faf499f6c8004303` (or a later owner-approved tag), and update the
   pinned MSMCP extra to `1.0.4` only after that release is published.
3. Update `src/masspilot/msn_similarity.py::entropy_comparison` to read
   `peaks_reference`/`peaks_query` from the current MassFlow return payload (or
   pin/use documented aliases after owner review); rerun
   `tests/test_scan_entropy.py` and `tests/test_scan_assignments.py`, then check
   for any follow-on assignment behavior before changing fixtures.
4. Update MassPilot's `ENTROPY_QUALIFICATION` text and spectra provenance
   snapshots to reflect the merged MassFlow software baseline and the new
   `similarity.py`/`spectral_entropy.py` source hashes. Historical fixture hashes
   are dated evidence; do not rewrite them merely to make old snapshots pass.
5. Keep algorithm/domain explicit in every MassFlow call: `PairwiseCosine` uses
   `algorithm="cosine"` (identity semantics), `modified_cosine` calls the
   pair scorer directly, and `spectra_backend` fingerprints the scorer module.
   MassFlow's default `modified_cosine`/`hybrid` behavior must not be inherited
   accidentally by code that intends cosine comparison. Treat MassFlow search
   `score`/`q_value` as ranking/uncalibrated diagnostics, never as identity or
   confidence in MassPilot findings.
6. Add compatibility assertions for scalar/NaN/zero semantics at the MassFlow
   seam: MassFlow `batch_score` returns `NaN` for undefined/ineligible pairs,
   while MassPilot's `PairwiseCosine.compare` returns `not_evaluated` with
   `score=None` for non-positive signal; map explicitly and test both.
7. Use MassFlow `retention_time_seconds`/`retention_time_source` rather than
   inferring units from MGF text; MSMCP/MSMCP-adapted mzML paths may report
   different units. Record MassFlow version, source hash, lock/environment and
   selected algorithm/domain in the report provenance.

**Concrete blockers:** stale MassFlow/MSMCP pins, the `peaks_a`/`peaks_b`
payload mismatch, divergent local MassPilot baseline/uncommitted work, and no
pinned MassFlow API contract test in MassPilot's default environment. No hard
MassFlow dependency was added to MassPilot by this assessment.

## 5. Concrete cross-project recommendations

- Keep MSMCP and ChromaMCP independent and re-use their existing probes/fixtures;
  add a small shared **synthetic mzML/MGF unit contract fixture** only when an
  adapter is approved, with explicit RT units, missing-precursor/zero-intensity
  cases and provenance hashes.
- Do not duplicate chemistry or a second embedding/scoring engine in downstream
  projects; delegate through the documented MassFlow seam and record the exact
  pinned revision.
- Treat MassFlow's merged baseline as the analytical reference; require every
  consumer to carry algorithm, search domain, tolerance set, confidence state
  and provenance separately rather than transferring scores/q-values.
- No cross-project runtime dependency or interface change is made in this PR.
