# MassFlow convergence baseline release-readiness assessment

**Date:** 2026-12-17
**Merged baseline:** `cd1bbc81cfedfcd39a4da714faf499f6c8004303` on `main` (PR #168)
**Package version:** `0.1.0a1`
**Assessment:** software baseline integrated; public release, tag and package
publication are **not authorized** by this record.

## 1. Exact merged commit and CI evidence

- PR #168 was marked ready, merged with a merge commit through the repository
  workflow, and no branch protection or required-status-check rule blocked it
  (`repos/janusson/MassFlow/branches/main/protection` returned “Branch not
  protected”; rulesets: `[]`).
- Exact candidate/head before merge:
  `82c31caff76c627c691df77041bf2d5f7e756d11`; exact merged commit:
  `cd1bbc81cfedfcd39a4da714faf499f6c8004303`; base before merge:
  `460279ddac49e0ac45eeac52598e0546f27d2584`.
- Hosted CI on the exact candidate (`run 50112580007`): all five jobs passed on attempt 3 — lockfile-and-lint, smoke, installed-wheel-contract, Ubuntu 3.13 (4m42s), and macOS arm64 / Python 3.13 (8m16s); CodeQL run 50112568763 also passed. Two earlier rerun attempts were cancelled while queued before runner allocation and were not counted as passes. The merged commit tree `cf87bfdbc97ef7ec2347cb9a76c58aba34784e8d` equals the qualified candidate tree.
  The earlier code-head evidence (`0971245`; final commit differed only in one
  documentation sentence) passed local full suite on macOS arm64:
  **2151 passed, 5 skipped, 35 deselected, 86.54% coverage**, plus lock check,
  Ruff, mypy, pre-commit and docs/config tests.
- The frozen MassBank diagnostic on exact head reproduced zero per-query
  differences on all four arms versus the committed baseline; this is
  retrospective retrieval evidence, not identification or FDR validation.

## 2. Repository and PR reconciliation

- Merged `main` contains the intended consolidated baseline:
  `git merge-base --is-ancestor 82c31ca main` and tree comparison verified.
- PR reconciliation (all comments reference #168 and are closed only where
  demonstrably superseded; no independent work is closed):
  Closed with explanatory comments referencing #168: **#137, #154, #163, #167** (closed as superseded). **#156, #157, #158, #164** were marked merged by GitHub because their exact heads were ancestors of the merge; explanatory reconciliation comments were added. Independent PRs preserved open: **#80, #86, #88, #89** (experimental network stack), **#92** (advisory feasibility), **#161** (dependency maintenance). All 8 reconciled PRs reference merged commit `cd1bbc8`.
- Recovery controls preserved: branch `recovery/consolidated-e4dba15`,
  `notes/cleanup-20261216/consolidated-e4dba15.bundle`, local historical
  branches/worktrees and uncommitted sibling-project work are untouched.
- Cleanup recommendation for owner approval:
  All four registered MassFlow worktrees are clean. The three auxiliary worktrees — `MassFlow-automation-release-readiness-20261217` (branch `automation/release-readiness-20261217`, ancestor), `MassFlow-qualification-20261216` (branch `qualification/consolidated-20261216`, ancestor), and detached `MassFlow-qualification-baseline` (base `460279d`, ancestor) — are eligible for owner-approved removal with `git worktree remove <path>`; no commits are lost. The 69 local and 32 remote branches already merged into `main` are deletion candidates after owner approval (including merged PR branches `origin/qualification/consolidated-20261216`, `origin/automation/capabilities-20261216`, `origin/automation/correctness-20261214`, and `origin/fix/db-merge-record-identity`/`report-inert-config-settings`). Preserve the 58 local branches with unique commits (including recovery/local snapshots and historical bundles), `recovery/consolidated-e4dba15`, both recovery bundles, experimental network PR branches, and all uncommitted sibling-project work. No branches, worktrees, bundles or sibling worktrees were deleted in this pass. Detailed machine-readable inventory: `notes/cleanup-20261216/branch-cleanup-inventory.json` (local only).

## 3. Installed-package qualification

- Clean-archive wheel (`fac5af61ffd8daf41cbe840f3f0e00acb31703dba98abe8c23a08a5eab6fde64`)
  and sdist (`cba3d9640a78f52e960e90bb1feb548e67aa530ce200773bb754200d7f55c103`)
  were installed into separate fresh locked Python 3.13 environments outside
  the checkout.
- Both passed the installed-package tutorial from
  `docs/getting-started/tutorial.md` (Synthetic compound A score 0.99918,
  4 matched peaks, explicit unavailable confidence; second query unmatched),
  the numerical probe, `massflow init` (`modified_cosine` default), and
  generated protobuf imports. Artifact inspection found no `.delta/`, `notes/`,
  `.venv/`, `__pycache__/`, tests, or scripts leaked into the wheel; the sdist
  contains expected source/tests/scripts/docs only.

## 4. Supported versus experimental capabilities

**Supported stable core (subject to this software baseline and the claim
limits below):** local open-format ingestion (mzML/mzXML/MGF/MSP/SQLite),
matchms processing, `cosine`, `modified_cosine` (default with hybrid eligibility
when domain is omitted), explicit `search_domain`, opt-in weighted/unweighted
`spectral_entropy`, verifiable peak assignments, SQLite library build/inspect/
merge and lineage, CSV/YAML/run provenance, diagnostics/degradation flags,
explicit confidence states and failure accounting.

**Experimental / outside qualified support:** ML engines (`spec2vec`,
`ms2deepscore`), `consensus`, `cascade`, routing, Numba prefilter, HNSW, Zarr/
hybrid storage, gRPC streaming, TUI, `watch`, `convert`, and non-conformant
experimental mzTab-shaped export.

## 5. Known limitations and dependency incompatibilities

- Inherited locked `spec2vec==0.9.1` cannot import against locked `matchms==0.33.1`
  (`ModuleNotFoundError: No module named 'matchms.Spikes'`); ML engine requests
  fail through the existing guard. No shim or new dependency was added.
- Five opt-in 100k-spectrum/aggregate benchmark stress variants remain outside
  qualified scope; 3k/25k controlled benchmarks and the extended functional
  selection passed.
- Pure Zarr retains existing permissive stored-duplicate-ID behavior; requested
  duplicate-ID reads on SQLite/hybrid fail closed. Peak-array reduction is
  explicit and manifest-validated.
- No Windows qualification; Linux and macOS arm64 Python 3.13 are the supported
  platforms in this record.
- The statistical q/p estimator is explicitly `estimated_uncalibrated` or
  `unavailable`; no empirically calibrated FDR state exists. The MassBank
  diagnostic uses deposited labels without independent adjudication and is not
  compound-identification validation.
- MassFlow's default changed to `modified_cosine` with hybrid eligibility;
  users needing precursor-gated identity search must set
  `search_domain: "identity"` or `algorithm: "cosine"`.

## 6. Downstream interoperability

- **MSMCP 1.0.3** two-environment probe passed all 9 checks on the merged
  baseline; 1.0.4 candidate changes distribution/metadata/docs only, with runtime
  source unchanged from 1.0.3. Divergences requiring adapter handling: MGF RT
  minutes vs MassFlow seconds; missing-precursor/zero-intensity policy; MSMCP
  all-zero/empty scorer returns `0.0` vs MassFlow undefined/NaN semantics;
  scoring algorithms/tolerances and uncalibrated q/p must not be equated;
  package-name collision with lowercase imaging `massflow`.
- **ChromaMCP:** `ChromaMCP` origin/main is specification-only; M1
  implementation is unmerged in local worktrees. Shared future contract is
  explicit RT units (ChromaMCP minutes vs MassFlow seconds), source-file hashes,
  deterministic provenance and independent readers; no hard dependency.
- **MassPilot:** archive of origin/main `e9e3fec` run read-only against merged
  MassFlow source passed 131 chemistry/adduct/theoretical-m/z/RT/spectral tests;
  9 entropy/assignment scan tests fail because MassPilot reads `peaks_a`/
  `peaks_b` from `entropy_similarity`, while merged MassFlow exposes
  `peaks_reference`/`peaks_query`. Actionable handoff is in
  [downstream interoperability](../integration/downstream-interoperability.md);
  MassPilot was not modified.
  Local MassPilot checkout has divergent uncommitted owner work preserved.

## 7. Remaining release blockers and recommended next release scope

**Not release blockers for integrating the software baseline:**

- No known unresolved demonstrated storage/scoring/diagnostic/compatibility
  regression in the merged software scope.
- Integration CI/evidence and installed-artifact qualification are recorded
  above.

**Still required before any public/tagged release (owner/science actions):**

1. Independent adjudication of a rights-cleared validation corpus and execution
   of the owner-review protocol (Stage 1 MVB-1 first; Stage 2 comprehensive).
2. Accepted scientific limitations and empirical confidence/FDR calibration if
   stronger identification or error-control claims are desired.
3. Explicit release approval, version decision, tag/PyPI publishing setup and
   protected release environment; manual release workflow qualification on the
   exact merged SHA.
4. Resolve or explicitly scope the inherited experimental `spec2vec`
   incompatibility and optional ML/TUI/streaming/Zarr surfaces; do not include
   them in the immediate release critical path.
5. Update downstream pins/handoffs (MSMCP 1.0.4 after publication, MassPilot
   `peaks_*` payload migration and pin refresh, future ChromaMCP M1 contract).

**Recommended next release:** keep `0.1.0a1` (exploratory alpha pre-release)
for the next owner-authorized publication, scoped exclusively to the stable core
candidate-retrieval surface: local open-format ingestion/processing,
`modified_cosine` default with explicit domain, `cosine` baseline, opt-in
`spectral_entropy` with stated limitations, SQLite libraries, CSV/YAML/run
provenance, diagnostic/degradation states and failure accounting. Do not
escalate to a stable `1.0.0` version or include experimental ML/meta/routing/
HNSW/Zarr/streaming/TUI/watch/convert/mzTab-shaped surfaces in that release;
independent scientific validation/adjudication, empirical calibration and
explicit release approval remain prerequisites for a stronger 1.0 release. Do
not publish or tag without further authorization.
