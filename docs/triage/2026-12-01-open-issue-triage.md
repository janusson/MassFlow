# Open-issue triage — 2026-12-01

Repository state inspected: branch `jolly-garden`, HEAD `a47feb7` (merge of #153, 0.1.0a1), `pyproject.toml` version `0.1.0a1`.
Scope: 28 open issues. No issue was labeled, commented on, or closed; this is a proposal only.

Legend for status: `ready` (actionable or ready to close), `needs-repro` (missing inputs or data),
`duplicate` (matching issue cited), `question` (needs a human answer), `stale` (no acceptance criteria or
no activity, and the code it targets has moved on).

| # | Title | Proposed labels | Status | Rationale |
|---|---|---|---|---|
| 132 | Reject non-finite precursor m/z at the raw spectrum boundary | bug | ready | Fixed on current main: `io.py:300` rejects with `Non-finite precursor_mz`, covered by `tests/test_io_validation_layer.py:146`; verify on the 0.1.0a1 artifact and close. |
| 130 | Measure HNSW recall and resolve float32 intensity-vector boundary | enhancement | ready | Still reproduces: `hnsw.py:145-220` and `:391` bin float64 spectra into float32, `hnsw_enabled` defaults `False` (`config.py:625`), so this stays opt-in evidence work rather than a stable-core defect. |
| 129 | 2026-10-25 baseline findings and prioritized evidence gates | documentation, enhancement | ready | This is the audit tracker whose execution order still governs the validation backlog; keep open as the index, not as standalone work. |
| 128 | Blinded standard-mixture study for a declared use case | enhancement, documentation | ready | Well-specified prospective study, but sequencing makes it last of the validation set (depends on #125). |
| 127 | Test acquisition transfer by polarity, adduct, collision energy, instrument | enhancement, documentation | ready | Concrete strata and acceptance criteria; depends on the frozen ledger in #125. |
| 126 | Empirically challenge decoy calibration and query-level confidence | enhancement, documentation | ready | Owns the empirical FDR test that #68/#91 cannot settle; explicitly depends on #125 and corrected candidate retrieval. |
| 125 | Freeze an independently adjudicated reference-standard corpus and identity ledger | enhancement, documentation | ready | Prerequisite for #126–#128 and the only route to any accuracy/FDR claim; planning can start immediately. |
| 124 | Preserve polarity, adduct, and charge in the VF-NPL benchmark corpus | bug | ready | Repaired on main: `scripts/benchmark_real_corpus.py:350-395` now writes source-resolved ion metadata instead of positive/+1 (merged #143/#144), and the 2026-11-17 recomputation is recorded; close after the provenance record is filed. |
| 109 | 1.0: qualify installed artifacts and gate release publication manually | enhancement, documentation | ready | The gate now exists on main (`.github/workflows/release.yml` is `workflow_dispatch`-only with a protected `release` environment and `.github/RELEASE_PROCESS.md`), so the remaining work is per-release execution evidence, not design. |
| 108 | 1.0: reconcile core installation with transitive RDKit requirements | documentation | ready | The chosen option B is now stated in `README.md:140` and `docs/getting-started/installation.md:32`; the alternative PR #121 was closed, so the decision is settled. |
| 97 | Verify report metrics, denominators, comparisons, and provenance | documentation, enhancement | needs-repro | Blocked since 2026-10-15 because none of the required B1–B5 artifacts are attached or present in the repository; the audit is not determinable until they are supplied. |
| 95 | P0 / T-003: Correct fragment m/z filtering and version processing fingerprints | bug | ready | Both halves are moot on main: batch eligibility is peak-count only (`processing.py:604-610`) with fragment truncation covered by `tests/test_fragment_window.py`, and `processing_fingerprint` no longer exists in `src/MassFlow`. |
| 91 | Hermes Queue: Reproduce and diagnose zero-decoy FDR behavior | duplicate | duplicate | Same reproduce-and-diagnose question as #68 and its 2026-10-15 comment already carries the diagnosis; the residual empirical-calibration scope is owned by #126. |
| 90 | Hermes Queue: Audit network PR stack and scientific merge gates | enhancement | stale | Read-only audit queue record for #80/#86/#88/#89 with no activity since 2026-10-12; the network package is absent from main, so the stack should be reviewed when #80 is actually proposed for merge. |
| 82 | R-2: `ms1_tolerance` conflates precursor candidacy with fragment tolerance | enhancement | ready | The conflation is real in the `NetworkConfig` proposal and open PR #86 targets it, but `NetworkConfig` does not exist on main, so it must be rebased/reviewed against #80 rather than fixed standalone. |
| 81 | R-3: no node-quality filtering; `TriageProfile` is unused in the network | enhancement | ready | Valid design gap with a concrete fix, but every cited file lives only on the unmerged #80 branch, so it is blocked on that merge. |
| 75 | Extend MassFlow into graph-based molecular analysis | enhancement | stale | Post-1.0 roadmap epic with no acceptance criteria and no activity since 2026-09-28; it should become a milestone or discussion rather than an open issue competing with v0.1 work. |
| 71 | Validate Modified Cosine vs Cosine candidate noise | enhancement | needs-repro | The "~20x increase" and `[cite: 1]` pointers reference no attached run, corpus, or report, so no pair count can be checked. |
| 70 | Evaluate 5 ppm Gate impact on library spectra | enhancement | needs-repro | The "~87% MASSBANK rejection" figure has no attached corpus hash, rejection ledger, or command, so true mass error versus adduct-notation mismatch cannot be separated. |
| 68 | Debug fdr_uncalibrated results & zero decoy hits | bug | needs-repro | P0 since September but still has no run config or corpus: both comments report the referenced config inputs and libraries are absent from the checkout, so counts cannot be recomputed. |
| 67 | Epic 3: Profile Numba prefilter & Polars memory allocations | enhancement | stale | No performance target, baseline number, or acceptance threshold, and no activity since 2026-09-14. |
| 66 | Epic 2: Benchmark storage backends & multi-core scaling | enhancement | stale | No recorded baseline or hardware scope; needs re-scoping before it can be measured. |
| 65 | Epic 2: Run regression & experimental benchmarks | enhancement | stale | Superseded in practice by the frozen-corpus benchmark work merged via #77/#117 and the #124 recomputation. |
| 64 | Epic 1: Structured JSON report output | enhancement | stale | Targets a `massflow.benchmark.baseline.v1` schema that does not exist anywhere in the tree; reporting now lives in `scripts/benchmark_reporting.py`. |
| 63 | Epic 1: Memory tracking & CLI configuration | enhancement | stale | The CLI flags never landed in `scripts/benchmark_annotation.py` (script absent) and RSS/tracemalloc instrumentation was not merged. |
| 62 | Epic 1: Phase-aware metric collection & timers | enhancement | stale | Stage counters partially exist in `scripts/benchmark_real_corpus.py`, but the named timer set was never implemented and the issue predates the current harness. |
| 61 | Epic 1: Implement benchmark_annotation.py script | enhancement | stale | `scripts/benchmark_annotation.py` does not exist on main; the benchmark need was met by `benchmark_real_corpus.py`, so this needs an explicit re-scope or close. |
| 60 | Implement benchmark_annotation.ppy function wrapping / monkeypatching hooks | duplicate | duplicate | Identical body to #61, including the same `scripts/benchmark_annotation.py` deliverable, so #61 is the surviving record. |

## Verification update — 2026-12-01

The triage above was a source review. The following focused evidence was added afterwards; it does not change the proposed dispositions.

- **#68 / #91 — controlled zero-decoy reproduction.** `scripts/validation_benchmark/decoy_funnel_diagnosis.py` runs seven deterministic engine cases plus an end-to-end empty-null fixture. Decoys are generated and scored in every non-precursor case; the empty null is produced by the score or matched-peak gate, not by the precursor gate. `fdr_uncalibrated` / `confidence_state = unavailable` is preserved and communicated through results, report sidecar, CSV and CLI. The historical real-world run remains unreproducible because its query/library/config are absent. Details: `docs/triage/2026-12-01-zero-decoy-diagnosis.md`. Three missing `_describe_empty_decoy_null` branch tests were added to `tests/test_confidence_semantics.py`.
- **#130 — measured HNSW recall decomposition.** `scripts/validation_benchmark/hnsw_recall.py` separates representation, float32 quantization and graph-approximation loss on the frozen MassBank cohort, plus a synthetic edge suite. HNSW remains experimental and default-off; no production threshold or numerical policy changed. Details: `benchmarks/hnsw-recall-v1/README.md`.
- **#125 — frozen corpus inventory.** Committed locally on `docs/issue-125-corpus-inventory` (`b447aff`) with scanner, tests, and inventory reports; not pushed. This is the prerequisite ledger for #126–#128, not a release change.

## Proposed changes to apply

- Close as fixed/decided after a verification pass: #132, #124, #95, #108.
- Keep as the active plan: #125 → #126/#127/#128, with #129 as the tracker.
- Ask for the missing inputs on #68, #97, #70, #71; close as not reproducible if none arrive.
- Fold #91 into #68 and #60 into #61.
- Consolidate #60–#67 into one benchmark-infrastructure issue before any of them is worked.

## Top three to address next

1. **#125 — freeze the adjudicated corpus and identity ledger.** Every remaining accuracy or FDR statement (#126, #127, #128) is blocked on it, and it is the only item that can start without new code.
2. **#130 — measure HNSW recall and bound the float32 boundary.** This is the one described defect that still reproduces in shipped code (`hnsw.py`), it contradicts the documented float64 policy, and it has concrete, checkable acceptance.
3. **#68 — resolve or close the zero-decoy P0.** The diagnosis is already in the thread; the blocker is a missing config/corpus, so triage now means obtaining the exact inputs or closing it and letting #126 own the empirical question.
