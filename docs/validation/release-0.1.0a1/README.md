# 0.1.0a1 release-convergence verification evidence

Evidence preserved from the 2026-11-29 verification of the `0.1.0a1` candidate
(`main@90335f3` + PR #149 + PR #150), recorded before any integration work. It
supports the defects and fixes described in the integration PR and in
`RELEASE_READINESS.md` §9. This is software-behaviour and input-fidelity
evidence; it is **not** identification-accuracy or FDR-calibration evidence.

## Contents

| Path | What it is |
| --- | --- |
| `probes/make_e2e.py` | Independent MassBank-record parser. Builds `library.msp` (Eawag records) and `queries.mzML` (Athens records plus derived controls) from the four pinned CC BY fixtures in `tests/fixtures/massbank/`. |
| `probes/make_probe2.py` | Builds `probe2.mzML`: a duplicate-fragment record (rejected) before a valid record, plus negative-scan copies of the Eawag valsartan peaks with no charge state and with an unsigned `charge state=1`. |
| `probes/zero_gate_leak.py` | Engine-level probe: cosine/modified cosine with `min_score=0` and `min_matched_peaks=0`, one in-window and one 250 Da out-of-window reference, in Da and ppm mode. |
| `configs/*.yaml` | The exact annotate configurations used. Paths are relative to the run directory. `run_default`/`run_probe2`/`run_gt_template` are the `massflow init` template of that date with paths filled in; `run_gt_default` uses model defaults. |
| `logs/evidence-summary.txt` | Excerpts of the test-gate summaries and the decisive annotate log lines (scratchpad paths redacted). |

The derived mzML/MSP inputs are not committed. They are regenerated
byte-for-byte from the fixtures by the probes. Control queries are **derived**
records (real peaks, one field altered), labelled as such in their IDs.

## Reproduce

From a checkout of the commit under test, with the core environment
(`uv sync --locked`). Use a scratch directory outside the repository:

```bash
export RUN=$(mktemp -d) && cp -r docs/validation/release-0.1.0a1/configs/*.yaml "$RUN"/
```

```bash
uv run python docs/validation/release-0.1.0a1/probes/make_e2e.py tests/fixtures/massbank "$RUN/inputs"
```

```bash
uv run python docs/validation/release-0.1.0a1/probes/make_probe2.py "$RUN/inputs/queries.mzML" "$RUN/inputs/probe2.mzML" "$RUN/inputs/library.msp"
```

```bash
cp tests/scientific_validation/ground_truth_library.msp tests/scientific_validation/ground_truth_experiment.msp "$RUN/inputs/"
```

```bash
for c in run_default run_probe2 run_gt_template run_gt_default; do (cd "$RUN" && uv run --project "$OLDPWD" massflow annotate --config $c.yaml); done
```

```bash
uv run python docs/validation/release-0.1.0a1/probes/zero_gate_leak.py
```

Expected on the verified candidate (`499bb20` and later):

- `run_probe2`: query `... scan=102` matches Eawag valsartan (cosine 1.0, Annotation_Status `Uncalibrated`); the negative-scan queries `scan=103` and `scan=104` have no candidate; the rejected `scan=101` does not lend its label.
- `run_default`: cross-laboratory Athens valsartan has no candidate at `min_score` 0.7. The independently computed greedy cosine for this pair is 0.128569 over 12 matched peaks (QTOF ramp CE vs Orbitrap CID 35 %).
- `run_gt_template` (the archived **old** template: explicit `filter_by_intensity: true`, `noise_threshold: 1000`) yields no candidates on the 999-scaled ground-truth data. From `afca2fb` onward the file is reported `degraded` with `empty_query_spectra_after_processing` and a warning, instead of completing silently. `run_gt_default` (model defaults, no intensity filter) yields 9 candidate rows. The current `massflow init` template no longer enables absolute intensity filtering.
- `zero_gate_leak.py`: before the integration, cosine also listed `ref_far_250Da` (score 0.0, 0 matched peaks) in both modes. After #152 (`a293d1a`) only the ppm mode was fixed. From `f2f72a5` onward, cosine lists only `ref_in_window` in both Da and ppm mode. `modified_cosine` has no MS1 window by design and still lists both.

Unpinned-install check (outside the repository):

```bash
python3.13 -m venv /tmp/mf-unpinned && /tmp/mf-unpinned/bin/pip install dist/massflow_msms-0.1.0a1-py3-none-any.whl && /tmp/mf-unpinned/bin/pip check
```

## Evidence that cannot be recovered

- **Deleted artifacts.** The built wheels/sdists and virtual environments were
  deleted during cleanup. Only their recorded hashes remain (final verified
  build of `7694aa0`: wheel `f8b0e8cc…5659`, sdist `969efe3c…bc14`). Rebuilds
  from the same commit are expected to match, but this was not checked.
- **Failure-path and smoke runs.** The per-run logs and outputs of the
  missing-input, vendor-raw, empty, truncated, missing-library, unknown-key,
  negative-tolerance and all-rejected annotate runs were deleted. The recorded
  outcome is exit code 1 with an explicit reason for each, and no results CSV.
- **Full test logs.** About 230 KB per run in the session scratchpad; only the
  excerpts in `logs/evidence-summary.txt` are kept. Rerun the gates to regenerate.
- **Unpinned-resolution state.** The matchms 1.0.0 resolution depends on the
  PyPI index at that time (2026-11-29). The versions observed are recorded above.
- **Frozen MassBank diagnostic.** It could not be run on 2026-11-29. On
  2026-11-30 the pinned archive was reproduced byte-identically from git (see
  `RELEASE_READINESS.md` §9), and the benchmark was run on `6b59fab`, `100516e`
  and the final `c32a4fe`. The full run directories (about 145 MB each) stay
  outside Git under `$HOME/.cache/massflow-validation/runs/`. Only per-arm
  outcomes, metrics and an artifact hash index for `c32a4fe` are committed, in
  `benchmark/run-c32a4fe/`.

## Final-candidate evidence (c32a4fe, 2026-11-30)

| Path | What it is |
| --- | --- |
| `benchmark/compare_frozen.py` | Per-query comparator: run directory vs `benchmarks/massbank-v1/measured-2026-10-22`. |
| `benchmark/comparison-c32a4fe.json` | Its output: zero per-query differences on all four arms. |
| `benchmark/run-c32a4fe/` | Per-arm outcomes and metrics, `leakage.json`, and the SHA-256 index of every non-native run artifact. |
| `benchmark/eligibility_overhead.py` and `eligibility-overhead-results.txt` | Zero-gate mask runtime and memory, candidate vs `main`. |
| `logs/c32a4fe/gates.txt` | Static, full, core, scientific, unpinned installed-package, and installed-wheel workflow results. |
| `logs/c32a4fe/*-freeze.txt`, `SHA256SUMS` | Resolved dependency versions (lock-pinned and unpinned) and the wheel/sdist checksums. |

Re-run the comparison:

```bash
python3 -I docs/validation/release-0.1.0a1/benchmark/compare_frozen.py "$HOME/.cache/massflow-validation/runs/<run>" benchmarks/massbank-v1/measured-2026-10-22 /tmp/comparison.json
```

## Consolidated `0.1.0a1` candidate evidence (`65a06a7`, 2026-12-14)

| Path | What it is |
| --- | --- |
| `QUALIFICATION-0.1.0a1.md` | Qualification manifest for the consolidated PR #163 candidate: gate results, source/lock/config/data hashes, artifact hashes, migration notes and rollback procedure. |
| `logs/65a06a7/gates.txt` | Static, full-suite, core, scientific, frozen-benchmark and installed wheel/sdist verification on `65a06a7`. |
| `benchmark/comparison-65a06a7.json` | Per-query comparison against the committed frozen baseline: zero differences on all four arms. |

The candidate remains an exploratory candidate-retrieval alpha; no merge, tag or
publication has been performed.
