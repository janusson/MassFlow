# Benchmark reporting handoff

Updated: 2026-10-18. This note is for the next agent continuing the cross-instrument
library-retrieval benchmark work. It records the verified state and the open investigation;
it is not a release or scientific-validation statement.

## Objective and current state

Continue the reporting correction in this checkout. The user authorized the reporting,
paired-comparison, test, and documentation work. Changes are currently uncommitted on
`main`, at base revision `ffef50bff913fcf400cb3de72595dab50e4f3fd8`:

```
 M docs/CHANGELOG.md
 M mkdocs.yml
 M scripts/benchmark_metrics.py
 M scripts/benchmark_real_corpus.py
?? docs/user-guide/benchmarking.md
?? scripts/benchmark_reporting.py
?? tests/test_benchmark_reporting.py
```

Preserve this work. Do not reset, overwrite, commit, push, merge, or publish without a new
user instruction. No production scoring or decoy/FDR algorithm was changed. The reporting
work adds explicit query-level metric definitions, schema-v2 reports and paired comparisons,
removes weighted classification metrics built from invented `WRONG:<reference>` labels, and
documents the interpretation limits of the FDR output.

## Fresh paired run evidence

Saved artifacts are under `/tmp/massflow-benchmark-20261018/`. Do not overwrite them. The
reports are `report-narrow.json` (baseline) and `report.json` (current); normalized inputs,
configs, CSVs, run provenance, and library DBs are alongside them. Both reports have dataset
fingerprint
`ac4428a0c5bb54eb9ce3ec7c81deefcf88290305f6e699c6bc4095f78a61331e`, 600 selected queries
(300 per source), a 28,260-spectrum library and 2,226 connectivity labels. Both runs used
cosine, `min_score=0.4`, `min_matched_peaks=3`, `min_query_peaks=3`, `fdr_threshold=1.0`,
and the default seed. Narrow tolerances were MS1/MS2 `0.01/0.01 Da`; wide tolerances were
`0.02/0.02 Da`. Runtime provenance is Darwin arm64, Python 3.13.12, dirty tree at the base
revision above.

| Metric | Narrow | Wide |
|---|---:|---:|
| Selected / preprocessing-rejected / searched | 600 / 100 / 500 | 600 / 100 / 500 |
| Calls / correct top-1 | 148 / 116 | 155 / 116 |
| End-to-end top-1 (correct / selected) | 19.33% | 19.33% |
| Conditional top-1 (correct / searched) | 23.20% | 23.20% |
| Selected-query call coverage (calls / selected) | 24.67% | 25.83% |
| Accepted-call accuracy (correct / calls) | 78.38% | 74.84% |
| True compound among candidates | 134 / 600 | 136 / 600 |
| Exported candidate rows | 472 | 508 |
| Wall time | 273.01 s | 135.87 s |

Paired candidate-row ratio is `508/472 = 1.0763x` (7.63% more rows); wall-time change is
`-50.23%`. Both MS1 and MS2 tolerances changed, so the comparison is descriptive and cannot
attribute the change to either tolerance separately. No previous real-corpus output was
found to substantiate the older values (174 calls/125 correct and funnel 400/276/188); do
not silently equate these fresh runs with those historical numbers.

**Open issue: LTQ returns zero calls.** In both fresh runs LTQ has 300 selected, 83 rejected
by preprocessing, 217 searched, and zero candidate calls. QTOF has 300 selected, 17 rejected,
and accounts for all 148 narrow or 155 wide calls. This conflicts with the earlier supplied
LTQ coverage observation (70.3% among searched), so investigate before presenting the new
pooled report as representative. Inspect saved query IDs, labels, precursor values, and
result rows; verify candidate accounting, mass/tolerance gates, minimum matched peaks, and
that the q filter is ineffective as configured. Preserve original artifacts and save any
diagnostic reruns to a new directory. If the historical selection/configuration and outputs
cannot be recovered, state that the discrepancy is not determinable from the available
artifacts.

For both runs the report's FDR sidecar has target competitions but zero decoy competitions
and marks `decoy_null_empty` / `fdr_uncalibrated`. At permissive gates the supplied fixture
was reported as 400 target / 375 decoy competitions and 3,780 rows at q <= 0.05; that is a
rank-based output, not calibrated FDR control.

## Verification already completed

On the current dirty tree: full required suite passed (`1366 passed, 4 skipped, 35 deselected`,
82.33% coverage); seven focused benchmark tests passed; Ruff passed; mypy for benchmark
scripts passed; CLI help passed; strict MkDocs build passed (with an upstream MkDocs 2.0
warning); `git diff --check` passed. An earlier isolated TUI test failure did not recur in
the full-suite rerun. Recheck current status and run required validation after any edits.

## Continue in this order

1. Diagnose the LTQ zero-call discrepancy from the saved wide and narrow inputs/CSVs without
   changing the algorithm or original run products.
2. Determine whether the older benchmark figures can be reproduced from the exact old inputs,
   selection, configuration, and candidate outputs. If not, keep old and fresh results clearly
   separated and label the missing reconciliation explicitly.
3. Review the complete diff and ensure user docs, changelog, tests, and report schema remain
   consistent with the verified results and caveats. Rerun the mandatory full test command
   after edits.
4. Report the resulting status and any unresolved discrepancy. Do not make causal claims
   about the paired tolerance change or claim unknown-sample identification performance.

## Claim boundary for FDR text

For the empty-decoy-null regime, permitted wording: “The decoy null was empty at this gate;
the reported q/FDR column is an uncalibrated rank bound and does not establish FDR control.”
Do not say the run achieved, estimated, validated, or controlled FDR at this gate.

For the permissive fixture, permitted wording: “At the permissive gate, 400 target and 375
decoy competitions produced 3,780 rows with q <= 0.05 under the implemented ranking procedure;
this is a fixture-specific rank-based result and is not evidence of calibrated FDR control.”
Do not describe those rows as “3,780 discoveries at 5% FDR” or claim a validated 5% error
rate.

The benchmark is cross-instrument reference-library retrieval. Any headline must state its
numerator/denominator and show selected-query end-to-end accuracy with call coverage and
preprocessing rejection counts; it must not be framed as compound identification accuracy
in unknown samples.
