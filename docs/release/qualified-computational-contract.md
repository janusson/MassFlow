# Qualified computational contract (MassFlow 0.1.0a1 baseline)

**Status:** stable software-contract summary for downstream scientific use of the
merged consolidated baseline (`cd1bbc81cfedfcd39a4da714faf499f6c8004303`).
Subsequent `main` (`e751a1e35bddc1240f25fa2f00c671ebe97ad85f`, 2026-12-24) includes
the MVB-1 validation harness, correctness fixes (charged-SMILES formula suffix
handling and post-ranking streamed decoy diagnostics), the isolated float32
HNSW boundary with its recall diagnostic, and a dependency update without
changing scoring, tolerances, eligibility, or confidence semantics for defined
inputs. Experimental HNSW remains default-off and has no recall guarantee. It is
a navigation and verification aid over the existing authoritative guides, not a
new API layer, release certificate, or scientific-validation claim. The package
remains `0.1.0a1`; no publication or release authorization is implied (the
historical remote `v1.0.0` tag is reviewed separately and is not a current
qualification).

The authoritative documents remain the [capability matrix](../CAPABILITY_MATRIX.md),
[classical similarity guide](../user-guide/similarity.md),
[scoring/confidence contract](../user-guide/scoring_logic.md),
[confidence semantics](../user-guide/confidence-semantics.md),
[result export contract](../user-guide/results.md),
[storage read-back contract](../api/storage.md), and
[database guide](../user-guide/database.md). This page states the cross-cutting
contract that downstream projects may rely on and names the executable checks.

## 1. Scope and evidence levels

MassFlow is a local MS/MS spectral library-search engine for small molecules. It
ingests open-format spectra, applies explicit processing, ranks local-library
candidates, and exports source-linked rows, assignments, diagnostics and
provenance. **A similarity score is a ranking quantity, not an identification or
an identification probability.** Numerical q/p values are uncalibrated
diagnostics, not demonstrated FDR control.

The stable software surface is the core CLI/API: `init`, `annotate`, `db
build/inspect/merge`, YAML config, mzML/mzXML/MGF/MSP/SQLite ingestion, matchms
processing, `cosine`, `modified_cosine`, opt-in `spectral_entropy`, explicit
`search_domain`, verified peak assignments, SQLite storage, CSV/YAML/report and
run provenance. Experimental surfaces are listed in §10.

Three evidence levels must stay separate:

1. **Software correctness** — deterministic functions, schema and arithmetic
   checks in the test suite.
2. **Retrospective retrieval diagnostics** — the frozen MassBank diagnostic
   (`benchmarks/massbank-v1/`), which reproduces known outcomes and limitations
   but uses deposited labels without independent adjudication.
3. **Scientific identification/FDR validation** — requires the owner-reviewed
   protocol and independently acquired/adjudicated data; it is not established by
   this baseline.

## 2. Similarity algorithms, defaults and numerical domains

| Setting | Contract |
| --- | --- |
| Default algorithm | `modified_cosine` in `SimilarityConfig`, `massflow init`, and the wizard |
| Default domain for modified cosine | Omitted `search_domain` resolves to `hybrid` (every reference is a candidate) |
| `cosine` | Precursor-gated `identity` domain when `search_domain` is omitted; greedy one-to-one matchms cosine within `ms2_tolerance` (Da) |
| `modified_cosine` | Greedy matchms modified cosine; unshifted or precursor-shifted fragment matching when precursor difference exceeds `ms2_tolerance`; inner-tolerance difference falls back to plain cosine |
| `spectral_entropy` | Opt-in only (`algorithm: "spectral_entropy"`); `identity` when `search_domain` is omitted; weighted (default) or unweighted Li et al. (2021) equations |
| `search_domain` | Explicit `identity` or `hybrid` supported only for the three classical algorithms; gives candidate eligibility, not scoring |
| Scores | Normalized similarity in `[0, 1]` for retained classical/entropy results; thresholds are algorithm-specific and not interchangeable |
| Peaks | `float64` m/z and intensity arrays; m/z finite positive; intensities finite positive at raw ingestion; canonical `float64` through storage/scoring |
| Tolerances | `ms1_tolerance` (Da, default `0.02`), optional `resolution_ppm` overriding it in `identity` domain, `ms2_tolerance` (Da, default `0.02`) |
| 5 ppm policy | Fixed chemical-metadata consistency check between declared structure/adduct and precursor m/z; it is **not** candidate eligibility or a universal instrument tolerance |
| Legacy `tolerance` | Deprecated alias mapped to `ms2_tolerance`; conflicting simultaneous values rejected; nonfinite/negative rejected |

Modified cosine's `hybrid` default deliberately broadens eligibility and can
return precursor-shifted analogues, including for compounds absent from the
library. Users requiring precursor-gated identity comparison must set
`search_domain: "identity"` or use `algorithm: "cosine"`. This default change is
owner-decided and covered by `tests/test_config.py`,
`tests/test_config_strictness.py`, and `tests/test_wizard.py`.

Algorithm-specific limitations:

- `cosine` and `modified_cosine` delegate peak matching to the pinned matchms
  version; greedy matching is not a global optimal assignment. The reviewed
  greedy-versus-optimal sample in `benchmarks/massbank-v1/SCORING-1.0.md` found
  negligible score differences and no top-1 structure change, but this is a
  bounded sample, not a universal guarantee.
- `spectral_entropy` uses deterministic maximum-cardinality one-to-one matching
  and explicitly stated `spectral_entropy_noise_threshold` (default `0.01` of
  base peak); it does not implicitly centroid dense peaks. The `ms_entropy 1.6.2`
  reference cross-check agrees within float32 precision on sparse pairs while
  documenting its implicit centroiding difference on dense peaks.
- No algorithm establishes structural identity or distinguishes isomers without
  orthogonal evidence.

## 3. Score states: valid zero, undefined, and unavailable/ineligible

Keep these states distinct in downstream code and serialization:

| State | Meaning and representation |
| --- | --- |
| Computed score, including valid `0.0` | The scorer evaluated the candidate pair. Empty spectra retain the historical classical matchms `score=0.0`, `matched_peaks=0` result; defined entropy spectra with no matching peaks can score `0.0`. Zero is a result, not missingness. |
| Undefined | A non-empty spectrum with no positive finite intensity, or non-finite m/z/intensity, makes classical or entropy scoring undefined. The pair is unscored and omitted from result rows (never reported as computed `0.0`). It is counted in `scoring_failures` and triggers `<algorithm>_undefined_pairs` (`cosine_undefined_pairs`, `modified_cosine_undefined_pairs`, `spectral_entropy_undefined_pairs`). Empty spectra are undefined for entropy. |
| Ineligible / unavailable | A pair outside the declared `identity` precursor window, rejected by polarity/adduct/RT gates, or failing another eligibility check is not scored and is omitted, with rejection counts in opt-in retrieval diagnostics where collected. Absent decoy evidence yields confidence `unavailable`; a missing score/estimate serializes as null/blank, never zero. |
| Batch primitive | `SimilarityEngine.batch_score` returns `float64` scores with `0.0` for an evaluated empty-spectrum classical pair and `NaN` for undefined or ineligible pairs; it never converts undefined to zero. Diagnostics aggregate across pairs independently of pair order. |
| Invalid input | Nonfinite/nonnumeric values in confidence/FDR arrays invalidate the family (`confidence_state=invalid` or raised error), are rejected by strict JSON diagnostic export, and cannot enter ranking as finite scores. |

Downstream code must not map `NaN` to `0.0`, treat `0.0` as missing, or treat an
absent result as a computed zero. `tests/test_entropy_similarity_engine.py`,
`tests/test_retrieval_diagnostics.py`, `tests/test_spectral_entropy.py`, and
`tests/test_confidence_semantics.py` encode these states.

## 4. Retrieval diagnostics and degradation flags

`similarity.collect_retrieval_diagnostics: true` opts into bounded,
machine-readable per-query and pair-stage accounting. Uncollected diagnostics
are `{}`; enabling diagnostics does not change scores or results.

- Per-query funnel records include `reference_pairs_total`, `prefilter_pairs`,
  `scored_pairs`, `score_threshold_pass_pairs`, `matched_peak_pass_pairs`,
  polarity/RT gates, `eligible_before_top_n`, `returned_by_search`, rejection
  counts, score distribution (including nonfinite counts) and a terminal outcome.
- `scoring_failures` summarizes undefined pairs: algorithm, candidate pair count,
  undefined pair count, undefined reference/query spectrum count, reason counts,
  tolerance, and entropy weighting/noise settings where applicable. Pair-stage
  `scored_pairs` and score histograms exclude undefined pairs.
- `degraded_mode_flags` is the non-silent degradation channel. Known values
  include `decoy_null_empty`, `fdr_uncalibrated`,
  `<algorithm>_undefined_pairs`, `engine_fallback:<algo>`,
  `consensus_subengine_failed:<algo>`, `consensus_all_subengines_failed`,
  `cascade_stage_failed:<algo>`, `cascade_hnsw_failed`,
  `cascade_hnsw_no_candidates`, `cascade_fallback`,
  `routing_hard_fallback:<engine>`,
  `empty_query_spectra_after_processing`, and propagated sub-engine flags.
- **Execution-path parity:** list and streamed/generator reference searches merge
  counts, `scoring_failures` and flags identically; empty streamed searches reset
  prior diagnostics/decoy state; consensus, cascade and router propagate
  sub-engine flags (including undefined-pair flags) and reset before empty
  returns; single-file and multiprocessing workflow execution carry the same
  per-file flags and diagnostics. `batch_score` aggregates flags and
  `scoring_failures` order-independently.
- Diagnostic JSON is written deterministically with `allow_nan=False`; nonfinite
  values raise instead of emitting invalid JSON.

## 5. Deterministic batch and streaming execution

- Results are ordered by descending score; ties break by ascending acquisition
  `reference_id`. Streamed library chunks use the same ordering and top-N
  selection, and decoys are generated deterministically and chunk-invariantly.
- List, generator/streamed and single/multi-worker paths are intended to produce
  identical candidate sets, scores, matched counts, rankings, flags and
  diagnostics within float64 roundoff; golden CSV tests compare values rather
  than byte digests across platforms because BLAS/Accelerate low-order rounding
  can differ without changing scientific outcomes.
- Workers receive only a compact `LibrarySpec` and open the prepared store
  themselves, streaming bounded 10k-spectrum chunks; the parent never pickles
  the full reference library into each worker.
- Peak assignments are bounded by `peak_assignment_top_n` per query/chunk and
  carry explicit `available`, `unavailable`, or `not_generated` state; they are
  reported only when reconstruction reproduces the scorer's score and
  matched-peak count.
- Provenance records application/version, lockfile digest, effective config,
  processing/engine settings, inputs/library digests, backend, decoy settings,
  and run/query counts. Query IDs are display labels; source identity is
  preserved separately (`query_source_id`/`query_source_index`, metadata,
  acquisition/source locators).

## 6. Storage identity, read-back and provenance

- **Canonical record identity:** `original_id` (non-empty string) is the store
  record identity; empty/missing IDs are absent identities, not duplicates.
  Chemical identifiers are never record keys.
- **Duplicate handling:** SQLite/hybrid append and merge preserve the first
  occurrence and rewrite later collisions to a unique derived ID
  (`<original>#massflow-merge:<row>`) within the same transaction; derived IDs
  are store-local and depend on input order. Legacy duplicate stores are opened
  non-mutating and fail closed on identity-sensitive reads
  (`AmbiguousSpectrumIdError`); explicit `disambiguate_record_ids()` repair is
  idempotent.
- **Read-back contract:** SQLite, Zarr, hybrid and raw-file stores preserve
  requested-ID order and duplicates, skip missing/empty IDs, return `None`
  requests in deterministic store order, validate unknown metadata fields even
  on empty stores, apply `category` before positional `indices` preserving order
  and duplicates, and return canonical dtypes (`float64` precursor m/z, `int64`
  charge, `object` string/metadata) including empty results. SQLite/hybrid fail
  closed on ambiguous stored duplicate IDs for requested-ID reads; pure Zarr
  retains its existing permissive stored-duplicate-ID limitation.
- **Peak fidelity:** flat Zarr/hybrid stores keep every peak; tensor Zarr
  rejects over-capacity spectra by default or records explicit `topN`
  reduction in a manifest validated on reopen.
- **Managed library generations:** immutable generations under
  `<output>/libraries/<generation id>/` bind source fingerprint, processing
  semantics revision, backend and manifest; runs record the exact opened
  generation and never silently reuse an older prepared cache. Superseded
  generations are preserved until an owner-approved reclamation policy exists.
- **Storage transactions:** SQLite operations own their transaction and reject
  an already-active caller transaction; `db merge` stages and atomically
  publishes the destination; hybrid logical atomicity is explicitly not
  physical Zarr reclamation.

## 7. Confidence and FDR availability

The current estimator is a pooled query-maxima target-decoy calculation:
`FDR_hat(t) = min(1, (1 + D(t))/T(t))`, complete equal-score blocks evaluated as
thresholds (decoys-first tie ordering), monotone q closure; p-values are
diagnostics only and never used for filtering. Each query contributes at most
one best target and one best decoy maximum; exported rows inherit the query's
assessment.

| State/field | Contract |
| --- | --- |
| `confidence_state=estimated_uncalibrated` | At least one target and one surviving decoy competition; numerical q estimate exists but empirical calibration is pending and must not be called calibrated FDR |
| `confidence_state=unavailable` | No targets or no surviving decoy competitions; `confidence_q_value` is null, legacy `q_value`/`p_value` are arithmetic diagnostics (`1/N`, `1`), and threshold filtering is bypassed with an explicit warning |
| `confidence_state=invalid` | Unattributable/nonfinite/nonnumeric row invalidates the family; workflow fails explicitly |
| `confidence_q_value` | Nullable numeric estimate; nonfinite inputs rejected; missing serializes as null/blank, never zero |
| `confidence_method` / `scope` | `pooled_query_maxima_plus_one_v1`; `query_best_target` (candidate rows inherit query-level estimate) |
| Limitations | Machine-readable assumptions (`decoy_exchangeability_unvalidated`, query dependence, selection conditioning, library redundancy, etc.) and `empirical_calibration: pending` |

There is no calibrated confidence state. No score threshold, library size,
nonempty null or test pass establishes empirical FDR control; calibration is a
scientific validation gate.

## 8. Serialization and error-handling contracts

- **Stable export:** CSV candidate table plus `.report.yaml` sidecar and
  `run_provenance.json`; `mztab` is explicitly experimental, non-standard-shaped
  diagnostic output (not mzTab-M); FBMN export is not shipped.
- **Failure model:** every input yields one `FileExecutionResult` status
  (`success`, `degraded`, `failed`) with counts, warnings, degraded flags, and
  fatal errors. Failed files produce `<stem>_failed.report.yaml` and **no CSV**;
  batch runs continue across files and CLI exits nonzero if any file failed.
- **Rejections:** invalid spectra are quarantined with stable categories and
  counted; raw query rejections have a source-ordinal JSONL ledger where
  applicable; partial scans mark `input_scan_complete: false`. Vendor raw
  formats are rejected with conversion instructions; unsupported/absent optional
  engines fail preflight or report explicit fallback flags.
- **Strict numeric handling:** missing values stay missing (`NaN` internally where
  required, JSON `null`/blank where required), never silent zero; strict JSON
  serializers reject nonfinite values; no undefined pair enters CSV/CSV-join or
  ranking; validation/processing failures are explicit, not swallowed.

## 9. Verification map

Run the full coverage gate and the explicit groups on a clean merged checkout:

```shell
uv sync --locked
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -q -rs
uv run pytest -m core -q
uv run pytest -m scientific -q
```

Key executable contracts: `tests/test_config.py`,
`tests/test_config_strictness.py`, `tests/test_wizard.py`,
`tests/test_mathematical_proof.py`, `tests/test_similarity.py`,
`tests/test_entropy_similarity_engine.py`, `tests/test_spectral_entropy.py`,
`tests/test_peak_assignment.py`, `tests/test_retrieval_diagnostics.py`,
`tests/test_confidence_semantics.py`, `tests/test_fdr_statistics.py`,
`tests/test_io_validation_layer.py`, `tests/test_storage_contract.py`,
`tests/test_database.py`, `tests/test_library.py`,
`tests/test_workflow.py`, `tests/test_failure_model.py`,
`tests/test_provenance.py`, and `tests/test_scientific_validation.py`.
Installed-distribution, tutorial and MSMCP interoperability evidence is recorded
separately in the [convergence readiness assessment](2026-12-17-convergence-readiness.md).

## 10. Supported versus experimental surfaces

**Stable core:** core CLI/API, SQLite, classical scoring plus opt-in entropy,
CSV/YAML/run provenance, validation/failure accounting. **Experimental and
outside the qualified support promise:** `spec2vec`, `ms2deepscore`, `consensus`,
`cascade`, routing, Numba prefilter, HNSW, Zarr/hybrid storage, gRPC streaming,
TUI, `watch`, `convert`, and experimental mzTab-shaped export. Experimental
HNSW approximate retrieval has no recall guarantee; measured recall on the frozen
MassBank diagnostic cohort is incomplete, exact rescoring applies only to
retrieved candidates, and issue #130 remains suspended pending an owner-accepted
recall criterion and scope. The inherited locked `spec2vec` dependency remains
unimportable with matchms 0.33.1; requests fail through the guard rather than
silently substituting an engine.
