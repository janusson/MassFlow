# Zero-decoy funnel diagnosis — #68 / #91

Date: 2026-12-01
Baseline: `origin/main` `a47feb7d8d7e9a23059f91c771aab7d23fe1d158` (merge of #153, version `0.1.0a1`)
Status: controlled synthetic reproduction and source-path verification. The historical real-world run is **not** reproduced because its query file, library, and effective config were never attached. No production code, threshold, decoy generator, or FDR arithmetic was changed.

## Question

`#68` asks why real-world runs report zero decoy hits, with three candidate causes:

1. decoy spectra are not generated or not scored;
2. the precursor (5 ppm / Da-window) gate rejects decoys;
3. the score or matched-peak gate removes decoys before target-decoy competition (TDC).

`#91` asks for a stage-count table, fixture/provenance, exact commands, interpretation, uncertainty, and minimal proposed fixes. This note supplies that evidence for the deterministic path on the current baseline.

## Method

`scripts/validation_benchmark/decoy_funnel_diagnosis.py` builds real `matchms.Spectrum` objects, generates decoys with the production `generate_decoys(..., random_seed=42, mz_shift_da=1.0)`, and runs the production `SimilarityEngine.search(..., include_decoys=True)`. Counts come from the engine's own `retrieval_diagnostics` / `decoy_diagnostics`, and confidence states come from `confidence.assess_confidence`.

```bash
uv run python -m scripts.validation_benchmark.decoy_funnel_diagnosis \
  --output /tmp/decoy-diagnosis.json
```

Environment at the run: Python 3.13, `matchms 0.33.1`, `scipy 1.16.3`, `numpy 2.2.6`; the repository was at `a47feb7` with no source changes.

The synthetic fixture is a three-peak reference (`m/z 100/150/200`, intensities `1.0/0.8/0.6`, precursor `250.0`, `[M+H]+`, positive mode). The generated decoy preserves the precursor and independently jitters each fragment by `U(-1.0, +1.0) Da` with a permuted intensity profile. These are synthetic spectra, not experimental records, and not a negative-control corpus.

## Stage counts

Columns are `prefilter / scored / score-pass / matched-peak-pass / returned`. `pre` is the MS1 candidate window; `score` is the configured `min_score`; `match` is `min_matched_peaks`.

| Case | Algorithm | Target | Decoy | Decoy null | Best decoy score | Confidence state |
|---|---|---|---|---|---|---|
| target survives, decoy gated out | cosine | 1/1/1/1/1 | 1/1/0/0/0 | true | 0.0000 | `unavailable` |
| target and decoy compete | cosine | 1/1/1/1/1 | 1/1/1/1/1 | false | 0.7071 | `estimated_uncalibrated` |
| precursor window removes pairs | cosine | 0/0/0/0/0 | 0/0/0/0/0 | true | n/a | `unavailable` |
| decoy fails matched peaks | cosine | 1/1/1/1/1 | 1/1/1/0/0 | true | 0.5246 | `unavailable` |
| decoy fails score | cosine | 1/1/1/1/1 | 1/1/0/0/0 | true | 0.0100 | `unavailable` |
| tied target and decoy | cosine | 1/1/1/1/1 | 1/1/1/1/1 | false | 0.7071 | `estimated_uncalibrated` |
| modified cosine, target only | modified_cosine | 1/1/1/1/1 | 1/1/0/0/0 | true | 0.0000 | `unavailable` |

Engine decoy diagnostics for the same rows:

| Case | `n_decoy_pairs_scored` | `n_decoy_scores_above_min_score` | `n_decoy_scores_above_gates` | `n_decoy_hits` | `decoy_null_empty` |
|---|---|---|---|---|---|
| target survives, decoy gated out | 1 | 0 | 0 | 0 | true |
| target and decoy compete | 1 | 1 | 1 | 1 | false |
| precursor window removes pairs | 0 | 0 | 0 | 0 | true |
| decoy fails matched peaks | 1 | 1 | 0 | 0 | true |
| decoy fails score | 1 | 0 | 0 | 0 | true |
| tied target and decoy | 1 | 1 | 1 | 1 | false |
| modified cosine, target only | 1 | 0 | 0 | 0 | true |

## Interpretation

**Generation and scoring are not the failure.** In every case except the deliberately precursor-ineligible one, the decoy was generated, entered the scored-pair count (`n_decoy_pairs_scored = 1`), and produced a finite score. The empty null is therefore not a decoy-generation or plumbing failure in these configurations.

**The precursor gate does not preferentially reject generated decoys.** `generate_decoys` preserves `precursor_mz`, so a decoy and its target share the same MS1 eligibility. The only case with zero scored decoy pairs is the query that is outside the reference precursor window (`500` vs `250` at `0.02 Da`); there the target is also removed, and the terminal outcome is `no_precursor_candidates`. The 5 ppm / Da-window gate is therefore not an explanation for target-present/decoy-absent runs.

**The score and matched-peak gates are sufficient to produce the reported symptom.** Two distinct gate failures appear:

- the decoy matches three peaks but scores below `min_score` (`best_decoy_score = 0.0100`);
- the decoy scores above `min_score` but matches fewer than `min_matched_peaks` (`best_decoy_score = 0.5246`, one/two matches).

Both produce `decoy_null_empty = true`, `n_decoy_competitions = 0`, and `confidence_state = unavailable`. This is the expected behaviour of 1.0 Da jittered decoys that share no fragment positions with the query at `0.02 Da` scoring tolerance.

**A decoy competition is not a calibration claim.** When a decoy does survive (the compete and tie cases), `assess_confidence` returns `estimated_uncalibrated`, not a calibrated expected FDR. The existing arithmetic intentionally treats a nonempty decoy null as necessary but not sufficient evidence of exchangeability; empirical calibration remains owned by #126.

**Modified cosine behaves the same way on this path.** The modified-cosine case reproduces the same empty-null state and `unavailable` confidence, so the zero-competition symptom is not specific to classical cosine.

**No code defect is established.** The evidence supports the 2026-10-06 source-path conclusion in #68: zero decoy competitions can arise because generated decoys fail the normal score/matched-peak gates. It does not show that thresholds are wrong, that the decoy generator is broken, or that the FDR arithmetic is incorrect.

## Unavailable calibration is communicated end to end

The same script runs the committed synthetic validation fixture (`tests/scientific_validation/ground_truth_experiment.msp` against `ground_truth_library.msp`) through `run_annotation_pipeline` and the real CLI. The observed payload:

| Surface | Observed |
|---|---|
| `FileExecutionResult.status` | `degraded` |
| `degraded_mode_flags` | `["decoy_null_empty", "fdr_uncalibrated"]` |
| `fdr_summary` | `n_competing_queries = 5`, `n_target_competitions = 5`, `n_decoy_competitions = 0` |
| `confidence_summary.state` | `unavailable` |
| `confidence_summary.filtering` | `applied = false`, `reason = bypassed_unavailable_empty_decoy_null` |
| report sidecar | `degraded_mode_flags`, `fdr`, and `confidence` all present |
| CSV | `Annotation_Status = Uncalibrated`, `confidence_state = unavailable` |
| CLI | exit 0, `DEGRADED`, `fdr_uncalibrated` |

The result rows are exported because the score filter is real evidence, but they are labelled uncalibrated so the table cannot be read as FDR-controlled. A requested `fdr_threshold = 0.01` is explicitly bypassed with a warning; it is never silently applied to an unavailable estimate.

## Distinction from the historical report

The reported real-world run cannot be reproduced from this checkout: issue #68 has no attached query file, library, or effective YAML, and the default `massflow_config.yaml` points at `../MassFlow_Data/...` inputs that are absent. The cases above are a **controlled synthetic reproduction of the mechanism**, not a reproduction of the historical dataset or its reported counts. No claim is made about which of these gates dominated that specific run.

## Minimal follow-up

- Keep `fdr_uncalibrated` / `confidence_state = unavailable`; do not weaken thresholds or impute decoy hits to obtain apparent calibration.
- Capture the real run's effective config, input hashes, and the same stage counters before attempting a historical reproduction.
- Empirical exchangeability and FDR remain #126 work; this diagnosis does not settle them.
- Regression coverage added for the three `_describe_empty_decoy_null` branches (missing instrumentation, non-finite score, scored-but-gated decoys) in `tests/test_confidence_semantics.py`, because existing tests exercised the warning and confidence state but not all explanation branches.
