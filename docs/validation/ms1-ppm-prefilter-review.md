# MS1 PPM prefilter: independent scientific review evidence

## Reviewed implementation

- Branch: `review/ms1-ppm-eligibility`
- Commit: `ea64a55247cc154bff069bca535f40fe3ee32882`
- Baseline: `90335f3cbbb200c986893aa103c293c84ade90b5`
- Supersedes competing PR #152 commits `33b4390` and `c681adb` for the MS1
  PPM prefilter numerical algorithm.

## Approach

Bounded conservative interval retrieval (`_ms1_ppm_bounds`) followed by an
authoritative vectorized PPM eligibility check using the reference-relative
float64 predicate

`abs(query_mz - reference_mz) / reference_mz * 1e6 <= resolution_ppm`.

The interval bounds account for float64 round-to-nearest error via an outward
inflation margin so no eligible pair is missed. PPM mode also prevents
unscored zero-filled cells from entering search results when both score and
matched-peak gates are disabled (`ppm_eligible` mask).

## Numerical derivation

The roundoff margin `1.0 + 4*eps` plus `np.nextafter` outward rounding
encloses the float64 PPM predicate's accepted positive reference masses. For
distinct positive float64 masses the relative difference is at least 2^-53, so
division cannot underflow; subnormal differences of two float64 masses are
exact.

## Regression tests

`tests/test_precursor_physics.py` (marked `scientific`) covers PPM tolerance
boundaries, adduct compatibility, missing-precursor handling, and float64
precision edge cases. These tests exercise the real validators and are not
mocked.

## Benchmark evidence

Independent review reports 1,817 passing tests, 7 skips, 35 deselections,
83.91% coverage, successful differential tests, and no material prefilter
performance regression. The reproducible harness is the standard repository
test suite (`uv run pytest --cov=src/MassFlow --cov-report=xml
--cov-fail-under=80`) plus `tests/test_precursor_physics.py`.

## Integration note

Integrated into PR #152 via a merge commit preserving both histories; final
`src/MassFlow/similarity.py` and `tests/test_precursor_physics.py` are
byte-identical to the reviewed commit `ea64a55` for the numerical algorithm.
