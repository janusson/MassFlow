# Classical Similarity Scoring

MassFlow ranks local-library candidates with `cosine`, `modified_cosine`, or
`spectral_entropy` scoring. The default algorithm is `modified_cosine`, which
with an omitted `search_domain` searches the `hybrid` domain (see below). Candidate eligibility is declared separately from
the scoring algorithm, and every score is a spectral comparison, not a chemical
identification or a calibrated error probability.

The stable engines use float64 m/z and intensity arrays. A retained candidate is
not a validated structure; review the [confidence semantics](confidence-semantics.md)
before interpreting q-like values.

---

## Candidate search domain

`similarity.search_domain` controls which reference records may become
candidates. It does not change how two spectra are scored.

| Value | Candidate eligibility |
| --- | --- |
| `identity` | A reference is a candidate only when its precursor m/z is inside the configured MS1 window (`ms1_tolerance` in Da, or `resolution_ppm` when set). A missing precursor on either side bypasses the window, preserving the historical cosine behaviour. |
| `hybrid` | Every reference is a candidate. The selected algorithm still scores the same peak arrays; modified cosine may align a precursor shift. This deliberately searches beyond precursor identity. |

When `search_domain` is omitted, the historical effective behaviour is kept:
`cosine` and `spectral_entropy` use `identity`, `modified_cosine` uses `hybrid`.
This compatibility policy means an existing configuration does not silently
change its candidate set. A configuration that omits `algorithm` gets the
default, `modified_cosine`, and therefore `hybrid` eligibility: precursor-shifted
analogues can be returned, including for compounds absent from the library. On
the frozen MassBank diagnostic cohort this default called an absent truth in
46/50 removed-truth queries, versus 2/50 for precursor-gated cosine
(`benchmarks/massbank-v1/SCORING-1.0.md`). For identity-style searches set
`search_domain: "identity"` (modified cosine then scores exactly as cosine) or
choose `algorithm: "cosine"`. Explicit values are supported only for the classical
algorithms. The resolved domain and the precursor/fragment tolerances are
recorded in the run provenance and each per-file report under
`search_semantics`.

The fixed 5 ppm chemical-metadata consistency check is separate from the
configurable precursor search window. It validates declared formula/adduct
metadata and does not define candidate eligibility or instrument tolerance.

## Supported classical engines

**Undefined spectra.** Empty spectra retain the historical matchms zero-score,
zero-match result. A non-empty spectrum with no positive finite intensity, or
with non-finite m/z or intensity, makes classical similarity undefined.
`modified_cosine` additionally requires a valid positive finite `precursor_mz`
on both spectra, because a missing, non-numeric, non-finite or non-positive
precursor cannot define the shift. Those candidate pairs are counted, logged,
recorded under retrieval diagnostics `scoring_failures`, and marked with the
`<algorithm>_undefined_pairs` degradation flag (`cosine_undefined_pairs` /
`modified_cosine_undefined_pairs`). They are left unscored rather than reported
as a computed `0.0` result, and `batch_score` returns `NaN` for an undefined
pair. In opt-in retrieval diagnostics, pair-stage `scored_pairs` and score
distributions include only pairs that were actually scored; undefined candidate
pairs are accounted for in `scoring_failures`.

### `cosine`
Greedy cosine similarity from `matchms`: align fragment peaks within
`ms2_tolerance` (Da), order candidate pairs by descending intensity product,
and keep each peak in at most one pair. The score is the normalized dot product
of the matched intensities.

```yaml
similarity:
  algorithm: "cosine"
  search_domain: "identity"   # optional; this is the cosine default
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.6
  min_matched_peaks: 3
```

**When to use:** comparing spectra expected to represent the same ion, with a
precursor window appropriate to the acquisition.

### `modified_cosine` (default)
Greedy modified cosine from `matchms`. When the precursor difference exceeds
`ms2_tolerance`, fragments are matched either unshifted or after applying the
precursor difference. A precursor difference inside the fragment tolerance
falls back to unshifted cosine matching.

```yaml
similarity:
  algorithm: "modified_cosine"
  search_domain: "hybrid"     # optional; this is the modified-cosine default
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.6
  min_matched_peaks: 3
```

**When to use:** searching for precursor-shifted fragmentation patterns
(possible analogues). The score does not establish an analogue relationship or
molecular identity, and the hybrid domain can produce many candidates for
compounds absent from the library.

### `spectral_entropy`
Entropy similarity as published by Li, Kind, Folz et al., *Nature Methods* 18,
1524–1531 (2021), DOI
[10.1038/s41592-021-01331-z](https://doi.org/10.1038/s41592-021-01331-z).

For sum-normalised intensities, equation (1) is `S = -Σ I ln I` in nats.
Equation (2) compares the 1:1 mixture `AB`:
`similarity = 1 - (2 S_AB - S_A - S_B) / ln 4`. With weighting enabled,
equation (3) transforms any spectrum with `S < 3` by
`I -> I**(0.25 + 0.25 S)` and renormalises; a spectrum with `S >= 3` is
unchanged.

```yaml
similarity:
  algorithm: "spectral_entropy"
  search_domain: "identity"          # optional; entropy defaults to identity
  ms2_tolerance: 0.02
  spectral_entropy_weighted: true    # false gives the unweighted equation (2)
  spectral_entropy_noise_threshold: 0.01
  min_score: 0.6
  min_matched_peaks: 3
  peak_assignment_top_n: 5
```

Scientific conventions:

- **Preprocessing is explicit.** `spectral_entropy_noise_threshold` removes
  peaks below that fraction of the base peak (`0.01` is the reference
  implementation's benchmark default; `0` keeps every positive peak). No
  centroiding, precursor removal, spectrum rejection or candidate loss happens
  implicitly. The threshold and weighting are recorded in provenance.
- **Matching is deterministic and one-to-one.** Both peak lists are sorted by
  m/z; each peak is paired with the lowest-m/z unmatched partner inside the
  inclusive `ms2_tolerance` window and no peak is used twice. This is the
  earliest-deadline greedy rule and maximises the number of one-to-one pairs.
- **Dense or ambiguous peaks are not refused.** The deterministic rule resolves
  them without silently merging the submitted peak list. If explicit
  centroiding is wanted, state it in preprocessing.
- **Undefined is not zero.** A spectrum with no positive intensity or a
  non-finite m/z/intensity makes entropy similarity undefined. Those pairs are
  counted, logged, and marked with the `spectral_entropy_undefined_pairs`
  degradation flag. They are never written as a computed `0.0` score, and an
  unscored pair cannot become a result even when both score gates are disabled.
- **Zero similarity is a result.** Two defined spectra with no matching peaks
  produce a computed `0.0` (subject to `min_score`), distinguishable from an
  unevaluated pair.
- **Extreme finite scales are defined.** Normalization rescales by the base
  peak only when direct summation would overflow `math.fsum`, so finite
  intensities near float64 max (for example two peaks of `1e308` whose sum
  exceeds float max) remain defined and match the same intensity ratios at
  ordinary scale. Ordinary-scale normalization and rounding are unchanged.

The authoritative reference implementation (Yuanyue Li, `ms_entropy` 1.6.2)
uses the same left-to-right one-to-one two-pointer matching and equations, but
its default cleaning first centroids peaks within `2 × tolerance` before the
noise filter. MassFlow does not centroid implicitly: the submitted peak list is
retained and matching is strictly one-to-one, so dense peak lists are matched
rather than merged or rejected. On spectra whose within-spectrum spacing
already exceeds `2 × tolerance`, weighted and unweighted scores reproduce
`ms_entropy` 1.6.2 to its float32 precision. The published equations are also
cross-checked against the reference implementation's equivalent
`f(x) = x log2 x` form in the test suite; `centroid_peaks` is available when
explicit merging is wanted.

## Peak assignments

For retained results, `peak_assignments` records the scorer's own pairing rather
than a proximity guess. Cosine and modified cosine assignments are reconstructed
from the reviewed matchms candidate ordering and are returned only if they
reproduce `pair()`'s score and match count. Modified-cosine assignments mark
whether the pair was direct or precursor-shifted and record the applied shift.
Entropy assignments are recomputed from the deterministic one-to-one matcher and
their contributions sum to the unclipped equation (2) value before clipping.

Each assignment carries query/reference peak indices, m/z, raw and (for entropy)
weighted intensities, signed m/z residual in Da, the applied precursor shift and
the score contribution where meaningful. The payload also reports explained
intensity fractions and unmatched peak indices. A changed matchms source, an
undefined spectrum, a failed reconstruction or a result beyond
`peak_assignment_top_n` yields an explicit `unavailable` or `not_generated`
state; no pairing is fabricated.

## Configuration parameters

The legacy `fdr_threshold` is a numerical candidate filter, not a calibrated
false-discovery guarantee.

### `ms1_tolerance`
*   **Type:** `float` (Da)
*   **Default:** `0.02`
*   **Description:** Maximum precursor m/z difference for `identity` candidate
    eligibility. Ignored in the `hybrid` domain.

### `resolution_ppm`
*   **Type:** `float` or `null`
*   **Default:** `null`
*   **Description:** Optional precursor tolerance in ppm for `identity`
    candidate eligibility; overrides `ms1_tolerance`. It is not applied in the
    `hybrid` domain.

### `ms2_tolerance`
*   **Type:** `float` (Da)
*   **Default:** `0.02`
*   **Description:** Maximum fragment m/z difference for peak matching. Must be
    positive for `spectral_entropy`.

### `min_score` and `min_matched_peaks`
Absolute score and matched-fragment-count gates applied to every algorithm.
Thresholds are not interchangeable across algorithms; qualify them on the
intended cohort rather than copying a value from another scorer.

### `peak_assignment_top_n`
Generate verified peak assignments for at most this many retained results per
query and per streamed library chunk (`5` by default; `0` disables). Assignments
reproduce the scorer's score and matched-peak count or are reported as
`unavailable`; results beyond the bound are reported as `not_generated`. They
are never materialised for every candidate pair.

---

## Experimental engines

`spec2vec`, `ms2deepscore`, `consensus`, `cascade`, routing, HNSW candidate
retrieval and hybrid/Zarr storage remain experimental and outside the qualified
1.0 support promise. They must not break the classical paths. See the
[Similarity Engine API](../api/similarity.md) for their settings.
