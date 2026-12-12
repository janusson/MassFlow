# 1.0 scoring comparison on the frozen MassBank diagnostic cohort

**Status:** diagnostic comparison, not identification validation and not empirical
FDR calibration. The corpus, manifest, selection and preprocessing are the frozen
`massbank-v1` diagnostic cohort described in [README.md](README.md). Deposited
standard-compound labels are not independently authenticated; raw centroiding and
acquisition independence are not established.

## Frozen inputs

| Input | Value |
| --- | --- |
| MassBank-data commit | `705afb7bccc3b2c42410a744eef73674716a60ef` |
| Archive SHA-256 | `cb30a4aab9d06dc5978c08e73397106a104955f1c31a57671ee5c15025985529` |
| Manifest digest | `66e27364488feb3e4dc74a452d964d0240d2763e1d1dd40c94ff33c400410b49` |
| Historical parameters digest | `096a6ea137ec010d28c5b657a7225bf57c274cc15fa0e3125166b0b5dd446738` |
| Identity parameters digest | `e2c28271c01a2259859d45bc303d08fefb8e2d8692d33f408638d179f035cb11` |
| Hybrid parameters digest | `10abc1a4ab1eb24e42c4f0e3daf51cfaabc2f835ca3eab2e9e318266f6f01760` |

All runs used the committed parameters, 0.02 Da precursor and fragment tolerances,
score ≥ 0.6, ≥ 3 matched peaks, no RT gate, legacy q threshold 1.0, Numba prefilter
disabled, `spectral_entropy_noise_threshold: 0.01`, and `peak_assignment_top_n: 0`.
No threshold was selected from the outcomes.

## Historical reproduction (required first step)

The unchanged historical parameter file reproduced every committed cosine and
modified-cosine count and every per-query top-1/top-5/rank/best-score outcome:

| Arm | Exact top-1 | Exact top-5 | Calls | False top-1 |
| --- | --- | --- | --- | --- |
| Present cosine | 52/99 | 53/99 | 55 | 3 |
| Present modified cosine | 27/99 | 46/99 | 92 | 65 |
| Mixed cosine | 26/49 | 27/49 | 29 | 3 |
| Mixed modified cosine | 16/49 | 21/49 | 91 | 75 |

Compared with `measured-2026-10-22/*-outcomes.jsonl`: **zero** per-query differences
in present/called/correct-top-1/true-structure-rank/distinct-candidate-structures/
top-structure/best-score for all four arms.

## Four-method comparison under equivalent candidate eligibility

The two parameter files make eligibility explicit. `identity` candidates require a
precursor inside the 0.02 Da window; `hybrid` scores every reference. Cosine and
spectral entropy score the same unshifted peak arrays in both domains; modified
cosine can additionally align a precursor shift.

### Identity domain

| Arm | Method | Top-1 | Top-5 | Calls | Wrong top-1 | Absent calls |
| --- | --- | --- | --- | --- | --- | --- |
| Present | cosine | 52/99 | 53/99 | 55 | 3 | — |
| Present | modified cosine (control) | 52/99 | 53/99 | 55 | 3 | — |
| Present | entropy, weighted | 49/99 | 49/99 | 50 | 1 | — |
| Present | entropy, unweighted | 50/99 | 50/99 | 51 | 1 | — |
| Mixed | cosine | 26/49 | 27/49 | 29 | 3 | 2/50 |
| Mixed | modified cosine (control) | 26/49 | 27/49 | 29 | 3 | 2/50 |
| Mixed | entropy, weighted | 27/49 | 27/49 | 28 | 1 | 1/50 |
| Mixed | entropy, unweighted | 28/49 | 28/49 | 29 | 1 | 1/50 |

The modified-cosine identity control is numerically identical to cosine, as
expected: an in-window precursor difference cannot exceed the fragment tolerance,
so `matchms` uses unshifted greedy cosine.

### Hybrid domain

| Arm | Method | Top-1 | Top-5 | Calls | Wrong top-1 | Absent calls |
| --- | --- | --- | --- | --- | --- | --- |
| Present | cosine | 50/99 | 53/99 | 62 | 12 | — |
| Present | modified cosine | 27/99 | 46/99 | 92 | 65 | — |
| Present | entropy, weighted | 48/99 | 49/99 | 51 | 3 | — |
| Present | entropy, unweighted | 49/99 | 50/99 | 53 | 4 | — |
| Mixed | cosine | 25/49 | 27/49 | 45 | 20 | 16/50 |
| Mixed | modified cosine | 16/49 | 21/49 | 91 | 75 | 46/50 |
| Mixed | entropy, weighted | 26/49 | 27/49 | 35 | 9 | 8/50 |
| Mixed | entropy, unweighted | 28/49 | 28/49 | 37 | 9 | 8/50 |

Removing the precursor gate increases candidate calls and wrong top-1 results for
every method. Modified cosine's shift matching is the most permissive: in the mixed
hybrid arm it calls 91/99 eligible queries and assigns an absent truth in 46/50
removed-truth queries. That is expected analogue-search behaviour, not a validated
identification result.

## Dense-peak prevalence and the removed 2×tolerance refusal

The historical entropy module refused any spectrum whose adjacent peaks were
within `2 × ms2_tolerance` (0.04 Da at the frozen 0.02 Da tolerance). On the raw
deposited peak lists of this frozen corpus:

- 3,114/7,530 reference spectra (41.4%) had at least one adjacent peak pair at or
  below 0.04 Da; 36,353 such pairs occurred, with up to 331 in one spectrum.
- 13/100 query spectra had at least one such pair; 24 pairs occurred, up to 4 in
  one spectrum.

Refusing those records would have removed a large, non-random part of a valid
library. The replacement rule matches every peak deterministically and one-to-one
inside the inclusive tolerance without merging or rejecting the record. The count
is descriptive of the raw deposited lists; configured processing may alter it.

## Candidate-domain differences

- Identity → hybrid, cosine: present calls 55 → 62, wrong top-1 3 → 12; mixed absent
  calls 2 → 16.
- Identity → hybrid, entropy weighted: present calls 50 → 51, wrong top-1 1 → 3;
  mixed absent calls 1 → 8.
- Identity → hybrid, entropy unweighted: present calls 51 → 53, wrong top-1 1 → 4;
  mixed absent calls 1 → 8.
- Modified cosine identity → hybrid: present calls 55 → 92, wrong top-1 3 → 65;
  mixed absent calls 2 → 46.

These are descriptive differences on a diagnostic cohort; they are not calibrated
error rates for a deployment population.

## Runtime and memory

Whole-run wall time and process high-water RSS are in the two comparison JSON files.
On this macOS arm64 host, identity runs completed in roughly 13–16 s; hybrid entropy
runs took roughly 49–51 s, dominated by exhaustive all-reference entropy matching.
RSS is a whole-process high-water mark and includes earlier arms, so it is not a
per-method memory measurement. Concurrent system load makes timing descriptive only.

## Greedy versus optimal one-to-one assignment

`peak-assignment-comparison.json` compares the production `CosineGreedy` with
`CosineHungarian` on 6,466 measured-spectrum pairs sampled per query from the top
greedy references, all truth-key references and a deterministic random reference
sample. Results:

- 2/6,466 pairs had any score difference; maximum Δ = 0.00524, median Δ = 0.
- 2/6,466 pairs had a matched-peak-count difference (one peak each).
- 4/100 queries changed top-1 acquisition record within the sampled candidates.
- **0/100 queries changed top-1 chemical structure** (all top-1 changes were
  different acquisitions of the same full InChIKey).
- Greedy took 0.092 s and Hungarian 0.160 s for the 6,466 pairs (1.74×).

The sample is bounded, not a full-library optimal reranking. Given the negligible
score difference and zero structural ranking changes, adding Hungarian assignment to
the production path is not justified; greedy remains the production scorer.

## Files

- `scoring-identity-comparison.json` — per-query outcomes, pairwise top-1 agreement,
  score and matched-peak distributions, runtime/RSS, method counts.
- `scoring-hybrid-comparison.json` — the same for the hybrid domain.
- `peak-assignment-comparison.json` — greedy/optimal pair ledger and limitations.
- `parameters-scoring-identity.json`, `parameters-scoring-hybrid.json` — frozen
  method definitions and digests above.

## Applicable audit constraints (#97, #124, #125)

- **Denominators (#97).** Top-1/top-5 denominators are eligible truth-present
  queries (99 present; 49 present in the mixed arms). Absent-call denominators
  are eligible truth-absent queries (50). Candidate calls are qualified target
  calls/rows, not independent structural discoveries. Every rate in the JSON
  retains its numerator and denominator; no percentage is reported without them.
- **Comparisons (#97).** Within one parameter file, corpus, manifest,
  preprocessing, tolerances, score/peak gates, seed and legacy q threshold are
  fixed; only the method definition changes. The identity-versus-hybrid contrast
  changes two prespecified things (method and candidate domain) and is reported
  as a separate domain comparison, not attributed to one cause. No threshold was
  optimized on these outcomes.
- **Polarity/adduct/charge (#124).** This comparison reuses the frozen
  positive-mode `[M+H]+` MassBank diagnostic selection; it does not use the
  legacy VF-NPL rewriter and does not substitute positive/+1 for source values.
  Original record metadata is retained in the manifest and reference ledgers.
  Negative-mode, multiply charged and missing-field corpora are **not**
  evaluated here.
- **Truth (#125).** Truth is the depositor's standard-compound label, not an
  independently adjudicated identity ledger. No confirmatory accuracy claim is
  made; a rights-cleared, independently reviewed corpus remains a separate
  prerequisite.

## Limitations

This is a small, deposited-label diagnostic cohort with Athens queries and Eawag
references. It does not establish chemical identity, acquisition independence,
deployment performance or calibrated FDR. Thresholds are not interchangeable across
scoring algorithms; the 0.6/3 gates were frozen for historical comparability, not
optimized for entropy. Entropy's top-1 counts are therefore descriptive, not a
tuned performance claim. The hybrid domain deliberately changes the question from
identity search to all-reference spectral ranking, and its higher false-call burden
must be read in that context.
