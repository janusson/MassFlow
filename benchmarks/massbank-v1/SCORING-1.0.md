# 1.0 scoring comparison on the frozen MassBank diagnostic cohort

**Status:** diagnostic comparison, not identification validation and not empirical
FDR calibration. The corpus, manifest, selection and preprocessing are the frozen
`massbank-v1` diagnostic cohort described in [README.md](README.md). Deposited
standard-compound labels are not independently authenticated; raw centroiding and
acquisition independence are not established.

**Final clean reproduction code head:** `0b20f334558a1f1b88aa7baa9a195222348f1e58`.
Both frozen parameter sets were rerun on that clean tree and reproduced the previous
head `7a0fc7f` exactly: all 16 method-arm result files and all 9,811 candidate rows
had zero score and zero outcome differences. Timing, RSS and result-file hashes in the
JSON ledgers refer to the `0b20f33` rerun.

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
cosine can additionally align a precursor shift. Top-10 and mean reciprocal rank
(MRR) use the same eligible truth-present denominators (99 present; 49 present in
the mixed arms); a missing truth rank contributes 0 to MRR. Full precision
numerator/denominator fields are in `scoring-1.0-analysis.json`.

### Identity domain

| Arm | Method | Top-1 | Top-5 | Top-10 | MRR | Calls | Wrong top-1 | Absent calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Present | cosine | 52/99 | 53/99 | 53/99 | 0.5303 | 55 | 3 | — |
| Present | modified cosine (control) | 52/99 | 53/99 | 53/99 | 0.5303 | 55 | 3 | — |
| Present | entropy, weighted | 49/99 | 49/99 | 49/99 | 0.4949 | 50 | 1 | — |
| Present | entropy, unweighted | 50/99 | 50/99 | 50/99 | 0.5051 | 51 | 1 | — |
| Mixed | cosine | 26/49 | 27/49 | 27/49 | 0.5408 | 29 | 3 | 2/50 |
| Mixed | modified cosine (control) | 26/49 | 27/49 | 27/49 | 0.5408 | 29 | 3 | 2/50 |
| Mixed | entropy, weighted | 27/49 | 27/49 | 27/49 | 0.5510 | 28 | 1 | 1/50 |
| Mixed | entropy, unweighted | 28/49 | 28/49 | 28/49 | 0.5714 | 29 | 1 | 1/50 |

The modified-cosine identity control is numerically identical to cosine, as
expected: an in-window precursor difference cannot exceed the fragment tolerance,
so `matchms` uses unshifted greedy cosine.

### Hybrid domain

| Arm | Method | Top-1 | Top-5 | Top-10 | MRR | Calls | Wrong top-1 | Absent calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Present | cosine | 50/99 | 53/99 | 53/99 | 0.5185 | 62 | 12 | — |
| Present | modified cosine | 27/99 | 46/99 | 49/99 | 0.3556 | 92 | 65 | — |
| Present | entropy, weighted | 48/99 | 49/99 | 49/99 | 0.4899 | 51 | 3 | — |
| Present | entropy, unweighted | 49/99 | 50/99 | 50/99 | 0.4983 | 53 | 4 | — |
| Mixed | cosine | 25/49 | 27/49 | 27/49 | 0.5306 | 45 | 20 | 16/50 |
| Mixed | modified cosine | 16/49 | 21/49 | 23/49 | 0.3827 | 91 | 75 | 46/50 |
| Mixed | entropy, weighted | 26/49 | 27/49 | 27/49 | 0.5408 | 35 | 9 | 8/50 |
| Mixed | entropy, unweighted | 28/49 | 28/49 | 28/49 | 0.5714 | 37 | 9 | 8/50 |

Removing the precursor gate increases candidate calls and wrong top-1 results for
every method. Modified cosine's shift matching is the most permissive: in the mixed
hybrid arm it calls 91/99 eligible queries and assigns an absent truth in 46/50
removed-truth queries. That is expected analogue-search behaviour, not a validated
identification result.

## Candidate pools and ranking levels

The frozen corpus contains one declared positive `[M+H]+` ion per record and no
independent ion-species truth label, so ion-level ranking is not separately scored.
Spectrum/acquisition-record ranking scores each reference record; compound ranking
collapses records to the maximum score per full InChIKey; connectivity ranking uses
the first InChIKey block. Candidate rows are qualified target rows passing the
frozen score/peak gates.

| Domain / arm | Method | Target candidate rows | Mean distinct structures per called query | Connectivity top-1/5/10 | Acquisition record top-1/5/10 |
| --- | --- | --- | --- | --- | --- |
| Identity present | cosine | 247 | 1.02 | 52/53/53 | 52/53/53 |
| Identity present | modified cosine | 247 | 1.02 | 52/53/53 | 52/53/53 |
| Identity present | entropy weighted | 238 | 1.00 | 49/49/49 | 49/49/49 |
| Identity present | entropy unweighted | 221 | 1.00 | 50/50/50 | 50/50/50 |
| Identity mixed | cosine | 108 | 1.03 | 26/27/27 | 26/27/27 |
| Identity mixed | modified cosine | 108 | 1.03 | 26/27/27 | 26/27/27 |
| Identity mixed | entropy weighted | 96 | 1.00 | 27/27/27 | 27/27/27 |
| Identity mixed | entropy unweighted | 94 | 1.00 | 28/28/28 | 28/28/28 |
| Hybrid present | cosine | 560 | 2.61 | 50/53/53 | 50/53/53 |
| Hybrid present | modified cosine | 3,490 | 16.90 | 27/46/49 | 27/43/47 |
| Hybrid present | entropy weighted | 345 | 1.41 | 48/49/49 | 48/49/49 |
| Hybrid present | entropy unweighted | 324 | 1.45 | 49/50/50 | 49/50/50 |
| Hybrid mixed | cosine | 391 | 2.82 | 25/27/27 | 25/27/27 |
| Hybrid mixed | modified cosine | 2,961 | 15.26 | 16/21/23 | 16/21/21 |
| Hybrid mixed | entropy weighted | 193 | 1.37 | 26/27/27 | 26/27/27 |
| Hybrid mixed | entropy unweighted | 186 | 1.41 | 28/28/28 | 28/28/28 |

Compound, connectivity and acquisition-record top-1 agree everywhere. Compound and
connectivity top-5/top-10 also agree everywhere; acquisition-record top-5/top-10 is
lower for hybrid modified cosine (present 43/47 versus compound 46/49; mixed 21/21
versus 23/23) because multiple acquisitions of the same wrong structure occupy
record-level slots that compound-level collapse avoids. Hybrid modified cosine also
fills its candidate pool with many more distinct structures per called query than
the other methods (15.3–16.9 versus 1.4–2.8).

## Acquisition strata

The frozen corpus has no instrument or polarity contrast: every record is positive
`LC-ESI-QTOF` `[M+H]+`. Collision energy and raw query peak count (before processing)
are the available strata. Strata are descriptive and were not used to select
thresholds. Raw peak count includes processing-rejected queries in the frozen
eligible-present denominator; the 8 minimum-peak drops sit in the 1–9 peak bin.

### Identity, present arm: top-1/N (MRR) by collision-energy group

| Method | Fixed ≤20 eV | Fixed ≥40 eV | Ramp |
| --- | --- | --- | --- |
| cosine | 24/65 (0.377) | 0/4 (0.000) | 28/30 (0.933) |
| modified cosine (control) | 24/65 (0.377) | 0/4 (0.000) | 28/30 (0.933) |
| entropy weighted | 20/65 (0.308) | 1/4 (0.250) | 28/30 (0.933) |
| entropy unweighted | 22/65 (0.338) | 0/4 (0.000) | 28/30 (0.933) |

### Identity, present arm: top-1/N (MRR) by raw peak-count bin

| Method | 1–9 peaks | 10–19 peaks | ≥20 peaks |
| --- | --- | --- | --- |
| cosine | 16/59 (0.271) | 20/23 (0.891) | 16/17 (0.941) |
| modified cosine (control) | 16/59 (0.271) | 20/23 (0.891) | 16/17 (0.941) |
| entropy weighted | 14/59 (0.237) | 19/23 (0.826) | 16/17 (0.941) |
| entropy unweighted | 13/59 (0.220) | 21/23 (0.913) | 16/17 (0.941) |

Hybrid modified cosine degrades most strongly on fixed ≤20 eV present queries
(8/65 top-1 versus cosine 24/65 and entropy weighted 20/65) and on absent-truth
calls in the hybrid mixed arm: fixed ≤20 eV 27/30, fixed ≥40 eV 3/3, ramp 16/17,
versus cosine 4/30, 2/3, 10/17 and entropy weighted 1/30, 0/3, 7/17. Per-stratum
present top-5/top-10/MRR and absent calls for every method, domain and arm are in
`scoring-1.0-analysis.json`.

## Ranking disagreements

Across the identity present arm, cosine and either entropy scorer have one
both-called query with a different top-1 structure (`query_0054`; entropy correct,
cosine ranks truth second). Cosine and modified cosine are identical in the
identity domain. In the hybrid present arm, cosine and modified cosine have 29
both-called different top-1 structures (23 cosine-correct, 0 modified-correct, 6
neither); modified cosine versus entropy unweighted has 24 (0 modified-correct, 23
entropy-correct, 1 neither). In the hybrid mixed arm, cosine versus modified
cosine has 18 different top-1 structures (9 cosine-correct, 0 modified-correct, 9
neither, 7 with absent truth); modified cosine versus entropy unweighted has 16 (0
modified-correct, 12 entropy-correct, 4 neither, 3 with absent truth). Complete
pairwise counts and example records are in `scoring-1.0-analysis.json`.

Representative cases (deposited labels; not independently authenticated):

- **`query_0054` (identity, present; deposited truth Mycophenolic acid,
  `HPNSFSBZBAHARI-RUDMXATFSA-N`, 10 eV).** Cosine ranks Enoxacin
  (`IDYZIJYBMGIQMJ-UHFFFAOYSA-N`, 0.862, 4 matched peaks) first and the truth
  second (0.673, 5 matched peaks). Weighted entropy ranks the truth first (0.806,
  4 matched peaks); unweighted entropy also ranks the truth first (0.767).
  Both precursors are near 321.13 Da (Enoxacin 321.1357, Mycophenolic acid
  321.1333), so identity eligibility admits both. Cosine's intensity product
  favours the four-peak overlap with an unrelated fluoroquinolone; entropy
  favours the five-peak standard overlap. The case shows a similarity-rank
  disagreement inside the precursor window, not a confirmed identity.
- **`query_0001` / `query_0002` (hybrid, present; deposited truths
  Imidacloprid-guanidine and Normianserin).** Cosine ranks both truths first
  (0.9639 and 0.999635, 3 matched peaks). Hybrid modified cosine ranks
  Acetamiprid (223.0745, 0.9642) above the 211.0745 truth for `query_0001`, and
  unrelated piperazines with precursors 231.1104 and 197.084 (0.99966) above the
  251.1543 truth for `query_0002`. The margins are ~3e-4 and ~3e-5. Precursor-shift
  matching aligns fragment patterns from different precursor ions, illustrating
  analogue-search permissiveness; it does not establish analogue or chemical
  identity.
- **`query_0000` (hybrid, present; deposited truth Cetirizine).** Weighted entropy
  ranks Cetirizine first (0.726); unweighted entropy and cosine rank
  1-[(4-chlorophenyl)phenylmethyl]piperazine first (0.788 and 0.906), with
  Cetirizine third for cosine. The candidates share piperazine-like fragment
  patterns and span precursors 287–389 Da. Entropy weighting changes which shared
  fragment distribution is emphasised; the disagreement is among structural
  analogues in a hybrid all-reference search.
- **`query_0004` (hybrid, mixed; truth connectivity deliberately removed).** All
  methods make an incorrect call by construction. Cosine calls Iminostilbene
  (0.9137, precursor 194.0964), modified cosine calls
  N-(2,4-dimethylphenyl)formamide (0.9314, precursor 150.0913), and both entropy
  weights call Iminostilbene (0.7444 unweighted, 0.6707 weighted). The example
  shows absent-truth false calls and method disagreement, not retrieval of the
  removed compound.

## Reference implementation cross-check

`scripts/compare_entropy_reference.py` compares the implementation against the
authoritative reference software `ms_entropy==1.6.2` (Yuanyue Li; PyPI sdist
SHA-256
`e8848a08c1cc54836db9c562de33d1838cf4a7959dda96ea37fd101519a2aafb`) on 200
deterministic sparse synthetic pairs (within-spectrum spacing > 2 × tolerance,
where the reference default centroiding is a no-op), tolerance 0.02 Da and noise
threshold 0.01. Maximum absolute differences were 4.65e-08 (weighted) and 4.99e-08
(unweighted), consistent with the reference's float32 arithmetic; the acceptance
bound was 1e-6. A dense-peak example (peaks 100.00/100.03 Da in one spectrum)
gives 0.97156155 from the reference default and 0.84776538 from MassFlow
(difference 0.12380): the reference implicitly centroids peaks within
2 × tolerance during cleaning, while MassFlow retains the submitted peak list and
applies the same deterministic one-to-one matcher directly. The equations and
matching rule are shared; the difference is the stated implicit preprocessing.
The full result is in `entropy-reference-crosscheck.json`.

Run:

```bash
uv venv /tmp/ms-entropy-1.6.2 --python 3.13
uv pip install --python /tmp/ms-entropy-1.6.2/bin/python ms_entropy==1.6.2 numpy==2.2.6
PYTHONPATH=src /tmp/ms-entropy-1.6.2/bin/python scripts/compare_entropy_reference.py
```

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
On this macOS arm64 host, identity runs completed in roughly 11–13 s; hybrid runs
took roughly 22–24 s for cosine, 26–28 s for modified cosine and 38–42 s for
entropy, dominated by exhaustive all-reference entropy matching. RSS is a
whole-process high-water mark and includes earlier arms, so it is not a per-method
memory measurement (identity arms ~756–778 MB; hybrid process high-water
~1,044 MB after the modified-cosine/entropy arms). Concurrent system load makes
timing descriptive only.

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
- Greedy took 0.092 s and Hungarian 0.160 s for the 6,466 pairs (1.74×) in the
  committed ledger; a rerun on clean head `0b20f33` reproduced the same counts
  and deltas with 0.0775 s vs 0.1348 s (1.74×).

The sample is bounded, not a full-library optimal reranking. Given the negligible
score difference and zero structural ranking changes, adding Hungarian assignment to
the production path is not justified; greedy remains the production scorer.

## Files

- `scoring-identity-comparison.json` — per-query outcomes, pairwise top-1 agreement,
  score and matched-peak distributions, runtime/RSS, method counts.
- `scoring-hybrid-comparison.json` — the same for the hybrid domain.
- `scoring-1.0-analysis.json` — top-10/MRR, spectrum/connectivity/compound endpoints,
  candidate pools, acquisition strata, disagreement counts and example records.
- `entropy-reference-crosscheck.json` — versioned `ms_entropy` 1.6.2 comparison.
- `peak-assignment-comparison.json` — greedy/optimal pair ledger and limitations.
- `parameters-scoring-identity.json`, `parameters-scoring-hybrid.json` — frozen
  method definitions and digests above.

## Reproduction

```bash
uv run python -m scripts.validation_benchmark.runner run \
  --cache "$HOME/.cache/massflow-validation" \
  --output "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-identity-repro" \
  --manifest benchmarks/massbank-v1/manifest.json \
  --manifest-sha256 66e27364488feb3e4dc74a452d964d0240d2763e1d1dd40c94ff33c400410b49 \
  --parameters benchmarks/massbank-v1/parameters-scoring-identity.json \
  --parameters-sha256 e2c28271c01a2259859d45bc303d08fefb8e2d8692d33f408638d179f035cb11

uv run python -m scripts.validation_benchmark.runner run \
  --cache "$HOME/.cache/massflow-validation" \
  --output "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-hybrid-repro" \
  --manifest benchmarks/massbank-v1/manifest.json \
  --manifest-sha256 66e27364488feb3e4dc74a452d964d0240d2763e1d1dd40c94ff33c400410b49 \
  --parameters benchmarks/massbank-v1/parameters-scoring-hybrid.json \
  --parameters-sha256 10abc1a4ab1eb24e42c4f0e3daf51cfaabc2f835ca3eab2e9e318266f6f01760

uv run python -m scripts.validation_benchmark.compare_methods \
  --run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-identity-repro" \
  --output /tmp/scoring-identity-repro.json
uv run python -m scripts.validation_benchmark.scoring_1_0_summary \
  --identity-run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-identity-repro" \
  --hybrid-run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-hybrid-repro" \
  --output /tmp/scoring-1.0-analysis-repro.json
```

## Applicable audit constraints (#97, #124, #125)

- **Denominators (#97).** Top-1/top-5/top-10 and MRR denominators are eligible
  truth-present queries (99 present; 49 present in the mixed arms). Absent-call
  denominators are eligible truth-absent queries (50). Candidate calls are
  qualified target calls/rows, not independent structural discoveries. Every rate
  in the JSON retains its numerator and denominator; no percentage is reported
  without them.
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
must be read in that context. Stratified counts are small in several groups (for
example 4 fixed ≥40 eV present queries), so those strata are descriptive only.
