# Owner-review scientific validation protocol (2026-12-17)

**Status:** proposed protocol for owner review. No new download, experiment,
benchmark run, or validation claim is authorized by this document. It extends
the existing [validation program](program/README.md) and the frozen
[MassBank diagnostic](https://github.com/janusson/MassFlow/tree/main/benchmarks/massbank-v1)
without tuning
algorithms against the frozen qualification corpus.

**Baseline under test:** merged consolidated MassFlow baseline
`cd1bbc81cfedfcd39a4da714faf499f6c8004303` (package `0.1.0a1`, default `modified_cosine` with `hybrid`
eligibility when `search_domain` is omitted, opt-in weighted/unweighted
`spectral_entropy`). The owner-approved scope remains bounded library retrieval;
no compound-identification accuracy or calibrated FDR claim is inherited from
existing tests or retrospective results.

## 1. Five questions that must not be conflated

| Layer | Question | Permitted evidence | Not implied |
| --- | --- | --- | --- |
| L1 Numerical correctness | Does each scorer/operator compute its stated equations and boundary behavior on fixed inputs? | Hand-computed values, independent reference implementations (e.g. `ms_entropy 1.6.2`, matchms 0.33.1), golden arithmetic tests | Real-world spectra performance |
| L2 Spectral-similarity performance | How do compatible scorers rank matched vs perturbed/related spectrum pairs under declared preprocessing? | Fixed pair panel with known labels/perturbations and independent implementation comparisons | Library-wide retrieval or identification accuracy |
| L3 Library retrieval performance | Given a frozen library and known queries, are true structures retrieved/ranked and are absent truths rejected? | Frozen closed-set/open-set corpora, independent label ledger, retrieval coverage/top-k/precision/recall/false-call rates | Confirmed structure or calibrated FDR |
| L4 Compound-identification accuracy | Does an accepted call identify the correct structure (including isomers) under the intended domain? | Independently adjudicated authentic standards/orthogonal evidence, prospective blinded test, leakage audit, uncertainty | A score or q threshold alone |
| L5 Confidence/FDR calibration | Does the reported acceptance procedure achieve its nominal error behavior across independent batches? | Prespecified present/absent mixture design, independent batches, observed FDP vs q, exchangeability diagnostics, group bootstrap | Validation of arbitrary future libraries or universal FDR control |

The existing frozen MassBank diagnostic is **L3 retrospective diagnostic only**:
it uses deposited standard-compound labels, does not independently authenticate
identity or raw lineage, has limited contributor/instrument/adduct coverage,
and yields 0–1 surviving decoy competitions in its arms. It must remain reported
as such (`benchmarks/massbank-v1/SCORING-1.0.md`).

## 2. Smallest scientifically defensible experiment first (Stage 1)

**Proposed pilot (`MVB-1` as specified in [program §8](program/README.md#8-smallest-useful-benchmark-mvb-1)).**
Execute only after owner approval and rights/identity review. This is the
smallest experiment that separates retrieval from false-call behavior without
requiring a confirmatory calibration claim.

### 2.1 Data and truth

- Freeze a versioned public experimental source; preferred primary source is
  MassBank-data release `2026.03`, commit
  `705afb7bccc3b2c42410a744eef73674716a60ef`, archive SHA-256
  `cb30a4aab9d06dc5978c08e73397106a104955f1c31a57671ee5c15025985529`, plus
  record-level CC0/CC BY rights and attribution.
- Inventory **before selection**: measured experimental positive ESI MS2,
  `[M+H]+`, `CONFIDENCE standard compound`, full InChIKey, finite positive
  precursor, declared polarity/adduct/charge, verified centroided representation
  (or validated documented centroiding lineage), interpretable collision-energy
  and instrument fields. Keep excluded records and reasons.
- Target **20 development + 100 test structures from 120 distinct connectivity
  groups**, one prespecified query acquisition per test structure, each with a
  traceable independent reference acquisition (different laboratory/instrument
  preferred). Truth is a depositor assertion until an independent label ledger
  adjudicates it; record missing authentic-standard/orthogonal confirmation.
  If the inventory cannot supply the panel, publish the shortfall and amend the
  protocol; never substitute synthetic spectra or relax undocumented
  independence.
- Freeze split, selection hashes, source assets, licenses, duplicate/leakage
  ledger, identity policy, query/R library files and evaluator-only truth table
  according to the existing [manifest contract](program/manifest-contract.md).

### 2.2 Leakage and independence controls

- Split by connectivity group before scoring; no connectivity group, salt/
  tautomer variant, or acquisition component may cross development/test.
- Remove all query acquisition groups, mirrored exports and unresolved
  cross-set duplicates from the reference library; audit exact peak hashes and
  near-duplicate screening (precursor within 5 ppm, direct cosine ≥0.99 at
  0.005 Da, ≥90% peaks matched in both spectra) as a screening rule, retaining
  flagged queries in a sensitivity cohort with explicit exclusions.
- Keep the entire eligible background library (do not construct a toy library
  containing only correct answers), record library size/multiplicity and the
  actual frozen file hashes.
- Query files carry no answer-bearing chemical labels; references retain their
  legitimate library metadata.

### 2.3 Minimal runs and endpoints

Four primary search runs on the same frozen queries: `cosine` and
`modified_cosine`, each against truth-present library L0 and truth-removed
library L50 (connectivity groups removed for 50 test structures). Use the
frozen production configuration (`ms1_tolerance=0.02 Da`,
`ms2_tolerance=0.02 Da`, `min_score=0.6`, `min_matched_peaks=3`,
`rt_tolerance=null`, full scoring/no Numba prefilter, `filter_by_mz=false`,
explicit `algorithm` and `search_domain` recorded; entropy as a separate
opt-in exploratory arm only if owner requests). Include a collection pass with
`fdr_threshold=1.0` to retain pre-q candidates and a separate deployment-policy
pass; never reuse test outcomes to tune gates.

Primary pilot endpoints (with explicit denominators and raw counts):

- closed-set end-to-end top-1/top-5 exact full-key and connectivity retrieval
  (distinct structures collapsed by maximum score, deterministic tie rules);
- retrieval coverage and candidate-call coverage;
- open-set absent-truth false-call rate and searched-abstention rate on L50,
  with processing failures reported separately;
- stage-loss decomposition (ingestion/processing, chemistry/metadata,
  precursor candidacy, scoring, gates, ranking, q filter);
- per-query outcomes, all failures and negative results saved.

This pilot is **retrospective retrieval evidence** (L3). It cannot by itself
validate identification accuracy (L4) or FDR calibration (L5); its role is to
expose gross retrieval/leakage/gate failures and to calibrate the design of the
confirmatory study. No p/q value from this pilot is promoted to calibrated.

## 3. Comprehensive validation study (Stage 2+, requires separate approval)

Only after Stage 1 results are reviewed and a new dated protocol is frozen:

1. **Independent reference panel and adjudication (L4).** Acquire or obtain
   rights-cleared independent standards/acquisitions under a prespecified
   design. Record lot/standard identity, orthogonal evidence, disputed-label
   adjudication and best/worst-case label-sensitivity bounds. Include negative
   controls, blanks and known matrices. Do not use synthetic spectra as
   experimental truth.
2. **Acquisition variability and transfer.** Prespecify strata by instrument
   model/analyzer, ionization, inlet, laboratory, column/method, CE value/unit,
   polarity, adduct/charge, precursor mass, peak count and structural class.
   Run a 2×2 tolerance sensitivity grid chosen on development data
   (`ms1` {0.01,0.02} Da × `ms2` {0.01,0.02} Da) and separate preprocessing
   perturbations (noise removal, top-N, ppm/Da shifts, missing fragments,
   blanks/background, synthetic chimeras as stress controls). Report strata with
   counts/uncertainty; empty strata remain unsupported. Confirm unexpected
   effects only with independent experimental acquisitions; never convert NCE
   to eV or compare raw CE numbers across instruments.
3. **Precursor, adduct and charge handling.** Primary cohort stays a declared
   adduct/polarity domain (`[M+H]+` positive first); expand to negative and
   multiply charged adducts only with prespecified eligibility and instrument
   qualification. Report search-window loss, metadata rejection and 5 ppm
   chemical-consistency rejection separately; a passing 5 ppm check is not
   identity evidence.
4. **Isomer discrimination.** Build a prespecified isomer/isobar panel with
   authentic standards and chromatographic/ion-mobility evidence where
   available. Report full-key vs connectivity ranking separately, ties as
   ambiguity, and withhold isomer claims when the method cannot exclude
   alternatives. Do not break score ties by choosing the answer.
5. **Decoy construction and exchangeability.** Keep the production
   target-derived jitter/permutation decoy as the object under test. Characterize
   score distributions of known incorrect targets and decoys (pre/post gates,
   empty-null frequency, peak count, entropy, precursor eligibility). Compare a
   fully reproduced published decoy method only as a separately named research
   arm; do not borrow its calibration. Do not tune jitter, gates or batch size
   on test outcomes.
6. **Confidence calibration (L5).** Freeze acquisition-balanced batches with
   prespecified present/absent fractions (e.g. 0, 0.25, 0.50, 0.75, 1 as stress
   scenarios, not prevalence estimates). Preserve per-file families and
   report query-level vs row-level discovery error separately. Evaluate fixed
   q thresholds (including deployment threshold) against observed FDP with
   counts, zero-call points, empty-null frequency and calibration curves.
   Report group-level bootstrap sensitivity (connectivity groups, 2,000
   replicates, fixed seed, resampled selection/thresholds as well as rows).
   Predeclare the primary operating point, allowable error and minimum useful
   retrieval/calls; state inconclusive when precision is insufficient. One
   retrospective batch is not confirmation.
7. **Out-of-distribution and operational evidence.** Separate retrospective
   library retrieval, prospective blinded standards/matrices, blanks/spikes,
   extraction/coelution/ion-suppression and retention-time behavior. Any
   deployment claim must match the actual sample type, instrument class,
   polarity/adduct, library rights and uncertainty.

## 4. Uncertainty, governance and stopping rules

- Report numerator and denominator beside every rate; null plus counts when the
  denominator is zero. Use Wilson/exact-binomial intervals only under an
  explicitly justified fixed-rule independent sampling model; use group-level
  resampling for q-based selection and repeated acquisitions. State that
  observed FDP on one fixed batch describes that batch, not future batches.
- Freeze the exact code commit, lockfile, environment, config, source assets,
  manifest, queries/library, seeds, commands, logs and artifact hashes; retain
  all failed/excluded records. Any code or criteria change after scoring creates
  a new protocol version and a new independent set; the old result remains.
- No tuning against the frozen qualification corpus; no large download,
  additional acquisition, paid resource or high-cost experiment without owner
  approval. Stop at the smallest stage that answers the question established
  by the evidence; negative/inconclusive results are valid outputs.

## 5. Immediate next step for owner review

Approve or amend Stage 1 (`MVB-1`) and nominate who adjudicates rights,
independence and deposited labels. After approval, freeze the inventory and
manifest before any MassFlow scoring; do not start Stage 2 or a calibrated-FDR
claim from the existing MassBank diagnostic.
