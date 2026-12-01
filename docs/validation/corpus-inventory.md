# Reference-standard corpus inventory (planning record)

Status: **preliminary inventory and procedure for issue #125**. This is not a frozen
corpus, not an adjudicated identity ledger, and not evidence of identification
accuracy or calibrated FDR. No retrieval, accuracy or FDR run was performed.

- Scanner: `scripts/validation_benchmark/corpus_inventory.py`
- Generated outputs: `benchmarks/corpus-inventory-2021.12/`
- Base contract: `docs/validation/program/record.schema.json` (v1)
- Reuses: `docs/validation/program/manifest-contract.md`, `docs/validation/program/datasets.md`,
  `docs/validation/program/issue-backlog.md` (V02), `benchmarks/massbank-v1/`,
  `scripts/validation_benchmark/dataset.py` (`_parse`, `peak_hash`)

## 1. What data is actually available

| Asset | State | Evidence |
| --- | --- | --- |
| MassBank-data checkout at `assets/spectral-libraries/massbank-data` | Present, clean, release **2021.12**, commit `a85e793f7b5ab45583c4d24d8913a44b084db26e` | `git describe --tags` → `2021.12`; `git status --short` empty |
| Record files in that checkout | **90,022** `.txt` records; Athens_Univ 5,633; Eawag 11,487 | `find -name '*.txt' | wc -l` |
| Committed `benchmarks/massbank-v1/manifest.json` | Describes MassBank **2026.03**, commit `705afb7bccc3b2c42410a744eef73674716a60ef`, tarball SHA-256 `cb30a4aa…85529`, 139,240 archive records | Manifest `source` block and `inventory_counts` |
| The 2026.03 bytes themselves | **Not present locally**; only the 2021.12 clone exists | Filesystem search found no 2026.03 tree |
| MoNA / VF-NPL source files | **Not present locally**; no matching local file was found | Filesystem search |
| Local MSP snapshots (`MASSBANK.msp`, `MONA.msp`, `HMDB.msp`, `GNPS-NIST14-MATCHES.msp`) | Present under `MassFlow_Data/libraries`; unversioned, no per-record licence, repository-asserted annotations | Not used as truth; usable only for future mirror screening |

Consequence: the committed `massbank-v1` manifest and the local clone are **different
releases**. Records from 2021.12 must not be mixed with, or used to substantiate,
2026.03 results. This inventory is therefore a procedure plus a preliminary panel
over genuinely present bytes, not a reconstruction of the diagnostic cohort.

## 2. What was scanned

Two laboratory strata already used by the diagnostic protocol, chosen so a future
2026.03 scan can be compared like-for-like:

- `Athens_Univ`: 5,633 records
- `Eawag`: 11,487 records
- total: **17,120** records, all declared `MS_TYPE MS2`

No other stratum was scanned, and no record outside these directories entered the
ledger.

## 3. Ledger format

The v1 record schema covers accession/source, structure, measurement, lineage,
rights, spectral content and selection. It was sufficient for all but eight items,
which are proposed as an **additive v1.1 extension** rather than a new format:

| Location | Field | Why v1 is insufficient |
| --- | --- | --- |
| `chemical_identity` | `compound_name` | v1 stores no display name, which is needed for alias/name-conflict review |
| `chemical_identity` | `structure_source` | v1 does not record which source fields support the structure claim |
| `source` | `release_version`, `release_commit`, `source_date`, `source_file_sha256` | v1 has `asset_id` only; per-record provenance needs the release and per-file hash |
| `measurement` | `retention_time_original` | v1 keeps seconds but loses the original text and unit |
| `spectral_content` | `splash` | Independent duplicate signal; not derivable from the peak hash |
| `selection.split` | value `"unassigned"` | v1 has no pre-split state, so a pre-split inventory cannot be represented |

Everything else is emitted strictly in v1 shape. A sidecar alternative
(`names.jsonl`, `sources.jsonl`, `splashes.jsonl`) is possible if strict v1
conformance is required; the single-row extension is preferable for auditability.
The extension is **proposed only** and is not yet adopted by the contract.

Interpretation rules recorded in the ledger, not inferred from scores:

- `truth_tier` is `repository_asserted` for `COMMENT: CONFIDENCE standard compound`
  with a well-formed InChIKey, otherwise `unknown`. Nothing is marked
  `verified_standard`; no certificate, standard lot or orthogonal confirmation was
  inspected.
- `standardization_policy_id` is `none-as-deposited-v1`: no salt/stereo/isotope
  standardization was performed, so `standardized_inchikey` is null.
- Raw and normalized peak values are float64; missing CE/RT/adduct/charge are null,
  never zero. A known zero CE would remain distinct from a missing CE.
- CE text is parsed only when a scalar and a unit are both present. `15 (nominal)`
  is recorded as unit `unknown`; `30 % (nominal)` as `percent`; `Ramp 20-30 eV` as
  `eV` with a null scalar. No unit is guessed.
- Licences: `CC0`/`CC BY` are marked `allowed`; other identifiers `restricted`;
  absent identifiers `unresolved`. This is a conservative policy, not a legal
  conclusion, and CC BY-SA is not cleared.

## 4. Reproduce

```bash
uv run python scripts/validation_benchmark/corpus_inventory.py \
  --massbank-root /Users/ericjanusson/Projects/MassFlow/assets/spectral-libraries/massbank-data \
  --release 2021.12 \
  --release-commit a85e793f7b5ab45583c4d24d8913a44b084db26e \
  --lab Athens_Univ --lab Eawag \
  --out benchmarks/corpus-inventory-2021.12 \
  --sample-size 80
```

- Environment: Python 3.13, repository lockfile via `uv run`.
- Runtime on the machine used: about 12 s for 17,120 records.
- Determinism: record order is file-sorted; groups and samples are ordered by
  SHA-256 of the record UID; no randomness and no score-dependent choice.
- Output: full `records.jsonl` (about 40 MB, git-ignored), `records.sample.jsonl`
  (80 rows), `duplicates.exact.jsonl`, `duplicates.splash.jsonl`,
  `collisions.low_information.jsonl`, `aliases.jsonl`,
  `acquisitions.repeated.jsonl`, `leakage.json`, `summary.json`.
- `summary.json` records the scanner SHA-256, inputs, policy IDs and non-claims.

Duplicate claims are gated at **3 peaks**, the default
`SimilarityConfig.min_matched_peaks`; below that an exact hash collides trivially.
One-peak and two-peak collisions are reported separately and are never called
duplicates.

## 5. Preliminary counts (17,120 records, 2021.12)

| Category | Count |
| --- | ---: |
| Eligible | 12,895 |
| Challenge (needs adjudication) | 1,748 |
| Excluded | 2,477 |
| Athens_Univ eligible / challenge / excluded | 3,806 / 970 / 857 |
| Eawag eligible / challenge / excluded | 9,089 / 778 / 1,620 |
| Positive / negative polarity | 12,910 / 4,210 |
| `CC BY` / `CC BY-SA` | 15,300 / 1,820 |
| CE unit `eV` / `percent` / `unknown` / `other` | 5,630 / 6,950 / 4,537 / 3 |
| CE given as a range (`Ramp a-b eV`) | 626 |
| Declared standard-compound assertion / unknown | 17,007 / 113 |
| Distinct connectivity keys | 1,367 |
| Connectivities with ≥ 2 acquisition groups | 1,307 |
| Connectivities present in both laboratories | 440 |

Disposition rules are explicit in the scanner and summarised here:

- **Excluded** (2,477): fewer than 3 peaks (2,477). These are measurement/utility
  failures, not rights failures.
- **Challenge** (1,748): licence not cleared (1,681 net) or no standard-compound
  assertion (67 net). Both need human adjudication, not silent inclusion.
- **Eligible** (12,895): MS2, positive finite precursor, full InChIKey, parsed
  adduct/charge consistent with polarity, ≥3 peaks, no in-silico marker, and a
  cleared licence.

Reason counts overlap across dispositions (for example a record can be excluded
*and* carry a CE-range note); per-row reasons are in the ledger.

## 6. Duplicates, aliases, repeated acquisitions, mirrors

| Signal | Result |
| --- | --- |
| Exact informative peak-hash duplicate groups (≥3 peaks) | **98** groups, 41 same-connectivity (CE replicates) and 57 crossing connectivity keys |
| Low-information hash collisions (<3 peaks) | 149 groups, reported but not treated as duplicates |
| Equal SPLASH with different peak hash | 28 groups, 0 crossing structures at ≥3 peaks |
| Alias groups | **155**: 48 stereo/salt aliases (same connectivity, several full keys), 107 name aliases (one structure key, several names) |
| Repeated acquisition groups | 3,489 groups covering 7,009 records (mostly CE series of one standard) |
| Cross-laboratory exact peak mirrors (≥3 peaks) | **0** |
| Cross-laboratory shared connectivity | 440 connectivities |

Example requiring review — an exact multi-structure duplicate at 9 peaks, which
is not explained by the repeated-CE structure of the cohort:

```
AU226903  O-Desmethyltramadol    RSMYYINTIXFRCJ  30 eV
AU226906  O-Desmethyltramadol    RSMYYINTIXFRCJ  Ramp 19.8-29.7 eV
AU227003  4-Aminoantipyrine      UWJUQVWARXYRCG  30 eV
AU227006  4-Aminoantipyrine      UWJUQVWARXYRCG  Ramp 18.1-27.2 eV
AU228703  N,O-Desmethyltramadol  UWJUQVWARXYRCG  30 eV
AU228706  N,O-Desmethyltramadol  UWJUQVWARXYRCG  Ramp 19.8-29.7 eV
```

Identical peak lists at one precursor across different structures are implausible
as independent measurements. This is a deposition/copy-integrity flag for human
review; it is **not** evidence about MassFlow's scoring, and it is not resolved
here. Note also that two different compound names share connectivity
`UWJUQVWARXYRCG`, which is a name/structure conflict, not a synonym.

Interpretation limits:

- An equal peak hash is sufficient to flag duplication, not to prove copied
  acquisition or chemical identity.
- `independence` is `unknown` for every record: MassBank deposits do not carry a
  raw-file or scan link here. `same_acquisition` is set when laboratory,
  instrument, connectivity, precursor and CE text coincide.
- Name aliases cannot be classified automatically as synonyms versus errors.

## 7. Grouping policy proposal (not applied)

Proposed, deterministic and connectivity-based:

1. **Split unit = connectivity key** (first InChIKey block). All full-key stereo
   variants of a connectivity stay in one split, avoiding stereo leakage.
2. **Ordering** = `SHA-256("connectivity-sha256-ordinal-v1|<connectivity>")`;
   ordinal < 50 → development, < 80 → test, else reference-only. On this cohort it
   would assign 8,217 / 5,140 / 3,763 records respectively (simulation only).
3. **Acquisition rule**: every acquisition group of a connectivity must receive the
   same role. For a closed-set test pair, the query's acquisition group is removed
   from the reference library, and the reference must come from a *different*
   acquisition group; 440 connectivities additionally have a second laboratory, which
   is a candidate for independence, not proof of it.
4. **Open set**: for an absent-target connectivity, remove every occurrence before
   scoring, including stereo aliases, name aliases and mirrors. Report removal
   counts.
5. **Roles are assigned by adjudication**, not by the scanner. The ledger keeps
   `selection.split = "unassigned"`.

Preliminary feasibility, before adjudication and restricted to eligible records:

| Stratum | Connectivities | ≥ 2 acquisition groups | ≥ 2 laboratories |
| --- | ---: | ---: | ---: |
| All | 1,199 | 1,125 | 328 |
| Positive | 1,124 | 1,055 | 301 |
| Negative | 376 | 354 | 59 |

So 120 closed-set pairs are *arithmetically* reachable in positive mode from this
release, but only after identity, rights and acquisition-independence review. This
is a feasibility ceiling, not a promise of 120 usable pairs.

## 8. Human adjudication required

Independent human review is required, and cannot be replaced by any check above,
for:

- **Standard identity**: repository `CONFIDENCE standard compound` plus an InChIKey
  is a depositor assertion. Verified-standard tier needs a certificate, standard
  lot, or orthogonal confirmation, and currently no record reaches that tier.
- **Rights**: CC BY-SA records (1,820 here) and any missing licence identifier must
  be decided by the rights owner/legal review. Redistribution is blocked until then.
- **Structure/name conflicts**: the 155 alias groups, especially the 107 name
  aliases and the 57 cross-structure duplicate groups.
- **CE semantics**: 4,537 records with a numeric value but no unit, and 626 range
  spectra, cannot support a transfer claim without a decision.
- **Acquisition independence**: 440 cross-lab shared connectivities and 3,489
  repeated acquisition groups; the two-laboratory case does not prove independent
  standards.
- **Split acceptance**: the grouping policy and role assignment must be approved
  before any scoring, and the full exclusion ledger accepted.

## 9. Unresolved records

- 2,477 excluded for < 3 peaks; 149 low-information collision groups are therefore
  also excluded from duplicate claims. Retained in the ledger for audit.
- 1,748 challenge records: 1,681 licence-not-cleared, 67 no standard-compound
  assertion.
- 4,537 CE-unit-missing and 626 CE-range records remain eligible but are flagged;
  they are not usable for CE-stratified analysis without adjudication.
- No record has a raw file hash, native scan, or sample/standard lot; those fields
  are null rather than inferred.
- The 2026.03 source is declared in the committed manifest but its bytes, record
  IDs and per-file hashes were not available for this inventory.

## 10. Review checklist

1. Acquire the declared 2026.03 release, verify tag/commit and tarball SHA-256, and
   re-run the scanner against those bytes; do not merge the 2021.12 panel.
2. Decide the licence policy for CC BY-SA and any unresolved licences, with
   per-record evidence URLs.
3. Adjudicate alias groups: classify each as synonym, stereo/salt alias, or
   deposition error.
4. Review the 98 informative duplicate groups, starting with the AU2269xx/AU2270xx
   cluster above.
5. Accept or reject the 3-peak minimum and confirm it matches the frozen engine
   configuration.
6. Obtain standard identity evidence for every compound admitted to the verified
   tier; downgrade the rest explicitly.
7. Decide acquisition independence for every proposed query/reference pair.
8. Approve split policy and role assignment, including the all-acquisitions-same-role
   rule.
9. Freeze with two independent retrievals and matching hashes; mark
   `selection.split` and the manifest `status: frozen` only after acceptance.
10. Recheck per-polarity pair counts after exclusions, and stop if the intended
    design cannot be met.

## 11. Non-claims

- The corpus is **not validated and not frozen**; `summary.json` records this.
- Counts describe a 2021.12 local checkout, not the 2026.03 cohort referenced by
  `benchmarks/massbank-v1/manifest.json`.
- Repository assertions are not independent chemical truth.
- No identification accuracy, q-value calibration or FDR result is claimed or
  implied by this inventory.
