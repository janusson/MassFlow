# Changelog

All notable changes to MassFlow will be documented in this file.

Historical entries may describe surfaces later removed or reclassified; the
Unreleased section and current documentation take precedence.

## [Unreleased]

### Added

- **Spectral entropy similarity** (`algorithm: "spectral_entropy"`): weighted
  and unweighted Li et al. (2021) entropy similarity with float64 peak arrays,
  an explicit noise threshold, deterministic maximum-cardinality one-to-one
  peak matching, and explicit undefined-pair accounting. Dense or ambiguous
  peaks are matched deterministically instead of refused; undefined spectra are
  never reported as computed zero similarity.
- **Explicit candidate search domains** (`search_domain: "identity" | "hybrid"`):
  candidate eligibility is now declared separately from the scoring algorithm.
  Omitting the setting preserves the historical effective behaviour (identity
  for cosine and spectral entropy, hybrid for modified cosine). Explicit domains
  score the declared domain exhaustively and skip the experimental Numba
  prefilter.
- **Inspectable peak assignments**: retained top results carry bounded,
  verified `peak_assignments` with query/reference peak indices, m/z and
  intensity values, direct versus precursor-shifted pairing, applied shift,
  signed residuals, score contributions, explained intensity and unmatched
  peaks. Assignments reproduce the reported score and match count or return an
  explicit unavailable/not-generated state.
- **Search-semantics provenance**: run-level and per-file provenance now record
  the resolved candidate domain, effective tolerances, entropy preprocessing and
  assignment bound.
- **Query acquisition metadata export**: CSV rows (with `query_spectra`) carry
  an additive `query_metadata` JSON column alongside `reference_metadata`, so
  available query acquisition metadata (instrument, collision energy, ionmode,
  source locators) is retained with the analytical result.

### Changed

- **Spectral-entropy exhaustive scoring** builds the 1:1 mixture with
  vectorized NumPy indexing and computes the mixture entropy directly for
  already-validated prepared spectra, instead of per-peak Python loops for
  every candidate pair. Scores, matched-peak counts, mixtures, and
  assignments are unchanged (confirmed against the frozen MassBank
  identity/hybrid diagnostic outcomes).
- **Spectral-entropy pair scoring** computes only the score and matched-peak
  count during exhaustive search; matched/unmatched peaks, explained
  intensity and assignment objects are built only when the retained-result
  payload is requested. Scores and matched-peak counts are unchanged.
- **Default similarity algorithm is now `modified_cosine`** (owner decision,
  2026-12-16). `SimilarityConfig`, the `massflow init` template and the
  configuration wizard all default to it. Omitting `search_domain` keeps the
  per-algorithm compatibility policy, so the default search is `hybrid`
  (every reference is a candidate). This trades identification precision for
  analogue recall: on the frozen MassBank diagnostic cohort, hybrid modified
  cosine called an absent truth in 46/50 removed-truth queries versus 2/50 for
  precursor-gated cosine. Configurations that set `algorithm` explicitly are
  unchanged. To keep precursor-gated behaviour, set `algorithm: "cosine"` or
  `search_domain: "identity"`. Spectral entropy remains opt-in.

### Fixed

- **Derived library size:** the size of a reference library is derived after
  backend fallback and routing, so it describes the references actually
  searched.
- **Extreme finite intensity normalization:** spectral-entropy normalization
  and explained-intensity accounting now catch `math.fsum` intermediate
  overflow and rescale by the base peak before summing. Finite intensities near
  float64 max (for example two `1e308` peaks whose sum overflows) are scored by
  the published equations and match the same intensity ratios at ordinary
  scale; ordinary-scale arithmetic is unchanged.
- **Undefined modified-cosine precursors and streamed ranking order:** missing,
  non-numeric, non-finite or non-positive `precursor_mz` makes a modified-cosine
  pair undefined (counted, flagged and left unscored) instead of raising a
  matchms `AssertionError` that failed the whole input file. Unscored cells are
  excluded from decoy diagnostics, and streamed searches now return the same
  query-major order, score tie-breaking and per-query `top_n` selection as list
  searches regardless of library chunk boundaries.
- **Streamed decoy diagnostics:** classical search now aggregates scored and
  qualified decoy pairs across chunks and reports returned decoy hits and
  `decoy_null_empty` only after final global top-N ranking. A decoy discarded
  by top-N is no longer counted as returned, and an empty chunk cannot leave a
  stale empty-null flag when another chunk returned a decoy. No scoring,
  thresholds, decoy generation or confidence estimates change.
- **Charged SMILES formula resolution:** RDKit formula strings retain a formal
  charge suffix (for example `C19H23N2O+`) that pyteomics cannot parse as an
  element, previously rejecting valid charged SMILES as malformed structural
  metadata. Formula derivation now strips only the formal-charge suffix while
  preserving isotope notation; the 5 ppm physical-integrity gate is unchanged.
- `massflow db merge` now builds the merged SQLite database in a staging file
  beside the destination and publishes it with one atomic rename after every
  input has merged and the merge lineage row is recorded. A failure on a later
  input, or while recording lineage, no longer leaves a partially merged
  destination behind and preserves any existing destination and its history.
  An existing destination is snapshotted through SQLite's backup API, so
  committed pages that still live in a write-ahead log are included, and the
  published file is a self-contained rollback-journal database. Zarr output
  keeps its previous direct-write behaviour.
- **Merged and appended record identity:** `db merge`, `db build` append, and
  `SpectralDatabase.add_spectra()` disambiguate only IDs affected by the current
  input. A non-unique `spectra.original_id` index supports targeted duplicate
  checks; IDs from unrelated records are not rewritten. Legacy stores are never
  repaired on open. Identity lookup and spectrum iteration fail explicitly when
  a legacy store contains duplicate non-empty IDs; empty or absent identifiers
  are not identities and resolve to "not found" instead of an ambiguity error.
  `disambiguate_record_ids()` remains an explicit operation.
- **SQLite transaction ownership:** write methods reject an already-active
  caller transaction before mutation and commit or roll back only their own
  operation. For legacy records without a `massflow_original_id` key, explicit
  repair preserves the pre-rewrite stored ID as the earliest available recorded
  identifier; this is not an independently verified source-file identity.
- **Hybrid storage boundary:** SQLite metadata/reference rows roll back on
  failed appends, but previously appended Zarr arrays can remain unreachable.
  Hybrid append is logically consistent, not physically atomic across SQLite and
  Zarr; orphaned arrays are not automatically reclaimed.
- **Managed library generations:** preparing a raw library from `annotate` now
  publishes an immutable generation under `<output>/libraries/<generation id>/`
  instead of overwriting `<stem>_library.db|.zarr`. The id binds the resolved
  source path, the source content SHA-256, the processing fingerprint and the
  backend, so two libraries with the same basename no longer collide and a
  rebuilt source cannot change what an active run's workers read. A generation
  is published only after it is validated and the source is re-hashed; a source
  that changes mid-build is rejected, and superseded generations are retained.
- A file in which processing drops only some query spectra now records a warning
  in the result and report sidecar. The warning gives the processing-drop count
  separately from input-validation rejections. Previously only the merged
  `spectra_rejected` count showed the loss. A total drop remains a file failure.

### Documentation

- The getting-started tutorial now runs entirely against the installed package,
  using self-contained synthetic files, and states the exploratory scope. It
  replaces a source-checkout walkthrough with an invalid configuration key and
  overstated FDR claims.
- `RELEASE_PROCESS.md` adds the acceptance criteria of issue #109 that the
  automated gates do not cover, and explains that publish mode uploads newly
  built artifacts and why the sdist hash can vary.
- `docs/release/1.0-readiness.md` is labelled as a historical record of
  October 2026, separate from the current `0.1.0a1` qualification.

## [0.1.0a1] - 2026-11-17

> **Exploratory alpha scope:** MassFlow `0.1.0a1` is **exploratory MS/MS candidate-retrieval software**, not validated compound-identification software. Statistical FDR calibration and optional experimental capabilities (`[chem]`, `[ml]`, `[hnsw]`, `[watch]`, `[tui]`, non-conformant `mztab` export, `consensus`, `cascade`, routing, Zarr/hybrid stores, and gRPC streaming) remain outside the qualified release.

### Confidence, Provenance & Benchmark Corrections (pre-0.1.0a1)

- **Confidence filtering separation (#146):** Kept candidate eligibility/ranking, confidence estimation, and `fdr_threshold` filtering distinct. When `confidence.state == "unavailable"` (empty decoy null), eligible score-ranked candidates are retained as uncalibrated and explicitly flagged as **not confidence-filtered** (both in CLI warnings and report sidecars) rather than silently discarded by the legacy `1/N` rank diagnostic. Filtering on `confidence_q_value <= fdr_threshold` remains preserved when decoys compete (`estimated_uncalibrated`), which stays explicitly uncalibrated (not validated FDR control).
- **Dependency provenance resolution (#147):** Fixed `_dependency_versions()` in `MassFlow.workflow` using `packaging.requirements.Requirement` so `run_provenance.json` records resolved package names and installed versions without PEP 508 constraint strings, and updated `AGENTS.md` `massflow db inspect`/`merge` examples.
- **Benchmark accounting & identity separation (#144, #145):** Aligned preprocessing rejection accounting across benchmark reporting/corpus runs and separated `INCHIKEY`-based connectivity matching from exact-reference fallback (`identity_metric_levels`) without label leakage.
- **Build/CI alignment (#148):** Updated `Makefile` targets (`lock-check`, `test-core`, `test-scientific`, `test-optional`, `--cov-report=xml`) to match CI workflows.
- **Non-finite precursor hardening (`90335f3`):** `SpectrumMetadata.precursor_mz` rejects `inf`/`NaN`, and the acceleration, Zarr and diagnostics boundaries reject or categorise non-finite precursor m/z.

### Fixed — query input fidelity (release verification)

- **mzML scan polarity was discarded:** the matchms mzML importer ignores the
  `positive scan`/`negative scan` terms. A negative-mode MS2 spectrum *without* a
  `charge state` reached the polarity gate as polarity-unknown. One *with* the
  unsigned `charge state=1` that converters commonly write was inferred to be
  **positive** by metadata cleaning. Either way it could be paired with
  positive-mode `[M+H]+` references (reproduced as a cosine 1.0 cross-polarity
  candidate). MassFlow now records the scan term as `ionmode`, which takes
  precedence over an unsigned charge state. The reader keeps the declared charge;
  metadata cleaning (matchms `correct_charge`) then re-signs it to match `ionmode`.
- **mzML polarity at every declared level; conflicts fail closed:** the reader
  takes scan polarity from the spectrum, its referenceable parameter groups, and the
  nested `scan` element (pre-1.0 and non-conformant writers). A spectrum declaring
  both polarities, or a positive scan with a negative signed charge, is
  quarantined (`Conflicting polarity metadata`, diagnostic `polarity_conflict`)
  instead of being resolved arbitrarily. End-to-end tests confirm that a
  negative-mode query with scan-level polarity and an unsigned charge never pairs
  with a positive `[M+H]+` reference.
- **Query source identity is exported separately from display labels:** new
  CSV columns `query_source_id` (the input identifier, blank if none) and
  `query_source_index` (reader position before quarantine). A file repeating an
  identifier yields deduplicated labels such as `dup_1`, which previously could be
  mistaken for a different source record named `dup_1`.
- **Configuration wizard writes what the user chose:** minimum-peak and absolute
  intensity filters are asked as explicit yes/no choices (off by default), so a
  typed threshold is never silently inert. The q-value cutoff is described as an
  uncalibrated target-decoy diagnostic, not an "FDR threshold". The default
  algorithm is `modified_cosine`, matching the model default and `massflow init`.
  Experimental engines, backends and the `mztab` export are labelled as such.
- **Documentation examples validate:** copy-paste examples used non-existent keys
  (`input.file_path`, `similarity.tolerance_unit`) or set the query `format` to
  `sqlite`. Every configuration block in the docs is now checked against the strict
  schema by `tests/test_docs_config_examples.py`.
- **Rejection categories reach the report sidecar (#132):** the per-file
  `.report.yaml` now carries `rejection_counts` by category (for example
  `Non-finite precursor_mz`, `Missing precursor_mz`, `Conflicting polarity
  metadata`, physical-integrity and processing drops) beside the existing total.
  Previously categories appeared only in the quarantine log or the opt-in
  diagnostics file. PR #137's broader lineage changes are not merged.
- **Native IDs are file-local:** mzML native IDs label query results. Library
  ingestion does not use them as record IDs, because they repeat across
  acquisitions; it keeps the generated content/ordinal ID and stores the native ID
  as the original ID, so merged mzML libraries stay unique.
- **Explicit stores built under older semantics are flagged:** `annotate` warns
  when an explicit `.db`/`.sqlite` library contains records built under an earlier
  processing-semantics revision, or when the store has no attributable build
  provenance. The revision is recovered from each build's recorded fingerprint,
  and the oldest build counts, so appending a new build does not hide older
  records. `db merge` now records each input's revision, so merged stores are
  attributed correctly. A store built from mzML before
  revision 7 may hold negative-mode records labelled positive; rebuild it from the
  raw source into a new destination.
- **mzML native spectrum IDs were discarded:** query results now carry the mzML
  `spectrum/@id` (e.g. `... scan=17`) as `query_id`.
- **Fallback query labels shifted after a rejection:** unlabelled queries were
  numbered after quarantine, so one rejected spectrum gave every later query the
  ordinal of a different source record. `<stem>_query_<n>` now uses the source
  ordinal recorded before validation.
- **Spectra emptied by peak processing were silent:** with the `massflow init`
  template (`filter_by_intensity: true`, absolute `noise_threshold: 1000`) and data
  scaled to a maximum intensity of 999, every fragment peak was removed and every
  query was reported `Unknown` with no warning. The empty-spectrum policy is
  unchanged, but zero-peak queries now add a warning and the
  `empty_query_spectra_after_processing` degraded flag, and `annotate`/`db build`
  warn about zero-peak references and record `empty_references_after_processing`
  in the library-build provenance.
- **Unpinned installs resolved an incompatible matchms:** `pip install` of the wheel
  without the lockfile resolved matchms 1.0.0, whose `calculate_scores` rejects the
  `references=` keyword, so every `massflow annotate` run failed. The core
  requirement is now `matchms>=0.33.1,<1.0` (locked 0.33.1; 0.34.0 also verified
  end to end in a fresh unpinned environment). Below 0.33.1 the cosine path's
  `sparse_array(progress_bar=...)` call fails, and psims (needed by pyteomics >= 5
  for mzML) is not pulled in.
- **`massflow init` template disables absolute intensity filtering:** the generated
  template now sets `filter_by_intensity: false`, matching the model default.
  Explicitly configured filtering and the empty-spectrum warnings are unchanged.
- **MS1 ppm prefilter eligibility (#152, independently reviewed `ea64a55`):** the ppm
  window uses the reference-relative predicate
  `abs(query_mz - reference_mz) / reference_mz * 1e6 <= resolution_ppm`, with
  conservative float64 interval retrieval. Unscored cells cannot become results when
  both gates are disabled.
- **Da-window eligibility at zero gates:** with `min_score=0` and
  `min_matched_peaks=0`, cosine returned references outside the default Da window
  (`ms1_tolerance`) as score-0 candidates. The #152 eligibility mask now applies to
  the Da window too. The inclusive `query_mz +/- ms1_tolerance` policy is unchanged.
  This reverses the previously documented "preserved for compatibility"
  unattributable-row behaviour. Four known-answer tests that read the unscored
  0.0 cell as a cosine score were updated.
- **Experimental consensus/cascade eligibility (owner decision):** these engines
  consumed that unscored row as an implicit "MS1-gated = 0.0" sentinel in Da mode,
  but re-weighted it away in ppm mode. A precursor-shifted pair therefore scored
  0.5 (Da) versus 1.0 (ppm). Computed zero, ineligible and not-evaluated are now
  distinct. A consensus candidate must be evaluated by every participating
  sub-engine, and cascade survival is per (query, reference) pair, so results no
  longer depend on batch composition. The consensus and cascade golden entries
  were regenerated through the independent reference implementation in
  `tests/scientific_validation/generate_ground_truth.py`. Other golden entries
  are unchanged.
- Processing-semantics revision 7: managed caches prepared from mzML under the old
  reader rebuild once. Explicit persistent stores built from mzML are not rewritten;
  rebuild them from the raw source into a new destination.

### Removed

- Removed the unsupported `massflow tutorial` CLI command. The synthetic generator
  remains a source-checkout-only repository script
  (`scripts/generate_tutorial_data.py`); it is not packaged in the wheel or sdist.
- Release qualification now installs only the default/core dependency set.
  Optional extras (`ml`, `hnsw`, `watch`, `tui`, `chem`) remain experimental and
  unqualified.

### Changed — release publication

- The guarded release workflow can upload the exact qualified wheel and sdist to
  PyPI with GitHub Actions OIDC Trusted Publishing. It uses no long-lived API
  token and does not rebuild distributions in the publish job.

### Changed — release packaging and export claims

- Adopt the owned PyPI distribution name `massflow-msms` while keeping the
  `MassFlow` import package and `massflow` command unchanged. The previous
  `massflow` name on PyPI belongs to an unrelated project.
- Withdraw the stable mzTab-M conformance claim. `format: mztab` now writes an
  explicit experimental, non-conformant mzTab-shaped table and omits the
  `mzTab-version` header. CSV remains the stable supported export.

### Fixed — fragment filtering and cache semantics (#95)

- Apply `filter_by_mz` to fragment peaks only; retain spectra whose precursor
  lies outside the fragment window. Preserve intensity/count order, the current
  empty-spectrum policy and the fixed 5 ppm physical-integrity gate.
- Include an explicit processing-semantics revision in canonical cache/build
  fingerprints. Managed prepared caches rebuild without mixing legacy rows;
  explicit persistent store inputs require a manual rebuild from raw sources
  into a new destination. See the processing guide for migration and PR #103
  integration requirements.

### Fixed — benchmark metric contract

- Benchmark reachability metrics now count the true compound among the
  candidates exported for a query, before the score, matched-peak, and q-value
  operating point, so `true_compound_retrieval_rate_selected` no longer moves
  with the sweep. A new `accepted_true_compound_rate_selected` reports the
  reachable fraction that survives the operating point, and
  `rank1_of_reachable` charges a reachable query that the operating point
  rejects as a ranking miss.
- A finite q-value threshold now raises instead of silently excluding every
  candidate when the results table has no `q_value` column or a candidate row
  carries no finite q-value.
- Report comparison now raises a named error for a run that recorded only an
  `error` entry or that lacks `candidate_rows_exported` or
  `wall_time_seconds`, instead of raising `KeyError`. A present `null` wall time
  remains a supported "not captured" value.

### Added

- Opt-in retrieval-funnel diagnostics (`similarity.collect_retrieval_diagnostics`) emit a versioned JSON sidecar with bounded typed preprocessing rejections, sequential target/decoy pair-stage counts, mutually exclusive query outcomes, confidence states, effective configuration, and input/library fingerprints. The benchmark harness keeps truth labels separate and adds query-level truth-record loss/rank attribution. Diagnostics do not alter scoring or candidate order; unknown causes remain explicitly unattributed.

- Added `massflow annotate --build-library-store` to prepare or reuse the configured SQLite/hybrid/Zarr reference store without scoring queries, using the existing strict physical-integrity gate and build provenance. See [CLI reference](api/cli.md).
- **`massflow tutorial` CLI command:** First-class command that generates a self-contained synthetic dataset (reference library, experimental queries, and pre-configured YAML) for instant local evaluation. No external files required.
- **Enhanced tutorial generator:** `scripts/generate_tutorial_data.py` now prints formatted next-steps with the exact `db build` and `annotate` commands to run after generation.
- **Hybrid SQLite + Zarr storage (Phase 1):** `SpectralDatabase` now supports a hybrid mode (`zarr_path=...` or `--backend hybrid`) where SQLite retains metadata plus a `zarr_ref`/`zarr_index` reference pair and fragment arrays live in a chunked, compressed `ZarrPeakArrayStore` with lock-free concurrent reads for multiprocessing.
- **BLOB → Zarr migration:** `scripts/migrations/0002_blobs_to_zarr.py` (wrapping `MassFlow.database.migrate_blobs_to_zarr`) migrates existing SQLite BLOB libraries to the hybrid backend with per-batch bitwise verification, idempotent re-runs, and orphaned-array recovery.
- **Algorithmic acceleration (Phase 2):** Numba-accelerated peak/neutral-loss prefilter (`MassFlow.acceleration`) that skips query-reference pairs below `min_matched_peaks` before exact modified-cosine scoring, with identical results and a pure-NumPy fallback.
- **HNSW candidate retrieval (Phase 2):** `MassFlow.hnsw` wraps hnswlib for sub-linear approximate candidate generation over binned spectral vectors, integrated into `CascadeEngine` as an optional pre-stage. Construction parameters (`hnsw_m`, `hnsw_ef_construction`, `hnsw_ef_search`, `hnsw_candidates_per_query`, binning) are exposed in `SimilarityConfig` with recall-friendly defaults because spectral similarity is non-metric. Requires the new `[hnsw]` extra.
- **Entropy-based decoy generation (Phase 3):** `generate_decoys` now produces entropy-preserving decoys that keep the precursor m/z and the Shannon entropy (ion information content) of each target while randomizing fragmentation pathways via intensity permutation and fragment-position jitter, replacing naive fragment shuffling. `ProcessingConfig` gains `decoy_min_relative_intensity` (strict baseline noise filtering before entropy computation) and `decoy_mz_shift_da`; the workflow logs a target-decoy entropy-divergence diagnostic for FDR calibration.
- **Real-time streaming hardening (Phase 4):** the gRPC `StreamSpectra` path now routes every packet through the `ConsensusEngine` (weighted multi-engine scoring) and enforces quality-gated backpressure: when the bounded queue reaches a configurable high-water mark, low-quality spectra are shed (reported via the new `ServerStatus.spectra_dropped_low_quality` field) to prevent memory exhaustion and latency collapse under instrument overrun. `massflow serve` gains `--queue-high-water-mark` and `--queue-low-quality-threshold`; `GetStatus` now also reports rolling processing latency.
- **ML API boundary (Phase 5):** external ML scoring is now fully decoupled behind `MLEngineProtocol`: `SimilarityConfig.ml_endpoints` routes Spec2Vec/MS2DeepScore scoring to remote REST (`http(s)://`) or gRPC (`grpc://`, the new `massflow.v1.ml` service) services via a `CircuitBreaker`-protected `RemoteMLEngine` client (no heavy dependencies required in core). `ConsensusEngine`, `CascadeEngine`, `MLRouter`, and the workflow now degrade gracefully to modified_cosine + empirical p-values when the ML service is unreachable or PyTorch/Gensim are missing.
- **Audit fix — HNSW neutral-loss channel:** `spectrum_to_binned_vector` now encodes a 2-channel concatenated vector `[binned exact m/z, binned neutral losses]`, so HNSW candidate retrieval can find precursor-shifted analogues (modified-cosine matches with disjoint exact m/z) that an exact-m/z-only index was blind to. `bin_spectra` and `HNSWSpectralIndex` dimensionality updated accordingly.
- **Audit fix — spectral entropy physics:** `spectral_entropy` and the decoy generator now apply the spectral-entropy `I**0.5` weighting and a hard baseline filter (peaks below `decoy_min_relative_intensity` × the **base peak**, default 1%) before computing the information content, preventing chemical noise from inflating entropy and biasing FDR calibration.
- **Golden scientific-validation suite:** `tests/test_scientific_validation.py` locks down the scientific contract end-to-end with known-answer assertions — perfect and near spectral matches (hand-computed cosine), precursor-mass and adduct violations, RT-tolerance filtering, deterministic entropy-preserving decoys, the per-query target-decoy FDR contract, duplicate-score ranking, large-peak-count round trips, and SQLite/Zarr storage equivalence (byte-identical result CSVs). The known-answer fixture set is produced deterministically by `tests/scientific_validation/generate_ground_truth.py` (the previously committed static MGF fixtures were removed); the suite runs in the default test selection under the `scientific` marker and explicitly in CI. See `docs/user-guide/scientific_validation.md`.
- **Terminal console (`massflow tui`):** a keyboard-first interactive console for finding, uploading, viewing, and identifying MS/MS data without leaving the terminal. Four tabs — **Browser** (recursive spectral-file discovery, vendor-format conversion hints, collision-safe upload into a workspace directory, library inspector), **Viewer** (interactive centroid stick plot with precursor marker; metadata panel with precursor m/z, RT, charge, adduct, base peak, TIC, spectral entropy), **Identify** (target-decoy search with q-value/p-value calibration, ranked hits, mirror plots), and **Diagnostics** (plain-English fixes plus the `massflow_quarantine.log` tail). New options `--input`, `--library`, `--workspace` (default `./massflow_workspace`); requires the new `[tui]` extra (`textual>=8`). Experimental — outside the stable product contract. See `docs/api/tui.md` and `tests/test_tui_*.py`.
- **Physical-integrity gate in the classical annotation paths (D-8 executed, see `docs/CAPABILITY_MATRIX.md`):** `MassFlow.processing` now runs the existing `SpectrumMetadata`/`MolecularStructure` 5 ppm contracts (`MassFlow.models`) on every spectrum that declares a structural claim (formula/SMILES/InChI) after `matchms` harmonization, via `processing.physical_integrity_reason` (wired into `process_spectra`/`process_spectra_batch` with an optional rejection reporter). Malformed structural metadata (unparseable formula/SMILES/InChI claims, formula/exact-mass conflicts beyond 5 ppm, non-registry adducts in a complete context) and **>5 ppm precursor deviations** are rejected with human-readable reasons, quarantine-logged, and never searched. Spectra without structural claims are exempt (raw experimental files pay no measurable cost; envelope auto-fill is suppressed in the gate — it is not consumed by the classical path). Semantics: **query files** count rejections in `spectra_rejected` with reasons surfaced in the failure report when the file fails; **raw reference libraries** abort `annotate`/`watch` with `processing.PhysicalIntegrityError` before any file is processed (a silently shrunk pool would corrupt every query's FDR calibration) and the partial store is removed; `db build` quarantines invalid entries (curation workflow). `massflow annotate` prints run-level failures to the console. Tests: `tests/test_physics_gate.py`; docs updated (`docs/user-guide/validation.md`, `docs/user-guide/data-requirements.md`, `docs/ARCHITECTURE.md`, `docs/index.md`).
- **Library-build provenance (lineage schema):** SQLite-backed stores now persist a lightweight lineage history — `store_meta` (schema version, first-open timestamp) and `library_builds` (`PRAGMA user_version` >= 1). Every `db build`, `db merge`, and annotate library-store build records the input file(s) used with a streaming SHA-256, the effective config hash (`config_digest_sha256`), the processing fingerprint, full processing and similarity (target-decoy) configuration JSON, the MassFlow version, and an exact UTC timestamp; merges additionally list their input databases and per-input spectrum counts in `details.merged_sources`. The schema is additive and idempotent raw SQL (pre-provenance databases self-upgrade on their next open; scientific payload bytes are untouched; Zarr stores are not modified). `massflow db inspect` is now a lineage query surface: it reports store metadata, the full build history (library versions), the recorded processing parameters, and the target-decoy configuration. The `annotate` YAML sidecar gains a `library:` block linking every result to the exact store searched and its `library_builds` row (build id, built-at timestamp, source file, config digest, processing fingerprint) so run config can be checked against build config. Programmatic access: `SpectralDatabase.record_library_build` / `get_library_builds` / `get_latest_library_build` / `get_schema_version` / `get_store_created_at`; `MassFlow.library.processing_fingerprint` is now public. Tests: `tests/test_db_lineage.py`. Docs: `docs/user-guide/database.md`, `docs/user-guide/results.md`, `docs/ARCHITECTURE.md`.
- **Pre-flight validation (fail fast before any expensive work):** `massflow annotate`, `db build`, and `db merge` now validate their inputs before any library store is built or any file is searched. `MassFlow.workflow.preflight_annotation_run` (wired into `run_annotation_pipeline` before the output directory is even created) checks, in order: (1) the configured similarity surface can be constructed with the installed optional extras — a pure ML engine such as `spec2vec` without `massflow-msms[ml]` aborts here with the install instruction instead of crashing workers as an opaque `BrokenProcessPool` after the store build; (2) the reference library is configured, exists, and is a loadable open-format/store input — vendor raw libraries and unknown formats abort before any temporary store is created; (3) the query input exists and is dispatchable — a direct vendor file/`.d` input aborts up-front, while vendor files *inside* a directory are announced at run start and keep the documented explicit per-file failure semantics. Missing optional extras that degrade instead of abort (`consensus`/`cascade` without `[ml]`, `cascade` + `hnsw_enabled: true` without `[hnsw]`) are emitted as run-start warnings carrying the `pip install massflow-msms[...]` fix (`MassFlow.workflow.optional_extra_warnings`). `db build` rejects vendor/unloadable sources and `db merge` rejects missing or non-store inputs before the output database file is created (previously an empty `.db` was left behind). CLI failures now print a plain-English `fix:` hint line via `MassFlow.tui.diagnostics.suggest_fix` (new HNSW branch) instead of a bare error; no failing run leaves output artifacts. Single-source-of-truth loadability helpers `io.is_vendor_raw` / `io.is_loadable_spectral_input` / `io.is_store_input` (with a canonical vendor error message) back both the loader and the pre-flight checks. Tests: `tests/test_preflight.py`; README gains a documented "happy path" (input → library build → annotation → export → inspect). Docs: `docs/user-guide/annotation.md` (Pre-flight validation + tightened vendor handling), `docs/CAPABILITY_MATRIX.md`.
- **Adduct registry expansion & notation normalisation (issue #72):** `MassFlow.cheminformatics` now recognises the adducts that dominate real library exports and resolves the many ways a file may spell them. New registry entries: positive mode `[M+3H]3+`, `[M+2Na-H]+`, `[M+H-H2O]+`, `[M+CH3CN+H]+`, `[M+CH3OH+H]+`; negative mode `[M-2H]2-`, `[M+Br]-`, `[M+I]-`, `[M+TFA-H]-`, `[M+HCO3]-`, `[M+NO3]-`. The new public `cheminformatics.normalize_adduct` canonicalises notation variants (`M+H`, `M+Na`, `[M+H]1+`, `[M+H]+1`, `[m+h]+`, interior whitespace, unbalanced brackets, and alias chemistry such as `M+FA-H`, `M+OAc`, `M+ACN+H`, `M-H2O+H`) onto the registry keys. Normalisation fails **closed**: a notation whose declared charge contradicts the chemistry (`[M+H]2+`), a charge-less ambiguous body (`M`), or chemistry outside the registry (`[M+Weird]+`) still resolves to `None` and is still rejected by the gate. `compute_adduct_offset` and `calculate_theoretical_mass` accept the same variants, and `SpectrumMetadata` stores the canonical spelling while `metadata_processing` canonicalises it during ingestion, so the physics gate, database columns, triage, and exports all agree on one form. Notably, normalisation cannot manufacture false positives — a resolved adduct must still clear the 5 ppm precursor gate. Tests: `tests/test_adduct_registry.py`; docs: `docs/user-guide/validation.md`, `docs/user-guide/data-requirements.md`, `docs/ARCHITECTURE.md`.

### Changed
- **Annotate input discovery includes `.baf` (vendor-format tightening):** directory discovery now derives its vendor extension set from `io.PROPRIETARY_FORMATS` (which includes Bruker `.baf`), so a `.baf` file inside an input directory produces an explicit per-file `failed` result like every other vendor raw format instead of being silently ignored. Vendor handling is documented in `docs/user-guide/annotation.md`.
- **Strict configuration validation (config audit):** all Pydantic configuration models now reject unknown keys (`extra="forbid"`) — a misspelled key such as `ms2_tolerence` fails immediately with a human-readable error carrying the YAML line number, a spelling suggestion (when one is close), and the allowed keys. Relative paths (`project.output_directory`, `input.input_path`, `input.library_path`) now resolve **relative to the YAML configuration file's directory** instead of the caller's working directory, making runs deterministic regardless of the invocation CWD; the legacy CWD-relative behavior is available via the documented `MASSFLOW_COMPAT_CWD_PATHS=1` environment variable. Invalid combinations now fail at validation time instead of silently doing nothing: `hnsw_enabled` requires `algorithm='cascade'`, `reduce_to_top_n_peaks` requires a positive `n_max`, `cascade_stages`/`consensus_weights` must reference leaf engines with positive weights, and `cascade_upper_bound >= cascade_lower_bound`. The batch processing path now honors the documented `filter_min_peaks` / `filter_by_mz` toggles (it previously dropped spectra by `min_peaks`/precursor `mz_max` even when the toggles were off). A normalized configuration representation (schema version, source config path, full effective config with resolved paths, SHA-256 digest) is written into provenance: a run-level `run_provenance.json` in the output directory before expensive processing, plus a `config:` section in every per-file report sidecar. See `docs/user-guide/configuration.md` and `tests/test_config_strictness.py`.
- **Failure model (per-file execution results):** every experimental input file now produces a structured `FileExecutionResult` (status `success`/`degraded`/`failed`, input path, spectra loaded, spectra rejected, hits produced, output path, warnings, fatal errors, degraded-mode flags). A file whose data could not be loaded, validated, or scored is reported as `failed` with an explicit `<stem>_failed.report.yaml` sidecar and **no results CSV** (an empty CSV can no longer be mistaken for a successful annotation). Batch runs continue across failed files, worker crashes are synthesized into failed results, and `massflow annotate` exits nonzero when any file failed. Spectrum-level rejections (I/O validation and processing drops) are counted and recorded in the provenance; engine fallbacks (classical, consensus, cascade, routing, HNSW) and uncalibrated FDR are surfaced as `degraded_mode_flags`. Unsupported vendor formats are now explicit per-file failures with a conversion hint instead of disappearing from the batch. Cascade mid-stage failures fall back to classical scoring instead of silently returning no results. See `docs/user-guide/results.md` (Failure Model) and `tests/test_failure_model.py`.
- **Per-query target-decoy FDR contract (statistical audit):** the FDR competition unit is now the **query spectrum** — each query contributes its best target hit and its best decoy hit exactly once — instead of pooling every threshold-passing hit. Ties are ranked decoys-first (conservative). The empirical p-value is a per-query diagnostic column and is **never** used as a filter; the small-library Bonferroni branch was removed (it silently compared FWER-corrected p-values against `fdr_threshold`). The true reference-library size is now threaded through the single-file and streaming execution paths (previously derived from empty worker-local state, forcing every such run into the small-library branch). Decoy generation is chunk-invariant (content-hashed per-spectrum seeds) and honors `processing.decoy_*` in every execution mode. Cascade now scores decoys when `include_decoys=True` (previously it never did). The streaming gRPC path reports `fdr_q_value = NaN` (uncalibrated) instead of a placeholder 1.0. See `docs/user-guide/scoring_logic.md` for the full contract and `tests/test_fdr_statistics.py` for the regression suite.
- **Onboarding overhaul:** Rewrote `docs/user-guide/usage.md` to use real, runnable tutorial file paths instead of hypothetical placeholders. Added Step 0 (Generate Tutorial Data) so a copy-paste follower can complete the full workflow without `FileNotFoundError`.
- **README and ARCHITECTURE docs:** Added `massflow tutorial` to stable feature lists, CLI command references, and quickstart sections. Fixed a stray `similarity:` key in the README YAML example.
- **Config storage backends:** `input.storage_backend` now accepts `"hybrid"` in addition to `"sqlite"` and `"zarr"`; `massflow db inspect` auto-detects hybrid databases by their sibling `.zarr` store.
- **Worker-owned library backends (multiprocessing redesign):** the annotation engine no longer serializes the full processed reference library (and its decoys) into every `ProcessPoolExecutor` worker. `MassFlow.library.prepare_library` normalizes raw-format libraries into a worker-openable store in the parent (store inputs such as `.db`/`.zarr` are used directly), and only a compact `LibrarySpec` (path/kind/backend, ~185 B pickled) crosses the process boundary. Workers open the store themselves and stream processed spectra in bounded 10k-spectrum chunks, so per-worker RSS is bounded by one chunk and parent RSS is flat regardless of library size or worker count. Measured on macOS/Python 3.13 (`spawn`): 8-worker spawn wall time drops from 33–54 s to ~0.02 s at 100k spectra, with byte-identical results locked by golden CSVs asserted in `tests/test_library.py` (decoy generation remains chunk-invariant). The memory model and reproduction steps are documented in `docs/multiprocessing.md` (`scripts/benchmark_multiprocessing.py`).

### Fixed
- **Raw precursor rejection provenance (#132 follow-up):** retain distinct categories for missing, NaN, positive/negative infinity, non-positive, and non-numeric raw precursors. Query YAML reports now link category counts to a streamed SHA-256-linked JSONL rejection ledger with source path and loader ordinal; reference-build counters group by bounded categories rather than arbitrary source values. Raw eligibility, scoring, and confidence calculations do not change. This is a stacked proposal requiring combined-tree acceptance.
- **Duplicate fragment rows could inflate matched-peak evidence:** exact duplicate fragment m/z rows are now quarantined at raw ingestion with the reason `Duplicate fragment m/z values`. Repeating one ion previously satisfied the row-based `min_matched_peaks` gate without adding distinct evidence. MassFlow does not merge rows or infer a centroiding tolerance; distinct masses (including one-ULP separation) remain accepted, and direct in-memory scoring and explicit native stores stay caller-managed. Managed raw-library caches rebuild under processing-semantics revision 6, and both `massflow annotate` and `massflow db build` report quarantined reference-spectrum counts in the log and in `library_builds.details`. See the [duplicate-fragment investigation](validation/duplicate-fragment-rows.md).
- **Missing precursor values remain missing:** batch processing preserves absent, malformed, and non-finite precursor m/z as float64 NaN rather than a fabricated zero. The configured m/z filter applies to fragment peaks and does not make precursor availability an eligibility gate.
- **Modified-cosine recall:** combine direct-fragment and neutral-loss prefilter counts so mixed-frame matches survive the default three-peak gate. Full matchms greedy scoring still enforces one-to-one peak use. See the [synthetic experiment](validation/mixed-frame-prefilter.md).
- Normalize retention times to seconds with source-unit evidence, preserve that metadata through SQLite/Zarr/hybrid reconstruction, and compare against explicit `similarity.rt_tolerance_unit` (`seconds` or `minutes`). Legacy unitless tolerances retain actual seconds behavior with a migration warning. Managed raw-library caches rebuild; explicit legacy stores require a rebuild from source. CSV exports add explicit time-unit/provenance columns. See issue #122 and the [migration guidance](user-guide/configuration.md#retention-time-units-and-migration).
- **Golden CSV tests made platform-portable (they failed on Linux):** the byte-exact CSV-digest assertions in `tests/test_library.py::TestGoldenDeterminism` and `tests/test_scientific_validation.py::TestGoldenPipelineRuns` failed on Linux because scores are exported at full float64 precision and macOS (Accelerate) and Linux (OpenBLAS) round the low-order bits differently — identical scientific results, different bytes. Comparison is now **by value**: column order, row counts, categorical/integer fields and matched-peak counts are compared exactly, numeric fields within a tight tolerance (~1e-9), and within a query the exported rows are compared as a set ordered by score then reference (score-tie order is not part of the contract). The SQLite/Zarr equivalence test runs both backends on the same platform (a portable byte-for-byte check). No production output or scientific contract changed; the manifest still records `csv_sha256` for provenance. Docs updated (`docs/multiprocessing.md`, `docs/user-guide/scientific_validation.md`).
- **Worker pool no longer `fork`s (fixes a Linux hang in CI and a latent production risk):** `run_annotation_pipeline` built its `ProcessPoolExecutor` without an explicit start method, so Linux used `fork` while macOS already used `spawn`. Forking a multi-threaded process copies the other threads' lock state into the child while dropping the threads themselves, so a child that needs a lock held at fork time deadlocks forever. That is reachable in practice: under pytest the process accumulates threads (an asyncio event loop and thread-pool workers) from earlier tests — which hung the Ubuntu CI job in `tests/test_provenance.py` for hours — and the streaming server carries a live event loop by design. The pool now pins `multiprocessing.get_context("spawn")` explicitly (`MassFlow.workflow._WORKER_MP_CONTEXT`), matching the benchmarked configuration, with a regression test asserting the start method. See `docs/multiprocessing.md`.
- **Ionisation-mode gate misread adduct notation (found reviewing #72):** the compatibility gate in `SimilarityEngine.search` classified a candidate pair as "opposite ionisation modes" whenever the two adduct strings each contained both a `+` and a `-` character, so `[M+HCOO]-` vs `[M-H]-` (both negative) and `[M+H-H2O]+` vs `[M+H]+` (both positive) were silently discarded before scoring. The #72 registry expansion grew the dual-sign population from 3 to 7 of 22 entries, making the latent defect substantially more reachable. Ionisation mode is now read from the resolved adduct charge via the new `MassFlow.cheminformatics.adduct_charge`; notation the registry cannot resolve falls back to its trailing charge token and otherwise still means "no opinion", so only genuinely opposite-mode pairs are dropped. Tests: `tests/test_similarity_internals.py`, `tests/test_adduct_registry.py`.
- **Adduct-notation rejections at ingestion (issue #72) — a registry-coverage gap, not a mass error:** real `.msp`/`.mgf` libraries write the same ion in many ways, and every spelling the strict 5 ppm gate could not resolve flagged an otherwise correct spectrum `is_physically_valid = False`, quarantining it at ingestion. Canonical strings such as `[M+H]+` already resolved; `M+H`, `M+Na`, `[M+H]1+`, `[m+h]+`, and alias chemistry such as `[M+FA-H]-` / `M+OAc` did not, and adducts common in public libraries (`[M+2Na-H]+`, `[M+TFA-H]-`, `[M+H-H2O]+`, `[M-2H]2-`, …) were absent from the registry entirely. Notation is now canonicalised before lookup and the registry covers those adducts (the legacy `[M+FA-H]-` spelling resolves to its canonical `[M+HCOO]-` key). Gate semantics are unchanged: an unresolvable adduct still fails closed and the 5 ppm tolerance is untouched. Tests: `tests/test_adduct_registry.py`.
- **Zero decoy hits on real-world runs (`fdr_uncalibrated`) — root cause, diagnostics, and honest labeling (issue #68):** an investigation on the MASSBANK benchmark store showed that the decoy null is empty by *geometry*, not because a decoy is lost: `generate_decoys` displaces every fragment by `±processing.decoy_mz_shift_da` (1.0 Da default), i.e. 50× the 0.02 Da MS2 scoring tolerance, so decoys can never satisfy the positional `min_matched_peaks`/`min_score` gates (measured: 0 decoy rows out of 195,737 scored decoy pairs vs 16,264 target rows in the recorded modified-cosine run). The 5 ppm/MS1 precursor gate is *not* involved — decoys preserve `precursor_mz` bit-for-bit and pass the same window as their targets (verified in Da and 5 ppm modes). Decoys are now **faithful null objects** (they keep their source's complete peak list — the baseline filter only selects which intensities are permuted — so a decoy is never systematically less matchable than the library spectrum it stands in for), and the empty-null state is diagnosable and honest: `SimilarityEngine.decoy_diagnostics` reports `n_decoy_pairs_scored`, `best_decoy_score`, `n_decoy_scores_above_min_score`/`above_gates`, `n_decoy_hits` and `decoy_null_empty` for the whole (chunk-aggregated) search; the engine flags `decoy_null_empty`, the workflow flags `fdr_uncalibrated` and its warning now carries the measured best decoy score; the engine warns when `decoy_mz_shift_da` is *below* the MS2 tolerance (near-copy decoys inflate the null and reject genuine annotations); and rows of an uncalibrated run are exported with `Annotation_Status: Uncalibrated` instead of `Matched`/`Putative`, so a score-filtered candidate list can never be read as an FDR-controlled result. No production threshold, precursor gate, or q-value formula was changed. Tests: `tests/test_eligibility_states.py`, `tests/test_confidence_semantics.py`; docs: `docs/user-guide/scoring_logic.md` (§5.1), `docs/user-guide/results.md`.
- **Unified storage backend interface (storage audit):** `MassFlow.storage.SpectralStore` is now the single backend interface consumed by every workflow — annotation workers, CLI database commands, and the streaming server. It supports everything the annotation engine needs: metadata lookup (`metadata_query`, now also implemented on the SQLite backend), precursor-range filtering (`get_precursor_mz_range`, `precursor_mz` metadata queries), sequential iteration (`get_spectra`/`iter_spectra`), batched access (`batch_get_arrays`, `iter_processed_chunks`), spectrum count, and `backend_provenance()`. The duplicate `LibraryBackend` protocol and `StoreLibraryBackend` wrapper were removed; `open_library` returns a `SpectralStore`; the raw-file fallback is now `RawFileLibraryStore`, a read-only `SpectralStore` adapter (writes rejected explicitly); the streaming server loads its reference library through the same interface. `storage_backend` now has one unambiguous meaning: `prepare_library` builds the library store in the configured backend (`<stem>_library.db` for sqlite/hybrid, `<stem>_library.zarr` for zarr), the store cache key includes the backend, and run provenance records the EFFECTIVE backend actually used. Contract tests (`tests/test_storage_contract.py`) run the same search against SQLite, Zarr, and hybrid libraries and assert identical spectrum IDs, precursor metadata, peak arrays, similarity scores, and ranking order.
- **Pytest discovery & test groups (repo audit):** explicit discovery is configured (`testpaths = ["tests"]`) so scratch/exploratory tests under `scripts/experiments/` are never collected, and the default `pytest` selection runs exactly the release suite (unit + integration + scientific-validation) while excluding `benchmark`, `slow`, and `optional` tests unless requested. Markers are registered and `--strict-markers` is enforced; `tests/benchmarks/` is benchmark-marked via conftest; scientific-validation files carry a module-level `scientific` marker; optional-dependency tests (hnswlib-backed HNSW) are marked `optional` and properly skip when the extra is missing (the previously failing `test_hnsw_parameters_flow_to_index` no longer breaks local runs). CI now verifies formatting (`ruff format --check`), linting, type checking, the release suite with coverage, the scientific group explicitly, and the optional group explicitly, on the declared supported matrix (Python 3.13 × Linux/macOS, declared via trove classifiers). Benchmarks and slow tests never run in CI and cannot block ordinary runs. See `CONTRIBUTING.md` (Tests) and `.github/workflows/ci.yml`.
- **Reproducible packaging (release audit):** `uv.lock` is now explicitly committed (it was tracked but listed in `.gitignore`). The supported Python version is explicit (`requires-python = ">=3.13,<3.14"`, `.python-version` = 3.13); the stale `[project.optional-dependencies] dev` extra was removed (the dev tooling lives in `[dependency-groups] dev`); CI installs strictly from the lockfile (`uv sync --frozen`) and fails when the lockfile is out of date (`uv lock --check`). Two people checking out the same commit can recreate the same environment with `uv sync --frozen`. See `docs/getting-started/installation.md` (Reproducible Environments).
- **First-class run provenance:** every completed annotation run now writes `run_provenance.json` (counter-suffixed per run) recording: MassFlow version, git SHA + dirty flag, Python version/implementation/platform, resolved dependency versions, the committed lockfile SHA-256, the normalized configuration with its digest, engine/processing configuration, storage backend, decoy seed and parameters, per-input-file SHA-256 hashes, the reference-library digest, run start/completion timestamps, and the completion summary (per-status counts, aggregated warnings, degraded-mode flags, failed files). The record is written before per-file processing begins and finalized afterwards; it is deterministic except for the explicitly time-varying fields (`run_started_at`, `completed_at`). See `docs/user-guide/results.md` (Run-Level Provenance) and `tests/test_provenance.py`.
- **Zarr peak fidelity (storage audit):** storing a spectrum can no longer silently change its scientific data. The tensor layout previously truncated over-capacity spectra to the first `max_peaks_per_spectrum` peaks with no warning or record. Now: (1) over-capacity spectra raise `PeakCapacityError` by default (`peak_reduction="none"`), rejecting the batch atomically; (2) an explicit `peak_reduction="topN"` policy retains the N **most intense** peaks deterministically and records the reduction in per-spectrum provenance (`extra_metadata.peak_reduction`), which round-trips into reconstructed spectra; (3) the layout, capacity, and reduction policy are persisted in a store manifest and validated on every open, so a store reopened with mismatched parameters fails loudly instead of misreading its data; (4) legacy pre-manifest stores are inferred from their arrays and may only be opened with the strict policy. The flat layout (and the hybrid `ZarrPeakArrayStore`) store every peak exactly with no capacity. See `tests/test_zarr_store.py` (`TestPeakFidelity`, `TestTopNReduction`, `TestStoreManifest`, `TestSimilarityEquivalenceAcrossStorage`).
- **Streaming server security (audit):** the gRPC streaming server previously bound `[::]` (all interfaces) with plaintext transport and an unauthenticated control plane that could replace the configuration and load arbitrary server-side library paths mid-stream. Now: (1) the default bind is loopback-only (`127.0.0.1`); (2) non-loopback binds require TLS (`--tls-cert`/`--tls-key`) or an explicit `--allow-insecure-remote` override that emits a prominent warning and an audit-log entry; (3) TLS is supported via `grpc.ssl_server_credentials`; (4) every control-plane operation requires the admin token (`--admin-token` / `MASSFLOW_ADMIN_TOKEN`, `authorization: Bearer <token>` metadata, constant-time comparison) and the control plane is **disabled entirely** when no token is configured; (5) `SET_CONFIG`/`LOAD_LIBRARY` additionally require `--allow-remote-control` and apply **transactionally** (a failed reload leaves the running state intact); (6) every administrative action is audit-logged to `massflow.streaming.security` with peer, command, and outcome; (7) message size, control-payload (1 MiB), and per-packet peak-count limits are enforced, and queue-rejected spectra always receive an explicit error response (no silent drops); (8) a single shared consumer routes responses strictly back to the owning connection — annotations can no longer leak across concurrent clients (the previous per-connection consumers crossed responses between clients). See `docs/api/queue.md` and `tests/test_streaming_security.py`.
- **Tooling deprecation & supply-chain hygiene:** `asyncio_default_fixture_loop_scope = "function"` is now set explicitly in `pyproject.toml`, silencing the pytest-asyncio deprecation warning about the future default change (all async fixtures in the suite are function-scoped, so behavior is unchanged). The docs site no longer loads `polyfill.io` (`mkdocs.yml`) — the CDN changed ownership in 2024 and is a known supply-chain risk, and MathJax 3 requires no polyfills on supported browsers.
- **Docs accuracy (capability-audit follow-up):** `serve` is documented as the deprecated alias of `stream-server` in the CLI/server guides (examples now use `stream-server`); the README quickstart YAML no longer enables `hnsw_enabled` under `modified_cosine` (an invalid combination under strict config validation); the unimplemented FBMN export and GraphML/`massflow visualize` workflows are explicitly marked as **not shipped** in `docs/user-guide/results.md`, `docs/user-guide/annotation.md`, `docs/user-guide/configuration.md`, and `.github/copilot-instructions.md` (matching `docs/CAPABILITY_MATRIX.md` C-4/C-5); `MassFlow.library` and `MassFlow.ml_client` were added to `docs/api_reference.md`; the `workflow` config section no longer claims unimplemented toggles; the ML satellite example README warns that its reference servers are unauthenticated demos (loopback or TLS-terminated reverse proxy recommended).

## [0.1.0] - 2026-05-10
### Added
- **Formal Data Model:** Implemented Pydantic-based validation for all spectral metadata.
- **SQLite Backend:** Added `massflow db build` to compile `.msp`/`.mgf` libraries into high-performance relational databases.
- **Flexible Validation:** Added graceful fallbacks for in-house libraries lacking structural (SMILES) data.
- **Small Library Support:** Introduced empirical p-value calculations as an alternative to target-decoy FDR for small datasets.
- **CLI Suite:** Finalized `init`, `db`, and `annotate` command structure.

### Changed
- Refactored `SimilarityEngine` to use a factory pattern for easier algorithm swapping.
- Optimized isotopic envelope generation to use vectorized NumPy operations.
- Updated `matchms` filtering pipeline for stricter precursor mass consistency.

### Fixed
- Resolved memory exhaustion when loading large (>2GB) MSP files.
- Fixed floating-point precision errors in cosine similarity scoring.
