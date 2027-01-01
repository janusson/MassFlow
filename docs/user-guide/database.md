# SQLite Library Management

MassFlow v0.1 natively supports persistent, reusable local spectral libraries backed by SQLite.

If you run `massflow annotate` against large, raw text-based formats (like `.msp` or `.mgf`), MassFlow must parse those massive files into Python objects every single time you launch the CLI.

By building a SQLite database, you preprocess the spectra, serialize their mass arrays into optimized binary blobs, and dramatically speed up subsequent annotation runs while reducing memory overhead.

---

## Why Use SQLite Databases?

1.  **Speed:** SQLite blobs bypass the slow string-parsing required for MGF/MSP files.
2.  **Memory:** SQLite allows MassFlow to lazily stream spectra into the scoring engine instead of materializing an entire 10GB `.msp` into RAM at once.
3.  **Organization:** You can merge multiple project-specific libraries together and query them by category.
4.  **Triage Scanning (Core Feature):** During database construction, MassFlow automatically scans spectra for key chemical features (like the Tyrosine immonium ion at 136.076 Da) and flags them in a `triage_flags` bitmask. This allows the workflow to intelligently route structurally significant spectra to advanced machine learning engines downstream without having to re-parse the raw peak arrays.

---

## The Database Workflow

The typical pattern for a local bioinformatics lab is to maintain curated, in-house databases.

### 1. Build a Database
Convert a raw open-format library (like `.msp`) into a MassFlow SQLite `.db` file.

This command streams the input file through the `matchms` filters defined in your configuration file, ensuring the database only stores *clean*, processed spectra.

```shell
uv run massflow db build \
    --input data/libraries/example_library.msp \
    --output results/user_library.db \
    --config massflow_config.yaml \
    --category personal
```

*   `--input`: The raw file to ingest.
*   `--output`: The destination `.db` file.
*   `--config`: The YAML config dictating how the spectra should be cleaned before storage.
*   `--category`: An optional tag (e.g., `personal`, `standards`, `gnps`) to organize the spectra internally.

If the input file is malformed or yields zero valid spectra after processing, the build will explicitly fail and alert you.

### 2. Inspect a Database
Quickly verify the contents and health of a built database without loading the full spectrum objects.

```shell
uv run massflow db inspect results/user_library.db
```

Every SQLite-backed database records its own **build lineage** at creation time: the input file(s) used (with content SHA-256), the effective config hash (`config_digest_sha256`), the processing parameters (including decoy-generation settings), the similarity / target-decoy configuration, the MassFlow version, and an exact UTC build timestamp. `db inspect` acts as the query surface for that history:

**Example Output:**
```text
DATABASE INSPECTION: results/user_library.db
Total Spectra: 15420
Precursor m/z Range: 50.0211 to 1400.9822

Categories:
  - personal: 15420 spectra

Store Metadata
  Backend          sqlite
  Schema Version   1
  Created At (UTC) 2026-09-06T10:00:00+00:00

Library Build History
  #  Built At (UTC)            Category  Spectra  Backend  Source                  Config Digest (sha256)
  1  2026-09-06T10:00:00+00:00 personal  15420    sqlite   data/libraries/lib.msp  5c7725e3d5e77f5b…

Processing Parameters
  min_peaks                   5
  decoy_min_relative_intensity 0.01
  decoy_mz_shift_da           1.0
  ...

Target-Decoy Configuration
  algorithm    cosine
  fdr_threshold 0.05
  ...
```

*   `db build` records one history row per build; rebuilding over changed input or configuration appends a new row, so the table reads as a version history.
*   `db merge` records the exact input databases and per-input spectrum counts (`details.merged_sources`).
*   Databases created before the provenance schema existed (``user_version 0``) are upgraded in place on their next MassFlow open; their spectra are untouched and their history starts at the first recorded build.
*   The same history is queryable programmatically via `SpectralDatabase.get_library_builds()` / `get_latest_library_build()` (all JSON fields parsed), and annotation result sidecars link back to these rows (see `docs/user-guide/results.md`).

### 3. Merge Databases
Combine multiple specialized databases into a single, master search library.

For example, you might maintain one database for authenticated in-house standards, and another for a downloaded GNPS library.

```shell
uv run massflow db merge \
    --inputs results/user_library.db \
    --inputs results/standards.db \
    --output results/master_library.db
```

Repeat `--inputs` once for each database to merge. The merged database will
retain all the processed spectra and metadata from the inputs.

!!! warning "Merge only databases you trust"
    The fast SQLite path attaches each input database to the output connection
    and copies its rows directly. SQLite executes schema objects contained in
    an attached file, so merging a database from an untrusted source is
    equivalent to giving that file code execution against the merge
    connection. MassFlow validates that the path is a MassFlow store and quotes
    it correctly (a quote in the path cannot inject a statement), but it does
    not sandbox the contents. Merge downloaded libraries only after building
    them yourself with `massflow db build`, or inside a container you are
    willing to expose.

Merging into an existing database is additive: its spectra and build history are
kept and the new merge is appended as another build. The merged database is
built in a staging file beside the destination and published in a single atomic
rename only after every input has merged and the merge itself is recorded. A
failure on any input, or while recording the build, therefore leaves an
existing destination unchanged and creates no new destination.

Record identity stays unambiguous across a merge. When two inputs (or a re-merged store) carry the same explicit record id, the first occurrence is preserved and each later duplicate is rewritten to a unique derived id (`<original>#massflow-merge:<row>`). The first occurrence and every unique ID are left unchanged. A warning reports rewrites. This keeps `get_spectrum_by_id` and annotation `reference_id` values resolving to one record per spectrum.

Details of the contract:

*   **Store identity vs source identity.** The rewrite changes the store's record id (the `original_id` column and JSON metadata `id`). An existing non-null `massflow_original_id`, source path, SHA-256 and source index are preserved; an explicitly null source ID remains null. If older/direct-store metadata has no `massflow_original_id` key, repair records the pre-rewrite stored ID there as the *earliest available recorded identifier*. That fallback is not independent verification that the ID came from the original file. No missing source path, digest or index is inferred. These metadata remain visible in CSV `reference_metadata`. Chemical identifiers (`inchikey`/`smiles`/`formula`) are never record keys.
*   **Store-local, not reproducible.** Derived ids embed the target row id, so which source keeps the plain id depends on merge order. They guarantee uniqueness within one store; they are not globally stable identifiers across builds. Merge the inputs in a fixed order when ids must be compared across runs.
*   **SQLite transaction ownership.** `add_spectra`, `db merge`'s SQLite fast path and `disambiguate_record_ids()` own their SQLite transaction. They reject a target connection with an already-active caller transaction before making changes; commit or roll back that caller transaction first. An operation-owned SQLite failure rolls back its rows and metadata rewrites. This is logical SQLite atomicity, not crash/power-loss durability.
*   **Missing ids are untouched.** Empty or absent record ids are not identities: they are never rewritten, and `get_spectrum_by_id("")`, `get_triage_profile("")` and empty entries in `batch_get_arrays()` resolve to "not found" rather than raising an ambiguity error.
*   **Legacy stores.** Opening or inspecting a store never repairs it. If an identity lookup or spectrum iteration finds duplicate non-empty IDs, it raises `AmbiguousSpectrumIdError` instead of returning an arbitrary record. Repair explicitly with:

    ```python
    from pathlib import Path
    from MassFlow.database import SpectralDatabase

    store = SpectralDatabase(Path("library.db"))
    try:
        rewritten = store.disambiguate_record_ids()
        print(f"Rewrote {rewritten} duplicate IDs")
    finally:
        store.close()
    ```

    Repair is idempotent. It may change duplicate internal IDs; preserve a copy of the store and review source provenance before repair.
*   **Hybrid storage limitation.** The SQLite metadata rows and their Zarr references roll back together, so existing and retried records remain logically readable. Peak arrays appended before a failure are not transactionally removed; they remain unreachable trailing storage and later valid appends use later indices. This is not physical atomicity, and storage is not reclaimed automatically. Pure Zarr is not covered in the qualified stable contract. For `db merge` to experimental Zarr or hybrid output, there is no staged publication: records may be appended directly to the destination before a later failure, and an existing experimental destination can be partially modified. SQLite output is the qualified staged/atomic merge path; do not infer its failure semantics for experimental backends.

---

## Using the Database in Annotation

Once your `.db` file is built, simply point your `massflow_config.yaml` to it instead of the raw `.msp` file:

```yaml title="massflow_config.yaml"
input:
  input_path: "data/experiments/experiment.mzML"
  library_path: "results/master_library.db"  # store type is detected from .db
  format: "mzml"  # format of the query file, not of the library
```

Run `massflow annotate` as normal. The workflow will automatically detect the database and stream the binary spectra directly into the similarity engine.
