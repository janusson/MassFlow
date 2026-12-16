# YAML Configuration

MassFlow operates on a **Config-First** principle. Instead of writing custom Python scripts for every analysis, all operational parameters—from file paths to noise thresholds—are defined in a single YAML file.

This ensures your MS/MS annotation workflows are completely reproducible.

---

## Generating a Template

The easiest way to start is by letting the CLI generate a canonical configuration file for you:

```shell
uv run massflow init --output massflow_config.yaml
```

This creates a `massflow_config.yaml` file with sensible defaults for a classical similarity search.

---

## The Configuration Schema

The YAML configuration is broken down into modular sections. Under the hood, MassFlow uses `Pydantic` to strictly validate these fields before any processing begins.

### `project`
Defines high-level run metadata.

```yaml
project:
  name: "Standard_Annotation_Project"
  output_directory: "results/standard_analysis"
```
*   `name`: A descriptive string for your run.
*   `output_directory`: The folder where the resulting CSVs and YAML sidecar reports will be saved.

### `input`
Defines where MassFlow should look for your experimental data and your reference library.

```yaml
input:
  input_path: "data/experiments/experiment.mzML"
  # input_path: "data/experiments/" # Use this to process a whole folder
  library_path: "data/libraries/library.msp"
  format: "mzml"
  storage_backend: "sqlite"
```
*   `input_path`: The experimental file **or** directory to process. A directory is recursively scanned for supported spectral files.
*   `library_path`: The file path to your reference library (e.g., an `.msp` file or a MassFlow `.db` SQLite file).
*   `format`: (Optional) An explicit format hint. If omitted, MassFlow infers the format from the file extension.
*   `storage_backend`: (Optional) How the reference library is stored: `"sqlite"` (default, BLOB peak arrays), `"zarr"` (pure Zarr), or `"hybrid"` (SQLite metadata + chunked Zarr peak arrays). The setting has **one unambiguous meaning everywhere**: it selects the backend of the library store built for the run — `massflow db build`, the annotation pipeline (`prepare_library`), and the streaming server all honor it. Pre-existing store inputs (`.db`/`.sqlite`/`.zarr`) are opened directly in their own backend. The annotation layer consumes every backend through the single `SpectralStore` interface, so SQLite, Zarr, and hybrid libraries produce identical results (verified by `tests/test_storage_contract.py`).

### `processing`
Controls how spectra are cleaned and filtered *before* they are scored. See the [Processing & Filtering](processing.md) guide for deep dives into these toggles.

```yaml
processing:
  clean_metadata: true
  filter_by_intensity: true   # off by default and in the `massflow init` template
  noise_threshold: 1000.0     # absolute: set it against your data's intensity scale
  min_intensity: 0.0
  filter_min_peaks: true
  min_peaks: 5
```

### `similarity`
Defines the scoring algorithm and the strict chemical constraints required for a valid match. See the [Classical Similarity](similarity.md) guide.

```yaml
similarity:
  algorithm: "modified_cosine"   # the default
  search_domain: "hybrid"   # optional; per-algorithm compatibility default
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.6
  min_matched_peaks: 3
  fdr_threshold: 0.05
```
*   `algorithm`: The core engine. Default `"modified_cosine"`. Stable choices are `"cosine"`, `"modified_cosine"` and `"spectral_entropy"`; `"spec2vec"` and `"ms2deepscore"` require the `ml` extra; `"consensus"` and `"cascade"` combine multiple engines (see the [Similarity API](../api/similarity.md)).
*   `search_domain`: Candidate eligibility, separate from scoring. `"identity"` admits only references inside the MS1 precursor window; `"hybrid"` makes every reference a candidate (modified cosine may align a precursor shift). Omit to preserve the historical effective behaviour: `identity` for cosine and spectral entropy, `hybrid` for modified cosine. Explicit values require a classical algorithm. The default modified cosine therefore searches `hybrid` unless you set `"identity"`. See [Classical Similarity](similarity.md#candidate-search-domain).
*   `ms1_tolerance`: Precursor mass tolerance in `Da` for `identity` candidate eligibility.
*   `resolution_ppm`: Optional precursor mass tolerance in ppm for `identity` candidate eligibility; overrides `ms1_tolerance`. When both precursor masses are positive and finite, a pair is eligible if `abs(query_mz - reference_mz) / reference_mz * 1e6 <= resolution_ppm` in float64. The window is inclusive. Missing precursor metadata follows the existing bypass rules. Not applied in the `hybrid` domain.
*   `ms2_tolerance`: Fragment mass tolerance in `Da`. Must be positive for `spectral_entropy`.
*   `min_score`: The absolute minimum score required to keep a hit. Thresholds are algorithm-specific and not interchangeable.
*   `min_matched_peaks`: Minimum number of matched fragment peaks.
*   `fdr_threshold`: Legacy cutoff for numerical query-level target/decoy estimates. Those estimates are uncalibrated; the cutoff is not a controlled FDR guarantee.
*   `spectral_entropy_weighted`: Apply the Li et al. equation (3) intensity weighting to `spectral_entropy` (default `true`). Set `false` for unweighted equation (2).
*   `spectral_entropy_noise_threshold`: Explicit fraction-of-base-peak filter applied before entropy matching (default `0.01`; `0` keeps every positive peak).
*   `peak_assignment_top_n`: Generate verified peak assignments for at most this many retained results per query and streamed library chunk (default `5`; `0` disables).

Advanced `similarity` keys include `analog_search` (deprecated and inert), the `consensus_*` / `cascade_*` engine settings, the `hnsw_*` approximate-candidate retrieval knobs (requires the `hnsw` extra), and `ml_endpoints` for routing Spec2Vec/MS2DeepScore scoring to a remote REST/gRPC service with automatic fallback to the classical engines.

### `export`
Defines the output format.

```yaml
export:
  format: "csv"
```
*   `format`: `"csv"` (default, stable) or `"mztab"` (experimental, non-conformant mzTab-shaped table). Only CSV is in the stable v0.1 export contract. `mztab` does not claim mzTab-M standards conformance. (Other formats such as `fbmn` are documented in places but not implemented; see the [Results guide](results.md) and `docs/CAPABILITY_MATRIX.md`.)

### `workflow`
Reserved for future pipeline stages (peak picking, retention-time alignment, networking). It currently has **no active fields** — all orchestration is handled directly by the workflow module, and the stable annotation path runs on the `processing` + `similarity` sections alone.

---

## Configuration Validation

MassFlow validates the entire configuration **before any expensive
processing begins**, and rejects invalid configuration with
human-readable errors that include the YAML line number.

### Unknown keys are errors, never silent

Configuration models are strict: any key that is not part of the schema
fails validation immediately. A misspelled key such as

```yaml
similarity:
  ms2_tolerence: 0.02   # typo
```

produces:

```
Configuration validation failed:
Line 3, Key 'similarity -> ms2_tolerence': Unknown configuration key
'ms2_tolerence' under 'similarity'. Did you mean 'ms2_tolerance'?
```

No typo is silently ignored and no default is silently substituted.

### Invalid combinations fail at validation time

- `hnsw_enabled: true` requires `algorithm: "cascade"` (HNSW candidate
  retrieval only exists inside the cascade engine).
- `reduce_to_top_n_peaks: true` requires a positive `n_max` (otherwise the
  toggle would silently do nothing).
- `cascade_stages` must be a non-empty list of leaf engines (`cosine`,
  `modified_cosine`, `spec2vec`, `ms2deepscore`).
- `consensus_weights` keys must be leaf engines with positive weights.
- `fdr_threshold` and `min_score` must lie in `[0, 1]`.
- `ms2_tolerance` / `ms1_tolerance` / `rt_tolerance` must be non-negative.

### Relative paths resolve against the config file

All relative paths (`project.output_directory`, `input.input_path`,
`input.library_path`) are resolved **relative to the YAML file's
directory**, not the caller's current working directory. The same
configuration therefore behaves identically regardless of where the
`massflow` command is invoked from.

Legacy CWD-relative resolution can be restored explicitly with the
compatibility environment variable:

```bash
MASSFLOW_COMPAT_CWD_PATHS=1 massflow annotate --config massflow_config.yaml
```

Programmatically constructed configurations (no YAML file) keep their
paths untouched; relative paths then resolve against the process working
directory at use time.

### Normalized configuration in provenance

Every run writes the normalized configuration representation into
provenance:

- a run-level file `run_provenance.json` (counter-suffixed when a run
  shares an output directory) in the project output directory, written
  before any expensive processing begins;
- a `config:` section in every per-file `*.report.yaml` sidecar.

The representation contains the schema version, the absolute source
config path, the full effective configuration (all paths resolved), and
a `config_digest_sha256` over the canonical JSON, so any result can be
verified to have been produced by exactly the configuration it claims.


## Retention-time units and migration

Spectrum `retention_time` is always **seconds**. The tolerance has an explicit
unit; these settings accept a difference of at most 12 seconds (inclusive):

```yaml
similarity:
  rt_tolerance: 0.2
  rt_tolerance_unit: minutes
```

`rt_tolerance_unit: seconds` with `rt_tolerance: 12` is equivalent. A missing
tolerance disables the gate. Both values must have an interpretable retention
time for the gate to apply; missing, invalid, or conflicting times remain missing.

Existing configurations that set `rt_tolerance` without a unit retain the actual
legacy **seconds** behavior and log a migration warning. Earlier documentation
incorrectly called those values minutes. Set the unit explicitly after reviewing
the intended window; no automatic factor-of-60 change is made to saved settings.
The per-file report records the original tolerance and its effective seconds value.

Unit-aware normalization changes prepared-library metadata. MassFlow-managed raw
file generations are rebuilt only when the source content, the processing
fingerprint, or the backend changes; a generation an active run opened is never
rewritten. Existing explicit SQLite/Zarr libraries are not rewritten;
rebuild legacy libraries from the original files into new destinations before
relying on retention-time filtering. A unit lost before storage cannot be recovered
from its plain numeric value. Retention-time comparison also requires comparable
chromatographic methods; matching numeric units does not establish method transfer.

The current implementation uses processing-semantics revision 7. It includes
the precursor, fragment-window, charge/adduct, and record-identity corrections
from revision 4, canonical seconds and source-unit evidence (revision 5),
duplicate-fragment quarantine (revision 6), and mzML native IDs and scan
polarity (revision 7). A managed generation from any predecessor is not reused
and a new generation is published instead; the next unchanged run reuses it.
Explicit persistent stores retain the manual-rebuild requirement above.
