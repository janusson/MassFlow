# MassFlow

> **What this is.** A local-first MS/MS annotation engine. Ingest `mzML`/`mzXML`/`MGF`,
> search local MSP/SQLite libraries with classical spectral similarity, calibrate
> confidence with target-decoy FDR, export CSV/mzTab-M with a provenance sidecar
> per output file.
>
> **Status.** The v0.1 product surface is defined in
> [`docs/CAPABILITY_MATRIX.md`](docs/CAPABILITY_MATRIX.md), which governs where docs
> disagree. The stable paths (CLI, FDR, export) are gated by the test suite and
> coverage gate in CI.
>
> **The design commitment.** Every result travels with the parameters and inputs
> that produced it. A silently shrunk target pool is treated as corruption, not a
> warning — it aborts the run rather than biasing every query's FDR.

[![CI](https://github.com/janusson/MassFlow/actions/workflows/ci.yml/badge.svg)](https://github.com/janusson/MassFlow/actions/workflows/ci.yml)
[![Documentation](https://img.shields.io/badge/docs-available-blue.svg)](https://ericjanusson.ca/MassFlow/)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

**MassFlow searches small-molecule MS/MS spectra against local reference libraries.**

It produces spectral similarity scores, ranked candidate annotations, and
query-level numerical target/decoy estimates with provenance. These outputs are
not experimentally confirmed identities. Version 0.1.0 does not claim independent
identification validation or calibrated FDR. Those are deferred scientific
research goals, not prerequisites for publishing this exploratory
candidate-retrieval toolkit.

## 📊 Measured results

One frozen run on public spectral data, so retrieval behaviour can be judged on numbers rather than adjectives. The full record — cohort selection, parameters, artifact hashes and failures — is in [`benchmarks/massbank-v1/RESULTS.md`](benchmarks/massbank-v1/RESULTS.md).

**Cohort.** 100 attempted queries from a MassBank-derived archive, 99 eligible after one similarity-screened query was excluded; four arms (present-only and mixed present/absent, each with cosine and modified cosine); 6,345–6,917 references after the minimum-peak filter. Truth is the depositor-declared full InChIKey, not independently authenticated identity. Positive ESI [M+H]+ only.

| Arm | Top-1 | Top-5 | Absent truth given some candidate |
| --- | --- | --- | --- |
| Present · cosine | 52/99 (52.5%) | 53/99 (53.5%) | — |
| Present · modified cosine | 27/99 (27.3%) | 46/99 (46.5%) | — |
| Mixed · cosine | 26/49 (53.1%) | 27/49 (55.1%) | 2/50 |
| Mixed · modified cosine | 16/49 (32.7%) | 21/49 (42.9%) | 46/50 |

**Runtime.** About 14.8 s, 33.6 s, 10.8 s and 39.4 s per arm on macOS arm64 / Python 3.13, peak process RSS ~405–621 MB. Single machine, tests running concurrently: execution observations, not a controlled benchmark.

**What this does not show.**

- No arm supports a calibrated FDR. Surviving decoys were 0–1 per arm, so the confidence state is `unavailable` for both cosine arms and `estimated_uncalibrated` for both modified-cosine arms. The wrong-top-one fractions at the legacy q ≤ 0.05 diagnostic (5.5%, 70.7%, 10.3%, 82.4%) are observed false-discovery proportions in this frozen labelled cohort — descriptive, not a population error rate, and not a threshold to tune against.
- Modified cosine scores badly on an exact-structure endpoint because it admits precursor-shifted analogues: scientifically useful matches that are still wrong as an identity.
- One cohort, one instrument class (LC-ESI-QTOF), positive mode. No estimate of a general instrument, polarity or adduct effect follows from it.

The next steps this run requires are listed in the benchmark document. None of them are done.

---

## 🚀 Quick Start

Get from installation to your first results in three simple steps.

### 1. Installation
For the source checkout, install the committed dependencies with Python 3.13:
```shell
git clone https://github.com/janusson/MassFlow && cd MassFlow
uv python pin 3.13
uv sync --locked
```

### 2. Configure Your Project
Create a configuration, then set input/library/output paths and review its parameters:
```shell
uv run massflow init --output massflow_config.yaml
```
The configuration wizard and TUI are optional experimental conveniences.

### 3. Run Annotation
Start the analysis using the reviewed configuration file:
```shell
uv run massflow annotate --config massflow_config.yaml
```
*Your results are saved as CSV files in your output directory, accompanied by a provenance report for every file. The `mztab` export is an experimental, non-conformant mzTab-shaped table; it is not the supported release export.*

---

## 🔬 Scientific Integrity

MassFlow separates spectral similarity, candidate ranking, chemical plausibility
and statistical confidence. Passing software tests does not validate chemical
identification accuracy.

### Chemical plausibility

Declared formula/structure/adduct metadata can be checked against a fixed 5-ppm
precursor policy. Missing chemical context skips parts of that comparison;
externally supplied persistent libraries are trusted inputs. This is metadata
consistency checking, not proof of identity or a universal instrument specification.

### Confidence availability and limitations

The current estimator pools each query's best qualifying target and decoy scores.
Synthetic decoys preserve precursor metadata and permute/jitter fragments; their
ability to represent incorrect chemical matches has not been empirically validated.
No output is labelled statistically calibrated solely because decoys survive.

Results expose `confidence_state` (`estimated_uncalibrated`, `unavailable`, or
`invalid`), nullable `confidence_q_value`, methodology and limitations. With no
surviving decoys, the statistical estimate is unavailable. Historical `q_value`
and `p_value` columns and their filtering remain for compatibility; their empty-null
values are numerical rank diagnostics, not FDR estimates or error bounds.
A q-value is not the probability that an individual candidate is incorrect.
See [confidence semantics](docs/user-guide/confidence-semantics.md).

### Traceability

Provenance sidecars describe the library input, effective configuration and run
context. Source-spectrum identity must be unique and retained separately from
chemical identity. Legacy stores with missing/duplicate record identifiers need
curation or rebuilding; sidecars cannot reconstruct provenance already lost.

---

## 🛠️ The Toolset

### Interactive Console (TUI, experimental)
Prefer a visual interface over the command line? Launch the MassFlow TUI to explore your data interactively:
```shell
# Install the TUI extra (optional; experimental and not release-qualified)
uv sync --extra tui
uv run massflow tui
```
- **Browser:** Find and upload spectral files.
- **Viewer:** Inspect centroid stick plots with a metadata panel.
- **Review candidates:** Inspect search scores and mirror plots; these do not confirm identity.
- **Diagnostics:** Get plain-English fixes for data problems.

### Library Management
SQLite is the supported library baseline. Zarr/hybrid backends are experimental.
- **Build:** `uv run massflow db build` prepares raw libraries as inspectable local stores.
- **Inspect:** `uv run massflow db inspect` views the lineage and history of your library.

### Input preparation
The supported annotation path consumes open formats. Convert vendor data with an
external tool before annotation. MassFlow's ProteoWizard wrapper is experimental
and excluded from the supported 1.0 launch path.

---

## ⚙️ Technical Architecture (For Power Users)

MassFlow is intended for transparent local candidate retrieval and review.

- **Hybrid Storage (experimental):** Combines SQLite metadata with compressed Zarr arrays.
- **Approximate Search (experimental):** Optional HNSW candidate indexing requires separate recall measurements and stays off the supported launch path.
- **ML Boundary (experimental):** Optional learned scoring and remote services have separate model/training and confidence limitations.
- **Numba Acceleration (experimental):** Keep disabled until candidate-recall equivalence is qualified on the selected release version.

## Installation Details

MassFlow supports **Python >=3.13,<3.14**. Python 3.14 is not qualified. The distribution name is `massflow-msms`; the import package remains `MassFlow` and the CLI remains `massflow`.

### Core installation contract

A core installation is **not** RDKit-free. The locked `matchms` dependency requires `rdkit>=2024.3.5`, so `uv sync` or a package install pulls RDKit transitively even without the `chem` extra. The `chem` extra declares MassFlow’s own direct RDKit requirement for its cheminformatics APIs; it does not control whether RDKit is present.

MassFlow’s core annotation path retains guarded fallbacks when RDKit is unavailable, but that fallback-only environment is not the supported core installation contract. A genuinely RDKit-free core installation is not claimed with the current locked `matchms`.

```shell
# Install the committed environment from the lockfile
uv python pin 3.13 && uv sync --locked

# Optional extras (experimental; not part of the release qualification)
# Use individual extras rather than treating --all-extras as a support claim.
uv sync --extra tui    # Interactive console
uv sync --extra ml     # ML scoring engines
uv sync --extra hnsw   # Experimental approximate candidate indexing
uv sync --extra chem   # MassFlow direct chemistry APIs (RDKit is already transitive in core)
```

Only the core install is release-qualified. Optional extras (`ml`, `hnsw`, `watch`, `tui`, `chem`) are experimental/optional and are not exercised by the 0.1.0 release qualification. `uv sync --all-extras` is a developer convenience, not a support claim.

## Proposed 1.0 scope

See the [release-scope decision and go/no-go gates](docs/release/1.0-readiness.md). The current package remains 0.1.0; no official 1.0 release is approved by this document.

## License
MIT. See [LICENSE](LICENSE).

## Contact
For collaborative development or consulting in cheminformatics, please contact Dr. Eric Janusson at [ericjanusson@outlook.com](mailto:ericjanusson@outlook.com) or visit [ericjanusson.ca/contact](https://ericjanusson.ca/contact/).
