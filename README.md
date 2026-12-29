# MassFlow

**MassFlow is a local, chemically informed, information-theoretic MS/MS spectral library-search engine, with reproducible and inspectable analytical data.**

Built for tandem mass spectrometry (MS/MS), specifically small-molecule spectral library searching by mass spectrometrists and analytical chemists.

> **Current integrated baseline (`main`, not yet published).** Ingest open-format
> spectra, search local MSP/SQLite libraries with classical spectral similarity,
> and export ranked candidates and analytical data in CSV with provenance. The
> merged baseline adds weighted/unweighted spectral entropy similarity, explicit
> identity/hybrid candidate domains, and bounded verified peak assignments.
> These remain subject to benchmark acceptance, independent review and owner
> release approval; package version remains `0.1.0a1`.
>
> **Status.** The v0.1 product surface is defined in
> [`docs/CAPABILITY_MATRIX.md`](docs/CAPABILITY_MATRIX.md), which governs where docs
> disagree. The stable paths (CLI, uncalibrated confidence diagnostics, CSV export)
> are gated by the test suite and coverage gate in CI.
>
> **The design commitment.** Every result travels with the parameters and inputs
> that produced it. A silently shrunk target pool is treated as corruption, not a
> warning — it aborts the run rather than biasing every query's FDR.

[![CI](https://github.com/janusson/MassFlow/actions/workflows/ci.yml/badge.svg)](https://github.com/janusson/MassFlow/actions/workflows/ci.yml)
[![Documentation](https://img.shields.io/badge/docs-available-blue.svg)](https://ericjanusson.ca/MassFlow/)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

The integrated baseline supports classical cosine, modified cosine and
weighted/unweighted spectral entropy similarity, with candidate eligibility
declared separately as an identity (precursor-gated) or hybrid (all-reference)
search domain.

It produces spectral similarity scores, ranked candidate annotations, and
query-level numerical target/decoy diagnostics with provenance. These outputs are
not experimentally confirmed identities. Exploratory release `0.1.0a1` does not
claim independent identification validation or statistically calibrated FDR;
statistical FDR calibration and optional experimental capabilities (`[chem]`,
`[ml]`, `[hnsw]`, `[watch]`, `[tui]`, `mztab`, `consensus`, `cascade`, routing,
Zarr/hybrid stores, and streaming) remain outside the qualified release.

---

## 🚀 Quick Start

Run the [synthetic library search](docs/getting-started/quickstart.md#worked-example-a-synthetic-msms-library-search) for an executable example with MGF and MSP inputs, ranked CSV results, and a provenance sidecar. The [professional portfolio](https://ericjanusson.ca/projects/#massflow) describes the analytical use case. For your own data, follow the steps below.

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
uv run massflow init --output my_config.yaml
```
The configuration wizard and TUI are optional experimental conveniences.

### 3. Run Annotation
Start the analysis using the reviewed configuration file:
```shell
uv run massflow annotate --config my_config.yaml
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
- **Approximate Search (experimental):** Optional HNSW candidate indexing is default-off and has no recall guarantee; exact rescoring applies only to retrieved candidates. On the frozen MassBank diagnostic cohort at production defaults, measured recall is incomplete (cosine micro 0.955 / top-1 0.945; modified cosine micro 0.360 / top-1 0.620). See [HNSW documentation](docs/api/hnsw.md); issue #130 remains suspended pending an owner-accepted recall criterion and scope.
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

Only the core install is release-qualified. Optional extras (`ml`, `hnsw`, `watch`, `tui`, `chem`) are experimental/optional and are not exercised by the 0.1.0a1 release qualification. `uv sync --all-extras` is a developer convenience, not a support claim.

## MassFlow 1.0 — frozen scope

The default is modified cosine (owner decision, 2026-12-16), with cosine as a precursor-gated baseline and weighted/unweighted spectral entropy as opt-in advanced similarity methods. The default modified cosine searches the hybrid (all-reference) domain, so it can return precursor-shifted analogues, including for compounds absent from the library; set `search_domain: "identity"` or `algorithm: "cosine"` for precursor-gated searches. The release focuses on reliable local spectral searching, transparent match data, reproducibility and inspectable results. MassFlow does not establish molecular identity or calibrated FDR. Experimental features are not release prerequisites.

The [owner-approved vision and completion boundary](AGENTS.md#0-owner-approved-product-vision-and-completion-boundary-2026-12-08) governs future work. The [capability matrix](docs/CAPABILITY_MATRIX.md) describes current support. The current package is exploratory pre-release `0.1.0a1`; 1.0 is not yet qualified or approved. MassFlow is in maintenance mode: accepted work is limited to demonstrated defects, security, required compatibility and essential documentation corrections. The open 1.0 gates are listed in the [1.0 preparation checklist](docs/release/1.0-preparation.md).

## License
MIT. See [LICENSE](LICENSE).

## Contact
For collaborative development or consulting in cheminformatics, please contact Dr. Eric Janusson at [ericjanusson@outlook.com](mailto:ericjanusson@outlook.com) or visit [ericjanusson.ca/contact](https://ericjanusson.ca/contact/).
