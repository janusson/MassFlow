# Quickstart Guide

This guide walks through local MS/MS candidate retrieval and review using MassFlow's CLI workflow.

---

## Workflow at a Glance

```mermaid
graph LR
    Config[YAML Config] --> CLI{MassFlow CLI}
    Input[Input Files] --> CLI
    Library[Reference Library] --> CLI
    CLI --> Processed[Processed Spectra]
    Processed --> Sim[Similarity Search]
    Sim --> Filter[Candidate and Numeric-Estimate Filtering]
    Filter --> Out[CSV + YAML Report]
```

---

## Worked example: a synthetic MS/MS library search

From the repository root with Python 3.13 and uv:

```shell
uv sync --locked
uv run --locked python scripts/generate_tutorial_data.py
uv run --locked massflow annotate --config tutorial/tutorial_config.yaml
```

The generator writes a three-entry MSP library, four MGF queries, and YAML
configuration under `tutorial/`. Running it again replaces the generated input
files with the same fixed-seed data. The peak lists are fabricated. The
compound names identify fixture labels only.

The config explicitly selects precursor-gated cosine similarity (not the default modified cosine), 0.02 Da precursor and fragment windows,
and a minimum of three matched peaks. The CLI builds a local SQLite library
from the MSP and scores eligible references. In
`tutorial/results/tutorial_experimental_results.csv`, inspect
`query_source_index`, `reference_name`, `score` and `matched_peaks`:

| Query index | Top retained reference | Cosine (rounded) | Matched peaks |
| --- | --- | ---: | ---: |
| 0 | Testosterone | 0.9995 | 5 |
| 1 | Progesterone | 0.9974 | 5 |
| 2 | None (shifted precursor) | | |
| 3 | None (noise query) | | |

Check `tutorial_experimental_results.report.yaml` beside the CSV for applied
parameters, source provenance and confidence diagnostics. This fixture has
no qualifying decoy hits, so the report flags degraded confidence and the
CSV records `confidence_state=unavailable`. The non-restrictive legacy
`fdr_threshold: 1.0` setting allows the example to display candidate scores.
These scores demonstrate retrieval and export mechanics. Chemical identity
and calibrated false-discovery rates require independent validation.

The generator is available in the source checkout. For an installed package,
start with `massflow init` and supply your own inputs.


---

## 1. Choose Your Inputs

You need:
1.  **One experimental file** (e.g., `experiment.mzML`).
2.  **One reference library** (e.g., `library.msp` or an existing SQLite `.db` library).

!!! warning "Vendor Raw Formats"
    MassFlow core pipeline directly supports open formats. It **does not** implicitly convert vendor raw formats (like `.raw`, `.d`, `.wiff`, `.lcd`) during the annotation run.

    You must pre-convert vendor files to `.mzML` prior to running MassFlow. We provide a convenient wrapper command to do this using ProteoWizard's MSConvert (if installed on your system):
    ```shell
    uv run massflow convert --input data/raw/ --output data/experiments/
    ```

**Supported user-facing input formats:**
*   `.mzML`
*   `.mzXML`
*   `.MGF`
*   `.MSP`
*   `.db` / `.sqlite` (MassFlow native databases)

---

## 2. Create a Starter Configuration

MassFlow is a "config-first" toolkit. Rather than passing dozens of flags into the terminal, you manage your analysis via a single YAML file.

Generate a canonical starter configuration:

```shell
uv run massflow init --output my_config.yaml

# Alternatively, use the interactive wizard for a guided setup:
uv run massflow config-wizard
```

Open `my_config.yaml` in your favorite text editor. It is pre-populated with standard `matchms` processing filters and the default `modified_cosine` similarity algorithm. Modified cosine searches every reference, so it can return precursor-shifted analogues. Set `search_domain: "identity"` or `algorithm: "cosine"` to restrict candidates to the precursor tolerance, or select `algorithm: "spectral_entropy"` explicitly to use spectral entropy similarity.

Update the `input` block to point to your files:

```yaml title="my_config.yaml"
project:
  name: "Standard_Annotation_Project"
  output_directory: "results/standard_analysis"

input:
  # Mandatory paths to your spectral data
  input_path: "data/experiments/experiment.mzML"
  library_path: "data/libraries/library.msp"
  format: "mzml"

processing:
  # Standard filters (see the processing guide); absolute intensity
  # filtering stays off unless you enable it for your intensity scale.
  clean_metadata: true

similarity:
  # Default. "cosine" is precursor-gated; "spectral_entropy" is opt-in.
  algorithm: "modified_cosine"
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.6
  min_matched_peaks: 3
  fdr_threshold: 0.05

export:
  format: "csv"
```

!!! tip "Directories instead of files"
    If you have a batch of experimental files, you can point `input_path` to a folder instead of a single file. MassFlow will recursively process all supported spectral files in that folder in parallel.

---

## 3. Run the Annotation

Execute the core workflow by passing your configuration to the CLI:

```shell
uv run massflow annotate --config my_config.yaml
```

MassFlow will:
1. Load the YAML config and validate your file paths.
2. Ingest and process the reference library through the defined metadata and peak filters.
3. Discover your experimental queries and process them identically.
4. Score queries against chunked reference libraries.
5. Report numerical target/decoy confidence diagnostics with explicit diagnostic states; empirical calibration is not established.
6. Keep retained matches and export the results.

---

## 4. Interactive 'Watch' Mode

If you are actively tweaking your noise thresholds or similarity parameters, you don't need to manually re-run the `annotate` command every time. MassFlow provides an interactive live-reloading UI:

```shell
uv run massflow watch --config my_config.yaml
```

This launches a real-time Rich table in your terminal. Whenever you save changes to your files or configuration, MassFlow will automatically re-run the pipeline and update the results preview on your screen.

---

## 5. Check the Results

MassFlow writes one CSV report per experimental input file directly into `project.output_directory`.

If your input file was named `experiment.mzML`, expect two outputs:
1. `results/standard_analysis/experiment_results.csv`
2. `results/standard_analysis/experiment_results.report.yaml`

### The CSV Result Table
The CSV contains retained candidate rows with a similarity `score`, `matched_peaks`, source-record metadata, and an `Annotation_Status` category. Scores do not confirm chemical identity.

!!! note "Unmatched Queries"
    The CSV includes matched and unmatched query spectra. A query with no retained candidate still has a row with reference-specific fields blank. Historical q-value filtering can affect retention, but it is not validated FDR control.

```csv title="experiment_results.csv (Simplified No-Match Example)"
query_id,query_precursor_mz,reference_id,reference_name,score,Annotation_Status
example_query_0,304.0,,,,Unknown
```

### The Provenance Sidecar Report
The sidecar report (`.report.yaml`) acts as a hard link between your CSV results and the run conditions that produced it. It captures:

- When the analysis was run.
- Which query file and library file were used.
- The path to the original `my_config.yaml`.
- The exact parsed configurations (`processing`, `similarity`, `workflow`) that were applied.

Retain the source files, configuration and software version with the sidecar to reproduce the run.
