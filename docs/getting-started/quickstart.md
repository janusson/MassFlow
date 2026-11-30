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

## Optional synthetic example

For an optional synthetic example (not a substitute for measured-data validation), use the tutorial generator:

```shell
uv run python scripts/generate_tutorial_data.py
```

This creates a `tutorial/` directory with a reference library, example queries, and a YAML config. Review the synthetic inputs and configuration before running the candidate workflow.
The generator is a source-checkout-only repository development aid and is not bundled as a wheel resource; the installed-package workflow starts with `massflow init`. The unsupported `massflow tutorial` CLI command was removed.

For a complete walkthrough, see the [Usage Guide](../user-guide/usage.md).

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
uv run massflow init --output massflow_config.yaml

# Alternatively, use the interactive wizard for a guided setup:
uv run massflow config-wizard
```

Open `massflow_config.yaml` in your favorite text editor. It is pre-populated with standard `matchms` processing filters and the classical `cosine` similarity algorithm.

Update the `input` block to point to your files:

```yaml title="massflow_config.yaml"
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
  # Classical algorithm
  algorithm: "cosine"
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
uv run massflow annotate --config massflow_config.yaml
```

MassFlow will:
1. Load the YAML config and validate your file paths.
2. Ingest and process the reference library through the defined metadata and peak filters.
3. Discover your experimental queries and process them identically.
4. Score queries against chunked reference libraries.
5. Report numerical target/decoy confidence diagnostics with explicit evidence states; empirical calibration is not established.
6. Keep retained matches and export the results.

---

## 4. Interactive 'Watch' Mode

If you are actively tweaking your noise thresholds or similarity parameters, you don't need to manually re-run the `annotate` command every time. MassFlow provides an interactive live-reloading UI:

```shell
uv run massflow watch --config massflow_config.yaml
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
- The path to the original `massflow_config.yaml`.
- The exact parsed configurations (`processing`, `similarity`, `workflow`) that were applied.

This ensures you can always reproduce how a specific CSV was generated months later.
