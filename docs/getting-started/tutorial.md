# Tutorial: A First Run with the Installed Package

!!! abstract "Goal"
    Run one complete, reproducible candidate-retrieval analysis with the
    installed `massflow` command, then read the result table and its
    provenance. Nothing here needs a source checkout.

!!! warning "Synthetic data, exploratory scope"
    The two library entries and two query spectra below are **constructed
    examples**, not measured reference standards. They exercise the workflow;
    they say nothing about identification accuracy. MassFlow `0.1.0a1` ranks
    library candidates by spectral similarity. It does not confirm molecular
    identity, and its target-decoy q-values are uncalibrated diagnostics.

---

## 1. Install

MassFlow requires Python 3.13. In a new, empty directory:

```shell
uv venv --python 3.13
uv pip install massflow-msms
source .venv/bin/activate
massflow --version
```

Until the package is published, install the wheel from a qualified release
artifact instead (`uv pip install massflow_msms-<version>-py3-none-any.whl`).

---

## 2. Create a library and a query file

Save this as `library.msp`. It holds two synthetic reference spectra.

```text title="library.msp"
NAME: Synthetic compound A
PRECURSORMZ: 250.1000
PRECURSORTYPE: [M+H]+
IONMODE: positive
Num Peaks: 4
91.0540 300
119.0490 1000
147.0440 650
232.0900 200

NAME: Synthetic compound B
PRECURSORMZ: 310.2000
PRECURSORTYPE: [M+H]+
IONMODE: positive
Num Peaks: 4
85.0280 500
129.0550 1000
183.0810 400
292.1900 150

```

Save this as `queries.mgf`. The first query is a noisy version of compound A;
the second resembles nothing in the library.

```text title="queries.mgf"
BEGIN IONS
TITLE=query_A_like
PEPMASS=250.1003
CHARGE=1+
IONMODE=positive
RTINSECONDS=95.0
91.0541 280
119.0489 1000
147.0442 610
232.0903 230
END IONS

BEGIN IONS
TITLE=query_unmatched
PEPMASS=410.3000
CHARGE=1+
IONMODE=positive
RTINSECONDS=140.0
101.0600 900
155.0700 1000
230.1200 300
END IONS
```

---

## 3. Write the configuration

Save this as `tutorial_config.yaml`. Relative paths are resolved against the
directory that contains the configuration file.

```yaml title="tutorial_config.yaml"
project:
  name: "first_run"
  output_directory: "results"

input:
  input_path: "queries.mgf"
  library_path: "library.msp"
  format: "mgf"

processing:
  clean_metadata: true
  normalize_intensity: true
  filter_min_peaks: true
  min_peaks: 3

similarity:
  # Precursor-gated cosine, set explicitly to keep this small example to
  # same-precursor candidates. The MassFlow default is "modified_cosine".
  algorithm: "cosine"
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.1
  min_matched_peaks: 3
  fdr_threshold: 1.0

export:
  format: "csv"
```

`massflow init` writes a fuller starting template with the same structure.
Unknown keys are rejected, so a misspelled setting fails loudly instead of being
ignored.

---

## 4. Run

```shell
massflow annotate --config tutorial_config.yaml
```

The run finishes with a **DEGRADED** status such as
`decoy_null_empty, fdr_uncalibrated`. That is expected and honest. A
two-spectrum library cannot produce a meaningful decoy null, so MassFlow
retains the score-ranked candidates and marks them as not confidence-filtered.
It does not invent an error rate.

---

## 5. Read the outputs

`results/` now contains:

| File | Contents |
|---|---|
| `queries_results.csv` | One row per retrieved candidate (`query_id`, `reference_name`, `score`, `matched_peaks`, `confidence_state` and further evidence columns), plus an empty-candidate row for every query that retrieved nothing |
| `queries_results.report.yaml` | Per-file counts, warnings, degraded-mode flags, the effective configuration and the confidence semantics |
| `run_provenance.json` | Configuration digest, resolved dependency versions, decoy seed and absolute input paths |
| `libraries/<generation id>/library_library.db` and `generation.json` | The immutable SQLite library generation built from `library.msp` for this run, and its build lineage |

For this example, the first query (`queries_query_0`) retrieves
`Synthetic compound A` with a cosine score of about 0.999 and 4 matched peaks,
and `confidence_state` is `unavailable`. The second query (`queries_query_1`)
has no library precursor inside the 0.02 Da window, so its row lists no
candidate. Query IDs come from the file name and the spectrum's position in the
file, so they stay stable when other spectra are rejected. Read the score as similarity evidence for a candidate, not as
an identification. See [Results](../user-guide/results.md) and
[Confidence Semantics](../user-guide/confidence-semantics.md) for every column.

Next, point `input_path` and `library_path` at your own open-format files
(mzML, mzXML, MGF, MSP, or a MassFlow SQLite library). To reuse a large library
across runs, build it once with [`massflow db build`](../user-guide/database.md).
