# MassFlow

**MassFlow** is a config-first Python toolkit for local, reproducible tandem mass spectrometry (MS/MS) annotation workflows. It is designed to be **dead easy to run** locally, producing highly reproducible scientific outputs.

!!! example "TL;DR - Dead easy to run"
    Run your entire annotation pipeline in just two commands:
    ```shell
    # 1. Generate a default config file
    uv run massflow init

    # 2. Run your annotation pipeline
    uv run massflow annotate --config massflow_config.yaml

    # 3. Or, run interactively and watch for file changes
    uv run massflow watch --config massflow_config.yaml
    ```

## Mission

MassFlow v0.1 delivers a reliable and easily configurable pipeline that takes open-format experimental spectra and reference libraries, applies standard `matchms` processing, performs classical similarity searching, and produces predictable tabular results.

We prioritize stability, predictability, and correct data handling over cutting-edge features.

---

## Stable vs. Experimental

| Surface | Status | Notes |
| --- | --- | --- |
| `massflow annotate --config ...` | **Stable** | Main documented workflow |
| YAML configuration | **Stable** | Standardized execution parameters |
| Open-format ingestion (`mzML`, `mzXML`, `MGF`, `MSP`) | **Stable** | Vendor raw formats rejected with an actionable error; `massflow convert` (experimental wrapper) can convert them externally |
| SQLite library workflows (`massflow db ...`) | **Stable** | Recommended for reusable local libraries. `db inspect` reports build lineage: input files, config hash, processing parameters, target-decoy configuration, and exact build timestamps (records written by `db build`, `db merge`, and annotate library-store builds) |
| `cosine` and `modified_cosine` | **Stable** | Best-supported classical scoring paths |
| CSV export | **Stable** | Main reporting surface, with YAML provenance reports. FBMN export is **not shipped** |
| mzTab-shaped export (`format: mztab`) | *Experimental* | Not mzTab-M standards-conformant: it uses MassFlow-specific SMH/SML columns and omits mandatory mzTab-M structure and `null` encoding. Retained for diagnostic interchange only; do not treat it as mzTab-M |
| Chemical metadata checks (fixed 5 ppm policy, theoretical isotopic envelopes) | **Stable** | Implemented in `MassFlow.models`/`cheminformatics`; enforced as a processing gate on spectra with declared structural claims in the classical `annotate`/`db build` paths (query rejections counted per file; raw reference-library violations abort `annotate`), plus the streaming ingestion gate. Spectra without structural claims are exempt. These software checks do not establish identification accuracy or a universal instrument tolerance |
| `massflow watch --config ...` | *Experimental* | Interactive live-reloading workflow (`[watch]` extra) |
| `massflow stream-server` | *Experimental* | Real-time gRPC streaming (loopback default, TLS/auth required for remote) |
| `massflow tui` | *Experimental* | Interactive terminal console (`[tui]` extra) |
| Advanced Engines (`spec2vec`, `ms2deepscore`, `consensus`, `cascade`) | *Experimental* | Higher setup and complex scientific validation; outside the stable support promise |
| GraphML networking & Visualization | *Planned* | Documented in places, **not implemented** — do not rely on it |
| Language Server (LSP) | Removed | The standalone LSP module is not part of the codebase; `docs/api/server.md` documents the removal |

---

## Why MassFlow?

MassFlow is designed specifically for domain experts (Analytical Chemists, Metabolomics Researchers) who just want their annotations to work, predictably and reliably.

1. **Stop writing ad-hoc scripts:** No more copy-pasting code from old projects. Keep all your noise thresholds and match tolerances in one easy-to-read, version-controlled YAML file.
2. **Use open formats directly:** Stop worrying about converters. Feed your `mzML`, `mzXML`, `MGF`, and `MSP` files directly into the pipeline, or use our `massflow convert` wrapper for vendor files.
3. **Keep large libraries off the heap:** instead of loading a 10 GB reference library into RAM on every run, build a local SQLite database once and query it from disk. Library-build and query speed are not benchmarked here; the retrieval numbers that are measured are in [`benchmarks/massbank-v1/RESULTS.md`](https://github.com/janusson/MassFlow/blob/main/benchmarks/massbank-v1/RESULTS.md).
4. **Protect your science:** We strictly enforce scientific constraints. MassFlow physically validates precursor masses against their theoretical exact mass and adduct to within a strict 5.0 ppm tolerance, preventing impossible matches.
5. **Easy Excel-ready exports:** Review your final annotations via standard, clean CSV files. We even provide a "receipt" alongside every CSV so you know exactly which settings produced it for your paper.

---

## Getting Started

Ready to dive in? Head over to the [Installation](getting-started/installation.md) and [Quickstart](getting-started/quickstart.md) guides to configure your first MS/MS annotation run.
