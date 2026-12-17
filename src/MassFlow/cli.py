"""
Command-line entry points for MassFlow.

This module defines the user-facing CLI for running MassFlow in a reproducible,
configuration-driven way. It wires together argument parsing, logging, and
dispatch for the major operational surfaces in the package:

- ``annotate`` for the end-to-end annotation workflow.
- ``watch`` for interactive, live-updating spectral annotation.
- ``init`` for generating a starter YAML configuration.
- ``db`` subcommands for building, inspecting, and merging SQLite libraries.
"""

from __future__ import annotations

import logging
import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Any, List, Literal, Optional

import typer
from rich.console import Console
from rich.table import Table
from rich.text import Text

from MassFlow import __version__
from MassFlow.diagnostics import RejectionEvent, raw_rejection_category
from MassFlow.log_config import setup_structured_logging
from MassFlow.tui.diagnostics import suggest_fix

app = typer.Typer(
    help="MassFlow: local, chemically informed MS/MS spectral library searching with reproducible, inspectable results and provenance.",
    no_args_is_help=True,
    add_completion=False,
)

db_app = typer.Typer(help="Manage local SQLite spectral libraries.")
app.add_typer(db_app, name="db")

logger = logging.getLogger(__name__)
console = Console()


# ---------------------------------------------------------------------------
# Failure rendering: human-first errors with a plain-English fix, mirroring
# MassFlow.tui.diagnostics (hints are printed, never raw tracebacks).
# ---------------------------------------------------------------------------


def _console_safe(text: str) -> str:
    """Escape rich-markup brackets so plain text renders literally."""
    return text.replace("[", "\\[")


def _print_run_failure(label: str, exception: BaseException) -> None:
    """Print a run failure with an actionable fix hint when one is known."""
    console.print(f"[bold red]✗ {label}:[/bold red] {_console_safe(str(exception))}")
    hint = suggest_fix(exception)
    if hint:
        console.print(f"[yellow]  fix: {_console_safe(hint)}[/yellow]")


# ---------------------------------------------------------------------------
# Database-command pre-flight checks: fail before any store is created.
# ---------------------------------------------------------------------------


def _preflight_db_build_source(source: Path) -> None:
    """Validate a ``db build --input`` source before the output store exists.

    A vendor raw or otherwise unloadable input currently fails *after*
    ``create_spectral_store`` has already created the output database,
    leaving an empty ``.db``/``.zarr`` behind. These checks raise the same
    errors the loader would raise (same class, same message) but before any
    output file is created.
    """
    from MassFlow import io

    if not source.exists():
        raise FileNotFoundError(f"Input path does not exist: {source}")
    if io.is_vendor_raw(source):
        raise io.UnsupportedVendorFormatError(io.VENDOR_FORMAT_ERROR_MESSAGE)
    if not io.is_loadable_spectral_input(source):
        raise ValueError(
            f"Unsupported db build input: {source}. MassFlow builds from "
            f"open-format spectral files (.msp, .mgf, .mzML, .mzXML) and "
            f"MassFlow stores (.db, .sqlite, .zarr); proprietary vendor "
            f"formats must be converted first (massflow convert)."
        )


def _preflight_db_merge_inputs(input_paths: List[Path]) -> None:
    """Validate ``db merge --inputs`` before the output store is created.

    Each input must exist and be a MassFlow store; a missing path would
    otherwise be silently *created* as an empty SQLite file by the open
    call, corrupting the merge with phantom empty inputs.
    """
    from MassFlow import io

    for input_path in input_paths:
        if not input_path.exists():
            raise FileNotFoundError(f"Input database does not exist: {input_path}")
        if not io.is_store_input(input_path):
            raise ValueError(
                f"Merge input is not a MassFlow database: {input_path} "
                f"(expected .db/.sqlite/.zarr store)."
            )


def _sqlite_sidecar_paths(database_path: Path) -> list[Path]:
    """Return the journal sidecar paths SQLite may leave beside a database."""
    return [
        database_path.with_name(database_path.name + suffix)
        for suffix in ("-wal", "-shm", "-journal")
    ]


def _discard_sqlite_merge_stage(stage_path: Path) -> None:
    """Remove a staging database and any journal sidecars it produced."""
    for path in [stage_path, *_sqlite_sidecar_paths(stage_path)]:
        path.unlink(missing_ok=True)


def _create_sqlite_merge_stage(destination: Path) -> Path:
    """Create the staging database a SQLite ``db merge`` builds into.

    The staging file lives in the destination's directory so that publishing
    it is a single atomic rename on one filesystem. When the destination
    already exists, it is snapshotted with SQLite's online backup API instead
    of being copied as bytes: a byte copy of a WAL database omits committed
    pages that still live in the ``-wal`` sidecar, whereas the backup API
    reads a consistent snapshot through a connection and includes them. The
    destination itself is opened read-only and is never modified.
    """
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    file_descriptor, stage_name = tempfile.mkstemp(
        suffix=".db",
        prefix="massflow_merge_",
        dir=destination.parent,
    )
    os.close(file_descriptor)
    stage_path = Path(stage_name)

    if destination.is_dir():
        _discard_sqlite_merge_stage(stage_path)
        raise IsADirectoryError(f"Merge output is a directory: {destination}")

    if not destination.exists():
        # Drop the empty file mkstemp created; the store creates the database.
        stage_path.unlink()
        return stage_path

    try:
        source_connection = sqlite3.connect(
            destination.resolve().as_uri() + "?mode=ro", uri=True
        )
        try:
            stage_connection = sqlite3.connect(stage_path)
            try:
                source_connection.backup(stage_connection)
            finally:
                stage_connection.close()
        finally:
            source_connection.close()
    except BaseException:
        _discard_sqlite_merge_stage(stage_path)
        raise

    return stage_path


def _publish_sqlite_merge_stage(stage_path: Path, destination: Path) -> None:
    """Publish a fully built staging database as *destination*.

    Publication is a required postcondition of a successful merge, so a
    staging database that is missing or is not a usable SQLite store raises
    instead of leaving the destination silently unwritten.

    Notes
    -----
    The staged file is made self-contained before it replaces the
    destination: a WAL-mode database keeps committed pages in its ``-wal``
    sidecar until checkpointed, so renaming it without the sidecar would
    publish an incomplete file. Journal sidecars of the *replaced* database
    are removed only after the rename, because SQLite would otherwise replay
    those stale frames over the new file; removing them first would corrupt
    the existing destination if the rename then failed.
    """
    stage_path = Path(stage_path)
    destination = Path(destination)

    if not stage_path.is_file():
        raise FileNotFoundError(
            "Staging database is missing; refusing to report a successful "
            f"merge without publishing {destination}: {stage_path}"
        )

    connection = sqlite3.connect(stage_path)
    try:
        journal_mode = connection.execute("PRAGMA journal_mode=DELETE").fetchone()
        if journal_mode is None or str(journal_mode[0]).lower() != "delete":
            raise RuntimeError(
                "Could not checkpoint the staging database to a self-contained "
                f"file (journal mode {journal_mode!r}): {stage_path}"
            )
        has_spectra_table = connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'spectra'"
        ).fetchone()
        if has_spectra_table is None:
            raise RuntimeError(
                f"Staging database is not a usable MassFlow store: {stage_path}"
            )
    finally:
        connection.close()

    os.replace(stage_path, destination)
    for sidecar in _sqlite_sidecar_paths(destination):
        sidecar.unlink(missing_ok=True)


def setup_logging() -> None:
    """Configure process-wide logging for CLI execution."""
    setup_structured_logging(level=logging.INFO)


def version_callback(value: bool):
    if value:
        typer.echo(f"MassFlow version: {__version__}")
        raise typer.Exit()


@app.callback()
def main_callback(
    version: Optional[bool] = typer.Option(
        None, "--version", callback=version_callback, help="Show version."
    ),
):
    """
    MassFlow: local, chemically informed MS/MS spectral library searching with
    reproducible, inspectable results and provenance.
    """
    setup_logging()


@app.command("config-wizard")
def run_config_wizard(
    output: str = typer.Option(
        "massflow_config.yaml",
        "--output",
        help="Path where the configuration YAML should be created.",
    ),
    force: bool = typer.Option(
        False,
        "--force",
        help="Overwrite existing configuration if it exists.",
    ),
):
    """Interactively guide the user through creating a MassFlow configuration file."""
    from MassFlow.wizard import run_config_wizard as wizard_impl

    output_path = Path(output)
    if output_path.exists() and not force:
        logger.error(
            f"Configuration file already exists at {output_path}. Use --force to overwrite."
        )
        raise typer.Exit(1)
    try:
        wizard_impl(output_path)
    except Exception as e:
        logger.error(f"Configuration wizard failed: {e}")
        raise typer.Exit(1)


@app.command("init")
def run_init(
    output: str = typer.Option(
        "massflow_config.yaml",
        "--output",
        help="Path where the configuration YAML should be created.",
    ),
    force: bool = typer.Option(
        False, "--force", help="Overwrite existing configuration if it exists."
    ),
):
    """Generate a standardized MassFlow configuration template."""
    output_path = Path(output)
    if output_path.exists() and not force:
        logger.error(
            f"Configuration file already exists at {output_path}. Use --force to overwrite."
        )
        raise typer.Exit(1)

    template = """project:
  name: "My_MassFlow_Analysis"
  output_directory: "results/run_01"

input:
  input_path: "../MassFlow_Data/experiments/"
  library_path: "../MassFlow_Data/libraries/example_library.msp"
  format: "mzml"

processing:
  clean_metadata: true
  # Absolute intensity filtering is off, as in the model defaults.
  # noise_threshold is in the data's own intensity units: libraries scaled
  # to a maximum of 999 or 100 lose every peak at 1000. Enable it only after
  # checking the intensity scale of both queries and library.
  filter_by_intensity: false
  noise_threshold: 1000.0
  reduce_to_top_n_peaks: true
  n_max: 100
  normalize_intensity: true

similarity:
  # Default since 1.0: modified cosine. Omitting search_domain gives the
  # modified-cosine "hybrid" domain (every reference is a candidate, so
  # precursor-shifted analogues can be returned). Set search_domain:
  # "identity" to keep only references inside the precursor window.
  algorithm: "modified_cosine"
  ms1_tolerance: 0.02
  ms2_tolerance: 0.02
  min_score: 0.7
  min_matched_peaks: 3
  fdr_threshold: 0.05

export:
  format: "csv"
"""
    try:
        with open(output_path, "w") as f:
            f.write(template)
        logger.info(f"Initialized new MassFlow configuration at: {output_path}")
        console.print(
            f"[bold green]✓ Initialized new configuration at {output_path}[/bold green]"
        )
    except Exception as e:
        logger.error(f"Failed to initialize configuration: {e}")
        raise typer.Exit(1)


@app.command("annotate")
def run_annotate(
    config: str = typer.Option(
        ..., "--config", help="Path to configuration YAML file."
    ),
    build_library_store: bool = typer.Option(
        False,
        "--build-library-store",
        help="Prepare or reuse the configured library store, then exit without annotating queries.",
    ),
) -> None:
    """Run annotation or prepare its library store from a YAML configuration.

    Parameters
    ----------
    config : str
        Path to the pipeline YAML configuration.
    build_library_store : bool
        Prepare only the reference library; do not load or score queries.

    Returns
    -------
    None

    Examples
    --------
    ``massflow annotate --config config.yaml --build-library-store``
    """
    from MassFlow.config import MassFlowConfig
    from MassFlow.workflow import (
        experimental_surface_flags,
        optional_extra_warnings,
        run_annotation_pipeline,
    )

    try:
        cfg = MassFlowConfig.from_yaml(config)

        if build_library_store:
            from MassFlow.library import prepare_library

            if cfg.input.library_path is None:
                raise ValueError("Library path not specified in configuration.")
            _preflight_db_build_source(Path(cfg.input.library_path))
            library_spec, spectrum_count = prepare_library(cfg, cfg.output_directory)
            if spectrum_count == 0:
                raise ValueError("No valid spectra found in library.")
            console.print(
                "[bold green]✓ Library store ready:[/bold green] "
                f"{_console_safe(str(library_spec.path))} "
                f"({library_spec.storage_backend}, {spectrum_count} spectra)"
            )
            return

        # Package boundary: experimental engine/routing/HNSW/remote-ML
        # surfaces must be visibly flagged at the CLI, never silent.
        experimental_flags = experimental_surface_flags(cfg)
        if experimental_flags:
            console.print(
                "[bold yellow]⚠ EXPERIMENTAL SURFACES ACTIVE:[/bold yellow] "
                + ", ".join(experimental_flags)
                + "\n  This run uses features outside the stable MassFlow "
                "product contract (docs/CAPABILITY_MATRIX.md); treat its "
                "output accordingly."
            )

        # Optional-extras warnings (e.g. a meta-engine configured without
        # massflow-msms[ml], or cascade + hnsw_enabled without massflow-msms[hnsw])
        # print the plain-English install fix before the run starts. The
        # pipeline's own pre-flight then validates files/engine availability
        # and fails fast with the same style of message.
        for warning in optional_extra_warnings(cfg):
            console.print(f"[bold yellow]⚠ {_console_safe(warning)}[/bold yellow]")

        results = run_annotation_pipeline(cfg, config_path=config)
    except Exception as e:
        logger.error(f"Annotation failed: {e}")
        _print_run_failure("Annotation failed", e)
        raise typer.Exit(1)

    # Failure model: the CLI exit status reflects the run outcome. A file
    # that failed must never be reported as a clean success.
    n_failed = sum(1 for r in results if r.status == "failed")
    n_degraded = sum(1 for r in results if r.status == "degraded")
    n_ok = len(results) - n_failed - n_degraded

    for r in results:
        if r.status == "failed":
            console.print(
                f"[bold red]✗ FAILED[/bold red] {r.input_path}: "
                f"{'; '.join(r.fatal_errors)}"
            )
        elif r.status == "degraded":
            console.print(
                f"[bold yellow]⚠ DEGRADED[/bold yellow] {r.input_path}: "
                f"{', '.join(r.degraded_mode_flags)}"
            )
        else:
            console.print(
                f"[bold green]✓ {r.input_path}[/bold green]: "
                f"{r.hits_produced} hit(s), {r.spectra_loaded} spectra loaded, "
                f"{r.spectra_rejected} rejected"
            )

    if n_failed > 0:
        console.print(
            f"[bold red]✗ Annotation incomplete: {n_failed} file(s) failed, "
            f"{n_degraded} degraded, {n_ok} succeeded. "
            f"Failure reports written to {cfg.project.output_directory}.[/bold red]"
        )
        raise typer.Exit(1)

    if n_degraded > 0:
        console.print(
            f"[bold yellow]⚠ Annotation finished with {n_degraded} degraded "
            f"file(s); check the report sidecars for details.[/bold yellow]"
        )

    console.print(
        f"[bold green]✓ Annotation complete![/bold green] Results saved to {cfg.project.output_directory}"
    )


@app.command("convert")
def run_convert(
    input: str = typer.Option(
        ...,
        "--input",
        help="Path to input directory containing vendor files (.raw, .d).",
    ),
    output: str = typer.Option(
        ..., "--output", help="Path to output directory for converted .mzML files."
    ),
):
    """Convert vendor raw files to open formats (mzML) using ProteoWizard msconvert.

    EXPERIMENTAL: this is a thin wrapper around the external ProteoWizard
    ``msconvert`` binary. The annotation pipeline itself rejects vendor
    formats (UnsupportedVendorFormatError) and never uses this converter
    internally.
    """
    from MassFlow.convert import MSConvertNotFoundError, convert_directory

    input_path = Path(input)
    output_path = Path(output)

    if not input_path.is_dir():
        logger.error(f"Input path {input_path} is not a directory.")
        raise typer.Exit(1)

    try:
        count = convert_directory(input_path, output_path)
        console.print(
            f"[bold green]✓ Successfully converted {count} files.[/bold green]"
        )
    except MSConvertNotFoundError as e:
        logger.error(str(e))
        _print_run_failure("Conversion failed", e)
        raise typer.Exit(1)
    except Exception as e:
        logger.error(f"Conversion failed: {e}")
        _print_run_failure("Conversion failed", e)
        raise typer.Exit(1)


@db_app.command("build")
def run_db_build(
    input: str = typer.Option(
        ..., "--input", help="Path to input spectral library file."
    ),
    output: str = typer.Option(
        ...,
        "--output",
        help="Path to output database file (.db for SQLite, .zarr directory for Zarr).",
    ),
    config: str = typer.Option(
        ...,
        "--config",
        help="Path to configuration YAML file for processing parameters.",
    ),
    category: str = typer.Option(
        "default", "--category", help="Tag for categorization inside the database."
    ),
    backend: str = typer.Option(
        "sqlite",
        "--backend",
        help="Storage backend: 'sqlite' (default), 'zarr', or 'hybrid'.",
    ),
):
    """Process a raw library file and store it in an optimized database."""
    try:
        from MassFlow import io, processing
        from MassFlow.config import MassFlowConfig
        from MassFlow.storage import create_spectral_store

        logger.info(f"Loading configuration from {config}")
        cfg = MassFlowConfig.from_yaml(config)

        # Resolve backend from config if available, CLI flag takes precedence
        effective_backend = backend
        if backend == "sqlite" and cfg.input.storage_backend != "sqlite":
            effective_backend = cfg.input.storage_backend

        # Pre-flight: validate the source BEFORE the output store is created.
        # A vendor raw or unloadable input must not leave an empty database
        # file behind after failing.
        _preflight_db_build_source(Path(input))

        logger.info(f"Initializing {effective_backend} store at {output}")
        store = create_spectral_store(Path(output), backend=effective_backend)

        logger.info(f"Streaming and processing spectra from {input}")
        ingestion_rejections: dict[str, int] = {}

        def _collect_ingestion_rejection(event: RejectionEvent) -> None:
            category = raw_rejection_category(event)
            ingestion_rejections[category] = ingestion_rejections.get(category, 0) + 1

        raw_spectra = io.load_spectra(
            Path(input),
            assign_record_ids=True,
            diagnostic_reporter=_collect_ingestion_rejection,
        )
        cleaned_spectra = processing.process_spectra(raw_spectra, cfg.processing)

        from MassFlow.library import EmptyPeakCounter, log_empty_reference_spectra

        empty_counter = EmptyPeakCounter()
        added = store.add_spectra(
            empty_counter.wrap(cleaned_spectra), category=category
        )
        log_empty_reference_spectra(empty_counter.count, added, Path(input))
        if ingestion_rejections:
            from MassFlow.library import summarize_rejection_reasons

            logger.warning(
                "Quarantined %d spectra during raw ingestion of %s: %s",
                sum(ingestion_rejections.values()),
                input,
                summarize_rejection_reasons(ingestion_rejections),
            )
        if added == 0:
            store.close()
            raise ValueError(f"No valid spectra were extracted from {input}.")

        # Record the build in the store's provenance history (source file,
        # config hash, processing parameters, exact timestamp) so `db
        # inspect` and annotation sidecars can trace this database's lineage.
        from MassFlow.database import record_library_build_provenance
        from MassFlow.library import processing_fingerprint

        normalized = cfg.normalized_config()
        build_id = record_library_build_provenance(
            store,
            logger_tag=f"db build {output}",
            source_path=Path(input),
            spectrum_count=added,
            category=category,
            storage_backend=effective_backend,
            processing_config=cfg.processing.model_dump(mode="json"),
            similarity_config=cfg.similarity.model_dump(mode="json"),
            processing_fingerprint=processing_fingerprint(cfg.processing),
            config_digest_sha256=normalized["config_digest_sha256"],
            details=(
                {
                    **(
                        {"raw_ingestion_rejections": dict(ingestion_rejections)}
                        if ingestion_rejections
                        else {}
                    ),
                    **(
                        {"empty_references_after_processing": empty_counter.count}
                        if empty_counter.count
                        else {}
                    ),
                }
                or None
            ),
        )
        store.close()

        logger.info("Recorded library build #%s in %s.", build_id, output)

        console.print(
            f"[bold green]✓ Successfully processed and added {added} spectra to {output}.[/bold green]"
        )
    except Exception as e:
        logger.error(f"Database build failed: {e}", exc_info=True)
        _print_run_failure("Database build failed", e)
        raise typer.Exit(1)


def _print_store_provenance(store: Any) -> None:
    """Print the provenance / lineage sections of ``db inspect``.

    SQLite-backed stores (``sqlite`` / ``hybrid``) record a store_meta
    block (schema version, first-open timestamp) and a library-build history
    (input files, config hash, processing parameters, exact build
    timestamps, and recorded target-decoy configuration). Pure Zarr stores
    do not carry this history.
    """
    if not hasattr(store, "get_library_builds"):
        console.print(
            "[yellow]Build history is recorded for SQLite-backed stores "
            "(sqlite/hybrid); this backend does not keep library-build "
            "provenance.[/yellow]"
        )
        return

    meta_table = Table(title="Store Metadata", show_header=False)
    meta_table.add_column("Property", style="cyan", no_wrap=True)
    meta_table.add_column("Value", style="magenta")
    backend_info = store.backend_provenance()
    meta_table.add_row("Backend", str(backend_info.get("backend", "unknown")))
    try:
        meta_table.add_row("Schema Version", str(store.get_schema_version()))
    except Exception:
        meta_table.add_row("Schema Version", "unknown")
    created_at = None
    try:
        created_at = store.get_store_created_at()
    except Exception:
        created_at = None
    if created_at:
        meta_table.add_row("Created At (UTC)", created_at)
    else:
        meta_table.add_row(
            "Created At (UTC)",
            "(pre-provenance database; re-open records it)",
        )
    console.print(meta_table)

    builds = store.get_library_builds(limit=25)
    if not builds:
        console.print(
            "[yellow]No recorded library build history for this store. Rebuild "
            "it with `massflow db build` (or re-run `massflow annotate` on the "
            "raw library) to record its lineage.[/yellow]"
        )
        return

    history_table = Table(title="Library Build History", header_style="bold cyan")
    for column in (
        "#",
        "Built At (UTC)",
        "Category",
        "Spectra",
        "Backend",
        "Source",
        "Config Digest (sha256)",
        "Version",
    ):
        justify: Literal["right", "left"] = "right" if column == "Spectra" else "left"
        if column in ("Source", "Config Digest (sha256)"):
            # Long values wrap across lines instead of being truncated.
            history_table.add_column(column, justify=justify, overflow="fold")
        else:
            history_table.add_column(column, justify=justify)
    for build in builds:
        source = build.get("source_path")
        if not source:
            details = build.get("details") or {}
            merged_sources = (
                details.get("merged_sources") if isinstance(details, dict) else None
            )
            source = (
                f"(merge of {len(merged_sources)} input database(s))"
                if isinstance(merged_sources, list)
                else "(merge)"
            )
        history_table.add_row(
            str(build.get("id", "?")),
            str(build.get("built_at", "?")),
            str(build.get("category", "?")),
            str(build.get("spectrum_count", "?")),
            str(build.get("storage_backend", "?")),
            source,
            str(build.get("config_digest_sha256") or "(not recorded)"),
            str(build.get("massflow_version") or "(not recorded)"),
        )
    console.print(history_table)

    latest = builds[0]

    # Merges additionally list their exact input databases.
    details = latest.get("details")
    merged_sources = (
        details.get("merged_sources") if isinstance(details, dict) else None
    )
    if isinstance(merged_sources, list) and merged_sources:
        merge_table = Table(title="Merge Inputs", header_style="bold cyan")
        for column in ("Input Database", "Backend", "Spectra Added"):
            merge_table.add_column(column)
        for source in merged_sources:
            if not isinstance(source, dict):
                continue
            merge_table.add_row(
                str(source.get("path", "?")),
                str(source.get("backend", "?")),
                str(source.get("spectra_added", "?")),
            )
        console.print(merge_table)

    processing_config = latest.get("processing_config")
    if isinstance(processing_config, dict):
        params_table = Table(title="Processing Parameters", show_header=False)
        params_table.add_column("Parameter", style="cyan", no_wrap=True)
        params_table.add_column("Value", style="magenta")
        for key in (
            "min_peaks",
            "noise_threshold",
            "filter_by_intensity",
            "filter_min_peaks",
            "filter_by_mz",
            "mz_min",
            "mz_max",
            "reduce_to_top_n_peaks",
            "n_max",
            "normalize_intensity",
            "decoy_min_relative_intensity",
            "decoy_mz_shift_da",
        ):
            if key in processing_config:
                params_table.add_row(key, str(processing_config[key]))
        console.print(params_table)

    similarity_config = latest.get("similarity_config")
    if isinstance(similarity_config, dict):
        tdc_table = Table(title="Target-Decoy Configuration", show_header=False)
        tdc_table.add_column("Parameter", style="cyan", no_wrap=True)
        tdc_table.add_column("Value", style="magenta")
        for key in (
            "algorithm",
            "search_domain",
            "fdr_threshold",
            "ms1_tolerance",
            "ms2_tolerance",
            "min_score",
            "min_matched_peaks",
            "spectral_entropy_weighted",
            "spectral_entropy_noise_threshold",
            "peak_assignment_top_n",
            "enable_routing",
        ):
            if key in similarity_config:
                tdc_table.add_row(key, str(similarity_config[key]))
        console.print(tdc_table)


@db_app.command("inspect")
def run_db_inspect(
    file: str = typer.Argument(
        ..., help="Spectral database file (.db or .zarr directory)."
    ),
):
    """Inspect a local spectral database: contents, health, and lineage.

    In addition to spectrum statistics, SQLite-backed stores report their
    build history: input files used, config hash, processing parameters,
    exact build timestamps, and the recorded target-decoy configuration.
    """
    try:
        from MassFlow.storage import create_spectral_store

        # Auto-detect backend from path. A hybrid database is a SQLite file
        # with a sibling `<stem>.zarr` array store.
        path = Path(file)
        if path.suffix == ".zarr" or (path.is_dir() and (path / ".zgroup").exists()):
            backend = "zarr"
        elif path.with_suffix(".zarr").is_dir():
            backend = "hybrid"
        else:
            backend = "sqlite"

        store = create_spectral_store(path, backend=backend)
        total = store.get_total_spectra_count()

        table = Table(title=f"Database Inspection: {file}", show_header=False)
        table.add_column("Property", style="cyan", no_wrap=True)
        table.add_column("Value", style="magenta")

        if total == 0:
            table.add_row("Status", "Empty (0 spectra)")
            console.print(table)
        else:
            mz_min, mz_max = store.get_precursor_mz_range()
            cat_counts = store.get_category_counts()

            table.add_row("Total Spectra", str(total))
            table.add_row("Precursor m/z Range", f"{mz_min:.4f} to {mz_max:.4f}")

            console.print(table)

            cat_table = Table(title="Categories")
            cat_table.add_column("Category", style="cyan")
            cat_table.add_column("Count", justify="right", style="green")

            if cat_counts:
                for cat, count in cat_counts.items():
                    cat_table.add_row(cat, str(count))
            else:
                cat_table.add_row("(None)", "0")

            console.print(cat_table)

        # Lineage: store metadata, build history, processing parameters, and
        # the recorded target-decoy configuration.
        _print_store_provenance(store)

    except Exception as e:
        logger.error(f"Database inspection failed: {e}", exc_info=True)
        _print_run_failure("Database inspection failed", e)
        raise typer.Exit(1)


def _input_revision(input_path: Path, backend: str) -> Optional[int]:
    """Oldest processing-semantics revision of a merge input, or None if unknown."""
    if backend != "sqlite":
        return None
    try:
        from MassFlow.library import store_processing_revision

        return store_processing_revision(input_path)
    except Exception:  # provenance is advisory; an unreadable input stays unknown
        logger.debug("Could not read build provenance of %s", input_path, exc_info=True)
        return None


@db_app.command("merge")
def run_db_merge(
    inputs: List[str] = typer.Option(
        ..., "--inputs", help="Paths to input database files (.db or .zarr)."
    ),
    output: str = typer.Option(
        ..., "--output", help="Path to output merged database file (.db or .zarr)."
    ),
    backend: str = typer.Option(
        "sqlite",
        "--backend",
        help="Storage backend for output: 'sqlite' (default) or 'zarr'.",
    ),
):
    """Merge multiple local spectral databases into a single new database."""
    out_store = None
    stage_path: Optional[Path] = None
    try:
        from MassFlow.database import SpectralDatabase
        from MassFlow.storage import create_spectral_store

        # Pre-flight: every input must exist and be a MassFlow store BEFORE
        # the output database is created (a missing input would otherwise be
        # silently opened/created as an empty SQLite file).
        _preflight_db_merge_inputs([Path(p) for p in inputs])

        out_path = Path(output)
        merge_path = out_path
        if backend == "sqlite":
            # Build into a staging database beside the destination; it is
            # published with one atomic rename only after every input has
            # merged and the lineage row is recorded.
            stage_path = _create_sqlite_merge_stage(out_path)
            merge_path = stage_path

        logger.info(f"Initializing merged {backend} database at {output}")
        out_store = create_spectral_store(merge_path, backend=backend)

        total_added = 0
        merge_sources: list[dict[str, Any]] = []
        for input_db_path in inputs:
            logger.info(f"Merging from input database: {input_db_path}")
            in_path = Path(input_db_path)

            # Determine input backend.
            if in_path.suffix == ".zarr" or (
                in_path.is_dir() and (in_path / ".zgroup").exists()
            ):
                in_backend = "zarr"
            else:
                in_backend = "sqlite"

            # ----------------------------------------------------------------
            # Fast-path: SQLite -> SQLite merge via ATTACH DATABASE bulk
            # INSERT.  Bypasses the row-by-row get_spectra()/add_spectra()
            # iteration loop, yielding orders-of-magnitude speedup for large
            # .db files.
            # ----------------------------------------------------------------
            if (
                in_backend == "sqlite"
                and backend == "sqlite"
                and isinstance(out_store, SpectralDatabase)
            ):
                try:
                    added = out_store.merge_from_sqlite(in_path, category="merged")
                except Exception as exc:
                    logger.error(
                        "Fast-path SQLite merge failed for %s: %s. "
                        "Falling back to iterator-based merge.",
                        in_path,
                        exc,
                    )
                    # Fall through to the iterator path below.
                else:
                    total_added += added
                    merge_sources.append(
                        {
                            "path": str(in_path),
                            "backend": in_backend,
                            "spectra_added": added,
                            "processing_semantics_revision": _input_revision(
                                in_path, in_backend
                            ),
                        }
                    )
                    if added == 0:
                        logger.warning(
                            "No spectra were merged from %s",
                            input_db_path,
                        )
                    else:
                        logger.info(
                            "Fast-path merged %d spectra from %s",
                            added,
                            input_db_path,
                        )
                    continue

            # ----------------------------------------------------------------
            # Fallback: iterator-based merge for cross-backend (Zarr <->
            # SQLite) or when the SQLite fast-path raised an exception.
            # ----------------------------------------------------------------
            in_store = create_spectral_store(in_path, backend=in_backend)

            try:
                added = out_store.add_spectra(in_store.get_spectra(), category="merged")
            finally:
                in_store.close()

            total_added += added
            merge_sources.append(
                {
                    "path": str(in_path),
                    "backend": in_backend,
                    "spectra_added": added,
                    "processing_semantics_revision": _input_revision(
                        in_path, in_backend
                    ),
                }
            )

            if added == 0:
                logger.warning("No valid spectra were found in %s", input_db_path)
            else:
                logger.info("Added %d spectra from %s", added, input_db_path)

        if total_added == 0:
            out_store.close()
            out_store = None
            raise ValueError("No valid spectra were merged from the input databases.")

        # Record the merge in the output store's provenance history: the
        # exact input databases used and per-input spectrum counts.
        from MassFlow.database import record_library_build_provenance

        build_id = record_library_build_provenance(
            out_store,
            logger_tag=f"db merge {output}",
            source_path=None,
            spectrum_count=total_added,
            category="merged",
            storage_backend=backend,
            details={"merged_sources": merge_sources},
        )
        out_store.close()
        out_store = None
        if stage_path is not None:
            _publish_sqlite_merge_stage(stage_path, out_path)
            stage_path = None

        logger.info("Recorded merge build #%s in %s.", build_id, output)

        console.print(
            f"[bold green]✓ Successfully merged {total_added} spectra "
            f"into {output}.[/bold green]"
        )
    except Exception as e:
        if out_store is not None:
            try:
                out_store.close()
            except Exception:
                pass
        if stage_path is not None:
            _discard_sqlite_merge_stage(stage_path)
        logger.error(f"Database merge failed: {e}", exc_info=True)
        _print_run_failure("Database merge failed", e)
        raise typer.Exit(1)


def _run_stream_server_impl(
    config: str,
    host: str,
    port: int,
    queue_capacity: int,
    queue_drop_on_full: bool,
    queue_put_timeout: float,
    queue_high_water_mark: float,
    queue_low_quality_threshold: float,
    top_n: int,
    tls_cert: Optional[str] = None,
    tls_key: Optional[str] = None,
    admin_token: Optional[str] = None,
    allow_remote_control: bool = False,
    allow_insecure_remote: bool = False,
) -> None:
    """Run the asyncio gRPC streaming server lifecycle.

    Delegates to :func:`MassFlow.streaming.server.run_server`, which loads
    the config, binds the gRPC port, and waits for termination inside an
    ``asyncio`` event loop with graceful SIGINT/SIGTERM draining.
    """
    import asyncio
    from pathlib import Path

    from MassFlow.streaming.queue import OverflowPolicy
    from MassFlow.streaming.server import run_server

    try:
        # Convert 0.0 to None (block indefinitely).
        effective_timeout: float | None = (
            queue_put_timeout if queue_put_timeout > 0 else None
        )

        asyncio.run(
            run_server(
                config_path=config,
                host=host,
                port=port,
                queue_capacity=queue_capacity,
                queue_overflow=OverflowPolicy.DROP_OLDEST
                if queue_drop_on_full
                else OverflowPolicy.BLOCK,
                queue_put_timeout=effective_timeout,
                high_water_mark=queue_high_water_mark,
                low_quality_threshold=queue_low_quality_threshold,
                top_n=top_n,
                tls_cert_path=Path(tls_cert) if tls_cert else None,
                tls_key_path=Path(tls_key) if tls_key else None,
                admin_token=admin_token,
                allow_remote_control=allow_remote_control,
                allow_insecure_remote=allow_insecure_remote,
            )
        )
    except KeyboardInterrupt:
        console.print("\n[bold yellow]Server stopped by user.[/bold yellow]")
    except Exception as e:
        logger.error(f"Server failed: {e}", exc_info=True)
        raise typer.Exit(1)


@app.command("stream-server")
def run_stream_server(
    config: str = typer.Option(
        ..., "--config", help="Path to configuration YAML file."
    ),
    host: str = typer.Option(
        "127.0.0.1",
        "--host",
        help="Bind address (default: 127.0.0.1 loopback only). "
        "Non-loopback binds require TLS (or --allow-insecure-remote).",
    ),
    port: int = typer.Option(50051, "--port", help="TCP port (default: 50051)."),
    queue_capacity: int = typer.Option(
        2048, "--queue-capacity", help="Max buffered spectra before backpressure."
    ),
    queue_drop_on_full: bool = typer.Option(
        False,
        "--queue-drop-on-full",
        help="Drop packets instead of blocking when the queue is full.",
    ),
    queue_put_timeout: float = typer.Option(
        5.0,
        "--queue-put-timeout",
        help="Max seconds to wait for queue space before discarding packet (0 = block indefinitely).",
    ),
    queue_high_water_mark: float = typer.Option(
        0.8,
        "--queue-high-water-mark",
        help=(
            "Fraction of queue capacity at which low-quality spectra start "
            "being dropped to protect buffer space for high-quality "
            "acquisitions."
        ),
    ),
    queue_low_quality_threshold: float = typer.Option(
        0.5,
        "--queue-low-quality-threshold",
        help=(
            "Minimum packet quality score (0.0-1.0) required to enqueue "
            "once the high-water mark is reached."
        ),
    ),
    top_n: int = typer.Option(
        5, "--top-n", help="Number of top annotation hits per spectrum."
    ),
    tls_cert: Optional[str] = typer.Option(
        None, "--tls-cert", help="PEM certificate chain for TLS (requires --tls-key)."
    ),
    tls_key: Optional[str] = typer.Option(
        None, "--tls-key", help="PEM private key for TLS (requires --tls-cert)."
    ),
    admin_token: Optional[str] = typer.Option(
        None,
        "--admin-token",
        envvar="MASSFLOW_ADMIN_TOKEN",
        help=(
            "Bearer token required for control-plane operations. When unset "
            "the control plane is disabled entirely (no remote config or "
            "library changes are possible)."
        ),
    ),
    allow_remote_control: bool = typer.Option(
        False,
        "--allow-remote-control",
        help=(
            "Permit authenticated clients to mutate the running config / "
            "reload libraries (SET_CONFIG, LOAD_LIBRARY). Requires "
            "--admin-token."
        ),
    ),
    allow_insecure_remote: bool = typer.Option(
        False,
        "--allow-insecure-remote",
        help=(
            "Explicitly allow a non-loopback bind WITHOUT TLS. Refused by "
            "default; the server logs a prominent security warning."
        ),
    ),
):
    """
    Start the gRPC streaming server for real-time spectral annotation.

    EXPERIMENTAL: the streaming server is outside the stable product
    contract (docs/CAPABILITY_MATRIX.md).

    The server listens for instrument clients sending MS2 spectra over the
    bidirectional StreamSpectra RPC and returns structural annotations as
    they are computed by the consensus engine. Backpressure is handled by a
    bounded queue with quality-gated high-water-mark shedding.

    Security defaults: loopback-only bind (127.0.0.1), no TLS on loopback,
    control plane disabled unless --admin-token is set, and remote config
    mutation disabled unless --allow-remote-control is set. Non-loopback
    binds require --tls-cert/--tls-key or an explicit --allow-insecure-remote.

    Prerequisites: run ``scripts/protoc_gen.sh`` to compile the protobuf stubs.
    """
    _run_stream_server_impl(
        config=config,
        host=host,
        port=port,
        queue_capacity=queue_capacity,
        queue_drop_on_full=queue_drop_on_full,
        queue_put_timeout=queue_put_timeout,
        queue_high_water_mark=queue_high_water_mark,
        queue_low_quality_threshold=queue_low_quality_threshold,
        top_n=top_n,
        tls_cert=tls_cert,
        tls_key=tls_key,
        admin_token=admin_token,
        allow_remote_control=allow_remote_control,
        allow_insecure_remote=allow_insecure_remote,
    )


@app.command("serve")
def run_serve(
    config: str = typer.Option(
        ..., "--config", help="Path to configuration YAML file."
    ),
    host: str = typer.Option(
        "127.0.0.1",
        "--host",
        help="Bind address (default: 127.0.0.1 loopback only). ",
    ),
    port: int = typer.Option(50051, "--port", help="TCP port (default: 50051)."),
    queue_capacity: int = typer.Option(
        2048, "--queue-capacity", help="Max buffered spectra before backpressure."
    ),
    queue_drop_on_full: bool = typer.Option(
        False,
        "--queue-drop-on-full",
        help="Drop packets instead of blocking when the queue is full.",
    ),
    queue_put_timeout: float = typer.Option(
        5.0,
        "--queue-put-timeout",
        help="Max seconds to wait for queue space before discarding packet (0 = block indefinitely).",
    ),
    queue_high_water_mark: float = typer.Option(
        0.8,
        "--queue-high-water-mark",
        help=(
            "Fraction of queue capacity at which low-quality spectra start "
            "being dropped to protect buffer space for high-quality "
            "acquisitions."
        ),
    ),
    queue_low_quality_threshold: float = typer.Option(
        0.5,
        "--queue-low-quality-threshold",
        help=(
            "Minimum packet quality score (0.0-1.0) required to enqueue "
            "once the high-water mark is reached."
        ),
    ),
    top_n: int = typer.Option(
        5, "--top-n", help="Number of top annotation hits per spectrum."
    ),
    tls_cert: Optional[str] = typer.Option(
        None, "--tls-cert", help="PEM certificate chain for TLS (requires --tls-key)."
    ),
    tls_key: Optional[str] = typer.Option(
        None, "--tls-key", help="PEM private key for TLS (requires --tls-cert)."
    ),
    admin_token: Optional[str] = typer.Option(
        None,
        "--admin-token",
        envvar="MASSFLOW_ADMIN_TOKEN",
        help="Bearer token required for control-plane operations.",
    ),
    allow_remote_control: bool = typer.Option(
        False,
        "--allow-remote-control",
        help="Permit authenticated config/library mutation (requires --admin-token).",
    ),
    allow_insecure_remote: bool = typer.Option(
        False,
        "--allow-insecure-remote",
        help="Explicitly allow a non-loopback bind WITHOUT TLS.",
    ),
):
    """
    Deprecated alias for ``massflow stream-server``. Use stream-server.
    """
    console.print(
        "[bold yellow]Note:[/bold yellow] 'massflow serve' is deprecated; "
        "use 'massflow stream-server' instead."
    )
    _run_stream_server_impl(
        config=config,
        host=host,
        port=port,
        queue_capacity=queue_capacity,
        queue_drop_on_full=queue_drop_on_full,
        queue_put_timeout=queue_put_timeout,
        queue_high_water_mark=queue_high_water_mark,
        queue_low_quality_threshold=queue_low_quality_threshold,
        top_n=top_n,
        tls_cert=tls_cert,
        tls_key=tls_key,
        admin_token=admin_token,
        allow_remote_control=allow_remote_control,
        allow_insecure_remote=allow_insecure_remote,
    )


@app.command("watch")
def run_watch(
    config: str = typer.Option(
        ..., "--config", help="Path to configuration YAML file."
    ),
):
    """
    Watch the workspace for file changes and re-run the annotation pipeline dynamically.
    Outputs high-tech Rich tables that gracefully handle pane resizing in Tmux/Zellij.

    EXPERIMENTAL: interactive live-reloading loop, requires the optional
    'watch' extra (pip install massflow-msms[watch]). Outside the stable product
    contract (docs/CAPABILITY_MATRIX.md).
    """
    try:
        from watchfiles import watch  # type: ignore[import-untyped]  # noqa: F401
    except ImportError:
        console.print(
            "[bold red]Error:[/bold red] The watch command requires the optional 'watchfiles' package.\n"
            "Install it with: pip install massflow-msms[watch]"
        )
        raise typer.Exit(1)

    import glob

    import polars as pl
    from rich.live import Live

    from MassFlow.config import MassFlowConfig
    from MassFlow.workflow import run_annotation_pipeline

    try:
        cfg = MassFlowConfig.from_yaml(config)
    except Exception as e:
        logger.error(f"Failed to load config: {e}")
        raise typer.Exit(1)

    input_path = Path(cfg.input.input_path)
    output_dir = Path(cfg.project.output_directory)

    # Render layout builder
    def generate_results_table() -> Table:
        """Reads recent CSV results and formats them via Rich."""
        table = Table(
            title="MassFlow Interactive Annotation Results",
            caption="Listening for file changes... (Press Ctrl+C to exit)",
            expand=True,
            show_lines=False,
            header_style="bold cyan",
        )
        table.add_column("Query ID", style="dim", no_wrap=True)
        table.add_column("Reference Match", style="bold white")
        table.add_column("Score", justify="right", style="green")
        table.add_column("Status", justify="center")

        # Find the latest results file
        ext = cfg.export.format.lower()
        search_ext = ext

        # Simplified find latest
        files = glob.glob(str(output_dir / f"*_results.{search_ext}"))
        if not files:
            table.add_row("...", "Waiting for first run to complete...", "...", "...")
            return table

        latest_file = max(files, key=lambda x: Path(x).stat().st_mtime)

        try:
            if search_ext == "csv":
                df = pl.read_csv(latest_file)
            else:
                # mzTab - treat as tab-delimited for preview
                df = pl.read_csv(latest_file, separator="\t")

            # Limit preview to top 15 results
            df_preview = df.head(15)

            for row in df_preview.iter_rows(named=True):
                q_id = str(row.get("query_id", "Unknown"))
                ref = str(row.get("reference_name", "Unknown"))

                score = row.get("score")
                score_str = f"{score:.3f}" if score is not None else "N/A"

                status = str(row.get("Annotation_Status", "Unknown"))
                status_color = (
                    "green"
                    if status == "Matched"
                    else "yellow"
                    if status == "Putative"
                    else "red"
                )
                status_text = Text(status, style=f"bold {status_color}")

                table.add_row(q_id, ref, score_str, status_text)

            if len(df) > 15:
                table.add_row("...", f"+ {len(df) - 15} more rows", "...", "...")

        except Exception as e:
            table.add_row("Error reading results", str(e), "...", "...")

        return table

    def trigger_run():
        """Executes the pipeline and catches exceptions quietly."""
        try:
            # Silence core logger during interactive watch to prevent table corruption
            logging.getLogger("MassFlow").setLevel(logging.CRITICAL)
            results = run_annotation_pipeline(cfg, config_path=config)
            n_failed = sum(1 for r in results if r.status == "failed")
            if n_failed:
                console.print(
                    f"[bold red]⚠ {n_failed} file(s) FAILED in the last run; "
                    f"check the _failed.report.yaml sidecars.[/bold red]"
                )
        except Exception as e:
            console.print(f"[bold red]Pipeline Error:[/bold red] {e}")

    # Initial Run
    trigger_run()

    # Watch loop with Rich Live updating Table
    try:
        with Live(generate_results_table(), refresh_per_second=4, screen=False) as live:
            for changes in watch(input_path):
                # Trigger pipeline on file change
                trigger_run()
                # Update UI
                live.update(generate_results_table())
    except KeyboardInterrupt:
        console.print("\n[bold yellow]Stopping watch mode.[/bold yellow]")


@app.command("tui")
def run_tui(
    input: str = typer.Option(
        None,
        "--input",
        help="Optional experimental file to preload into the console.",
    ),
    library: str = typer.Option(
        None,
        "--library",
        help="Optional reference library to preselect (.msp/.mgf/.db/.zarr).",
    ),
    workspace: str = typer.Option(
        None,
        "--workspace",
        help="Upload directory for imported files (default: ./massflow_workspace).",
    ),
):
    """
    Launch the interactive MassFlow terminal console.

    EXPERIMENTAL: interactive console requiring the optional 'tui' extra
    (pip install massflow-msms[tui]); outside the stable product contract
    (docs/CAPABILITY_MATRIX.md).

    Find, upload, view, and identify MS/MS data without leaving the terminal:
    a spectral file browser, an interactive centroid stick-plot viewer, a
    target-decoy similarity search tab with mirror plots, and a diagnostics
    tab with plain-English fixes plus the quarantine log.

    Requires the optional TUI extra: pip install massflow-msms[tui]
    """
    try:
        from MassFlow.tui.app import MassFlowApp
    except ImportError as e:
        console.print(
            "[bold red]Error:[/bold red] The interactive console requires the "
            "optional 'textual' package.\n"
            "Install it with: pip install massflow-msms\\[tui]"
        )
        raise typer.Exit(1) from e

    initial_query = Path(input).expanduser() if input else None
    initial_library = Path(library).expanduser() if library else None
    workspace_path = Path(workspace).expanduser() if workspace else None

    MassFlowApp(
        initial_query=initial_query,
        initial_library=initial_library,
        workspace=workspace_path,
    ).run()


def main():
    app()
