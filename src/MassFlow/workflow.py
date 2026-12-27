"""
High-level orchestration for MassFlow annotation runs.

This module coordinates the end-to-end execution path used by the CLI: loading
and validating the reference library, discovering experimental inputs,
processing spectra, dispatching per-file similarity searches across worker
processes, and exporting result tables. It is the integration layer that turns
the config, I/O, processing, and similarity modules into a reproducible
pipeline.

The workflow is designed to stay memory-aware. Worker processes build their own
similarity engines, reference libraries are accessed through a worker-owned
backend (see :mod:`MassFlow.library`) and searched in chunks rather than as a
single monolithic matrix, and false discovery rate filtering is applied after
aggregating all chunk results for each experimental file. Only a compact
``LibrarySpec`` crosses the process boundary — never the spectral payload.
"""

import hashlib
import importlib.util
import json
import logging
import math
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional, cast

from matchms import Spectrum

from MassFlow import io, processing, similarity as similarity_module
from MassFlow.diagnostics import (
    DiagnosticReason,
    RejectionEvent,
    RejectionSummary,
    raw_rejection_category,
)
from MassFlow.config import MassFlowConfig, SimilarityConfig
from MassFlow.library import LibrarySpec, open_library, prepare_library
from MassFlow.storage import SpectralStore
from MassFlow.similarity import (
    MLRouter,
    SearchResult,
    SimilarityEngine,
    _MLEngineBase,
    get_similarity_engine,
)

from MassFlow.protocols import MLEngineProtocol

logger = logging.getLogger(__name__)

# The worker pool must never ``fork``. Forking a multi-threaded process copies the
# other threads' lock state into the child while dropping the threads themselves,
# so a child that needs a lock held at fork time deadlocks forever. That is
# reachable in practice: under pytest the process accumulates threads (an asyncio
# event loop, thread-pool workers) from earlier tests, and the streaming server
# carries a live event loop by design. Linux defaults to ``fork`` (which hung CI
# for hours); macOS already defaults to ``spawn``. Pin ``spawn`` explicitly so
# every platform matches the benchmarked configuration.
_WORKER_MP_CONTEXT = multiprocessing.get_context("spawn")


@dataclass
class FileExecutionResult:
    """Structured per-file execution outcome (failure-model contract).

    Every experimental input file processed by the workflow produces exactly
    one of these. A scientific analysis must never silently succeed when
    required data were not processed: a file whose data could not be loaded,
    validated, or scored is reported as ``failed`` (never as an empty
    success), and a file that was processed with degraded machinery is
    reported as ``degraded`` with the degradation made explicit.

    Attributes
    ----------
    status : Literal["success", "degraded", "failed"]
        ``success`` — the file was fully processed with the configured
        pipeline. ``degraded`` — results were produced, but some part of the
        configured pipeline fell back (engine fallback, uncalibrated FDR,
        ...) and the degradation is listed in ``degraded_mode_flags``.
        ``failed`` — the file could not be processed; ``fatal_errors``
        explains why and no results CSV is written.
    input_path : Path
        The experimental input file.
    spectra_loaded : int
        Spectra that passed the I/O validation layer and entered processing.
    spectra_rejected : int
        Spectra dropped by validation or processing (recoverable
        spectrum-level issues, reported explicitly rather than silently).
    hits_produced : int
        Number of annotation hits exported for the file.
    output_path : Path or None
        Path of the written results file (``None`` for failed files).
    warnings : list[str]
        Human-readable non-fatal warnings (e.g. small-library FDR caveat).
    fatal_errors : list[str]
        Human-readable fatal errors; non-empty iff ``status == "failed"``.
    degraded_mode_flags : list[str]
        Machine-readable degradation markers (``engine_fallback:<algo>``,
        ``consensus_*``, ``cascade_*``, ``routing_*``, ``fdr_uncalibrated``).
    """

    status: Literal["success", "degraded", "failed"]
    input_path: Path
    spectra_loaded: int = 0
    spectra_rejected: int = 0
    hits_produced: int = 0
    output_path: Path | None = None
    warnings: list[str] = field(default_factory=list)
    fatal_errors: list[str] = field(default_factory=list)
    degraded_mode_flags: list[str] = field(default_factory=list)
    # Rejected query spectra per category (input validation, the physical
    # integrity gate, and otherwise unattributed processing drops).
    rejection_counts: dict[str, int] = field(default_factory=dict)

    # Internal payload for the exporter (not part of the failure contract).
    query_spectra: List[Spectrum] = field(default_factory=list, repr=False)
    results: List[SearchResult] = field(default_factory=list, repr=False)
    fdr_summary: dict[str, int] | None = field(default=None, repr=False)
    confidence_summary: dict[str, Any] | None = field(default=None, repr=False)
    library_provenance: dict[str, Any] | None = field(default=None, repr=False)
    retrieval_diagnostics: dict[str, Any] | None = field(default=None, repr=False)
    raw_input_rejections: dict[str, Any] | None = field(default=None, repr=False)


_worker_engine: SimilarityEngine | _MLEngineBase | MLEngineProtocol | None = None
_worker_router: MLRouter | None = None

# Worker-owned library backend (see MassFlow.library): opened once per worker
# from the compact LibrarySpec; spectra are streamed in bounded chunks per
# file. The full spectral payload is NEVER passed between processes.
_worker_backend: SpectralStore | None = None
_worker_library_spec: LibrarySpec | None = None

# Classical fallback engine for the ML API boundary: when the configured
# engine (remote ML endpoint or locally-missing heavy dependencies) fails,
# the worker retries with modified_cosine so the run never crashes.
_worker_fallback_engine: SimilarityEngine | None = None


class _RejectionCollector:
    """Collects spectrum-level rejection reasons from the I/O validation layer.

    Recoverable spectrum-level issues (missing precursor, empty peaks, ...)
    must be observable in the per-file execution result instead of existing
    only as quarantine log lines. The collector keeps a bounded list of
    reasons (first occurrences) plus a total count.
    """

    def __init__(self) -> None:
        self.count: int = 0
        self.reasons: list[str] = []
        # Counts per rejection category (the reason without its offending
        # value), so every rejection class survives into the report sidecar.
        self.category_counts: dict[str, int] = {}

    def __call__(self, reason: str) -> None:
        self.count += 1
        if len(self.reasons) < 10 and reason not in self.reasons:
            self.reasons.append(reason)
        category = reason.split(":", 1)[0].split(" (", 1)[0].strip() or "unspecified"
        self.category_counts[category] = self.category_counts.get(category, 0) + 1


class _CountingIterator:
    """Iterator wrapper that counts consumed items.

    Used by the streaming-library path so the true processed reference-
    library size is known when the per-query TDC block runs, even though
    the library is consumed lazily (and never materialized) by the engine.
    """

    def __init__(self, iterator: Any) -> None:
        self._iterator = iter(iterator)
        self.count: int = 0

    def __iter__(self) -> "_CountingIterator":
        return self

    def __next__(self) -> Any:
        item = next(self._iterator)
        self.count += 1
        return item


# Engines outside the stable product contract (docs/CAPABILITY_MATRIX.md).
EXPERIMENTAL_ENGINES = ("spec2vec", "ms2deepscore", "consensus", "cascade")


# ---------------------------------------------------------------------------
# Pre-flight validation (fail fast before any expensive work)
# ---------------------------------------------------------------------------


def optional_extra_warnings(config: MassFlowConfig) -> list[str]:
    """Warnings (never errors) for optional extras the run would silently lack.

    Meta-engines degrade gracefully when the ``[ml]`` extra is missing and
    cascade falls back to exact scoring when ``hnswlib`` (the ``[hnsw]``
    extra) is absent — both are documented behaviour, but a run must never
    quietly score differently than the user asked for. Each returned warning
    carries the plain-English install fix, mirroring the diagnostics layer
    (``MassFlow.tui.diagnostics.suggest_fix``).

    Parameters
    ----------
    config : MassFlowConfig
        The validated pipeline configuration.

    Returns
    -------
    list of str
        Human-readable warnings; empty when every configured surface has its
        required extras (or needs none).
    """
    warnings: list[str] = []
    algorithm = config.similarity.algorithm
    if algorithm in ("consensus", "cascade") and not similarity_module._HAS_ML:
        warnings.append(
            f"Algorithm '{algorithm}' is configured without the machine-learning "
            f"extras: scoring will run with classical sub-engines only. "
            f"Install the full engines with: pip install massflow-msms[ml]"
        )
    if (
        algorithm == "cascade"
        and config.similarity.hnsw_enabled
        and importlib.util.find_spec("hnswlib") is None
    ):
        warnings.append(
            "Cascade is configured with hnsw_enabled: true but the optional "
            "'hnsw' extra (hnswlib) is not installed: candidate retrieval "
            "falls back to exact cascade scoring. Install it with: "
            "pip install massflow-msms[hnsw]"
        )
    return warnings


def _probe_similarity_surface(config: MassFlowConfig) -> None:
    """Construct the configured similarity surface once in the parent process.

    Mirrors :func:`_init_worker` (the same factory call, the same config).
    Pure ML engines (spec2vec, ms2deepscore) raise ``RuntimeError`` at
    construction when the ``[ml]`` extra is missing; probing here turns that
    into a clear pre-flight failure instead of a worker crash surfaced later
    as an opaque ``BrokenProcessPool`` after the library store was already
    built. Engine construction is lazy with respect to spectra and model
    weights, so the probe adds no parsing and no measurable throughput cost
    on the stable path.
    """
    get_similarity_engine(config.similarity)
    if config.similarity.enable_routing:
        MLRouter(config.similarity)


def _discover_query_inputs(input_path: Path) -> list[Path]:
    """Discover the query inputs of an annotation run (single file or scan).

    This is the single discovery routine shared by the pre-flight checks and
    the run itself, so a pre-flight verdict can never drift from what the run
    actually dispatches. Vendor raw files inside a directory are deliberately
    included: they are dispatched like any other input and rejected
    explicitly per-file by ``load_spectra`` with
    ``UnsupportedVendorFormatError`` (a documented failure-model outcome,
    never a silently ignored file).
    """
    if input_path.is_file():
        return [input_path]
    supported_exts = {".mzml", ".mzxml", ".mgf", ".msp"} | set(io.PROPRIETARY_FORMATS)
    inputs: list[Path] = []
    for entry in input_path.rglob("*"):
        if entry.is_file() and entry.suffix.lower() in supported_exts:
            inputs.append(entry)
        # Handle .d directories (Agilent/Bruker)
        if entry.is_dir() and entry.suffix.lower() == ".d":
            inputs.append(entry)
    return inputs


def preflight_annotation_run(config: MassFlowConfig) -> list[str]:
    """Strict pre-flight sanity checks for an annotation run.

    Runs before any library store is built and before any file is searched,
    so a misconfigured run fails in milliseconds with a clear error instead
    of after minutes of preparation. Every check mirrors the exception the
    corresponding stage would raise later (same class, same message); the
    only difference is *when* it is raised.

    Checks, in order:

    1. The configured similarity surface can be constructed with the
       installed optional extras (raises ``RuntimeError`` with an install
       hint when, e.g., ``spec2vec`` is requested without ``massflow-msms[ml]``).
    2. The reference library is configured, exists, is not a vendor raw
       format, and has a format the loader can dispatch.
    3. The query input path exists; a single-file input must be loadable
       (vendor raw files abort here), and a directory must contain at least
       one dispatchable input (vendor files inside it are announced in the
       returned warnings and fail explicitly per file — batch robustness is
       preserved).

    Parameters
    ----------
    config : MassFlowConfig
        The validated pipeline configuration.

    Returns
    -------
    list of str
        Human-readable warnings the caller must surface (missing optional
        extras, vendor raw files queued for explicit per-file failure).

    Raises
    ------
    ValueError
        Library or input path missing/unsupported, or no supported query
        inputs found.
    UnsupportedVendorFormatError
        The reference library or a single-file query input is a vendor raw
        format.
    RuntimeError
        The configured similarity surface requires missing optional extras.
    """
    # 1. Similarity surface (engine + optional routing) must be constructible
    # in this environment before any library work begins.
    _probe_similarity_surface(config)

    # 2. Reference library: mirror ``prepare_library``'s checks so the exact
    # same failure is raised here, before any temporary store is created.
    library_path = config.input.library_path
    if library_path is None:
        raise ValueError("Library path not specified in configuration.")
    library_path = Path(library_path)
    if not library_path.exists():
        raise ValueError(f"Library path does not exist: {library_path}")
    if io.is_vendor_raw(library_path):
        raise io.UnsupportedVendorFormatError(io.VENDOR_FORMAT_ERROR_MESSAGE)
    if not io.is_loadable_spectral_input(library_path):
        raise ValueError(
            f"Reference library format is not supported by MassFlow: "
            f"{library_path}. Supported: .msp, .mgf, .mzML, .mzXML files and "
            f"MassFlow stores (.db, .sqlite, .zarr)."
        )

    # 3. Query inputs: existence first, then vendor/format gates for direct
    # file inputs; directories only need at least one dispatchable input.
    input_path = Path(config.input.input_path)
    if not input_path.exists():
        raise ValueError(f"Input path does not exist: {input_path}")
    if io.is_vendor_raw(input_path):
        # Direct vendor input (a .raw/.wiff/... file or a .d directory):
        # nothing else in the run can succeed, so fail before building the
        # library store.
        raise io.UnsupportedVendorFormatError(io.VENDOR_FORMAT_ERROR_MESSAGE)
    if input_path.is_file():
        if config.input.format is None and not io.is_loadable_spectral_input(
            input_path
        ):
            raise ValueError(
                f"Input file format is not supported by MassFlow: {input_path}. "
                f"Supported query formats: .mzML, .mzXML, .mgf, .msp (or "
                f"MassFlow stores .db/.sqlite/.zarr)."
            )
        return optional_extra_warnings(config) + retention_time_unit_warnings(config)

    query_inputs = _discover_query_inputs(input_path)
    if not query_inputs:
        raise ValueError(f"No supported spectral files found in {input_path}")

    # Vendor raw files in a directory keep the documented batch semantics
    # (explicit per-file failures) — but they are announced here instead of
    # appearing only after the library store has been built.
    warnings = optional_extra_warnings(config) + retention_time_unit_warnings(config)
    vendor_entries = [p for p in query_inputs if io.is_vendor_raw(p)]
    if vendor_entries:
        names = "".join(f"\n  - {p}" for p in vendor_entries[:5])
        extra = f" (+{len(vendor_entries) - 5} more)" if len(vendor_entries) > 5 else ""
        warnings.append(
            f"{len(vendor_entries)} vendor raw format file(s) found in the "
            f"input directory; each will fail explicitly (never silently "
            f"drop). Convert them to an open format first with "
            f"`massflow convert`:{names}{extra}"
        )
    return warnings


def retention_time_unit_warnings(config: MassFlowConfig) -> list[str]:
    """Warn when an assumed RT unit can change which candidates survive.

    ``retention.py`` follows a documented seconds contract for unlabelled
    canonical/MSP fields (``retention_time``, ``retentiontime``, ``rt``) and
    records the assumption as ``unit_origin: field_contract`` in
    ``retention_time_source``. That assumption is inert until
    ``rt_tolerance`` gates pairs, at which point a library that actually
    stores minutes is read 60x shorter and valid pairs are silently dropped.
    The run boundary is the only place this can be said once instead of per
    spectrum.

    Parameters
    ----------
    config : MassFlowConfig
        The validated pipeline configuration.

    Returns
    -------
    list of str
        A single advisory when RT tolerance filtering is active, otherwise
        an empty list.

    Examples
    --------
    >>> retention_time_unit_warnings(config)  # doctest: +SKIP
    ['Retention-time tolerance filtering is enabled: ...']
    """
    if config.similarity.rt_tolerance_seconds is None:
        return []
    return [
        "Retention-time tolerance filtering is enabled. Unlabelled "
        "retention_time/retentiontime/rt values are interpreted as seconds "
        "(the documented contract) and marked "
        "retention_time_source.unit_origin = 'field_contract'. A library "
        "that stores minutes without a unit will be read 60x shorter and its "
        "pairs will be filtered out: declare retention_time_unit or use "
        "rtinminutes for those sources."
    ]


def experimental_surface_flags(config: MassFlowConfig) -> list[str]:
    """Return the active experimental surfaces of a configuration.

    The stable product contract covers cosine / modified_cosine scoring,
    SQLite libraries, and CSV exports (the mzTab-shaped exporter is an
    experimental, non-conformant diagnostic format). Everything else — meta-
    engines (consensus, cascade), ML engines (spec2vec, ms2deepscore), ML
    routing, HNSW candidate retrieval, and remote ML endpoints — is
    experimental and must be visibly flagged at the run boundary so an
    experimental run is never mistaken for a stable-product run.

    Parameters
    ----------
    config : MassFlowConfig
        The validated pipeline configuration.

    Returns
    -------
    list of str
        Stable, order-independent flag strings; empty for a pure stable
        configuration.
    """
    flags: list[str] = []
    algorithm = config.similarity.algorithm
    if algorithm in EXPERIMENTAL_ENGINES:
        flags.append(f"experimental_engine:{algorithm}")
    if config.similarity.enable_routing:
        flags.append("experimental_routing")
    if config.similarity.hnsw_enabled:
        flags.append("experimental_hnsw")
    if config.similarity.ml_endpoints:
        flags.append("experimental_remote_ml")
    return flags


def _emit_small_library_warning(lib_size: int, fdr_threshold: float) -> None:
    """Emit a library-size advisory without asserting statistical sufficiency.

    In an interactive terminal the warning is rendered as a visually distinct
    Rich Panel.  When output is piped or redirected a clean single log line is
    emitted instead.  Only one rendering path is taken — never both.
    """
    msg = (
        f"Small library advisory: {lib_size} reference spectra; configured "
        f"fdr_threshold={fdr_threshold}. Library size alone cannot establish "
        "calibration or error control. Inspect surviving decoy counts and "
        "confidence_state; sparse or absent decoy evidence limits interpretation. "
        "Changing a threshold does not validate an estimate."
    )

    if sys.stderr.isatty():
        # Interactive: show a styled Rich Panel only.
        from rich.console import Console
        from rich.panel import Panel

        console = Console(stderr=True)
        console.print(
            Panel(
                msg,
                title="[bold yellow]Warning[/bold yellow]",
                border_style="red",
                highlight=True,
            )
        )
    else:
        # Piped / redirected: emit a clean structured log line.
        logger.warning(msg)


def _describe_empty_decoy_null(decoy_diagnostics: dict[str, Any]) -> str:
    """Explain an empty decoy null from the engine's decoy statistics.

    Distinguishes the two very different causes of ``n_decoy_competitions ==
    0``: decoys that were never generated or scored (a configuration/plumbing
    problem — nothing to report here) versus decoys that *were* scored but
    whose best hit stayed below the configured score/matched-peak gates. The
    latter is the expected outcome of decoys that share no fragment positions
    with real fragments at scoring tolerance, so production thresholds are out
    of reach for them; the accepted target hits are genuine matches and the run
    supports no false-positive estimate.

    Parameters
    ----------
    decoy_diagnostics : dict
        Decoy-side search statistics (see
        :attr:`MassFlow.similarity.SimilarityEngine.decoy_diagnostics`).
        Empty when the active engine does not report them.

    Returns
    -------
    str
        A sentence appended to the uncalibrated-FDR warning.
    """
    n_pairs = decoy_diagnostics.get("n_decoy_pairs_scored")
    best_score = decoy_diagnostics.get("best_decoy_score")
    if not isinstance(n_pairs, int) or not isinstance(best_score, float):
        return (
            "The configured engine does not report decoy-side search "
            "statistics; decoys are generated and scored through its internal "
            "pipeline."
        )
    if not math.isfinite(best_score):
        return (
            f"Decoys were generated but {n_pairs} decoy pairs produced no finite score."
        )
    return (
        f"Decoys were generated and scored ({n_pairs} decoy pairs); the "
        f"best decoy score was {best_score:.4f}, below the configured gates "
        "— no decoy-based false-positive estimate is possible at this "
        "configuration."
    )


def _init_worker(
    config: MassFlowConfig,
    library_spec: LibrarySpec | None,
) -> None:
    """
    Initialize a worker-local similarity engine and open the library backend.

    Each subprocess instantiates its own engine from the shared configuration
    so large model state is not serialized. The reference library is NOT
    passed as data: the worker receives only the compact :class:`LibrarySpec`
    and opens the SQLite/Zarr store itself (see :mod:`MassFlow.library`), so
    worker count never multiplies a serialized Python library. Spectra are
    streamed from the store in bounded chunks during each file's search.
    """
    from MassFlow.log_config import setup_structured_logging

    setup_structured_logging(level=logging.INFO, force_json=True)

    global _worker_engine, _worker_router, _worker_fallback_engine
    global _worker_backend, _worker_library_spec

    _worker_engine = get_similarity_engine(config.similarity)
    _worker_router = (
        MLRouter(config.similarity) if config.similarity.enable_routing else None
    )
    _worker_fallback_engine = _build_classical_fallback_engine(config.similarity)

    _worker_library_spec = library_spec
    if library_spec is not None:
        _worker_backend = open_library(library_spec, config.processing)
    else:
        _worker_backend = None


def _build_classical_fallback_engine(
    similarity_config: SimilarityConfig,
) -> SimilarityEngine:
    """Build the modified_cosine fallback engine for the ML API boundary.

    Used when the configured engine fails at search time — a remote ML
    endpoint that is unreachable (or whose circuit breaker has opened) or a
    local environment missing the heavy dependencies (PyTorch, Gensim).
    Empirical p-value scoring is applied on top of these results by the
    normal FDR block in ``_process_single_file``.

    Parameters
    ----------
    similarity_config : SimilarityConfig
        The active similarity configuration (tolerances are inherited).

    Returns
    -------
    SimilarityEngine
        A classical modified_cosine engine.
    """
    fallback_config = SimilarityConfig(
        algorithm="modified_cosine",
        ms1_tolerance=similarity_config.ms1_tolerance,
        ms2_tolerance=similarity_config.ms2_tolerance,
        resolution_ppm=similarity_config.resolution_ppm,
        min_score=similarity_config.min_score,
        min_matched_peaks=similarity_config.min_matched_peaks,
        rt_tolerance=similarity_config.rt_tolerance,
        rt_tolerance_unit=similarity_config.rt_tolerance_unit,
    )
    return SimilarityEngine(fallback_config)


def _process_single_file(
    query_file: Path,
    config: MassFlowConfig,
    library_size: int | None = None,
    library_spec: LibrarySpec | None = None,
) -> FileExecutionResult:
    """
    Process one experimental file against the configured reference library.

    The worker loads and processes the query spectra, ensures query IDs are
    stable, streams the reference library from the worker-owned backend in
    bounded chunks (the engine generates deterministic decoys per chunk), runs
    similarity search on each chunk, and then applies FDR filtering across the
    aggregated results for that one file.

    When ``config.similarity.enable_routing`` is True, each query spectrum is
    classified by :class:`MLRouter` as "easy" or "hard" based on its
    :class:`~MassFlow.models.TriageProfile`. Easy queries are scored by a fast
    classical engine (e.g. modified cosine); hard queries are dispatched to an
    ML consensus engine. All results are pooled for a unified per-query
    target-decoy FDR calculation (see :func:`MassFlow.similarity.calculate_fdr`
    for the competition-unit contract).

    If the ML engine fails or times out, the hard batch automatically falls
    back to a classical engine without aborting the file.

    Parameters
    ----------
    query_file : Path
        Experimental spectral file to process.
    config : MassFlowConfig
        Full pipeline configuration used for loading, processing, and scoring.
    library_size : int or None
        The true processed reference-library size (targets only, decoys
        excluded), provided by the parent's :func:`prepare_library` call.
        When None, the size is derived from the backend store count or the
        streamed library iterator.
    library_spec : LibrarySpec or None
        Compact worker-openable library description. When None (direct API
        call without a prepared store), the configured raw library file is
        streamed via a file backend.

    Returns
    -------
    FileExecutionResult
        The structured per-file outcome: status (``success`` / ``degraded`` /
        ``failed``), spectrum counts, hits produced, warnings, fatal errors,
        and degraded-mode flags. A file whose data could not be loaded,
        validated, or scored is reported as ``failed`` with explicit
        ``fatal_errors`` — never as an empty success. The processed query
        spectra and filtered results are carried on the result for export.
    """
    result = FileExecutionResult(status="success", input_path=query_file)
    collect_diagnostics = config.similarity.collect_retrieval_diagnostics
    rejection_summary = RejectionSummary() if collect_diagnostics else None
    diagnostic_reporter = rejection_summary.record if rejection_summary else None
    if collect_diagnostics:
        run_sha, run_tree_dirty = _git_sha()
        result.retrieval_diagnostics = {
            "schema_version": 1,
            "run_sha": run_sha,
            "run_tree_dirty": run_tree_dirty,
            "query_file": str(query_file),
            "effective_configuration": config.normalized_config(),
            "spectrum_counts": {},
            "rejections": {},
            "search": {"status": "not_started"},
            "confidence": {"state": "unavailable"},
            "terminal_query_outcomes": {},
            "unknown_or_unattributable": 0,
        }
    try:
        # ------------------------------------------------------------------
        # 1. Load, validate, and process query spectra
        # ------------------------------------------------------------------
        # The I/O validation layer drops malformed spectra; each rejection is
        # collected so spectrum-level issues are observable and recorded in
        # provenance instead of vanishing into the quarantine log alone.
        rejection_collector = _RejectionCollector()
        raw_rejection_counts: dict[str, int] = {}
        raw_ledger = io.RawRejectionLedger(
            config.output_directory / f"{query_file.stem}_raw_rejections.jsonl"
        )

        def _record_raw_rejection(event: RejectionEvent) -> None:
            category = raw_rejection_category(event)
            raw_rejection_counts[category] = raw_rejection_counts.get(category, 0) + 1
            raw_ledger.record(event)
            if diagnostic_reporter is not None:
                diagnostic_reporter(event)

        load_kwargs: dict[str, Any] = {
            "file_format": config.input.format,
            "rejection_reporter": rejection_collector,
            "diagnostic_reporter": _record_raw_rejection,
        }
        query_gen = io.load_spectra(query_file, **load_kwargs)
        validated_queries = _CountingIterator(query_gen)
        # Rejections from the strict 5 ppm physical-integrity gate in
        # processing are collected separately so their reasons surface in the
        # file-level failure message (the drop itself is counted through the
        # usual processing length-delta accounting below).
        physics_collector = _RejectionCollector()
        processing_kwargs: dict[str, Any] = {
            "rejection_reporter": physics_collector,
        }
        if diagnostic_reporter is not None:
            processing_kwargs["diagnostic_reporter"] = diagnostic_reporter
        raw_input_scan_complete = False
        try:
            with raw_ledger:
                query_spectra = list(
                    processing.process_spectra(
                        validated_queries,
                        config.processing,
                        **processing_kwargs,
                    )
                )
                raw_input_scan_complete = True
        finally:
            # Include records for both successful mixed files and failed files.
            if raw_ledger.count:
                result.raw_input_rejections = {
                    "schema_version": 1,
                    "source_path": str(query_file),
                    "total": raw_ledger.count,
                    "input_scan_complete": raw_input_scan_complete,
                    "reason_counts": dict(sorted(raw_rejection_counts.items())),
                    "ledger_path": str(raw_ledger.path),
                }

        n_validated = validated_queries.count
        n_processing_drops = max(n_validated - len(query_spectra), 0)
        result.spectra_loaded = n_validated
        result.spectra_rejected = rejection_collector.count + n_processing_drops
        rejection_counts = dict(rejection_collector.category_counts)
        for category, count in physics_collector.category_counts.items():
            key = f"physical_integrity: {category}"
            rejection_counts[key] = rejection_counts.get(key, 0) + count
        unattributed_drops = n_processing_drops - physics_collector.count
        if unattributed_drops > 0:
            rejection_counts["processing (peak filters or metadata)"] = (
                unattributed_drops
            )
        result.rejection_counts = rejection_counts
        if result.retrieval_diagnostics is not None and rejection_summary is not None:
            known_processing_rejections = sum(
                count
                for stage, count in rejection_summary.stage_counts.items()
                if stage != "input_validation"
            )
            result.retrieval_diagnostics["spectrum_counts"] = {
                "input_rejected": rejection_collector.count,
                "validated_before_processing": n_validated,
                "processing_rejected": n_processing_drops,
                "processed": len(query_spectra),
                "observed_by_pipeline": rejection_collector.count + n_validated,
            }
            result.retrieval_diagnostics["rejections"] = rejection_summary.as_dict()
            result.retrieval_diagnostics["unknown_or_unattributable"] = max(
                n_processing_drops - known_processing_rejections, 0
            )

        if not query_spectra:
            # The file yielded no analyzable spectra: its data were NOT
            # processed. This is a file-level failure, not a success.
            reasons = "; ".join(rejection_collector.reasons) or "none recorded"
            physics_note = ""
            if physics_collector.count:
                physics_reasons = "; ".join(physics_collector.reasons)
                physics_note = (
                    f" ({physics_collector.count} failed the strict 5 ppm "
                    f"physical-integrity validation: {physics_reasons})"
                )
            if result.retrieval_diagnostics is not None:
                rejected = rejection_collector.count + n_processing_drops
                result.retrieval_diagnostics["terminal_query_outcomes"] = {
                    "preprocessing_rejected": rejected,
                }
            result.status = "failed"
            result.fatal_errors.append(
                f"No analyzable spectra: {rejection_collector.count} rejected "
                f"by validation ({reasons}), {n_processing_drops} dropped by "
                f"processing{physics_note}."
            )
            logger.error("Failed to process %s: %s", query_file, result.fatal_errors[0])
            return result

        # A partial processing drop must be as explicit as a total one: the
        # report's spectra_rejected count alone does not say that configured
        # filters, rather than input validation, removed searchable spectra.
        if n_processing_drops:
            processing_drop_warning = (
                f"{n_processing_drops} of {n_validated} validated query spectra "
                "were dropped by processing (configured peak filters, metadata "
                "processing or the strict 5 ppm physical-integrity gate) and were "
                "not searched; they are counted in spectra_rejected together with "
                f"{rejection_collector.count} input-validation rejection(s)."
            )
            logger.warning(processing_drop_warning)
            result.warnings.append(processing_drop_warning)

        # Empty spectra survive processing by documented policy, but a query
        # with no fragment peaks cannot produce spectral evidence. Make the
        # loss explicit so an all-"Unknown" file is not read as "no match".
        empty_query_count = sum(1 for q in query_spectra if q.peaks.mz.size == 0)
        if empty_query_count:
            empty_warning = (
                f"{empty_query_count} of {len(query_spectra)} query spectra have no "
                "fragment peaks left after peak processing; no fragment can match, "
                "so they carry no spectral evidence for any candidate. Check "
                "noise_threshold/min_intensity against the file's intensity scale "
                "and the configured m/z window."
            )
            logger.warning(empty_warning)
            result.warnings.append(empty_warning)
            if empty_query_count == len(query_spectra):
                # Every query lost all peaks: the file cannot yield evidence.
                # Isolated empty scans (common in DDA mzML) warn only.
                result.degraded_mode_flags.append(
                    "empty_query_spectra_after_processing"
                )

        # Ensure unique IDs for nodes. An unlabelled query is named by its
        # loader ordinal (recorded before validation), so quarantined records
        # cannot shift later labels onto a different source spectrum.
        seen_ids = set()
        for i, q in enumerate(query_spectra):
            base_id = q.get("id")
            # Source identity is exported separately from the display label
            # (query_source_id / query_source_index), so a deduplicated label
            # such as "X_1" is never mistaken for a source record called "X_1".
            # This sets one bookkeeping key on a pipeline-owned spectrum.
            q.set("massflow_source_id", None if base_id is None else str(base_id))
            if base_id is None:
                source_index = q.get("massflow_source_index")
                ordinal = source_index if isinstance(source_index, int) else i
                base_id = f"{query_file.stem}_query_{ordinal}"
            # Fallback labels share the dedup loop: a real ID equal to a fallback
            # label must not produce two rows with one query_id (FDR keys on it).
            new_id = str(base_id)
            counter = 1
            while new_id in seen_ids:
                new_id = f"{base_id}_{counter}"
                counter += 1

            q.set("id", new_id)
            seen_ids.add(new_id)

        global _worker_engine, _worker_router, _worker_backend

        standard_queries = query_spectra

        # ---- Routing decision --------------------------------------------------
        enable_routing = getattr(config.similarity, "enable_routing", False)

        counted_ref_iterator: _CountingIterator | None = None
        materialized_library_size: int | None = None

        # Decoy-generation parameters come from the processing config; the
        # engine generates deterministic per-chunk decoys (chunk-invariant),
        # identical to a full-library decoy set.
        decoy_min_relative_intensity = config.processing.decoy_min_relative_intensity
        decoy_mz_shift_da = config.processing.decoy_mz_shift_da

        # ---- Library access (unified backend streaming) ------------------------
        # Workers open the SQLite/Zarr store themselves from the compact
        # LibrarySpec: only the spec crosses the process boundary, never the
        # spectral payload. The engine's lazy decorator consumes the backend
        # stream in bounded 10k chunks and generates decoys per chunk, so
        # per-worker memory is bounded by the chunk size, not the library
        # size. Results are identical to a full in-memory library because the
        # store round-trips spectra byte-for-byte and decoys are
        # chunk-invariant.
        backend = _worker_backend
        if backend is None:
            spec = library_spec
            if spec is None:
                # Direct-API / test fallback: stream the configured raw file.
                if config.input.library_path is None:
                    raise ValueError("Library path is not configured.")
                spec = LibrarySpec(path=config.input.library_path, kind="file")
            backend = open_library(spec, config.processing)

        if enable_routing:
            # Routing dispatches queries across engines that each iterate the
            # library, so the (experimental) routing path materializes the
            # library once per file, matching the pre-refactor worker path.
            library_list = list(backend.iter_spectra())
            materialized_library_size = len(library_list)
            router = (
                _worker_router
                if _worker_router is not None
                else MLRouter(config.similarity)
            )
            all_results = router.route_and_search(
                standard_queries,
                library_list,
                include_decoys=True,
                decoy_min_relative_intensity=decoy_min_relative_intensity,
                decoy_mz_shift_da=decoy_mz_shift_da,
            )
            result.degraded_mode_flags.extend(
                getattr(router, "degraded_mode_flags", [])
            )
            active_engine: Any = router
        else:
            counted_ref_iterator = _CountingIterator(backend.iter_spectra())
            engine = (
                _worker_engine
                if _worker_engine is not None
                else get_similarity_engine(config.similarity)
            )
            active_engine = engine
            try:
                all_results = engine.search(
                    standard_queries,
                    counted_ref_iterator,
                    include_decoys=True,
                    decoy_min_relative_intensity=decoy_min_relative_intensity,
                    decoy_mz_shift_da=decoy_mz_shift_da,
                )
            except Exception as exc:
                logger.warning(
                    "Configured engine '%s' failed (%s); falling back "
                    "to modified_cosine scoring.",
                    config.similarity.algorithm,
                    exc,
                )
                result.degraded_mode_flags.append(
                    f"engine_fallback:{config.similarity.algorithm}"
                )
                fallback_engine = (
                    _worker_fallback_engine
                    if _worker_fallback_engine is not None
                    else _build_classical_fallback_engine(config.similarity)
                )
                # Retry with a FRESH library stream: the failed engine may
                # have consumed part of the first iterator. Count this pass so
                # the derived library size reflects the pass that succeeded.
                counted_ref_iterator = _CountingIterator(backend.iter_spectra())
                all_results = fallback_engine.search(
                    standard_queries,
                    counted_ref_iterator,
                    include_decoys=True,
                    decoy_min_relative_intensity=decoy_min_relative_intensity,
                    decoy_mz_shift_da=decoy_mz_shift_da,
                )
                active_engine = fallback_engine
            result.degraded_mode_flags.extend(
                getattr(active_engine, "degraded_mode_flags", [])
            )

        # Decoy-side search statistics of the engine that actually produced the
        # results: how many decoy pairs were scored and how good the best decoy
        # hit was. Used to explain an empty decoy null below ("scored but below
        # the gates" vs "never scored").
        decoy_diagnostics: dict[str, Any] = dict(
            getattr(active_engine, "decoy_diagnostics", {}) or {}
        )
        search_diagnostics = dict(
            getattr(active_engine, "retrieval_diagnostics", {}) or {}
        )
        if result.retrieval_diagnostics is not None:
            result.retrieval_diagnostics["search"] = (
                search_diagnostics
                if search_diagnostics
                else {
                    "status": "unavailable",
                    "reason": "active engine does not expose classical pair-stage counts",
                }
            )

        # Per-query target-decoy competition (TDC): the competition unit is the
        # query spectrum. Each query contributes its best target hit and its
        # best decoy hit exactly once (see
        # MassFlow.similarity.calculate_fdr for the full contract).
        from MassFlow.confidence import assess_confidence

        assessment = assess_confidence(all_results)
        result.confidence_summary = assessment.metadata()
        if assessment.state == "invalid":
            raise ValueError(f"Invalid confidence family: {assessment.invalid_reason}")
        q_by_query = assessment.legacy_q_values
        p_by_query = assessment.legacy_p_values
        fdr_summary = assessment.summary

        # True processed library size (targets only): the explicit parameter
        # from the parent's store build is authoritative; direct-API callers
        # fall back to the streamed count (exact after a successful search) or
        # the materialized routing library's length. The backend's
        # ``spectrum_count`` is deliberately NOT used here for file backends —
        # it would require an extra full parse of the library.
        if library_size is not None:
            lib_size = library_size
        elif counted_ref_iterator is not None:
            lib_size = counted_ref_iterator.count
        elif materialized_library_size is not None:
            lib_size = materialized_library_size
        else:
            lib_size = 0

        is_small_library = lib_size < 2000

        # When the parent process could not know the library size (direct API
        # invocation without a prepared store), emit the small-library warning
        # here so no execution mode silently loses it.
        if (
            is_small_library
            and library_size is None
            and _worker_library_spec is None
            and getattr(config.similarity, "fdr_threshold", 0.01) < 0.1
        ):
            _emit_small_library_warning(
                lib_size, getattr(config.similarity, "fdr_threshold", 0.01)
            )

        # FDR provenance for the YAML sidecar: the competition-unit summary
        # behind every exported q-value, including the true library size that
        # determined the small-library status.
        result.fdr_summary = {**fdr_summary, "library_size": lib_size}

        if is_small_library:
            result.warnings.append(
                f"Small reference library ({lib_size} spectra): target-decoy FDR "
                "calibration is unvalidated; inspect surviving decoy counts and "
                "confidence_state. Library size alone establishes no error bound."
            )

        if fdr_summary["n_decoy_competitions"] == 0:
            # No decoy evidence: retain the historical numerical diagnostic,
            # explicitly unavailable as a statistical estimate. Neither a
            # target's correctness nor an error bound follows from this null.
            result.degraded_mode_flags.append("fdr_uncalibrated")
            detail = _describe_empty_decoy_null(decoy_diagnostics)
            result.warnings.append(
                "No decoy hits survived scoring; q-values are uncalibrated "
                "(legacy 1/N rank diagnostic). FDR claims are not supported for this "
                f"file. {detail}"
            )

        fdr_threshold = getattr(config.similarity, "fdr_threshold", 0.01)
        confidence_filtering_applied = assessment.state == "estimated_uncalibrated"
        filtering_reason = (
            "query_best_target_tdc_q_value"
            if confidence_filtering_applied
            else (
                "bypassed_unavailable_empty_decoy_null"
                if fdr_summary["n_target_competitions"] > 0
                else "no_target_observations"
            )
        )
        if result.confidence_summary is not None:
            result.confidence_summary["filtering"] = {
                "applied": confidence_filtering_applied,
                "fdr_threshold": fdr_threshold,
                "reason": filtering_reason,
            }

        if (
            not confidence_filtering_applied
            and fdr_threshold < 1.0
            and fdr_summary["n_target_competitions"] > 0
        ):
            bypass_warning = (
                f"Requested confidence filter (fdr_threshold={fdr_threshold}) could "
                "not be applied because confidence is unavailable (empty decoy null); "
                "retained candidates are uncalibrated and not confidence-filtered "
                f"(they do not satisfy a {fdr_threshold:g} FDR criterion)."
            )
            logger.warning(bypass_warning)
            result.warnings.append(bypass_warning)

        # Conceptual separation: candidate eligibility and scoring ran inside
        # search; assess_confidence produced confidence_state and nullable
        # confidence_q_value; confidence filtering runs ONLY when a real
        # decoy-competed confidence_q_value is available ("estimated_uncalibrated").
        # When confidence is unavailable, legacy_q_values retains the historical
        # 1/N rank diagnostic for compatibility without discarding valid candidates.
        fdr_filtered_results = []
        for res in all_results:
            if res.get("is_decoy", False):
                continue

            query_id = res.get("query_id")
            if query_id is None:
                # A result without a query id cannot be attributed to a
                # competition unit; it is never calibrated or exported.
                continue

            q_val = q_by_query.get(query_id, 1.0)
            p_val = p_by_query.get(query_id, 1.0)
            confidence_q = assessment.q_values.get(query_id)

            res["confidence_state"] = assessment.state
            res["confidence_q_value"] = confidence_q
            res["confidence_method"] = "pooled_query_maxima_plus_one_v1"
            res["confidence_scope"] = "query_best_target"
            res["confidence_limitations"] = list(assessment.limitations)
            res["q_value"] = q_val
            res["p_value"] = p_val

            if confidence_filtering_applied:
                if confidence_q is not None and confidence_q <= fdr_threshold:
                    fdr_filtered_results.append(res)
            else:
                fdr_filtered_results.append(res)

        # Sort results descending by score
        fdr_filtered_results.sort(key=lambda x: x["score"], reverse=True)
        if result.retrieval_diagnostics is not None:
            result.retrieval_diagnostics["confidence"] = {
                "state": assessment.state,
                "limitations": list(assessment.limitations),
                "legacy_q_values_are_calibrated": False,
                "filtering_applied": confidence_filtering_applied,
                "fdr_threshold": fdr_threshold,
                "filtering_reason": filtering_reason,
            }
            terminal_outcomes: dict[str, int] = {
                "preprocessing_rejected": rejection_collector.count + n_processing_drops
            }
            unknown_count = int(
                result.retrieval_diagnostics.get("unknown_or_unattributable", 0)
            )
            search_queries = search_diagnostics.get("queries", {})
            if not isinstance(search_queries, dict):
                search_queries = {}
            processed_query_count = len(query_spectra)
            confidence_state_counts: dict[str, int] = {}
            if search_queries:
                exported_query_ids = {
                    str(row.get("query_id")) for row in fdr_filtered_results
                }
                for query_id, query_diagnostic in search_queries.items():
                    query_diagnostic["confidence_state"] = assessment.state
                    confidence_state_counts[assessment.state] = (
                        confidence_state_counts.get(assessment.state, 0) + 1
                    )
                    target_diagnostic = query_diagnostic.get("target", {})
                    if target_diagnostic.get("returned_by_search", 0) > 0:
                        outcome = (
                            DiagnosticReason.CANDIDATE_RETURNED.value
                            if str(query_id) in exported_query_ids
                            else DiagnosticReason.CONFIDENCE_FILTER_REJECTED.value
                        )
                        query_diagnostic["terminal_outcome"] = outcome
                    outcome = str(query_diagnostic.get("terminal_outcome", "unknown"))
                    terminal_outcomes[outcome] = terminal_outcomes.get(outcome, 0) + 1
                    if outcome == DiagnosticReason.UNKNOWN.value:
                        unknown_count += 1
                missing_query_count = max(
                    processed_query_count - len(search_queries), 0
                )
                if missing_query_count:
                    unknown_outcome = DiagnosticReason.UNKNOWN.value
                    terminal_outcomes[unknown_outcome] = (
                        terminal_outcomes.get(unknown_outcome, 0) + missing_query_count
                    )
                    unknown_count += missing_query_count
                    confidence_state_counts[assessment.state] = (
                        confidence_state_counts.get(assessment.state, 0)
                        + missing_query_count
                    )
            else:
                unknown_outcome = DiagnosticReason.UNKNOWN.value
                terminal_outcomes[unknown_outcome] = (
                    terminal_outcomes.get(unknown_outcome, 0) + processed_query_count
                )
                unknown_count += processed_query_count
                confidence_state_counts[assessment.state] = processed_query_count
            result.retrieval_diagnostics["confidence_state_counts"] = dict(
                sorted(confidence_state_counts.items())
            )
            result.retrieval_diagnostics["terminal_query_outcomes"] = dict(
                sorted(terminal_outcomes.items())
            )
            result.retrieval_diagnostics["unknown_or_unattributable"] = unknown_count

        result.hits_produced = len(fdr_filtered_results)
        result.query_spectra = query_spectra
        result.results = fdr_filtered_results

        # A file processed with any degraded machinery is "degraded", never
        # silently "successful".
        if result.degraded_mode_flags:
            result.status = "degraded"

        return result

    except Exception as e:
        # Last-resort boundary: ANY exception escapes as an explicit file
        # failure. The file must never degrade into an empty successful run.
        result.status = "failed"
        result.fatal_errors.append(f"{type(e).__name__}: {e}")
        logger.error(f"Failed to process {query_file}: {e}", exc_info=True)
        return result


def _handle_file_results(
    result: FileExecutionResult,
    config: MassFlowConfig,
    config_path: Path | str | None = None,
) -> None:
    """Export results (or an explicit failure report) for one processed file.

    Failure model: a ``failed`` file NEVER produces a results CSV — an empty
    CSV would be mistaken for a successful annotation. Instead it produces
    an explicit ``<stem>_failed.report.yaml`` provenance record carrying the
    fatal errors. Successful and degraded files produce the normal
    ``<stem>_results.<ext>`` table plus the provenance sidecar, which records
    the status, spectrum counts, warnings, and degraded-mode flags.
    """
    if result.status == "failed":
        failure_report = (
            config.output_directory / f"{result.input_path.stem}_failed.report.yaml"
        )
        _write_analysis_report(
            report_path=failure_report,
            config=config,
            result=result,
            config_path=config_path,
        )
        logger.error(
            "File FAILED: %s — %s",
            result.input_path,
            "; ".join(result.fatal_errors),
        )
        return

    if not result.query_spectra:
        logger.warning(f"No valid spectra extracted from {result.input_path}.")
        return

    # Save intermediate results for this file (Collision Prevention)
    base_stem = result.input_path.stem
    export_format = config.export.format.lower()
    ext_map = {
        "csv": "csv",
        "mztab": "mztab",
    }
    ext = ext_map.get(export_format, "csv")

    out_file = config.output_directory / f"{base_stem}_results.{ext}"
    counter = 1
    while out_file.exists():
        out_file = config.output_directory / f"{base_stem}_{counter}_results.{ext}"
        counter += 1

    results_dict = cast(List[Dict[str, Any]], result.results)
    # A run whose decoy null was empty supports no FDR claim: its q-values are
    # a legacy 1/N rank diagnostic. The rows are exported (the score filter
    # is real evidence) but labeled uncalibrated so the table can never be read
    # as FDR-controlled.
    uncalibrated = "fdr_uncalibrated" in result.degraded_mode_flags
    # Route to the correct exporter based on config.export.format
    if export_format == "mztab":
        io.save_match_results_to_mztab(
            results_dict,
            out_file,
            query_spectra=result.query_spectra,
            uncalibrated=uncalibrated,
        )
    else:
        io.save_match_results(
            results_dict,
            out_file,
            query_spectra=result.query_spectra,
            uncalibrated=uncalibrated,
        )

    result.output_path = out_file

    report_file = config.output_directory / f"{out_file.stem}.report.yaml"
    _write_analysis_report(
        report_path=report_file,
        config=config,
        result=result,
        config_path=config_path,
    )


def _write_analysis_report(
    report_path: Path,
    config: MassFlowConfig,
    result: FileExecutionResult,
    config_path: Path | str | None = None,
) -> None:
    """
    Generate a concise provenance payload and delegate saving to the I/O layer.

    The sidecar records the per-file execution outcome — status, spectrum
    counts, warnings, fatal errors, and degraded-mode flags — so that a
    degraded or partially failed run is never indistinguishable from a clean
    one.

    The I/O helper :func:`io.save_analysis_report` is used so tests can patch and
    assert calls instead of inspecting on-disk files.
    """
    report_payload = {
        "query_file": str(result.input_path),
        "results_csv": str(result.output_path) if result.output_path else None,
        "library_path": str(config.input.library_path)
        if config.input.library_path
        else None,
        "status": result.status,
        "spectra_loaded": result.spectra_loaded,
        "spectra_rejected": result.spectra_rejected,
        "rejection_counts": dict(result.rejection_counts),
        "hits_produced": result.hits_produced,
        "warnings": list(result.warnings),
        "fatal_errors": list(result.fatal_errors),
        "degraded_mode_flags": list(result.degraded_mode_flags),
        "num_queries": len(result.query_spectra),
        "num_matches": len(result.results),
        "processing": config.processing.model_dump(mode="json"),
        "similarity": config.similarity.model_dump(mode="json"),
        "search_semantics": config.similarity.search_semantics(),
        "workflow": config.workflow.model_dump(mode="json"),
        "retention_time": {
            "unit": "seconds",
            "tolerance_value": config.similarity.rt_tolerance,
            "tolerance_unit": config.similarity.rt_tolerance_unit,
            "tolerance_seconds": config.similarity.rt_tolerance_seconds,
        },
        # Normalized configuration representation (schema version, source
        # config file, full effective config with resolved paths, digest).
        "config": config.normalized_config(),
    }

    # Full raw-input rejection identities live in a streaming JSONL file.
    # The sidecar retains exact category counts and hashes for auditability.
    if result.raw_input_rejections is not None:
        raw = dict(result.raw_input_rejections)
        ledger_path = Path(raw["ledger_path"])
        if ledger_path.is_file():
            raw["ledger_sha256"] = _file_sha256(ledger_path)
        if result.input_path.is_file():
            raw["source_sha256"] = _file_sha256(result.input_path)
        report_payload["raw_input_rejections"] = raw

    # FDR provenance: the competition-unit summary behind every exported
    # q-value.
    if result.fdr_summary is not None:
        report_payload["fdr"] = {
            "model": "per_query_target_decoy",
            **result.fdr_summary,
        }

    if result.confidence_summary is not None:
        report_payload["confidence"] = result.confidence_summary

    # Library lineage: the exact database store searched, its build-history
    # row (input file, config hash, processing fingerprint, exact build
    # timestamp), and the store's schema version. The recorded build digest
    # can be compared with this run's ``config`` digest to detect stale
    # libraries.
    if result.library_provenance is not None:
        report_payload["library"] = result.library_provenance

    if result.retrieval_diagnostics is not None:
        diagnostic_path = report_path.with_name(
            report_path.name.replace(".report.yaml", ".diagnostics.json")
        )
        fingerprints: dict[str, Any] = {}
        if result.input_path.is_file():
            fingerprints["query_file_sha256"] = _file_sha256(result.input_path)
        if config.input.library_path is not None:
            library_path = Path(config.input.library_path)
            if library_path.exists() and library_path.is_file():
                fingerprints["library_file_sha256"] = _file_sha256(library_path)
        result.retrieval_diagnostics["fingerprints"] = fingerprints
        report_payload["retrieval_diagnostics_json"] = str(diagnostic_path)
        io.save_retrieval_diagnostics_json(
            diagnostic_path, result.retrieval_diagnostics
        )
    # Delegate to IO layer for file writing so tests can patch io.save_analysis_report
    io.save_analysis_report(report_path, report_payload)


def _write_run_provenance(output_directory: Path, payload: dict[str, Any]) -> Path:
    """Write the run-level provenance file.

    Written BEFORE any per-file processing begins, so every result file can
    be traced back to the exact environment, configuration, and inputs that
    produced it.  Repeated runs sharing an output directory use the same
    counter-suffix convention as result CSVs (``run_provenance.json``,
    ``run_provenance_1.json``, ...) and never overwrite each other.
    """
    provenance_path = output_directory / "run_provenance.json"
    counter = 1
    while provenance_path.exists():
        provenance_path = output_directory / f"run_provenance_{counter}.json"
        counter += 1
    provenance_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return provenance_path


def _repo_root() -> Optional[Path]:
    """Return the repository root (when running from a checkout)."""
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / ".git").exists() or (candidate / "uv.lock").exists():
        return candidate
    return None


def _git_sha() -> tuple[Optional[str], bool]:
    """Return (commit SHA, dirty flag) for the checkout, or (None, False)."""
    import subprocess

    root = _repo_root()
    if root is None:
        return None, False
    try:
        sha = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        ).stdout.strip()
        dirty_proc = subprocess.run(
            ["git", "-C", str(root), "status", "--porcelain"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        )
        return (sha or None), bool(dirty_proc.stdout.strip())
    except Exception:
        return None, False


def _dependency_versions() -> dict[str, str]:
    """Resolved versions of the direct dependencies (importlib.metadata)."""
    import importlib.metadata as metadata
    import re

    from packaging.requirements import InvalidRequirement, Requirement

    from . import __distribution_name__

    versions: dict[str, str] = {}
    try:
        dist = metadata.distribution(__distribution_name__)
        for requirement_str in dist.requires or []:
            try:
                req = Requirement(requirement_str)
            except InvalidRequirement:
                name = re.split(r"[<>=!~;\[\s]", requirement_str.strip(), maxsplit=1)[0]
            else:
                name = req.name
            if not name:
                continue
            try:
                versions[name] = metadata.version(name)
            except metadata.PackageNotFoundError:
                versions.setdefault(name, "<not installed>")
    except metadata.PackageNotFoundError:
        pass
    try:
        versions["massflow"] = metadata.version(__distribution_name__)
    except metadata.PackageNotFoundError:
        versions["massflow"] = "<not installed>"
    return versions


def _lockfile_digest() -> Optional[str]:
    """SHA-256 of the committed ``uv.lock`` (None when not a checkout)."""
    root = _repo_root()
    if root is None:
        return None
    lockfile = root / "uv.lock"
    if not lockfile.is_file():
        return None
    return _file_sha256(lockfile)


def _file_sha256(path: Path) -> str:
    """Streaming SHA-256 of a file's contents."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _path_digest(path: Path) -> tuple[str, str]:
    """Content digest of a file, or a manifest digest of a directory.

    Returns ``(kind, sha256)`` where ``kind`` is ``"file"`` or
    ``"directory"``.  Directory digests are computed over the sorted
    relative paths and sizes of every contained file, so identical directory
    contents produce identical digests.
    """
    if path.is_dir():
        digest = hashlib.sha256()
        entries: list[tuple[str, int]] = []
        for child in sorted(path.rglob("*")):
            if child.is_file():
                entries.append((str(child.relative_to(path)), child.stat().st_size))
        for relative, size in entries:
            digest.update(relative.encode("utf-8"))
            digest.update(b"\0")
            digest.update(str(size).encode("utf-8"))
            digest.update(b"\n")
        return "directory", digest.hexdigest()
    return "file", _file_sha256(path)


def _build_run_provenance(
    config: MassFlowConfig,
    input_files: list[Path],
    backend: str,
    library_spec: LibrarySpec | None = None,
    library_size: int | None = None,
) -> dict[str, Any]:
    """Assemble the run-level provenance payload (static part).

    Records everything needed to recreate the run's scientific context:
    MassFlow version, git SHA, Python version, resolved dependency
    versions, the committed lockfile digest, the normalized configuration
    (with its own digest), engine/processing configuration, storage
    backend, decoy seed, input file hashes, the reference-library digest,
    and the (explicitly time-varying) run start timestamp.

    The only fields that vary between two identical runs are
    ``run_started_at`` (and ``completed_at``/``results``, added by
    :func:`_finalize_run_provenance` after processing).
    """
    import platform
    from datetime import datetime, timezone

    git_sha, git_dirty = _git_sha()

    library_digest: Optional[str] = None
    library_kind: Optional[str] = None
    if config.input.library_path is not None:
        library_kind, library_digest = _path_digest(config.input.library_path)

    input_hashes: dict[str, str] = {}
    for input_file in input_files:
        kind, digest = _path_digest(input_file)
        input_hashes[str(input_file)] = f"{kind}:{digest}"

    payload: dict[str, Any] = {
        "schema_version": 2,
        "massflow_version": _dependency_versions().get("massflow", "unknown"),
        "git_sha": git_sha,
        "git_dirty": git_dirty,
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "dependencies": _dependency_versions(),
        "lockfile_digest_sha256": _lockfile_digest(),
        "config_file": str(config.config_path) if config.config_path else None,
        "effective_config": json.loads(config.model_dump_json()),
        "config_digest_sha256": config.normalized_config()["config_digest_sha256"],
        "engine": json.loads(config.similarity.model_dump_json()),
        "search_semantics": config.similarity.search_semantics(),
        "processing": json.loads(config.processing.model_dump_json()),
        "backend": backend,
        "decoy_seed": 42,  # generate_decoys() default; per-spectrum seeds are content-derived
        "decoy_config": {
            "min_relative_intensity": config.processing.decoy_min_relative_intensity,
            "mz_shift_da": config.processing.decoy_mz_shift_da,
        },
        "input_file_hashes": input_hashes,
        "reference_library_path": (
            str(config.input.library_path) if config.input.library_path else None
        ),
        "reference_library_sha256": library_digest,
        "reference_library_kind": library_kind,
        # The exact prepared store every worker opens: a managed library
        # generation is immutable, so this path keeps resolving to the data
        # this run recorded even if the source is edited or rebuilt later.
        "prepared_library": (
            {
                "path": str(library_spec.path),
                "kind": library_spec.kind,
                "storage_backend": library_spec.storage_backend or backend,
                "managed_generation": library_spec.managed_generation,
                "source_sha256": library_spec.managed_source_sha256,
                "spectrum_count": library_size,
            }
            if library_spec is not None
            else None
        ),
        "run_started_at": datetime.now(timezone.utc).isoformat(),
    }
    return payload


def _finalize_run_provenance(
    provenance_path: Path,
    execution_results: list[FileExecutionResult],
) -> None:
    """Append the completion summary to the run provenance file.

    Adds ``completed_at`` (explicitly time-varying) and the aggregated
    ``results`` summary (per-file statuses, warnings, degraded-mode flags,
    failed files) so a completed run's record includes warnings and
    degraded modes.
    """
    from datetime import datetime, timezone

    if not provenance_path.exists():
        return
    payload = json.loads(provenance_path.read_text())
    payload["completed_at"] = datetime.now(timezone.utc).isoformat()

    warnings: list[str] = []
    degraded_flags: list[str] = []
    failed_files: list[dict[str, Any]] = []
    for result in execution_results:
        for warning in result.warnings:
            if warning not in warnings:
                warnings.append(warning)
        for flag in result.degraded_mode_flags:
            if flag not in degraded_flags:
                degraded_flags.append(flag)
        if result.status == "failed":
            failed_files.append(
                {
                    "input_path": str(result.input_path),
                    "fatal_errors": list(result.fatal_errors),
                }
            )

    payload["results"] = {
        "files_total": len(execution_results),
        "files_succeeded": sum(1 for r in execution_results if r.status == "success"),
        "files_degraded": sum(1 for r in execution_results if r.status == "degraded"),
        "files_failed": sum(1 for r in execution_results if r.status == "failed"),
        "spectra_loaded_total": sum(r.spectra_loaded for r in execution_results),
        "spectra_rejected_total": sum(r.spectra_rejected for r in execution_results),
        "hits_produced_total": sum(r.hits_produced for r in execution_results),
        "warnings": warnings,
        "degraded_mode_flags": degraded_flags,
        "failed_files": failed_files,
    }
    provenance_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _emit_entropy_diagnostic(library_spec: LibrarySpec, config: MassFlowConfig) -> None:
    """Streaming target-decoy entropy diagnostic (bounded memory).

    Replaces the previous full-library in-memory comparison: spectra are
    streamed from the worker-openable store in bounded chunks, decoys are
    generated per chunk (deterministic and chunk-invariant), and the per-pair
    statistics are aggregated exactly (entropy is a per-spectrum quantity, so
    weighted aggregation over chunks equals the full-library comparison).
    """
    from MassFlow.similarity import compare_target_decoy_entropy, generate_decoys

    backend = open_library(library_spec, config.processing)
    try:
        total_pairs = 0
        weighted_mean_target = 0.0
        weighted_mean_decoy = 0.0
        weighted_mean_delta = 0.0
        max_delta = 0.0
        for chunk in backend.iter_processed_chunks(chunk_size=10_000):
            if not chunk:
                continue
            decoys = generate_decoys(
                chunk,
                min_relative_intensity=config.processing.decoy_min_relative_intensity,
                mz_shift_da=config.processing.decoy_mz_shift_da,
            )
            comparison = compare_target_decoy_entropy(
                chunk,
                decoys,
                min_relative_intensity=config.processing.decoy_min_relative_intensity,
            )
            n_pairs = int(comparison["compared_pairs"])
            total_pairs += n_pairs
            if n_pairs == 0:
                continue
            weighted_mean_target += comparison["mean_target_entropy"] * n_pairs
            weighted_mean_decoy += comparison["mean_decoy_entropy"] * n_pairs
            weighted_mean_delta += comparison["mean_abs_entropy_delta"] * n_pairs
            max_delta = max(max_delta, float(comparison["max_abs_entropy_delta"]))
    finally:
        backend.close()

    if total_pairs == 0:
        return
    mean_target = weighted_mean_target / total_pairs
    mean_decoy = weighted_mean_decoy / total_pairs
    mean_abs_delta = weighted_mean_delta / total_pairs
    logger.info(
        "Target-decoy entropy comparison: mean_target=%.4f nats, "
        "mean_decoy=%.4f nats, mean_abs_delta=%.6f, max_abs_delta=%.6f "
        "(%d pairs).",
        mean_target,
        mean_decoy,
        mean_abs_delta,
        max_delta,
        total_pairs,
    )
    if mean_abs_delta > 0.01:
        logger.warning(
            "Target and decoy entropy distributions systematically "
            "diverge (mean |delta| = %.4f nats). FDR calibration may be "
            "biased; check that baseline noise filtering is applied "
            "before decoy generation.",
            mean_abs_delta,
        )


def _build_library_provenance(
    config: MassFlowConfig,
    library_spec: LibrarySpec,
    library_size: int,
) -> dict[str, Any]:
    """Lineage payload linking results to the exact library store and build.

    Composed once in the parent process after :func:`prepare_library` and
    attached to every per-file :class:`FileExecutionResult`, so the YAML
    sidecar can point at the exact database that was searched: the effective
    store path/backend, its schema version and first-open timestamp, and the
    recorded ``library_builds`` row (input file, exact build timestamp,
    config digest, processing fingerprint). When the library is a raw file
    (direct-API path) or a pre-provenance / Zarr store without history, the
    missing parts are reported as ``None`` rather than guessed.
    """
    payload: dict[str, Any] = {
        "configured_library_path": (
            str(config.input.library_path) if config.input.library_path else None
        ),
        "store": {
            "path": str(library_spec.path),
            "kind": library_spec.kind,
            "storage_backend": library_spec.storage_backend or "sqlite",
            "managed_generation": library_spec.managed_generation,
            "source_sha256": library_spec.managed_source_sha256,
            "spectrum_count": library_size,
        },
        "build": None,
    }
    if library_spec.kind != "store":
        return payload

    backend = open_library(library_spec, config.processing)
    try:
        if hasattr(backend, "get_schema_version"):
            payload["store"]["schema_version"] = backend.get_schema_version()
        if hasattr(backend, "get_store_created_at"):
            payload["store"]["created_at"] = backend.get_store_created_at()
        if hasattr(backend, "get_latest_library_build"):
            latest = backend.get_latest_library_build()
            if latest is not None:
                payload["build"] = {
                    "id": int(latest["id"]),
                    "built_at": latest.get("built_at"),
                    "source_path": latest.get("source_path"),
                    "category": latest.get("category"),
                    "spectrum_count": latest.get("spectrum_count"),
                    "storage_backend": latest.get("storage_backend"),
                    "config_digest_sha256": latest.get("config_digest_sha256"),
                    "processing_fingerprint": latest.get("processing_fingerprint"),
                    "massflow_version": latest.get("massflow_version"),
                }
                details = latest.get("details")
                if isinstance(details, dict):
                    raw_rejections = details.get("raw_ingestion_rejections")
                    if isinstance(raw_rejections, dict):
                        # Surface the exact accepted-library lineage counts in
                        # ordinary per-file YAML provenance, not just db inspect.
                        payload["build"]["raw_ingestion_rejections"] = dict(
                            sorted(raw_rejections.items())
                        )
    finally:
        backend.close()
    return payload


def run_annotation_pipeline(
    config: MassFlowConfig, config_path: Path | str | None = None
) -> List[FileExecutionResult]:
    """
    Execute the full MassFlow annotation workflow.

    The workflow performs these major stages:

    0. Pre-flight validation: fail fast with clear errors before any
       expensive work (engine availability with the installed extras,
       library existence/format, query-input existence) — see
       :func:`preflight_annotation_run`.
    1. Normalize the reference library into a worker-openable store
       (streaming, bounded memory) and emit the FDR-calibration diagnostics.
    2. Discover query inputs from either a single file or a data directory.
    3. Dispatch one task per experimental file to a process pool; workers
       open the library store themselves and never receive spectral data.
    4. Within each worker, search the processed queries against chunked
       reference spectra and apply per-file FDR filtering.
    5. Export a result file (or an explicit failure report) for each
       processed experimental input.

    Parameters
    ----------
    config : MassFlowConfig
        The configuration object containing all settings for input/output paths,
        processing parameters, and similarity search options.
    config_path : Path or str or None, optional
        Original YAML configuration path used to create ``config``. When
        provided, it is written into the per-results provenance report.

    Returns
    -------
    list of FileExecutionResult
        One structured outcome per experimental input file. Files that
        failed are reported with ``status == "failed"`` and non-empty
        ``fatal_errors``; degraded files carry ``degraded_mode_flags``.
        Callers (e.g. the CLI) must treat any ``failed`` entry as a nonzero
        exit condition.

    Raises
    ------
    ValueError
        If the reference library path is missing or unsupported, no valid reference spectra are found,
        the input path is missing, or no supported input files are found.
    UnsupportedVendorFormatError
        If the reference library (or a single-file query input) is a vendor
        raw format; pre-flight, before any library store is built.
    RuntimeError
        If the configured similarity engine requires missing optional extras
        (e.g. ``spec2vec`` without ``massflow-msms[ml]``); pre-flight.

    Notes
    -----
    Batch robustness is preserved: one problematic experimental file does
    not abort the batch, but its failure is recorded explicitly in the
    returned results and in a ``<stem>_failed.report.yaml`` sidecar — never
    as a silently empty success.
    """
    # 0. Pre-flight: fail fast with clear errors BEFORE any library store is
    # built or any file is searched. A run whose engine cannot be
    # constructed, whose library is missing/vendor/unsupported, or whose
    # inputs do not exist must never spend minutes preparing a store first
    # (and must never leave partial stores behind). Warnings (missing
    # optional extras, vendor files queued for explicit per-file failure)
    # are logged here; the CLI additionally prints them at run start.
    for warning in preflight_annotation_run(config):
        logger.warning("PRE-FLIGHT: %s", warning)

    # 1. Prepare the reference library as a worker-openable store.
    # The full spectral payload never crosses the process boundary: the parent
    # normalizes the library once (streaming, bounded memory) and workers
    # open the store themselves from the compact LibrarySpec.
    config.output_directory.mkdir(parents=True, exist_ok=True)

    # Package boundary: an experimental configuration must be visibly
    # flagged before any processing begins. Experimental features are
    # implemented and tested, but they are outside the stable product
    # contract and must never be mistaken for it (docs/CAPABILITY_MATRIX.md).
    experimental_flags = experimental_surface_flags(config)
    if experimental_flags:
        logger.warning(
            "EXPERIMENTAL SURFACES ACTIVE: %s. This run is NOT part of the "
            "stable MassFlow product contract (see docs/CAPABILITY_MATRIX.md).",
            ", ".join(experimental_flags),
        )

    library_spec, library_size = prepare_library(config, config.output_directory)
    logger.info(
        "Reference library ready: %d spectra via %s (kind=%s).",
        library_size,
        library_spec.path,
        library_spec.kind,
    )
    # Lineage payload for the per-file YAML sidecars: links every result to
    # the exact library store used and its recorded build-history row.
    library_provenance = _build_library_provenance(config, library_spec, library_size)

    # FDR-calibration diagnostic: entropy-preserving decoys must not
    # systematically diverge from targets in spectral entropy. A large
    # delta indicates biased decoy generation and unreliable q-values.
    # Streamed in bounded chunks so the parent never holds the library.
    _emit_entropy_diagnostic(library_spec, config)

    # Only warn when both conditions are met:
    # 1. Library is small (< 2000 spectra)
    # 2. User has actually requested strict FDR (threshold < 0.1)
    fdr_threshold = getattr(config.similarity, "fdr_threshold", 0.01)
    if library_size < 2000 and fdr_threshold < 0.1:
        _emit_small_library_warning(library_size, fdr_threshold)

    # 2. Determine Input Files
    input_files = []
    input_path = Path(config.input.input_path)
    if not input_path.exists():
        raise ValueError(f"Input path does not exist: {input_path}")

    input_files = _discover_query_inputs(input_path)
    if not input_files:
        # Defense in depth: the pre-flight check already validated this, but
        # files may have changed between the check and the dispatch.
        raise ValueError(f"No supported spectral files found in {input_path}")

    # Run-level provenance: written BEFORE any per-file processing begins so
    # every result file can be traced back to the exact environment,
    # configuration, and inputs that produced it.  The recorded backend is
    # the EFFECTIVE backend of the library store actually used (from the
    # prepared spec), not merely the configured one.
    provenance_payload = _build_run_provenance(
        config,
        input_files,
        backend=library_spec.storage_backend or "sqlite",
        library_spec=library_spec,
        library_size=library_size,
    )
    provenance_path = _write_run_provenance(config.output_directory, provenance_payload)
    logger.info("Run provenance written to %s", provenance_path)

    # 3. Process Each File
    config.output_directory.mkdir(parents=True, exist_ok=True)

    logger.info(f"Processing {len(input_files)} experimental files...")

    execution_results: List[FileExecutionResult] = []

    if len(input_files) == 1:
        # Optimization for single file: avoid ProcessPool overhead and pickling
        qf = input_files[0]
        result = _process_single_file(
            qf, config, library_size=library_size, library_spec=library_spec
        )
        result.library_provenance = library_provenance
        _handle_file_results(result, config, config_path=config_path)
        execution_results.append(result)
    else:
        with ProcessPoolExecutor(
            mp_context=_WORKER_MP_CONTEXT,
            initializer=_init_worker,
            initargs=(config, library_spec),
        ) as executor:
            futures = {
                executor.submit(
                    _process_single_file, qf, config, library_size, library_spec
                ): qf
                for qf in input_files
            }

            for future in as_completed(futures):
                qf = futures[future]
                try:
                    result = future.result()
                except Exception as exc:
                    # The worker process died or raised something that escaped
                    # _process_single_file: synthesize an explicit failed
                    # result so the batch continues without pretending the
                    # file succeeded.
                    logger.error(f"Worker crashed for {qf}: {exc}", exc_info=True)
                    result = FileExecutionResult(
                        status="failed",
                        input_path=qf,
                        fatal_errors=[f"worker_crash: {type(exc).__name__}: {exc}"],
                    )
                result.library_provenance = library_provenance
                _handle_file_results(result, config, config_path=config_path)
                execution_results.append(result)

    # Per-file outcome summary: every file is accounted for explicitly.
    for result in sorted(execution_results, key=lambda r: str(r.input_path)):
        if result.status == "failed":
            logger.error(
                "[%s] %s: %s",
                result.status.upper(),
                result.input_path,
                "; ".join(result.fatal_errors),
            )
        else:
            suffix = (
                f" (degraded: {', '.join(result.degraded_mode_flags)})"
                if result.degraded_mode_flags
                else ""
            )
            logger.info(
                "[%s] %s: %d spectra loaded, %d rejected, %d hits%s",
                result.status.upper(),
                result.input_path,
                result.spectra_loaded,
                result.spectra_rejected,
                result.hits_produced,
                suffix,
            )

    n_failed = sum(1 for r in execution_results if r.status == "failed")
    logger.info(
        "Pipeline finished: %d file(s) processed, %d failed.",
        len(execution_results),
        n_failed,
    )

    # Completion summary (warnings, degraded modes, failed files) appended
    # to the run provenance record.
    _finalize_run_provenance(provenance_path, execution_results)

    return execution_results
