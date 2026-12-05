"""
Library preparation and the worker-owned backend model.

The multiprocessing failure of the previous design was serializing the FULL
``list[Spectrum]`` library into every ``ProcessPoolExecutor`` worker via
``initializer`` initargs: on ``spawn`` (macOS/Windows) each worker received a
private pickled copy (measured: ~116 MiB pickled + ~1.0 GiB RSS per worker at
100k spectra), and even on ``fork`` the copy-on-write pages were touched during
scoring, so RAM scaled linearly with worker count.

This module replaces that with a **worker-owned backend** model:

* ``prepare_library()`` runs once in the parent and normalizes any raw
  spectral library (mzML/mzXML/MGF/MSP) into a MassFlow store whose backend
  is selected by ``config.input.storage_backend`` (``sqlite`` default,
  ``zarr``, or ``hybrid``) — the setting has ONE meaning everywhere.  Store
  inputs (``.db``/``.sqlite``/``.zarr``) are used directly in their own
  backend.
* Only a compact, pickle-safe :class:`LibrarySpec` (a path plus two strings)
  crosses the process boundary.
* Every worker opens the store itself via :func:`open_library` and streams
  processed spectra in bounded chunks (10k spectra), so per-worker RAM is
  bounded by the chunk size, not the library size.
* The backend interface is the single :class:`MassFlow.storage.SpectralStore`
  contract: the annotation layer, CLI database commands, and streaming server
  all consume the same interface and never care whether the underlying
  library is SQLite or Zarr.
* Results are identical across backends because the store round-trips
  spectra byte-for-byte (float64 peak arrays + full metadata JSON; verified
  by ``tests/test_library.py`` and ``tests/test_storage_contract.py``) and
  decoy generation is chunk-invariant.

No distributed computing is introduced: everything stays on one machine, and
the store is a local file.
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Iterator, Literal, Optional

import numpy as np
from matchms import Spectrum

from MassFlow import io, processing
from MassFlow.config import MassFlowConfig, ProcessingConfig
from MassFlow.diagnostics import RejectionEvent, raw_rejection_category
from MassFlow.storage import SpectralStore, create_spectral_store

logger = logging.getLogger(__name__)

# Revision 7 keeps the mzML native spectrum ID and positive/negative scan
# polarity (as ``ionmode``) that the matchms mzML importer discarded, on top of
# revision 6 (quarantine of spectra with exact duplicate fragment m/z rows),
# revision 5 (canonical retention-time seconds and source-unit evidence) and
# revision 4 (missing precursors, fragment-only m/z windows, charge/adduct
# consistency, and acquisition-record identity). Caches prepared from mzML under
# an older reader lack record identity and polarity, so this union invalidates
# all earlier prepared caches.
PROCESSING_SEMANTICS_REVISION = 7

# Extension of MassFlow-native stores (opened directly by workers).
_STORE_EXTENSIONS = {".db", ".sqlite", ".zarr"}


@dataclass(frozen=True)
class LibrarySpec:
    """Compact, pickle-safe description of a reference library.

    This is the ONLY library-related object that crosses the process
    boundary. The full spectral payload never does.
    """

    path: Path
    kind: Literal["store", "file"]
    storage_backend: Optional[str] = None
    """For ``kind == "store"``: ``sqlite``, ``zarr``, or ``hybrid``."""


class RawFileLibraryStore(SpectralStore):
    """Read-only :class:`SpectralStore` adapter over a raw open-format file.

    Implements the unified backend interface by parsing and processing the
    file on demand (mzML/mzXML/MGF/MSP).  Used only for direct API calls that
    pass a ``LibrarySpec(kind="file")``; the pipeline itself normalizes raw
    files into MassFlow stores via :func:`prepare_library`.  Writes are
    rejected explicitly — a raw file is never a write target.
    """

    def __init__(self, path: Path, processing_config: ProcessingConfig) -> None:
        self._processing_config = processing_config
        super().__init__(path)

    def _initialize(self) -> None:
        """Nothing to open: the file is parsed lazily on each read."""

    def _iter_processed(self) -> Iterator[Spectrum]:
        raw = io.load_spectra(self.store_path, assign_record_ids=True)
        for spectrum in processing.process_spectra(raw, self._processing_config):
            if spectrum is None:
                continue
            yield spectrum

    def add_spectra(
        self,
        spectra: Iterator[Spectrum],
        category: str = "default",
        batch_size: int = 5000,
    ) -> int:
        raise NotImplementedError(
            "Raw spectral files are read-only; build a MassFlow store first "
            "(e.g. via MassFlow.library.prepare_library or `massflow db build`)."
        )

    def get_spectra(
        self,
        category: Optional[str] = None,
        name_pattern: Optional[str] = None,
    ) -> Iterator[Spectrum]:
        regex = None
        if name_pattern is not None:
            pattern = re.escape(name_pattern).replace(r"\%", ".*").replace(r"\_", ".")
            regex = re.compile(pattern)
        for spectrum in self._iter_processed():
            if (
                category is not None
                and str(spectrum.get("category", "raw")) != category
            ):
                continue
            if regex is not None:
                name = str(spectrum.get("compound_name") or spectrum.get("name") or "")
                if not regex.match(name):
                    continue
            yield spectrum

    def get_spectrum_by_id(self, spectrum_id: str) -> Optional[Spectrum]:
        for spectrum in self._iter_processed():
            if str(spectrum.get("id", "")) == spectrum_id:
                return spectrum
        return None

    def batch_get_arrays(
        self,
        spectrum_ids: Optional[list[str]] = None,
    ) -> tuple[list[np.ndarray], list[np.ndarray]]:
        spectra = list(self._iter_processed())
        if spectrum_ids is not None:
            wanted = set(spectrum_ids)
            spectra = [s for s in spectra if str(s.get("id", "")) in wanted]
        mz_arrays = [np.asarray(s.peaks.mz, dtype=np.float64) for s in spectra]
        intensity_arrays = [
            np.asarray(s.peaks.intensities, dtype=np.float64) for s in spectra
        ]
        return mz_arrays, intensity_arrays

    def get_total_spectra_count(self) -> int:
        return sum(1 for _ in self._iter_processed())

    def get_category_counts(self) -> dict[str, int]:
        return {"raw": self.get_total_spectra_count()}

    def get_precursor_mz_range(self) -> tuple[float, float]:
        values = [
            float(s.get("precursor_mz"))
            for s in self._iter_processed()
            if s.get("precursor_mz") is not None
        ]
        if not values:
            return (0.0, 0.0)
        return (min(values), max(values))

    _RAW_METADATA_FIELDS = [
        "id",
        "name",
        "precursor_mz",
        "charge",
        "ionmode",
        "adduct",
        "category",
    ]

    def metadata_query(
        self,
        fields: list[str],
        indices: Optional[np.ndarray] = None,
        category: Optional[str] = None,
    ) -> dict[str, np.ndarray]:
        for field in fields:
            if field not in self._RAW_METADATA_FIELDS:
                raise ValueError(
                    f"Unknown metadata field: '{field}'. "
                    f"Available: {self._RAW_METADATA_FIELDS}"
                )
        spectra = list(self._iter_processed())
        if category is not None:
            spectra = [s for s in spectra if str(s.get("category", "raw")) == category]
        result: dict[str, np.ndarray] = {}
        for field in fields:
            if field == "precursor_mz":
                result[field] = np.asarray(
                    [
                        float(s.get("precursor_mz"))
                        if s.get("precursor_mz") is not None
                        else np.nan
                        for s in spectra
                    ],
                    dtype=np.float64,
                )
            elif field == "charge":
                result[field] = np.asarray(
                    [int(s.get("charge") or 0) for s in spectra], dtype=np.int64
                )
            elif field == "name":
                result[field] = np.asarray(
                    [
                        str(s.get("compound_name") or s.get("name") or "")
                        for s in spectra
                    ],
                    dtype=object,
                )
            else:
                result[field] = np.asarray(
                    [str(s.get(field) or "") for s in spectra], dtype=object
                )
        if indices is not None:
            idx = np.asarray(indices, dtype=np.int64)
            result = {f: arr[idx] for f, arr in result.items()}
        return result

    def close(self) -> None:
        """Nothing to release (parses are ephemeral)."""

    def backend_provenance(self) -> dict[str, Any]:
        return {
            "backend": "raw-file",
            "path": str(self.store_path),
            "spectrum_count": self.get_total_spectra_count(),
        }


def _detect_store_backend(path: Path) -> str:
    """Detect the storage backend of a MassFlow store path."""
    if path.suffix.lower() == ".zarr" or path.is_dir():
        return "zarr"
    if path.with_suffix(".zarr").is_dir():
        return "hybrid"
    return "sqlite"


def library_spec_for_config(config: MassFlowConfig) -> LibrarySpec:
    """Build the :class:`LibrarySpec` for the configured library path.

    Store inputs (``.db``/``.sqlite``/``.zarr``) become ``kind="store"``
    specs opened in their own backend; raw open-format files become
    ``kind="file"`` specs streamed through :class:`RawFileLibraryStore`.
    """
    library_path = config.input.library_path
    if library_path is None:
        raise ValueError("Library path is not configured.")
    library_path = Path(library_path)
    if not library_path.exists():
        raise ValueError(f"Library path does not exist: {library_path}")
    if library_path.suffix.lower() in _STORE_EXTENSIONS:
        return LibrarySpec(
            path=library_path,
            kind="store",
            storage_backend=_detect_store_backend(library_path),
        )
    return LibrarySpec(path=library_path, kind="file")


def open_library(
    spec: LibrarySpec, processing_config: ProcessingConfig
) -> SpectralStore:
    """Open a :class:`MassFlow.storage.SpectralStore` for a :class:`LibrarySpec`.

    ``kind == "store"`` opens the SQLite/Zarr/hybrid store via the unified
    backend factory (workers open the library themselves); ``kind == "file"``
    returns the read-only :class:`RawFileLibraryStore` adapter.

    Returns
    -------
    SpectralStore
        The unified backend interface.  The annotation layer never needs to
        know which concrete backend it is.
    """
    if spec.kind == "store":
        backend = spec.storage_backend or _detect_store_backend(spec.path)
        return create_spectral_store(spec.path, backend=backend)
    return RawFileLibraryStore(spec.path, processing_config)


def processing_fingerprint(processing_config: ProcessingConfig) -> str:
    """Fingerprint processing settings and the combined semantics revision.

    A revision change invalidates managed prepared caches even when the
    configuration is unchanged. Direct persistent stores are not rewritten;
    rebuild those from raw sources into a new destination. This digest is also
    stored in library-build provenance.

    Parameters
    ----------
    processing_config : ProcessingConfig
        Processing settings to combine with the semantics revision.

    Returns
    -------
    str
        Deterministic hexadecimal SHA-256 digest.

    Examples
    --------
    >>> len(processing_fingerprint(ProcessingConfig()))
    64
    """
    payload = {
        "processing_semantics_revision": PROCESSING_SEMANTICS_REVISION,
        "processing": processing_config.model_dump(mode="json"),
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


# Backward-compatible alias for the pre-provenance private helper name.
_processing_fingerprint = processing_fingerprint


def build_processing_revision(build: dict[str, Any]) -> Optional[int]:
    """Recover the processing-semantics revision a recorded library build used.

    The recorded ``processing_fingerprint`` hashes the revision together with
    the build's own processing configuration, which is stored beside it.
    Recomputing that digest for each known revision identifies the one used.

    Parameters
    ----------
    build : dict
        A ``library_builds`` row as returned by ``SpectralDatabase.get_library_builds``.

    Returns
    -------
    int or None
        The matching revision, or None when the row cannot be attributed.

    Examples
    --------
    >>> build_processing_revision({"processing_config": None})
    """
    recorded = build.get("processing_fingerprint")
    processing = build.get("processing_config")
    if not isinstance(recorded, str) or not isinstance(processing, dict):
        return None
    for revision in range(PROCESSING_SEMANTICS_REVISION, 0, -1):
        payload = {"processing_semantics_revision": revision, "processing": processing}
        canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
        if hashlib.sha256(canonical.encode("utf-8")).hexdigest() == recorded:
            return revision
    return None


def store_processing_revision(store_path: Path) -> Optional[int]:
    """Return the oldest processing-semantics revision recorded for a store.

    Every build row counts, so a new build appended to an old store does not
    hide its older records. A ``db merge`` row contributes the revisions it
    recorded for each input database.

    Parameters
    ----------
    store_path : Path
        Explicit SQLite store (``.db``/``.sqlite``).

    Returns
    -------
    int or None
        The oldest attributable revision, or None when the store has no build
        provenance or any build (or merge input) cannot be attributed.

    Examples
    --------
    >>> # store_processing_revision(Path("library.db"))
    """
    from MassFlow.database import SpectralDatabase

    database = SpectralDatabase(store_path)
    try:
        builds = database.get_library_builds(limit=100_000)
    finally:
        database.close()
    revisions: list[Optional[int]] = []
    for build in builds:
        details = build.get("details")
        merged_sources = (
            details.get("merged_sources") if isinstance(details, dict) else None
        )
        if isinstance(merged_sources, list):
            for source in merged_sources:
                value = (
                    source.get("processing_semantics_revision")
                    if isinstance(source, dict)
                    else None
                )
                revisions.append(value if isinstance(value, int) else None)
        else:
            revisions.append(build_processing_revision(build))
    if not revisions or any(revision is None for revision in revisions):
        return None
    return min(revision for revision in revisions if revision is not None)


def _warn_if_store_predates_current_semantics(store_path: Path) -> None:
    """Log a warning when an explicit store was built under older semantics.

    Explicit stores are never reprocessed. Records built from mzML before
    revision 7 lack scan polarity and native IDs, and an unsigned charge state
    could have labelled a negative-mode spectrum positive.
    """
    if store_path.suffix.lower() not in {".db", ".sqlite"}:
        return
    try:
        revision = store_processing_revision(store_path)
    except Exception:  # provenance is advisory; never block a run on it
        logger.debug("Could not read build provenance of %s", store_path, exc_info=True)
        return
    if revision == PROCESSING_SEMANTICS_REVISION:
        return
    described = (
        f"processing-semantics revision {revision}"
        if revision is not None
        else "an unrecorded or unknown processing-semantics revision"
    )
    logger.warning(
        "Library store %s contains records built under %s (current revision %d) "
        "and is not reprocessed. Rebuild it from its raw source into a new "
        "destination before relying on polarity filtering or record provenance: "
        "before revision 7, mzML-derived records lack scan polarity and native "
        "IDs, and an unsigned charge state could label a negative-mode spectrum "
        "positive.",
        store_path,
        described,
        PROCESSING_SEMANTICS_REVISION,
    )


def summarize_rejection_reasons(rejections: dict[str, int], limit: int = 3) -> str:
    """Render rejection counts for logs and build provenance.

    Keeps the bounded ``reason (xN)`` form used in library-build errors so a
    malformed or duplicate-row library never loses records without a visible
    count.

    Parameters
    ----------
    rejections : dict[str, int]
        Mapping of rejection reason to number of quarantined spectra.
    limit : int, default=3
        Maximum number of distinct reasons to spell out.

    Returns
    -------
    str
        Semicolon-separated summary, with a remainder count when truncated.
    """
    ordered = list(rejections.items())
    rendered = "; ".join(
        f"{reason} (x{count})" if count > 1 else reason
        for reason, count in ordered[:limit]
    )
    remaining = len(ordered) - limit
    if remaining > 0:
        rendered += f"; +{remaining} more reason(s)"
    return rendered


class EmptyPeakCounter:
    """Count spectra that reach storage with no fragment peaks.

    Empty spectra survive processing by documented policy (see the processing
    guide); this observer only makes the loss of spectral evidence visible.

    Examples
    --------
    >>> counter = EmptyPeakCounter()
    >>> stored = list(counter.wrap(iter([])))
    >>> counter.count
    0
    """

    def __init__(self) -> None:
        self.count = 0

    def wrap(self, spectra: Iterable[Optional[Spectrum]]) -> Iterator[Spectrum]:
        """Yield spectra unchanged, counting those whose peak list is empty."""
        # One check per spectrum record, not a loop over peak arrays.
        for spectrum in spectra:
            if spectrum is None:
                continue
            if spectrum.peaks.mz.size == 0:
                self.count += 1
            yield spectrum


def log_empty_reference_spectra(
    empty_count: int, total_count: int, source: Path
) -> None:
    """Warn when stored reference spectra have no fragment peaks left.

    Parameters
    ----------
    empty_count : int
        Number of stored reference spectra with an empty peak list.
    total_count : int
        Number of reference spectra stored.
    source : Path
        Raw library file the spectra were processed from.

    Examples
    --------
    >>> log_empty_reference_spectra(0, 10, Path("library.msp"))  # no warning
    """
    if not empty_count:
        return
    logger.warning(
        "%d of %d reference spectra have no fragment peaks left after peak "
        "processing of %s; they cannot match any query. Check "
        "noise_threshold/min_intensity against the library's intensity scale "
        "and the configured m/z window.",
        empty_count,
        total_count,
        source,
    )


def _source_cache_metadata(source_path: Path) -> dict[str, str | int]:
    """Describe the source file without hashing it on every cache hit."""
    source_stat = source_path.stat()
    return {
        "source": str(source_path),
        "source_mtime_ns": source_stat.st_mtime_ns,
        "source_ctime_ns": source_stat.st_ctime_ns,
        "source_size": source_stat.st_size,
        "source_device": source_stat.st_dev,
        "source_inode": source_stat.st_ino,
    }


def _store_is_fresh(
    store_path: Path,
    source_path: Path,
    fingerprint: str,
    backend: str,
) -> bool:
    """A cached temp store is reusable only if the source, the processing
    pipeline, AND the backend that built it are unchanged."""
    meta_path = store_path.with_suffix(store_path.suffix + ".meta.json")
    if not store_path.exists() or not meta_path.exists():
        return False
    try:
        meta = json.loads(meta_path.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    return (
        isinstance(meta, dict)
        and meta.get("fingerprint") == fingerprint
        and meta.get("backend") == backend
        and all(
            meta.get(key) == value
            for key, value in _source_cache_metadata(source_path).items()
        )
    )


def _promote_prepared_store(
    staged_store_path: Path,
    staged_meta_path: Path,
    store_path: Path,
    backend: str,
) -> None:
    """Replace a managed cache only after its staged build is complete.

    Store payloads and their freshness metadata are moved on the same
    filesystem. If a promotion step raises, already moved files are rolled
    back so the previous cache remains available.
    """
    meta_path = store_path.with_suffix(store_path.suffix + ".meta.json")
    resources: list[tuple[Optional[Path], Path]] = [(staged_store_path, store_path)]
    if backend == "hybrid":
        staged_zarr_path = staged_store_path.with_suffix(".zarr")
        zarr_path = store_path.with_suffix(".zarr")
        resources.append((staged_zarr_path, zarr_path))
        resources.append((None, zarr_path.with_suffix(zarr_path.suffix + ".meta.json")))
    elif store_path.suffix.lower() in {".db", ".sqlite"}:
        resources.append((None, store_path.with_suffix(".zarr")))
    resources.append((staged_meta_path, meta_path))
    io.promote_cache_resources(resources, store_path.parent)


def _build_prepared_library_store(
    config: MassFlowConfig,
    library_path: Path,
    store_path: Path,
    backend_name: str,
    fingerprint: str,
) -> int:
    """Build, validate, and promote a staged prepared-library cache."""
    # Keep the pre-read identity so a changed source cannot make the staged
    # store appear fresh for bytes it did not consume.
    source_metadata = _source_cache_metadata(library_path)
    with io.temporary_directory(
        store_path.parent, prefix=".massflow-cache-build-"
    ) as staging_directory:
        staged_store_path = staging_directory / store_path.name
        logger.info(
            "Building worker library store (%s): %s (source %s, %d MiB)",
            backend_name,
            store_path,
            library_path,
            library_path.stat().st_size // (1024 * 1024),
        )
        store = create_spectral_store(staged_store_path, backend=backend_name)
        physics_rejections: dict[str, int] = {}
        ingestion_rejections: dict[str, int] = {}

        def _collect_physics_rejection(reason: str) -> None:
            physics_rejections[reason] = physics_rejections.get(reason, 0) + 1

        def _collect_ingestion_rejection(event: RejectionEvent) -> None:
            category = raw_rejection_category(event)
            ingestion_rejections[category] = ingestion_rejections.get(category, 0) + 1

        build_id: Optional[int] = None
        try:
            raw = io.load_spectra(
                library_path,
                assign_record_ids=True,
                diagnostic_reporter=_collect_ingestion_rejection,
            )
            processed = processing.process_spectra(
                raw, config.processing, rejection_reporter=_collect_physics_rejection
            )
            empty_counter = EmptyPeakCounter()
            count = store.add_spectra(empty_counter.wrap(processed), category="library")
        except Exception:
            store.close()
            raise
        empty_reference_count = empty_counter.count
        log_empty_reference_spectra(empty_reference_count, count, library_path)
        if ingestion_rejections:
            logger.warning(
                "Quarantined %d reference spectra during raw ingestion of %s: %s",
                sum(ingestion_rejections.values()),
                library_path,
                summarize_rejection_reasons(ingestion_rejections),
            )
        if physics_rejections:
            store.close()
            example_reasons = summarize_rejection_reasons(physics_rejections)
            raise processing.PhysicalIntegrityError(
                "Reference library %s contains %d spectrum/spectra that fail "
                "the strict 5 ppm physical-integrity validation and was not "
                "stored. Fix or remove the offending entries, or rebuild a "
                "curated store with `massflow db build`; examples: %s"
                % (
                    library_path,
                    sum(physics_rejections.values()),
                    example_reasons,
                ),
                rejection_reasons=list(physics_rejections),
            )
        if count == 0:
            store.close()
            raise ValueError("No valid spectra found in library.")

        from MassFlow.database import record_library_build_provenance

        normalized = config.normalized_config()
        build_details: dict[str, Any] = {"annotate_prepared_store": True}
        if ingestion_rejections:
            build_details["raw_ingestion_rejections"] = dict(ingestion_rejections)
        if empty_reference_count:
            build_details["empty_references_after_processing"] = empty_reference_count
        build_id = record_library_build_provenance(
            store,
            logger_tag=f"annotate library store {store_path}",
            source_path=library_path,
            spectrum_count=count,
            category="library",
            storage_backend=backend_name,
            processing_config=config.processing.model_dump(mode="json"),
            similarity_config=config.similarity.model_dump(mode="json"),
            processing_fingerprint=fingerprint,
            config_digest_sha256=normalized["config_digest_sha256"],
            details=build_details,
        )
        store.close()

        validation_store = open_library(
            LibrarySpec(
                path=staged_store_path,
                kind="store",
                storage_backend=backend_name,
            ),
            config.processing,
        )
        try:
            validated_count = validation_store.spectrum_count()
        finally:
            validation_store.close()
        if validated_count != count:
            raise RuntimeError(
                "Prepared library store validation failed: "
                f"expected {count} spectra, found {validated_count}."
            )

        staged_meta_path = staged_store_path.with_suffix(
            staged_store_path.suffix + ".meta.json"
        )
        staged_meta_path.write_text(
            json.dumps(
                {
                    **source_metadata,
                    "fingerprint": fingerprint,
                    "backend": backend_name,
                }
            )
        )
        if not _store_is_fresh(
            staged_store_path, library_path, fingerprint, backend_name
        ):
            raise RuntimeError(
                f"Reference library source changed while preparing its cache, "
                f"or the staged metadata is invalid: {library_path}"
            )
        _promote_prepared_store(
            staged_store_path, staged_meta_path, store_path, backend_name
        )
        logger.info("Library store built with %d spectra (build #%s).", count, build_id)
        return count


def prepare_library(
    config: MassFlowConfig, output_directory: Path
) -> tuple[LibrarySpec, int]:
    """Normalize the configured reference library into a worker-openable store.

    Runs once in the parent process:

    * Store inputs (``.db``/``.sqlite``/``.zarr``) are used directly in
      their own backend.
    * Raw open-format files are processed and written to a temporary store
      in ``output_directory`` whose backend is ``config.input.storage_backend``
      (``<stem>_library.db`` for ``sqlite``/``hybrid``, ``<stem>_library.zarr``
      for ``zarr``).  The store is reused on later runs when the source file,
      the processing pipeline, AND the backend are unchanged.

    Returns the compact :class:`LibrarySpec` handed to workers (pickle-safe,
    constant-size) and the exact processed spectrum count. Memory stays
    bounded: the conversion streams, it never materializes the library.

    Parameters
    ----------
    config : MassFlowConfig
        Full pipeline configuration (``input.library_path``,
        ``input.storage_backend``, ``processing``).
    output_directory : Path
        Directory for the temporary store (created if missing).

    Returns
    -------
    tuple[LibrarySpec, int]
        The worker-openable library spec and its processed spectrum count.

    Raises
    ------
    ValueError
        If the library path is missing or yields no valid spectra.
    """
    if not config.input.library_path:
        raise ValueError("Library path not specified in configuration.")
    library_path = Path(config.input.library_path)
    if not library_path.exists():
        raise ValueError(f"Library path does not exist: {library_path}")

    extension = library_path.suffix.lower()
    if extension in _STORE_EXTENSIONS:
        _warn_if_store_predates_current_semantics(library_path)
        spec = LibrarySpec(
            path=library_path,
            kind="store",
            storage_backend=_detect_store_backend(library_path),
        )
        backend = open_library(spec, config.processing)
        try:
            count = backend.spectrum_count()
        finally:
            backend.close()
        return spec, count

    # Raw open-format file: build (or reuse) a temporary store in the
    # configured backend.  `storage_backend` has exactly one meaning here:
    # it selects the backend of the library store this run builds.
    backend_name = config.input.storage_backend
    if backend_name == "zarr":
        store_path = output_directory / f"{library_path.stem}_library.zarr"
    else:
        store_path = output_directory / f"{library_path.stem}_library.db"
    output_directory.mkdir(parents=True, exist_ok=True)
    fingerprint = _processing_fingerprint(config.processing)

    if not _store_is_fresh(store_path, library_path, fingerprint, backend_name):
        count = _build_prepared_library_store(
            config, library_path, store_path, backend_name, fingerprint
        )
    else:
        backend = open_library(
            LibrarySpec(path=store_path, kind="store", storage_backend=backend_name),
            config.processing,
        )
        try:
            count = backend.spectrum_count()
        finally:
            backend.close()
        logger.info("Reusing cached library store %s (%d spectra).", store_path, count)

    return LibrarySpec(
        path=store_path, kind="store", storage_backend=backend_name
    ), count
