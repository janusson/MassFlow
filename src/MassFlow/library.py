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
from datetime import datetime, timezone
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

# Managed prepared libraries are immutable generations below the run's output
# directory: ``<output>/libraries/<generation id>/<stem>_library.db|.zarr``.
# A generation is published by one atomic rename of a validated staging build
# and is never replaced, so a worker that opened it keeps reading exactly the
# spectra recorded in the run provenance. Superseded generations are retained;
# delete a generation directory only when no run is using it.
_MANAGED_LIBRARY_DIRECTORY = "libraries"
_GENERATION_MANIFEST_NAME = "generation.json"
_GENERATION_SCHEMA_VERSION = 1


class LibrarySourceChangedError(RuntimeError):
    """Raised when a raw library changes while its generation is being built.

    The prepared store would no longer describe the file content its
    generation identity and provenance record, so nothing is published.
    """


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
    managed_generation: Optional[str] = None
    """Identity of the immutable managed generation, when one was prepared.

    ``None`` for user-supplied persistent stores and raw-file specs, which
    MassFlow opens where the user put them.
    """
    managed_source_sha256: Optional[str] = None
    """Source content digest the managed generation was built from.

    ``None`` unless a managed generation was prepared; it ties the opened
    store to the content recorded in run provenance.
    """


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
            spectra_by_id: dict[str, Spectrum] = {}
            for spectrum in spectra:
                spectrum_id = str(spectrum.get("id", ""))
                if spectrum_id and spectrum_id not in spectra_by_id:
                    spectra_by_id[spectrum_id] = spectrum
            spectra = [
                spectra_by_id[str(spectrum_id)]
                for spectrum_id in spectrum_ids
                if str(spectrum_id) in spectra_by_id
            ]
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
        all_spectra = list(self._iter_processed())
        if not all_spectra:
            return {
                field: np.asarray(
                    [],
                    dtype=(
                        np.float64
                        if field == "precursor_mz"
                        else np.int64
                        if field == "charge"
                        else object
                    ),
                )
                for field in fields
            }
        spectra = all_spectra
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
            elif field == "category":
                result[field] = np.asarray(
                    [str(s.get("category", "raw")) for s in spectra], dtype=object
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


def library_generation_id(
    source_path: Path,
    source_sha256: str,
    fingerprint: str,
    backend: str,
) -> str:
    """Identify one prepared-library generation.

    A generation is the immutable store built from exactly one source file's
    content under one processing pipeline and one backend. The identity
    covers all four inputs, so editing the source file, changing processing
    semantics, or switching backends yields a new generation instead of
    rewriting the store an active run is reading. The resolved source path is
    included so two different files that happen to share content and basename
    still keep separate lineage.

    Parameters
    ----------
    source_path : Path
        Raw library file the generation is built from.
    source_sha256 : str
        Content digest of that file at preparation time.
    fingerprint : str
        :func:`processing_fingerprint` of the processing configuration.
    backend : str
        Storage backend that built (and will open) the generation.

    Returns
    -------
    str
        Deterministic hexadecimal SHA-256 identity.

    Examples
    --------
    >>> len(library_generation_id(Path("lib.msp"), "0" * 64, "1" * 64, "sqlite"))
    64
    """
    payload = {
        "schema_version": _GENERATION_SCHEMA_VERSION,
        "source_path": str(source_path.resolve()),
        "source_sha256": source_sha256,
        "processing_fingerprint": fingerprint,
        "storage_backend": backend,
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _store_resource_paths(store_path: Path, backend: str) -> list[Path]:
    """Return the paths a store of *backend* must already have on disk."""
    paths = [store_path]
    if backend == "hybrid":
        paths.append(store_path.with_suffix(".zarr"))
    return paths


_SQLITE_HEADER = b"SQLite format 3\x00"


def _require_existing_store(store_path: Path, backend: str) -> None:
    """Reject a missing, empty, or mislabelled store before opening it.

    Opening a missing SQLite file or Zarr group creates it, and opening a
    zero-byte SQLite file writes a new schema. Both would modify an immutable
    published generation, so the on-disk shape is checked first.
    """
    missing = [
        path for path in _store_resource_paths(store_path, backend) if not path.exists()
    ]
    if missing:
        raise RuntimeError(
            "Prepared library store is incomplete "
            f"({', '.join(str(path) for path in missing)}); refusing to open it. "
            "An incomplete generation is never used or deleted automatically; "
            "remove it and rerun."
        )
    if backend in {"sqlite", "hybrid"}:
        with store_path.open("rb") as handle:
            header = handle.read(len(_SQLITE_HEADER))
        if header != _SQLITE_HEADER:
            raise RuntimeError(
                f"Prepared library store is not a usable SQLite database: "
                f"{store_path}. An incomplete generation is never used or "
                "deleted automatically; remove it and rerun."
            )
    array_store_paths = (
        [store_path.with_suffix(".zarr")] if backend == "hybrid" else [store_path]
    )
    if backend in {"hybrid", "zarr"}:
        for array_store_path in array_store_paths:
            if not array_store_path.is_dir() or not any(array_store_path.iterdir()):
                raise RuntimeError(
                    "Prepared library peak-array store is empty: "
                    f"{array_store_path}. An incomplete generation is never "
                    "used or deleted automatically; remove it and rerun."
                )


def _count_store_spectra(store_path: Path, backend: str) -> int:
    """Open an existing store and return its recorded spectrum count.

    The expected on-disk resources are verified first, so validation cannot
    add files to a generation (see :func:`_require_existing_store`).
    """
    _require_existing_store(store_path, backend)
    store = create_spectral_store(store_path, backend=backend)
    try:
        return store.spectrum_count()
    finally:
        store.close()


def _validate_generation(
    generation_directory: Path,
    store_name: str,
    backend: str,
    expected_count: Optional[int],
) -> int:
    """Open a published generation and confirm its recorded spectrum count.

    Publication only happens through one atomic rename of a validated
    staging directory, so a generation directory is expected to be complete.
    A directory without its manifest, or with a different spectrum count, is
    reported instead of being silently trusted or deleted.
    """
    manifest_path = generation_directory / _GENERATION_MANIFEST_NAME
    if not manifest_path.is_file():
        raise RuntimeError(
            f"Managed library generation {generation_directory} has no "
            f"{_GENERATION_MANIFEST_NAME}. An incomplete generation is never "
            "used or deleted automatically; remove the directory and rerun."
        )
    try:
        manifest = json.loads(manifest_path.read_text())
    except (OSError, ValueError) as error:
        raise RuntimeError(
            f"Managed library generation {generation_directory} has an "
            "unreadable manifest; remove the directory and rerun."
        ) from error
    recorded_count = (
        manifest.get("spectrum_count") if isinstance(manifest, dict) else None
    )
    if (
        not isinstance(recorded_count, int)
        or isinstance(recorded_count, bool)
        or recorded_count < 1
    ):
        raise RuntimeError(
            f"Managed library generation {generation_directory} records an "
            f"invalid spectrum count ({recorded_count!r}); remove the directory "
            "and rerun."
        )
    if expected_count is not None and recorded_count != expected_count:
        raise RuntimeError(
            f"Managed library generation {generation_directory} is invalid: "
            f"the manifest records {recorded_count} spectra but the build "
            f"produced {expected_count}."
        )
    store_path = generation_directory / store_name
    count = _count_store_spectra(store_path, backend)
    if count != recorded_count:
        raise RuntimeError(
            f"Managed library generation {generation_directory} is invalid: "
            f"the manifest records {recorded_count} spectra but the store has "
            f"{count}. Remove the directory and rerun to rebuild it."
        )
    return count


def _build_prepared_library_generation(
    config: MassFlowConfig,
    library_path: Path,
    generation_root: Path,
    generation_id: str,
    store_name: str,
    backend_name: str,
    fingerprint: str,
    source_sha256: str,
) -> int:
    """Build, validate, and atomically publish one prepared-library generation."""
    generation_root.mkdir(parents=True, exist_ok=True)
    generation_directory = generation_root / generation_id
    with io.temporary_directory(
        generation_root, prefix=f".staging-{generation_id[:12]}-"
    ) as staging_directory:
        staged_store_path = staging_directory / store_name
        logger.info(
            "Building worker library store (%s): %s (source %s, %d MiB)",
            backend_name,
            generation_directory,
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
        build_details: dict[str, Any] = {
            "annotate_prepared_store": True,
            "managed_generation": generation_id,
            "source_sha256": source_sha256,
        }
        if ingestion_rejections:
            build_details["raw_ingestion_rejections"] = dict(ingestion_rejections)
        if empty_reference_count:
            build_details["empty_references_after_processing"] = empty_reference_count
        build_id = record_library_build_provenance(
            store,
            logger_tag=f"annotate library store {generation_directory}",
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

        validated_count = _count_store_spectra(staged_store_path, backend_name)
        if validated_count != count:
            raise RuntimeError(
                "Prepared library store validation failed: "
                f"expected {count} spectra, found {validated_count}."
            )

        # The source must still be the file the generation is bound to. A
        # build that streamed a changing file would otherwise publish a store
        # whose recorded content digest does not describe its spectra.
        if io.file_sha256(library_path) != source_sha256:
            raise LibrarySourceChangedError(
                f"Raw library {library_path} changed while the prepared "
                "generation was being built; nothing was published. Rerun "
                "against a stable source file."
            )

        manifest = {
            "schema_version": _GENERATION_SCHEMA_VERSION,
            "generation": generation_id,
            "source_path": str(library_path.resolve()),
            "source_sha256": source_sha256,
            "source_size": library_path.stat().st_size,
            "processing_fingerprint": fingerprint,
            "processing_semantics_revision": PROCESSING_SEMANTICS_REVISION,
            "storage_backend": backend_name,
            "store_name": store_name,
            "spectrum_count": count,
            "created_at": datetime.now(timezone.utc).isoformat(),
        }
        # Publication is one directory rename of the complete, validated
        # staging build. A concurrent build of the same generation publishes
        # first; that generation is validated and reused, never replaced.
        if io.publish_prepared_generation(
            staging_directory,
            generation_directory,
            manifest,
            _GENERATION_MANIFEST_NAME,
        ):
            published_count = count
        else:
            published_count = _validate_generation(
                generation_directory, store_name, backend_name, count
            )
        logger.info(
            "Library generation %s published with %d spectra (build #%s).",
            generation_id[:12],
            published_count,
            build_id,
        )
        return published_count


def prepare_library(
    config: MassFlowConfig, output_directory: Path
) -> tuple[LibrarySpec, int]:
    """Normalize the configured reference library into a worker-openable store.

    Runs once in the parent process:

    * Store inputs (``.db``/``.sqlite``/``.zarr``) are used directly in
      their own backend.
    * Raw open-format files are processed into an immutable managed
      *generation* below ``output_directory`` whose backend is
      ``config.input.storage_backend``:
      ``<output_directory>/libraries/<generation id>/<stem>_library.db``
      (``sqlite``/``hybrid``) or ``/<stem>_library.zarr`` (``zarr``). The
      generation identity binds the resolved source path, the source content
      SHA-256, the processing fingerprint and the backend, so a rebuilt or
      renamed source produces a new generation instead of overwriting the
      store an active run is reading. Published generations are retained.

    Returns the compact :class:`LibrarySpec` handed to workers (pickle-safe,
    constant-size) and the exact processed spectrum count. Memory stays
    bounded: the conversion streams, it never materializes the library.

    Parameters
    ----------
    config : MassFlowConfig
        Full pipeline configuration (``input.library_path``,
        ``input.storage_backend``, ``processing``).
    output_directory : Path
        Directory that holds managed library generations (created if missing).

    Returns
    -------
    tuple[LibrarySpec, int]
        The worker-openable library spec and its processed spectrum count.

    Raises
    ------
    ValueError
        If the library path is missing or yields no valid spectra.
    LibrarySourceChangedError
        If a raw source file changes while its generation is being built.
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

    # Raw open-format file: reuse or build one immutable generation in the
    # configured backend. ``storage_backend`` has exactly one meaning here: it
    # selects the backend of the library store this run builds.
    backend_name = config.input.storage_backend
    store_name = (
        f"{library_path.stem}_library.zarr"
        if backend_name == "zarr"
        else f"{library_path.stem}_library.db"
    )
    output_directory.mkdir(parents=True, exist_ok=True)
    fingerprint = _processing_fingerprint(config.processing)
    source_sha256 = io.file_sha256(library_path)
    generation_id = library_generation_id(
        library_path, source_sha256, fingerprint, backend_name
    )
    generation_root = output_directory / _MANAGED_LIBRARY_DIRECTORY
    generation_directory = generation_root / generation_id

    if generation_directory.is_dir():
        count = _validate_generation(
            generation_directory, store_name, backend_name, None
        )
        logger.info(
            "Reusing library generation %s at %s (%d spectra).",
            generation_id[:12],
            generation_directory,
            count,
        )
    else:
        count = _build_prepared_library_generation(
            config,
            library_path,
            generation_root,
            generation_id,
            store_name,
            backend_name,
            fingerprint,
            source_sha256,
        )

    return (
        LibrarySpec(
            path=generation_directory / store_name,
            kind="store",
            storage_backend=backend_name,
            managed_generation=generation_id,
            managed_source_sha256=source_sha256,
        ),
        count,
    )
