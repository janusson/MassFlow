"""
I/O helpers for MassFlow spectral data.

This module is the file-system boundary for MassFlow. It loads spectra from
open interchange formats such as mzML, mzXML, MGF, and MSP, as well as
SQLite databases. It exports search results to CSV (stable) and to an
experimental, non-conformant mzTab-shaped table, and provides utilities for
writing provenance reports and open-format spectra.

The loader is intentionally narrow in scope: it does not auto-convert
proprietary vendor files and it does not sanitize metadata during import.
Vendor raw formats are rejected with an actionable error, and metadata
harmonization is deferred to :mod:`MassFlow.processing` after import.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import shutil
import tempfile
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Optional, Sequence, TextIO

import numpy as np
import polars as pl
import yaml
from lxml import etree
from matchms import Spectrum
from matchms.importing import (
    load_from_mgf,
    load_from_msp,
    load_from_mzxml,
)
from matchms.importing.parsing_utils import parse_mzml_mzxml_metadata, sort_by_mz
from pyteomics import mzml as pyteomics_mzml

from MassFlow.diagnostics import DiagnosticReason, DiagnosticStage, RejectionEvent
from MassFlow.retention import normalize_retention_time

logger = logging.getLogger(__name__)


@contextmanager
def temporary_directory(parent: Path, prefix: str) -> Iterator[Path]:
    """Create a temporary directory below a selected parent directory.

    Parameters
    ----------
    parent : Path
        Existing directory on the same filesystem as resources that may be
        atomically promoted from the temporary directory.
    prefix : str
        Prefix for the temporary directory name.

    Yields
    ------
    Path
        The temporary directory path. It is removed when the context exits.

    Examples
    --------
    >>> with temporary_directory(Path("results"), ".massflow-stage-") as stage:
    ...     (stage / "payload").write_text("ready")
    """
    with tempfile.TemporaryDirectory(prefix=prefix, dir=parent) as directory:
        yield Path(directory)


def _remove_path(path: Path) -> None:
    """Remove a file, symlink, or directory if it exists."""
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def promote_cache_resources(
    resources: Sequence[tuple[Optional[Path], Path]], parent: Path
) -> None:
    """Promote staged cache resources as one rollback-capable transaction.

    A ``None`` staged path means the destination is obsolete and should be
    removed as part of the same transaction. All staged resources and
    destinations must be on the same filesystem to support atomic replacement.

    Parameters
    ----------
    resources : Sequence[tuple[Optional[Path], Path]]
        Ordered staged-source and destination pairs. A missing source removes
        its destination transactionally.
    parent : Path
        Existing directory used to store temporary rollback backups.

    Returns
    -------
    None
        The operation completes without a return value. On failure, previous
        destinations are restored before the original exception is raised.

    Examples
    --------
    >>> promote_cache_resources([(Path("stage/store.db"), Path("cache/store.db"))], Path("cache"))
    """
    backup_directory = Path(
        tempfile.mkdtemp(prefix=".massflow-cache-backup-", dir=parent)
    )
    backups: list[tuple[Path, Path]] = []
    installed: list[Path] = []
    rollback_error: Optional[BaseException] = None
    try:
        for _, destination in resources:
            if destination.exists() or destination.is_symlink():
                backup_path = backup_directory / destination.name
                os.replace(destination, backup_path)
                backups.append((backup_path, destination))
        for staged_path, destination in resources:
            if staged_path is not None:
                os.replace(staged_path, destination)
                installed.append(destination)
    except BaseException:
        for destination in reversed(installed):
            try:
                _remove_path(destination)
            except BaseException as error:
                rollback_error = error
                break
        if rollback_error is None:
            for backup_path, destination in reversed(backups):
                if backup_path.exists() or backup_path.is_symlink():
                    try:
                        os.replace(backup_path, destination)
                    except BaseException as error:
                        rollback_error = error
                        break
        if rollback_error is not None:
            logger.exception(
                "Could not fully restore the prior prepared library cache; "
                "the backup remains at %s",
                backup_directory,
            )
            raise RuntimeError(
                "Prepared library promotion failed and rollback was incomplete; "
                f"the previous cache backup remains at {backup_directory}."
            ) from rollback_error
        raise
    finally:
        if rollback_error is None:
            shutil.rmtree(backup_directory, ignore_errors=True)


PROPRIETARY_FORMATS = {".raw", ".d", ".wiff", ".lcd", ".t2d", ".baf"}

# Open-format spectral files the loader dispatches to the matchms importers.
TEXT_SPECTRA_EXTENSIONS = frozenset({".mzml", ".mzxml", ".mgf", ".msp"})

# MassFlow-native stores that ``load_spectra`` reads through a spectral store.
STORE_SPECTRA_EXTENSIONS = frozenset({".db", ".sqlite", ".zarr"})

VENDOR_FORMAT_ERROR_MESSAGE = (
    "MassFlow requires open data formats. Please convert vendor files to .mzML "
    "or .mgf using ProteoWizard or MS-DIAL prior to pipeline ingestion."
)


class UnsupportedVendorFormatError(Exception):
    """Raised when ``load_spectra`` receives a vendor-specific raw data format."""

    pass


def is_vendor_raw(path: Path) -> bool:
    """True when ``load_spectra`` would reject *path* as a vendor raw input.

    This is the loader's own classification (extension set plus Bruker/Agilent
    ``.d`` directory semantics), kept here so pre-flight checks, discovery, and
    the loader itself can never drift apart.

    Parameters
    ----------
    path : Path
        File or directory to classify (existence is not required).

    Returns
    -------
    bool
        True for vendor raw formats (``.raw``, ``.d`` directories/files,
        ``.wiff``, ``.lcd``, ``.t2d``, ``.baf``).
    """
    path = Path(path)
    return path.suffix.lower() in PROPRIETARY_FORMATS or (
        path.is_dir() and path.suffix.lower() == ".d"
    )


def is_store_input(path: Path) -> bool:
    """True when *path* is a MassFlow-native store (SQLite/Zarr).

    Zarr stores are directories carrying the ``.zgroup`` marker (or a ``.zarr``
    suffix). Existence of the underlying arrays is not verified here.
    """
    path = Path(path)
    if path.is_dir():
        return (path / ".zgroup").exists() or path.suffix.lower() == ".zarr"
    return path.suffix.lower() in STORE_SPECTRA_EXTENSIONS


def is_loadable_spectral_input(path: Path) -> bool:
    """True when *path* is an input ``load_spectra`` can dispatch.

    Covers open-format spectral files (mzML/mzXML/MGF/MSP) and MassFlow stores
    (``.db``/``.sqlite``/``.zarr``). Vendor raw formats and unknown extensions
    are never loadable. The check is extension/marker based (no parsing), so it
    is safe for cheap pre-flight validation.
    """
    path = Path(path)
    if path.is_dir():
        return is_store_input(path)
    return path.suffix.lower() in TEXT_SPECTRA_EXTENSIONS or is_store_input(path)


quarantine_logger = logging.getLogger("quarantine")


class RawRejectionLedger:
    """Stream complete raw-ingestion rejection events without retaining them in RAM."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.count = 0
        self._handle: Optional[TextIO] = None

    def __enter__(self) -> "RawRejectionLedger":
        return self

    def record(self, event: RejectionEvent) -> None:
        """Append one rejection; materialize the ledger only when needed."""
        if self._handle is None:
            self._handle = self._open_new_ledger()
        self._handle.write(json.dumps(event.as_dict(), sort_keys=True) + "\n")
        self.count += 1

    def _open_new_ledger(self) -> TextIO:
        """Allocate a ledger without replacing one linked by an earlier report."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        requested_path = self.path
        candidate_path = requested_path
        collision_index = 1
        while True:
            try:
                handle = candidate_path.open("x", encoding="utf-8")
            except FileExistsError:
                candidate_path = requested_path.with_stem(
                    f"{requested_path.stem}_{collision_index}"
                )
                collision_index += 1
            else:
                self.path = candidate_path
                return handle

    def close(self) -> None:
        """Close the output handle, if any."""
        if self._handle is not None:
            self._handle.close()
            self._handle = None

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()


def _validate_spectra_iterator(
    spectra: Iterable[Spectrum],
    source_path: Path,
    rejection_reporter: Optional[Callable[[str], None]] = None,
    diagnostic_reporter: Optional[Callable[[RejectionEvent], None]] = None,
) -> Iterator[Spectrum]:
    """
    A high-performance validation layer for spectrum iterators.

    This generator function intercepts each spectrum and performs a series of
    strict checks. If a spectrum is invalid, it is logged to a dedicated
    quarantine log and skipped, never reaching the downstream processing engine.

    Checks:
    1. Precursor MZ must exist, be numeric, finite, and positive.
    2. Peak arrays must not be empty.
    3. M/Z and intensity arrays must have matching lengths.
    4. Fragment M/Z and intensity values must be finite.
    5. M/Z values must be strictly increasing (no exact duplicate fragments).
    6. All intensity values must be positive.

    Parameters
    ----------
    spectra : Iterable[Spectrum]
        An iterator of raw spectrum objects from a loader.
    source_path : Path
        The file path the spectrum was loaded from (for logging).
    rejection_reporter : Callable[[str], None] or None
        Optional callback invoked with the rejection reason for every
        spectrum dropped by this validation layer. Used by the workflow to
        make spectrum-level rejections observable in the per-file execution
        result and provenance (a scientific analysis must never silently
        drop data).

    Yields
    ------
    Spectrum
        A valid spectrum object that has passed all checks.
    """
    for source_ordinal, spectrum in enumerate(spectra):
        if spectrum is None:
            continue

        # Manually handle PEPMASS for MGF files when harmonization is off
        if spectrum.get("precursor_mz") is None and spectrum.get("pepmass") is not None:
            pepmass = spectrum.get("pepmass")
            if isinstance(pepmass, (tuple, list)) and len(pepmass) > 0:
                spectrum.set("precursor_mz", pepmass[0])
            else:
                spectrum.set("precursor_mz", pepmass)

        spec_id = "Unknown"
        if spectrum.get("id"):
            spec_id = f"ID={spectrum.get('id')}"
        elif spectrum.get("spectrum_id"):
            spec_id = f"ID={spectrum.get('spectrum_id')}"
        elif spectrum.get("scans"):
            spec_id = f"SCANS={spectrum.get('scans')}"

        is_valid = True
        rejection_reason = ""
        diagnostic_reason = DiagnosticReason.INPUT_INVALID
        precursor_detail = None

        # 0. Contradictory polarity declarations (mzML reader) fail closed.
        polarity_conflict = spectrum.get("massflow_polarity_conflict")
        if polarity_conflict:
            is_valid = False
            rejection_reason = f"Conflicting polarity metadata: {polarity_conflict}"
            diagnostic_reason = DiagnosticReason.POLARITY_CONFLICT

        # 1. Precursor Check
        precursor_mz = spectrum.get("precursor_mz")
        if not is_valid:
            pass
        elif precursor_mz is None:
            is_valid = False
            rejection_reason = "Missing precursor_mz"
            diagnostic_reason = DiagnosticReason.PRECURSOR_MISSING
        else:
            try:
                precursor_value = float(precursor_mz)
                if not np.isfinite(precursor_value):
                    is_valid = False
                    rejection_reason = f"Non-finite precursor_mz: {precursor_mz}"
                    diagnostic_reason = DiagnosticReason.PRECURSOR_NONFINITE
                    if np.isnan(precursor_value):
                        precursor_detail = "precursor_nan"
                    elif np.isposinf(precursor_value):
                        precursor_detail = "precursor_positive_infinity"
                    else:
                        precursor_detail = "precursor_negative_infinity"
                elif precursor_value <= 0:
                    is_valid = False
                    rejection_reason = f"Non-positive precursor_mz: {precursor_mz}"
                    diagnostic_reason = DiagnosticReason.PRECURSOR_NONPOSITIVE
            except (ValueError, TypeError, OverflowError):
                is_valid = False
                rejection_reason = f"Non-numeric precursor_mz: {precursor_mz}"
                diagnostic_reason = DiagnosticReason.PRECURSOR_NONNUMERIC

        # 2. Peaks Check
        if is_valid:
            if spectrum.peaks is None or len(spectrum.peaks.mz) == 0:
                is_valid = False
                rejection_reason = "Empty peak arrays"
            elif len(spectrum.peaks.mz) != len(spectrum.peaks.intensities):
                is_valid = False
                rejection_reason = (
                    f"Mismatched array lengths (mz={len(spectrum.peaks.mz)}, "
                    f"int={len(spectrum.peaks.intensities)})"
                )
            elif not np.all(np.isfinite(spectrum.peaks.mz)):
                # A non-finite mass is not a measurable ion. It also defeats the
                # strictly-increasing check below when it sits at the upper end
                # of the array.
                is_valid = False
                rejection_reason = "Non-finite fragment m/z values"
                diagnostic_reason = DiagnosticReason.FRAGMENT_MZ_NONFINITE
            elif not np.all(np.isfinite(spectrum.peaks.intensities)):
                # Base-peak normalization divides by the largest intensity, so a
                # non-finite intensity turns the whole spectrum into NaN scores
                # that silently drop out of every similarity result.
                is_valid = False
                rejection_reason = "Non-finite intensity values"
                diagnostic_reason = DiagnosticReason.INTENSITY_NONFINITE
            elif not np.all(np.diff(spectrum.peaks.mz) >= 0):
                is_valid = False
                rejection_reason = "M/Z values are not monotonically increasing"
            elif np.any(np.diff(spectrum.peaks.mz) == 0):
                # Row-based peak assignment would count repeated copies of one
                # ion as separate evidence toward min_matched_peaks. Reject the
                # ambiguous input rather than invent an intensity-merge policy.
                is_valid = False
                rejection_reason = "Duplicate fragment m/z values"
            elif not np.all(spectrum.peaks.intensities > 0):
                is_valid = False
                rejection_reason = "Contains non-positive intensity values"

        if is_valid:
            yield spectrum
        else:
            if rejection_reporter is not None:
                rejection_reporter(rejection_reason)
            if diagnostic_reporter is not None:
                diagnostic_reporter(
                    RejectionEvent(
                        stage=DiagnosticStage.INPUT_VALIDATION,
                        reason=diagnostic_reason,
                        detail=rejection_reason,
                        spectrum_id=(
                            str(
                                spectrum.get("id")
                                or spectrum.get("spectrum_id")
                                or spectrum.get("scans")
                                or ""
                            )
                            or None
                        ),
                        source_path=str(source_path),
                        source_ordinal=source_ordinal,
                        reason_detail=precursor_detail,
                    )
                )
            quarantine_logger.warning(
                f"Quarantined Spectrum | Source: {source_path.name} | "
                f"ID: {spec_id} | Reason: {rejection_reason}"
            )


def _assign_library_record_ids(
    spectra: Iterable[Spectrum], source_path: Path
) -> Iterator[Spectrum]:
    """Clone library records with source locators and unambiguous per-file IDs."""
    with source_path.open("rb") as handle:
        source_sha256 = hashlib.file_digest(handle, "sha256").hexdigest()
    seen_ids: set[str] = set()
    # Source ordinals precede validation/filtering; chemistry never keys records.
    for source_index, spectrum in enumerate(spectra):
        if spectrum is None:
            continue
        original_id = spectrum.get("id")
        record_id = str(original_id) if original_id is not None else ""
        # A file-local native acquisition ID (mzML spectrum/@id) repeats across
        # runs, so it never becomes a library record ID; it stays the original.
        file_local_id = spectrum.get("massflow_native_id") is not None
        missing_id = file_local_id or record_id.strip().lower() in {
            "",
            "none",
            "null",
            "nan",
        }
        if missing_id or record_id in seen_ids:
            record_id = f"massflow:sha256:{source_sha256}:spectrum:{source_index}"
        if record_id in seen_ids:
            raise ValueError(
                f"Library record ID collides with generated ID: {record_id}"
            )
        seen_ids.add(record_id)
        # Spectrum is mutable: clone before adding record provenance.
        record = spectrum.clone()
        record.set("id", record_id)
        record.set("massflow_original_id", original_id)
        record.set("massflow_source_path", str(source_path.resolve()))
        record.set("massflow_source_sha256", source_sha256)
        record.set("massflow_source_index", source_index)
        yield record


def _mzxml_original_times(path: Path) -> dict[str, str]:
    """Read original MS2 duration attributes before pyteomics converts them.

    Only scan IDs and duration strings are retained. Peak elements are cleared
    during this metadata pass, so binary peak payloads do not accumulate.
    """
    original_times: dict[str, str] = {}
    with path.open("rb") as handle:
        for event, element in etree.iterparse(handle, events=("start", "end")):
            if event == "start":
                if (
                    etree.QName(element).localname == "scan"
                    and element.get("msLevel") == "2"
                ):
                    scan_number = element.get("num")
                    duration = element.get("retentionTime")
                    if scan_number is not None and duration is not None:
                        original_times[scan_number] = duration
            else:
                element.clear()
                parent = element.getparent()
                if parent is not None:
                    while element.getprevious() is not None:
                        del parent[0]
    return original_times


def _mzxml_spectra_with_original_time(path: Path) -> Iterator[Spectrum]:
    """Attach raw duration text by scan ID while retaining matchms peak decoding."""
    original_times: Optional[dict[str, str]] = None
    for spectrum in load_from_mzxml(str(path), metadata_harmonization=False):
        scan_number = spectrum.get("scan_number")
        if scan_number is not None:
            if original_times is None:
                original_times = _mzxml_original_times(path)
            duration = original_times.get(str(scan_number))
            if duration is not None:
                spectrum.set(
                    "retention_time_original",
                    {
                        "field": "retentionTime",
                        "value": duration,
                        "unit": "ISO8601 duration",
                        "format": "mzXML",
                        "scan_number": str(scan_number),
                    },
                )
        yield spectrum


_MZML_POLARITY_TERMS: dict[str, str] = {
    "positive scan": "positive",  # PSI-MS MS:1000130
    "negative scan": "negative",  # PSI-MS MS:1000129
}


def _mzml_declared_polarity(
    raw_spectrum: dict[str, Any], charge: Any
) -> tuple[Optional[str], Optional[str]]:
    """Resolve the declared scan polarity of one pyteomics mzML spectrum.

    The mzML 1.1 mapping places scan polarity (children of MS:1000465) on the
    spectrum, directly or through a referenceable parameter group (resolved by
    pyteomics). Pre-1.0 and mapping-violating writers put it on the nested
    ``scan`` element, so both levels are read. Contradictions are reported,
    never resolved by picking one declaration: both polarities declared, or a
    positive scan with a negative signed charge state. An unsigned
    ``charge state=1`` in a negative scan is the converter norm, not a conflict.

    Returns
    -------
    tuple
        ``(polarity, conflict)``: ``polarity`` is "positive", "negative" or
        None; ``conflict`` is a reason string or None.
    """
    declared: set[str] = {
        mode for term, mode in _MZML_POLARITY_TERMS.items() if term in raw_spectrum
    }
    scan_list = raw_spectrum.get("scanList")
    scans = scan_list.get("scan", []) if isinstance(scan_list, dict) else []
    # One iteration per scan record of a single spectrum (usually one).
    for scan in scans if isinstance(scans, list) else [scans]:
        if isinstance(scan, dict):
            declared.update(
                mode for term, mode in _MZML_POLARITY_TERMS.items() if term in scan
            )
    if len(declared) > 1:
        return None, "both positive and negative scan polarity declared"
    polarity = declared.pop() if declared else None
    try:
        signed_charge = int(charge) if charge is not None else None
    except (TypeError, ValueError):
        signed_charge = None
    if polarity == "positive" and signed_charge is not None and signed_charge < 0:
        return None, f"positive scan polarity with charge state {signed_charge}"
    return polarity, None


def _mzml_spectra_with_native_identity(path: Path) -> Iterator[Spectrum]:
    """Load MS2 mzML spectra, keeping the native spectrum ID and scan polarity.

    This mirrors ``matchms.importing.load_from_mzml`` (same pyteomics reader,
    the same ``parse_mzml_mzxml_metadata`` metadata parser and ``sort_by_mz``
    peak ordering, no metadata harmonization) but retains two fields matchms
    discards: the mandatory mzML ``spectrum/@id`` (the native ID that ties a
    result back to its acquisition scan) and the ``positive scan`` /
    ``negative scan`` term, recorded as ``ionmode``. Without the scan term a
    negative-mode spectrum lacking a signed ``charge state`` reaches the
    polarity gate as polarity-unknown and can pair with positive-mode
    references. The declared charge state is left exactly as written.
    """
    with pyteomics_mzml.read(str(path), dtype=dict) as reader:
        # This loop runs once per spectrum record (metadata and array
        # hand-off), not over peak arrays, so vectorization does not apply.
        for raw_spectrum in reader:
            if raw_spectrum.get("ms level") != 2:
                continue
            metadata = parse_mzml_mzxml_metadata(raw_spectrum)
            native_id = raw_spectrum.get("id")
            if native_id is not None and str(native_id).strip():
                # Native IDs are unique only within one acquisition file. They
                # serve as query labels; library ingestion keeps them only as
                # the original ID (see _assign_library_record_ids).
                metadata["id"] = str(native_id)
                metadata["massflow_native_id"] = str(native_id)
            polarity, conflict = _mzml_declared_polarity(
                raw_spectrum, metadata.get("charge")
            )
            if conflict is not None:
                metadata["massflow_polarity_conflict"] = conflict
            elif polarity is not None:
                metadata["ionmode"] = polarity
            mz, intensities = sort_by_mz(
                mz=np.asarray(raw_spectrum["m/z array"], dtype=np.float64),
                intensities=np.asarray(
                    raw_spectrum["intensity array"], dtype=np.float64
                ),
            )
            yield Spectrum(
                mz=mz,
                intensities=intensities,
                metadata=metadata,
                metadata_harmonization=False,
            )


def _tag_query_source_ordinals(spectra: Iterable[Spectrum]) -> Iterator[Spectrum]:
    """Record each raw query's zero-based loader ordinal before validation.

    The ordinal is stored as ``massflow_source_index`` so a fallback query label
    names the source record even when earlier records are quarantined. It sets
    one bookkeeping key on the freshly loaded object (owned by this generator);
    no scientific metadata is altered.
    """
    for source_index, spectrum in enumerate(spectra):
        if spectrum is not None and spectrum.get("massflow_source_index") is None:
            spectrum.set("massflow_source_index", source_index)
        yield spectrum


def load_spectra(
    file_path: Path,
    file_format: Optional[str] = None,
    rejection_reporter: Optional[Callable[[str], None]] = None,
    *,
    assign_record_ids: bool = False,
    diagnostic_reporter: Optional[Callable[[RejectionEvent], None]] = None,
) -> Iterator[Spectrum]:
    """
    Load spectra from an open spectral file or a MassFlow-native store.

    The loader infers the format from ``file_path`` unless ``file_format`` is
    provided explicitly. Supported formats are mzML, mzXML, MGF, MSP, and SQLite
    (``db``/``sqlite``). Peak decoding is delegated to the backend loader.
    mzXML spectra also retain the original duration text by scan ID, before
    importer unit conversion. Metadata normalization and peak filtering happen
    later in :func:`MassFlow.processing.process_spectra`.

    Parameters
    ----------
    file_path : Path
        Path to the input file or directory. Bruker ``.d`` directories are
        treated as vendor raw inputs and rejected unless pre-converted.
    file_format : str, optional
        Explicit format override. Accepted values are ``mzml``, ``mzxml``,
        ``mgf``, ``msp``, ``db``, and ``sqlite``. If omitted, the format is
        inferred from the file extension.
    rejection_reporter : Callable[[str], None] or None
        Optional callback invoked with the rejection reason for every
        spectrum dropped by the validation layer (see
        :func:`_validate_spectra_iterator`).
    assign_record_ids : bool
        For raw library ingestion, clone each loader record with its source
        SHA-256 and zero-based loader ordinal. Preserve the first occurrence of
        an existing ID; missing or repeated IDs receive a content/ordinal ID.
        Original IDs remain in ``massflow_original_id``. Chemical identifiers
        are never used as record keys. Native stores are read without changes.
    diagnostic_reporter : Callable[[RejectionEvent], None] or None
        Optional typed observer for bounded failure-attribution diagnostics.

    Yields
    ------
    matchms.Spectrum
        Raw spectrum objects yielded one at a time.

    Raises
    ------
    UnsupportedVendorFormatError
        If ``file_path`` points to a vendor-specific raw format that must be
        converted to an open format before MassFlow ingestion.
    ValueError
        If the file format is unsupported.

    Notes
    -----
    ``matchms`` importers are called with ``metadata_harmonization=False`` so
    that MassFlow can apply its own processing pipeline in
    :mod:`MassFlow.processing`.
    """
    path = Path(file_path)
    if not path.exists():
        raise FileNotFoundError(f"Input path does not exist: {path}")

    # Step 1: Check for unsupported vendor formats
    if is_vendor_raw(path):
        raise UnsupportedVendorFormatError(VENDOR_FORMAT_ERROR_MESSAGE)

    # Step 2: Determine loading function
    ext = path.suffix.lower()
    fmt = (file_format or ext.lstrip(".")).lower()
    if fmt in {"db", "sqlite", "zarr"}:
        from MassFlow.storage import create_spectral_store

        if fmt == "zarr":
            backend = "zarr"
        elif path.with_suffix(".zarr").is_dir():
            # Read metadata and fragment arrays from the sibling stores.
            backend = "hybrid"
        else:
            backend = "sqlite"
        with closing(create_spectral_store(path, backend=backend)) as store:
            yield from _validate_spectra_iterator(
                store.get_spectra(), path, rejection_reporter, diagnostic_reporter
            )
        return

    # Disable matchms internal harmonization to allow MassFlow's processing module to handle it

    if fmt == "mzml":
        loader = _mzml_spectra_with_native_identity(path)
    elif fmt == "msp":
        loader = load_from_msp(str(path), metadata_harmonization=False)
    elif fmt == "mgf":
        loader = load_from_mgf(str(path), metadata_harmonization=False)
    elif fmt == "mzxml":
        loader = _mzxml_spectra_with_original_time(path)
    else:
        raise ValueError(f"Format '{fmt}' is not supported by MassFlow.")

    # Assign library identity before validation, so rejected records cannot
    # renumber later source records. Raw query records keep their loader IDs
    # and only gain a source ordinal for fallback labelling.
    if assign_record_ids:
        loader = _assign_library_record_ids(loader, path)
    else:
        loader = _tag_query_source_ordinals(loader)

    # Step 3: Yield spectra through the validation layer
    yield from _validate_spectra_iterator(
        loader, path, rejection_reporter, diagnostic_reporter
    )


def _optional_float(value: Any) -> Optional[float]:
    """Best-effort scalar float conversion for metadata export values.

    Real mzML loaders (pyteomics) can emit list-valued metadata such as
    ``retention_time: [0.017]`` or ``retention_time: []``, and matchms may
    leave them untouched. Export requires a scalar (or None), so a container is
    unwrapped to its first element, empty containers and non-numeric values
    become None. A malformed metadata field must never abort an export after a
    successful search.
    """
    if isinstance(value, (list, tuple)):
        if len(value) == 0:
            return None
        value = value[0]
    if value is None or (isinstance(value, str) and value.strip() == ""):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _build_results_dataframe(
    results: list[dict[str, Any]],
    query_spectra: Optional[Iterable[Spectrum]] = None,
    uncalibrated: bool = False,
) -> Optional[pl.DataFrame]:
    """
    Construct a results DataFrame from match results and optional query spectra.

    This is an internal helper shared by the various export functions to ensure
    consistent data shaping, merging, and status labeling.

    ``uncalibrated`` marks rows produced by a run whose decoy null was empty:
    the q-values are then the legacy ``1/N`` rank diagnostic, not a
    target-decoy FDR estimate, so no row may read as confident. Rows of such a
    run carry ``Annotation_Status = "Uncalibrated"`` (queries without any hit
    keep ``"Unknown"``).
    """
    # Sanitize result dicts before they enter Polars:
    # * numpy bool/int/float scalars trigger DeprecationWarnings (and future
    #   errors) when interpreted as indices during DataFrame construction;
    # * nested structures (e.g. the consensus engine's ``score_breakdown``
    #   dict) cannot be written to CSV/mzTab-M by Polars, so they are
    #   serialized to compact deterministic JSON. Scientific data is never
    #   dropped: the breakdown remains recoverable from the exported row.
    clean_results = []
    for r in results:
        clean_r = {}
        for key, value in r.items():
            if isinstance(value, (dict, list, tuple)):
                clean_r[key] = json.dumps(value, sort_keys=True, separators=(",", ":"))
            elif hasattr(value, "item"):
                clean_r[key] = value.item()
            else:
                clean_r[key] = value
        clean_results.append(clean_r)

    if query_spectra is not None:
        q_ids, q_mzs, query_times_seconds, query_time_sources = [], [], [], []
        q_source_ids: list[Optional[str]] = []
        q_source_indices: list[Optional[int]] = []
        for q in query_spectra:
            q_ids.append(str(q.get("id")))
            source_id = q.get("massflow_source_id")
            q_source_ids.append(None if source_id is None else str(source_id))
            source_index = q.get("massflow_source_index")
            q_source_indices.append(
                source_index
                if isinstance(source_index, int) and not isinstance(source_index, bool)
                else None
            )
            q_mzs.append(_optional_float(q.get("precursor_mz")))
            normalized_time = normalize_retention_time(q)
            query_times_seconds.append(normalized_time.get("retention_time"))
            query_time_sources.append(
                json.dumps(
                    normalized_time.get("retention_time_source"),
                    sort_keys=True,
                    separators=(",", ":"),
                )
            )

        base_df = pl.DataFrame(
            {
                "query_id": q_ids,
                "query_source_id": q_source_ids,
                "query_source_index": q_source_indices,
                "query_precursor_mz": q_mzs,
                "query_retention_time": query_times_seconds,
                "query_retention_time_seconds": query_times_seconds,
                "query_retention_time_unit": ["seconds"] * len(q_ids),
                "query_retention_time_source": query_time_sources,
            },
            schema={
                "query_id": pl.Utf8,
                "query_source_id": pl.Utf8,
                "query_source_index": pl.Int64,
                "query_precursor_mz": pl.Float64,
                "query_retention_time": pl.Float64,
                "query_retention_time_seconds": pl.Float64,
                "query_retention_time_unit": pl.Utf8,
                "query_retention_time_source": pl.Utf8,
            },
        )

        if clean_results:
            results_df = pl.DataFrame(clean_results)
            if "is_decoy" in results_df.columns:
                results_df = results_df.with_columns(
                    pl.col("is_decoy").cast(pl.Boolean)
                )

            df = base_df.join(results_df, on="query_id", how="left")
            if "query_precursor_mz_right" in df.columns:
                df = df.drop("query_precursor_mz_right")
        else:
            df = base_df
    else:
        if not clean_results:
            return None
        df = pl.DataFrame(clean_results)

    if not clean_results:
        df = df.with_columns(
            pl.lit("unavailable").alias("confidence_state"),
            pl.lit(None, dtype=pl.Float64).alias("confidence_q_value"),
            pl.lit("pooled_query_maxima_plus_one_v1").alias("confidence_method"),
            pl.lit("query_best_target").alias("confidence_scope"),
            pl.lit('["no_target_observations"]').alias("confidence_limitations"),
        )
    if "confidence_state" in df.columns:
        df = df.with_columns(pl.col("confidence_state").fill_null("unavailable"))
    unvalidated_confidence = (
        pl.col("confidence_state").is_in(
            ["estimated_uncalibrated", "unavailable", "invalid"]
        )
        if "confidence_state" in df.columns
        else pl.lit(False)
    )

    # Add Annotation_Status. A run without decoy evidence cannot support an
    # FDR claim, so its hits are labeled "Uncalibrated" instead of
    # "Matched"/"Putative" (queries without a hit stay "Unknown").
    if "score" in df.columns:
        status = (
            pl.when(pl.col("score").is_null())
            .then(pl.lit("Unknown"))
            .when(pl.lit(uncalibrated) | unvalidated_confidence)
            .then(pl.lit("Uncalibrated"))
            .when(pl.col("score") >= 0.9)
            .then(pl.lit("Matched"))
            .otherwise(pl.lit("Putative"))
            .alias("Annotation_Status")
        )
        df = df.with_columns(status)
    else:
        df = df.with_columns(pl.lit("Unknown").alias("Annotation_Status"))

    return df


def save_match_results(
    results: list[dict[str, Any]],
    output_path: Path,
    query_spectra: Optional[Iterable[Spectrum]] = None,
    uncalibrated: bool = False,
) -> None:
    """
    Save annotation results to a CSV report.

    If ``query_spectra`` is provided, the output contains one row per query
    spectrum, including unmatched queries. Match rows are left-joined onto that
    base table using ``query_id``. An ``Annotation_Status`` column is added with
    the values ``Matched`` for scores of at least 0.9, ``Putative`` for lower
    non-null scores, and ``Unknown`` when no score is available. When
    ``uncalibrated`` is True (the run had no decoy evidence, so q-values are the
    ``1/N`` rank bound rather than an FDR estimate), every matched row is
    labeled ``Uncalibrated`` instead — the table must never read as
    FDR-controlled when it is not.

    Parameters
    ----------
    results : list of dict
        Match result rows to export. Each row is expected to contain at least a
        ``query_id`` key when ``query_spectra`` is provided.
    output_path : Path
        The destination file path for the CSV output. Parent directories will be
        created if they do not exist.
    query_spectra : Optional[Iterable[Spectrum]]
        Full set of experimental query spectra. When provided, unmatched queries
        are still represented in the CSV output.
    uncalibrated : bool
        True when the run's decoy null was empty and the q-values are the
        legacy ``1/N`` rank diagnostic (no FDR claim is supported).

    Returns
    -------
    None

    Raises
    ------
    OSError
        If the output directory cannot be created or the CSV file cannot be
        written.

    Notes
    -----
    If both ``results`` is empty and ``query_spectra`` is ``None``, the
    function logs a warning and returns without writing a file.
    """
    df = _build_results_dataframe(results, query_spectra, uncalibrated=uncalibrated)
    if df is None:
        logger.warning("No results to save and no query_spectra provided.")
        return

    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.write_csv(output_path)
    logger.info(f"Results saved to {output_path}")


def save_analysis_report(
    output_path: Path,
    report_data: dict[str, Any],
) -> None:
    """
    Save a YAML sidecar report describing the provenance of an analysis output.

    The report is intended to accompany a CSV results file and capture the
    configuration and runtime context that produced it. This helps keep result
    tables lightweight while preserving the scientific and procedural details
    needed to reproduce or interpret a run.

    Parameters
    ----------
    output_path : Path
        Destination path for the YAML report file.
    report_data : dict[str, Any]
        Serializable report content describing the analysis provenance.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If the output directory cannot be created or the file cannot be
        written.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    report_payload = {
        "report_created_at": datetime.now(timezone.utc).isoformat(),
        **report_data,
    }

    with open(output_path, "w") as file_handle:
        yaml.safe_dump(
            report_payload,
            file_handle,
            sort_keys=False,
            allow_unicode=True,
        )

    logger.info(f"Analysis report saved to {output_path}")


def save_retrieval_diagnostics_json(
    output_path: Path, diagnostics: dict[str, Any]
) -> None:
    """Write a compact machine-readable retrieval-funnel sidecar.

    Parameters
    ----------
    output_path : Path
        Destination JSON path.
    diagnostics : dict[str, Any]
        Versioned, JSON-safe diagnostic payload.

    Returns
    -------
    None
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as output_file:
        json.dump(diagnostics, output_file, indent=2, sort_keys=True, allow_nan=False)
        output_file.write("\n")


def save_spectra_to_msp(spectra: Iterable[Spectrum], export_path: Path) -> None:
    """
    Export spectra to an MSP file.

    Parameters
    ----------
    spectra : Iterable[matchms.Spectrum]
        Spectra to export. The iterable is materialized into memory before
        passing it to the MSP writer.
    export_path : Path
        The file path for the resulting MSP file.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If the output directory cannot be created or the MSP file cannot be
        written.
    """
    from matchms.exporting import save_as_msp

    export_path.parent.mkdir(parents=True, exist_ok=True)
    save_as_msp(list(spectra), str(export_path))


def save_spectra_to_mgf(spectra: Iterable[Spectrum], export_path: Path) -> None:
    """
    Export spectra to an MGF file.

    Parameters
    ----------
    spectra : Iterable[matchms.Spectrum]
        Spectra to export.
    export_path : Path
        The file path for the resulting MGF file.
    """
    from matchms.exporting import save_as_mgf

    export_path.parent.mkdir(parents=True, exist_ok=True)
    save_as_mgf(list(spectra), str(export_path))


def save_match_results_to_mztab(
    results: list[dict[str, Any]],
    output_path: Path,
    query_spectra: Optional[Iterable[Spectrum]] = None,
    uncalibrated: bool = False,
) -> None:
    """
    Save annotation results in an experimental mzTab-shaped tab-separated format.

    This exporter is **not** mzTab-M standards-conformant. It writes MTD, SMH and
    SML sections with MassFlow-specific columns, but it does not write the
    mandatory mzTab-M controlled vocabulary, required table structure, or
    ``null`` missing-value encoding. CSV is the stable supported export. This
    function remains available for backward-compatible diagnostic interchange
    only.

    Parameters
    ----------
    results : list of dict
        Match result rows to export.
    output_path : Path
        The destination file path for the mzTab-shaped output.
    query_spectra : Optional[Iterable[Spectrum]]
        Full set of experimental query spectra.
    uncalibrated : bool
        True when the run's decoy null was empty and the q-values are the
        legacy ``1/N`` rank diagnostic (no FDR claim is supported); matched
        rows are then labeled ``Uncalibrated``.
    """
    df = _build_results_dataframe(results, query_spectra, uncalibrated=uncalibrated)
    if df is None:
        logger.warning("No results to save and no query_spectra provided.")
        return

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as f:
        # 1. Metadata Section (MTD). Deliberately do not emit mzTab-version:
        # this file is mzTab-shaped, not mzTab-M standards-conformant.
        f.write(
            "MTD\tcomment\tMassFlow experimental tabular export; "
            "NOT mzTab-M standards-conformant\n"
        )
        f.write("MTD\tmassflow-export-id\tMassFlow_Export\n")
        f.write(
            f"MTD\ttitle\tMassFlow Annotation Results - {datetime.now().isoformat()}\n"
        )
        f.write("MTD\tdescription\tAutomated spectral annotation via MassFlow\n")

        # 2. Small Molecule Header (SMH)
        cols = df.columns
        header = "SMH\t" + "\t".join(cols) + "\n"
        f.write(header)

        # 3. Small Molecule List (SML)
        for row in df.iter_rows():
            row_vals = [str(v) if v is not None else "" for v in row]
            f.write("SML\t" + "\t".join(row_vals) + "\n")

    logger.warning(
        "Experimental mzTab-shaped export written to %s; this file is NOT "
        "mzTab-M standards-conformant. Use CSV for the supported export.",
        output_path,
    )
