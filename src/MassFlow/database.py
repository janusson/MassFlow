"""
Spectral Database Management for MassFlow.

MIGRATION NOTE
--------------
MassFlow previously used a legacy SQLite schema in which the ``spectra`` table
stored peak data in a single ``peaks`` column. The current schema stores
fragment arrays explicitly as ``mz_array`` and ``intensity_array`` BLOB columns
encoded as ``float64`` bytes.

Legacy databases are no longer upgraded automatically. In particular, MassFlow
will not silently drop or rewrite a legacy ``spectra`` table during database
initialization. If a legacy schema is detected, :class:`SpectralDatabase`
raises a ``RuntimeError`` with instructions to run the explicit migration
workflow:

- ``scripts/migrations/0001_peaks_to_arrays.py``

That migration path is intended to be explicit, validated, and reversible. The
database module provides the schema inspection and migration helpers used by the
migration script so SQL remains centralized in this file.

Zarr array storage (hybrid SQLite + Zarr schema)
-----------------------------------------------
As of the Phase 1 storage migration, :class:`SpectralDatabase` can optionally
outsource fragment arrays to a chunked Zarr store instead of the SQLite BLOB
columns. When ``zarr_path`` is supplied the database stores only metadata plus
two reference columns:

- ``zarr_ref TEXT`` — the unique identifier (UUID) of the Zarr group that owns
  the peak arrays (:attr:`ZarrPeakArrayStore.store_uuid`).
- ``zarr_index INTEGER`` — the spectrum's index into the flat Zarr arrays
  (``peaks/mz_flat``, ``peaks/intensity_flat``, ``peaks/boundaries``).

Fresh hybrid tables are created without ``mz_array`` / ``intensity_array``
BLOB columns. Pre-existing BLOB tables keep their columns (rows written
before migration fall back to BLOB reads) and gain the two reference columns
via ``ALTER TABLE``. A BLOB-mode instance reading a Zarr-referenced row raises
``RuntimeError`` with instructions to reopen with ``zarr_path``.

Existing BLOB databases are migrated with:

- ``scripts/migrations/0002_blobs_to_zarr.py`` (wraps
  :func:`migrate_blobs_to_zarr`)

The migration is append-ordered, verified bit-for-bit before BLOBs are
NULLed, and idempotent. If a run is interrupted, rerun it; orphaned Zarr
arrays from the interrupted batch are automatically truncated. Use
``overwrite=True`` (or delete the ``.zarr`` directory) to rebuild the array
store from scratch.

Current schema version
----------------------
The active ``spectra`` table stores (BLOB mode):

- ``original_id``
- ``name``
- ``precursor_mz``
- ``charge``
- ``ionmode``
- ``adduct``
- ``category``
- ``metadata``
- ``mz_array``
- ``intensity_array``

Hybrid (Zarr) mode replaces the two BLOB columns with:

- ``zarr_ref``
- ``zarr_index``

Library provenance schema (additive, ``PRAGMA user_version >= 1``)
--------------------------------------------------------------------
Two lightweight tables record *how a library database came to be*, so that
``massflow db inspect`` can answer lineage questions and annotation result
sidecars can link back to the exact database build:

- ``store_meta`` — key/value store metadata: ``schema_version`` and the
  ``created_at`` timestamp of the first MassFlow open.
- ``library_builds`` — one row per library build / merge event: exact UTC
  ``built_at`` timestamp, MassFlow version, the input file(s) used
  (``source_path`` + streaming ``source_sha256``), the ``category`` and
  ``spectrum_count`` stored, the storage backend, the full processing and
  similarity (target-decoy) configuration as JSON, the processing
  fingerprint, the effective-config digest, and free-form ``details`` JSON
  (e.g. the list of input databases for a merge).

The non-unique ``spectra_original_id_idx`` index is additive and is created
idempotently when the spectra table is initialized. It accelerates record
lookup and duplicate checks without rejecting legacy duplicate identifiers.

The provenance schema is additive and idempotent: opening an existing
pre-provenance database upgrades it in place with ``CREATE TABLE IF NOT
EXISTS`` + ``PRAGMA user_version`` (raw SQLite only — no ORM, no migration
framework). Pre-existing databases keep ``user_version = 0`` until the next
MassFlow open. Recording a build row is an explicit caller action
(:meth:`SpectralDatabase.record_library_build`); plain ``add_spectra``
writes never create history rows, so scientific payload bytes are
unaffected.
"""

from __future__ import annotations

import ast
import json
import logging
import shutil
import sqlite3
from collections.abc import Iterator
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional, Union

import numpy as np
from matchms import Spectrum

from MassFlow.storage import SpectralStore
from MassFlow.models import TriageProfile
from MassFlow.zarr_store import (
    ZarrPeakArrayStore,
    _DEFAULT_BOUNDARY_CHUNK_SIZE,
    _DEFAULT_PEAK_CHUNK_SIZE,
)

logger = logging.getLogger(__name__)

CURRENT_SPECTRA_COLUMNS = {
    "id",
    "original_id",
    "name",
    "precursor_mz",
    "charge",
    "ionmode",
    "adduct",
    "category",
    "metadata",
    "mz_array",
    "intensity_array",
    "triage_flags",
}
LEGACY_PEAKS_COLUMN = "peaks"

# ---------------------------------------------------------------------------
# Library provenance schema (see module docstring). Additive and idempotent:
# existing databases are upgraded in place on their next MassFlow open.
# ---------------------------------------------------------------------------

# Version of the library-provenance schema, persisted via PRAGMA user_version
# (and mirrored in store_meta['schema_version'] for tooling that only reads
# tables). user_version == 0 means "pre-provenance database".
PROVENANCE_SCHEMA_VERSION = 1

LIBRARY_BUILDS_TABLE = "library_builds"
STORE_META_TABLE = "store_meta"

# store_meta keys
STORE_META_SCHEMA_VERSION_KEY = "schema_version"
STORE_META_CREATED_AT_KEY = "created_at"


def record_library_build_provenance(
    store: Any,
    *,
    logger_tag: str,
    source_path: Optional[Union[str, Path]] = None,
    spectrum_count: int,
    category: str,
    storage_backend: str,
    processing_config: Optional[Union[dict[str, Any], str]] = None,
    similarity_config: Optional[Union[dict[str, Any], str]] = None,
    processing_fingerprint: Optional[str] = None,
    config_digest_sha256: Optional[str] = None,
    details: Optional[dict[str, Any]] = None,
) -> Optional[int]:
    """Record a library build row on a store that supports provenance.

    Best-effort bridge used by the CLI and :func:`MassFlow.library.prepare_library`
    against the unified :class:`MassFlow.storage.SpectralStore` interface:
    SQLite-backed stores (``sqlite`` / ``hybrid``) implement
    :meth:`SpectralDatabase.record_library_build`; other backends (e.g. pure
    Zarr stores) simply return ``None`` without error. A failure to record is
    logged as a warning and never fails the build itself.

    Returns
    -------
    int or None
        The recorded ``library_builds.id``, or None when the backend does not
        support provenance history or recording failed.
    """
    record = getattr(store, "record_library_build", None)
    if record is None:
        return None
    try:
        return int(
            record(
                source_path=source_path,
                spectrum_count=spectrum_count,
                category=category,
                storage_backend=storage_backend,
                processing_config=processing_config,
                similarity_config=similarity_config,
                processing_fingerprint=processing_fingerprint,
                config_digest_sha256=config_digest_sha256,
                details=details,
            )
        )
    except Exception as exc:
        logger.warning(
            "Could not record library build provenance for %s: %s",
            logger_tag,
            exc,
        )
        return None


class LegacyDatabaseSchemaError(RuntimeError):
    """
    Raised when a database uses the legacy ``peaks`` schema.

    Returns
    -------
    None

    Examples
    --------
    >>> raise LegacyDatabaseSchemaError("Database requires migration.")
    """


class AmbiguousSpectrumIdError(LookupError):
    """Raised when an identifier resolves to more than one stored spectrum."""

    def __init__(self, spectrum_id: str) -> None:
        super().__init__(
            f"Record identifier {spectrum_id!r} is ambiguous: multiple spectra "
            "share it. Call SpectralDatabase.disambiguate_record_ids() "
            "explicitly, then retry."
        )


def _is_record_identity(spectrum_id: Any) -> bool:
    """Return whether ``spectrum_id`` can identify a stored record.

    Empty and missing identifiers are not record identities: ingestion never
    assigns them, duplicate repair never rewrites them, and identity lookups
    treat them as absent rather than as an ambiguous id. Every path that
    distinguishes "no id" from "an id" uses this predicate.

    Parameters
    ----------
    spectrum_id : Any
        Candidate identifier as stored in ``original_id`` or supplied by a
        caller.

    Returns
    -------
    bool
        ``True`` for a non-empty identifier.

    Examples
    --------
    >>> _is_record_identity("") or _is_record_identity(None)
    False
    >>> _is_record_identity("ref_001")
    True
    """
    return spectrum_id is not None and str(spectrum_id) != ""


def _current_utc_timestamp_for_names() -> str:
    """
    Build a compact UTC timestamp for SQLite backup table names.

    Parameters
    ----------
    None

    Returns
    -------
    str
        UTC timestamp in ``YYYYMMDD_HHMMSS`` format.

    Examples
    --------
    >>> _current_utc_timestamp_for_names()
    '20250101_120000'
    """
    return datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")


def _create_sqlite_connection(db_path: Union[str, Path]) -> sqlite3.Connection:
    """
    Open a SQLite connection configured for MassFlow use.

    Parameters
    ----------
    db_path : str or Path
        Path to the SQLite database file.

    Returns
    -------
    sqlite3.Connection
        Open SQLite connection with row-factory support.

    Examples
    --------
    >>> connection = _create_sqlite_connection("library.db")
    """
    database_path = Path(db_path)
    database_path.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(database_path, timeout=30.0)
    connection.row_factory = sqlite3.Row
    # Busy timeout: readers must tolerate brief writer locks (e.g. schema
    # upgrades or provenance rows) when several MassFlow processes open the
    # same store (annotation workers, db inspect, concurrent Zarr readers).
    connection.execute("PRAGMA busy_timeout = 30000")
    return connection


def get_spectra_table_columns(
    connection: sqlite3.Connection,
) -> list[str]:
    """
    Return the column names present in the ``spectra`` table.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    list[str]
        Ordered column names reported by ``PRAGMA table_info``. Returns an empty
        list when the table does not exist.

    Examples
    --------
    >>> columns = get_spectra_table_columns(connection)
    """
    cursor = connection.cursor()
    cursor.execute("PRAGMA table_info(spectra)")
    return [str(row[1]) for row in cursor.fetchall()]


def has_table(connection: sqlite3.Connection, table_name: str) -> bool:
    """
    Check whether a SQLite table exists.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.
    table_name : str
        Table name to check.

    Returns
    -------
    bool
        True if the table exists, otherwise False.

    Examples
    --------
    >>> has_table(connection, "spectra")
    True
    """
    cursor = connection.cursor()
    cursor.execute(
        "SELECT name FROM sqlite_master WHERE type='table' AND name = ?",
        (table_name,),
    )
    return cursor.fetchone() is not None


def is_legacy_spectra_schema(connection: sqlite3.Connection) -> bool:
    """
    Determine whether the ``spectra`` table uses the legacy schema.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    bool
        True when the table exists and contains the legacy ``peaks`` column.

    Examples
    --------
    >>> is_legacy = is_legacy_spectra_schema(connection)
    """
    columns = get_spectra_table_columns(connection)
    return bool(columns) and LEGACY_PEAKS_COLUMN in columns


def is_current_spectra_schema(connection: sqlite3.Connection) -> bool:
    """
    Determine whether the ``spectra`` table matches the current schema.

    The current schema has two accepted variants:

    - BLOB mode: peak arrays stored in ``mz_array`` / ``intensity_array``.
    - Hybrid (Zarr) mode: peak arrays stored in a Zarr store referenced by
      ``zarr_ref`` / ``zarr_index``.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    bool
        True when the required current-schema columns are present.

    Examples
    --------
    >>> is_current = is_current_spectra_schema(connection)
    """
    columns = set(get_spectra_table_columns(connection))
    if not columns:
        return False
    has_blob_arrays = {"mz_array", "intensity_array"}.issubset(columns)
    has_zarr_reference = {"zarr_ref", "zarr_index"}.issubset(columns)
    return has_blob_arrays or has_zarr_reference


def legacy_migration_error_message(db_path: Union[str, Path]) -> str:
    """
    Build the standard legacy-schema migration error message.

    Parameters
    ----------
    db_path : str or Path
        Path to the legacy SQLite database.

    Returns
    -------
    str
        Detailed runtime error message with remediation steps.

    Examples
    --------
    >>> message = legacy_migration_error_message("legacy.db")
    """
    return (
        f"Legacy database schema detected in '{Path(db_path)}'. "
        f"This database still contains the '{LEGACY_PEAKS_COLUMN}' column and "
        f"will not be upgraded automatically. Run the explicit migration script "
        f"'scripts/migrations/0001_peaks_to_arrays.py' before using this "
        f"database with the current MassFlow release."
    )


def create_current_spectra_table(
    connection: sqlite3.Connection,
    include_peak_blobs: bool = True,
) -> None:
    """
    Create the current ``spectra`` table if it does not exist.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.
    include_peak_blobs : bool, optional
        If ``True`` (default, BLOB mode) the table includes the
        ``mz_array`` / ``intensity_array`` BLOB columns. If ``False``
        (hybrid Zarr mode) the table includes the ``zarr_ref`` /
        ``zarr_index`` reference columns instead, so SQLite retains only
        metadata plus the Zarr reference.

    Returns
    -------
    None

    Examples
    --------
    >>> create_current_spectra_table(connection)
    """
    cursor = connection.cursor()
    if include_peak_blobs:
        cursor.execute(
            """
            CREATE TABLE IF NOT EXISTS spectra (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                original_id TEXT,
                name TEXT,
                precursor_mz REAL,
                charge INTEGER,
                ionmode TEXT,
                adduct TEXT,
                category TEXT,
                metadata TEXT,
                mz_array BLOB,
                intensity_array BLOB,
                triage_flags TEXT
            )
            """
        )
    else:
        cursor.execute(
            """
            CREATE TABLE IF NOT EXISTS spectra (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                original_id TEXT,
                name TEXT,
                precursor_mz REAL,
                charge INTEGER,
                ionmode TEXT,
                adduct TEXT,
                category TEXT,
                metadata TEXT,
                zarr_ref TEXT,
                zarr_index INTEGER,
                triage_flags TEXT
            )
            """
        )

    columns = get_spectra_table_columns(connection)
    if columns and "triage_flags" not in columns:
        cursor.execute("ALTER TABLE spectra ADD COLUMN triage_flags TEXT")
    cursor.execute(
        "CREATE INDEX IF NOT EXISTS spectra_original_id_idx ON spectra(original_id)"
    )

    connection.commit()


def _ensure_zarr_columns(connection: sqlite3.Connection) -> None:
    """
    Add the ``zarr_ref`` and ``zarr_index`` columns to an existing table.

    Idempotent: columns that already exist are left untouched. Used when a
    hybrid Zarr-mode :class:`SpectralDatabase` opens a table originally
    created in BLOB mode.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    None

    Examples
    --------
    >>> _ensure_zarr_columns(connection)
    """
    columns = get_spectra_table_columns(connection)
    if not columns:
        return
    cursor = connection.cursor()
    if "zarr_ref" not in columns:
        cursor.execute("ALTER TABLE spectra ADD COLUMN zarr_ref TEXT")
    if "zarr_index" not in columns:
        cursor.execute("ALTER TABLE spectra ADD COLUMN zarr_index INTEGER")
    connection.commit()


def _ensure_provenance_schema(connection: sqlite3.Connection) -> None:
    """
    Create the library-provenance tables and version markers if missing.

    The provenance schema (``library_builds`` + ``store_meta``) is additive:
    databases created before the provenance schema existed are upgraded in
    place on their next MassFlow open. The upgrade is idempotent and performs
    no writes at all when the tables are already present, so warm opens (and
    concurrent read-only workers) never contend for a write lock.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    None

    Examples
    --------
    >>> _ensure_provenance_schema(connection)
    """
    if has_table(connection, LIBRARY_BUILDS_TABLE) and has_table(
        connection, STORE_META_TABLE
    ):
        return

    cursor = connection.cursor()
    cursor.execute(
        f"""
        CREATE TABLE IF NOT EXISTS {LIBRARY_BUILDS_TABLE} (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            built_at TEXT NOT NULL,
            massflow_version TEXT,
            source_path TEXT,
            source_sha256 TEXT,
            source_size INTEGER,
            category TEXT,
            spectrum_count INTEGER,
            storage_backend TEXT,
            processing_config TEXT,
            similarity_config TEXT,
            processing_fingerprint TEXT,
            config_digest_sha256 TEXT,
            details TEXT
        )
        """
    )
    cursor.execute(
        f"""
        CREATE TABLE IF NOT EXISTS {STORE_META_TABLE} (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        )
        """
    )
    cursor.execute(
        f"INSERT OR IGNORE INTO {STORE_META_TABLE} (key, value) VALUES (?, ?)",
        (STORE_META_SCHEMA_VERSION_KEY, str(PROVENANCE_SCHEMA_VERSION)),
    )
    cursor.execute(
        f"INSERT OR IGNORE INTO {STORE_META_TABLE} (key, value) VALUES (?, ?)",
        (STORE_META_CREATED_AT_KEY, datetime.now(timezone.utc).isoformat()),
    )
    # Mirror the schema version in PRAGMA user_version (standard SQLite
    # schema-version marker). Never downgrade a version another tool set.
    cursor.execute("PRAGMA user_version")
    current_version = int(cursor.fetchone()[0])
    if current_version < PROVENANCE_SCHEMA_VERSION:
        cursor.execute(f"PRAGMA user_version = {PROVENANCE_SCHEMA_VERSION}")
    connection.commit()


def _json_value(value: Optional[Union[dict[str, Any], str]]) -> Optional[str]:
    """Serialize a config dict (or pass through an existing JSON string)."""
    if value is None:
        return None
    if isinstance(value, str):
        return value
    return json.dumps(value, sort_keys=True)


def _parse_json_column(raw: Any, default: Any = None) -> Any:
    """Parse a JSON TEXT column, tolerating NULL and unparseable values."""
    if raw is None:
        return default
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8", errors="replace")
    try:
        return json.loads(raw)
    except (json.JSONDecodeError, TypeError):
        return raw


def _stream_file_sha256(path: Path) -> str:
    """Streaming SHA-256 of a file's contents (large inputs stay bounded)."""
    import hashlib

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _installed_massflow_version() -> Optional[str]:
    """Resolved MassFlow distribution version, or None when not installed."""
    import importlib.metadata as metadata

    from . import __distribution_name__

    try:
        return metadata.version(__distribution_name__)
    except metadata.PackageNotFoundError:
        return None


def _json_serialize_metadata(metadata: dict[str, Any]) -> str:
    """
    Serialize spectrum metadata into JSON.

    Parameters
    ----------
    metadata : dict[str, Any]
        Metadata dictionary to serialize.

    Returns
    -------
    str
        JSON string.

    Examples
    --------
    >>> _json_serialize_metadata({"id": "spec_1"})
    '{"id": "spec_1"}'
    """
    return json.dumps(metadata, default=str)


def _decode_legacy_peaks_payload(
    peaks_payload: Any,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Decode a legacy ``peaks`` payload into float64 m/z and intensity arrays.

    Parameters
    ----------
    peaks_payload : Any
        Legacy payload from the ``peaks`` column. Supported forms include JSON
        strings, Python literal strings, lists of ``[mz, intensity]`` pairs, or
        dictionaries containing peak arrays.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Decoded ``mz_array`` and ``intensity_array`` as ``float64`` arrays.

    Raises
    ------
    ValueError
        If the payload cannot be decoded into a valid two-array representation.

    Examples
    --------
    >>> mz_array, intensity_array = _decode_legacy_peaks_payload("[[100.0, 1.0]]")
    """
    if peaks_payload is None:
        return (
            np.array([], dtype=np.float64),
            np.array([], dtype=np.float64),
        )

    parsed_payload = peaks_payload

    if isinstance(parsed_payload, bytes):
        try:
            parsed_payload = parsed_payload.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("Legacy peaks payload bytes are not valid UTF-8.") from exc

    if isinstance(parsed_payload, str):
        text_payload = parsed_payload.strip()
        if text_payload == "":
            return (
                np.array([], dtype=np.float64),
                np.array([], dtype=np.float64),
            )

        try:
            parsed_payload = json.loads(text_payload)
        except json.JSONDecodeError:
            try:
                parsed_payload = ast.literal_eval(text_payload)
            except (ValueError, SyntaxError) as exc:
                raise ValueError(
                    "Legacy peaks payload is neither valid JSON nor a Python literal."
                ) from exc

    if isinstance(parsed_payload, dict):
        if "peaks" in parsed_payload:
            parsed_payload = parsed_payload["peaks"]
        elif "mz" in parsed_payload and "intensity" in parsed_payload:
            mz_array = np.asarray(parsed_payload["mz"], dtype=np.float64)
            intensity_array = np.asarray(parsed_payload["intensity"], dtype=np.float64)
            if mz_array.shape != intensity_array.shape:
                raise ValueError("Legacy peaks dictionary has mismatched array shapes.")
            return mz_array, intensity_array
        elif "mz_array" in parsed_payload and "intensity_array" in parsed_payload:
            mz_array = np.asarray(parsed_payload["mz_array"], dtype=np.float64)
            intensity_array = np.asarray(
                parsed_payload["intensity_array"], dtype=np.float64
            )
            if mz_array.shape != intensity_array.shape:
                raise ValueError("Legacy peaks dictionary has mismatched array shapes.")
            return mz_array, intensity_array
        else:
            raise ValueError("Legacy peaks dictionary shape is not recognized.")

    if isinstance(parsed_payload, (list, tuple)):
        if len(parsed_payload) == 0:
            return (
                np.array([], dtype=np.float64),
                np.array([], dtype=np.float64),
            )

        first_item = parsed_payload[0]

        if isinstance(first_item, dict):
            if not all(
                isinstance(item, dict) and "mz" in item and "intensity" in item
                for item in parsed_payload
            ):
                raise ValueError(
                    "Legacy peaks list-of-dicts payload must contain 'mz' and "
                    "'intensity' for every peak."
                )
            mz_array = np.asarray(
                [float(item["mz"]) for item in parsed_payload],
                dtype=np.float64,
            )
            intensity_array = np.asarray(
                [float(item["intensity"]) for item in parsed_payload],
                dtype=np.float64,
            )
            return mz_array, intensity_array

        if isinstance(first_item, (list, tuple)) and len(first_item) >= 2:
            mz_values = [float(item[0]) for item in parsed_payload]
            intensity_values = [float(item[1]) for item in parsed_payload]
            mz_array = np.asarray(mz_values, dtype=np.float64)
            intensity_array = np.asarray(intensity_values, dtype=np.float64)
            return mz_array, intensity_array

        if len(parsed_payload) == 2 and all(
            isinstance(item, (list, tuple)) for item in parsed_payload
        ):
            mz_array = np.asarray(parsed_payload[0], dtype=np.float64)
            intensity_array = np.asarray(parsed_payload[1], dtype=np.float64)
            if mz_array.shape != intensity_array.shape:
                raise ValueError("Legacy peaks tuple has mismatched array shapes.")
            return mz_array, intensity_array

    raise ValueError("Legacy peaks payload format is not supported.")


def _validate_decoded_legacy_arrays(
    mz_array: np.ndarray,
    intensity_array: np.ndarray,
) -> None:
    """
    Validate decoded legacy arrays before storage.

    Parameters
    ----------
    mz_array : np.ndarray
        Decoded fragment m/z values.
    intensity_array : np.ndarray
        Decoded fragment intensities.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If the arrays are invalid for MassFlow storage.

    Examples
    --------
    >>> _validate_decoded_legacy_arrays(mz_array, intensity_array)
    """
    if mz_array.dtype != np.float64:
        mz_array = mz_array.astype(np.float64)

    if intensity_array.dtype != np.float64:
        intensity_array = intensity_array.astype(np.float64)

    if mz_array.shape != intensity_array.shape:
        raise ValueError("Decoded legacy arrays have mismatched shapes.")

    if mz_array.ndim != 1 or intensity_array.ndim != 1:
        raise ValueError("Decoded legacy arrays must be one-dimensional.")

    if mz_array.size > 1 and np.any(np.diff(mz_array) < 0):
        raise ValueError("Decoded legacy m/z values are out of order.")


def _serialize_peak_arrays(
    mz_array: np.ndarray,
    intensity_array: np.ndarray,
) -> tuple[bytes, bytes]:
    """
    Serialize validated fragment arrays as float64 BLOBs.

    Parameters
    ----------
    mz_array : np.ndarray
        Fragment m/z values.
    intensity_array : np.ndarray
        Fragment intensities.

    Returns
    -------
    tuple[bytes, bytes]
        Serialized ``mz_array`` and ``intensity_array`` BLOB payloads.

    Examples
    --------
    >>> mz_blob, intensity_blob = _serialize_peak_arrays(mz_array, intensity_array)
    """
    mz_float64 = np.asarray(mz_array, dtype=np.float64)
    intensity_float64 = np.asarray(intensity_array, dtype=np.float64)
    return mz_float64.tobytes(), intensity_float64.tobytes()


def _create_backup_table_name() -> str:
    """
    Build a unique backup table name for a migration run.

    Parameters
    ----------
    None

    Returns
    -------
    str
        Backup table name such as ``spectra_backup_20250101_120000``.

    Examples
    --------
    >>> _create_backup_table_name()
    'spectra_backup_20250101_120000'
    """
    return f"spectra_backup_{_current_utc_timestamp_for_names()}"


def quote_sqlite_string_literal(value: str) -> str:
    """
    Render ``value`` as a safe single-quoted SQLite string literal.

    ``ATTACH DATABASE`` does not accept a bound parameter for its file name,
    so the path has to be embedded in the statement text. Doubling embedded
    single quotes (SQLite's own escape) keeps a path containing ``'`` from
    terminating the literal and appending SQL to the statement; rejecting NUL
    prevents the C string boundary from truncating the literal. The returned
    text is a complete literal, including its quotes.

    Parameters
    ----------
    value : str
        Raw text to embed as a string literal.

    Returns
    -------
    str
        Quoted literal, for example ``'my library.db'``.

    Raises
    ------
    ValueError
        If ``value`` contains a NUL byte.

    Examples
    --------
    >>> quote_sqlite_string_literal("it's mine.db")
    "'it''s mine.db'"
    """
    if "\x00" in value:
        raise ValueError("SQLite string literals cannot contain NUL bytes.")
    return "'" + value.replace("'", "''") + "'"


def quote_sqlite_identifier(value: str) -> str:
    """
    Render ``value`` as a safe double-quoted SQLite identifier.

    Table names cannot be bound as parameters either. Doubling embedded
    double quotes keeps a name from closing the identifier and injecting SQL.

    Parameters
    ----------
    value : str
        Raw identifier to embed in a statement.

    Returns
    -------
    str
        Quoted identifier, for example ``"spectra"``.

    Raises
    ------
    ValueError
        If ``value`` contains a NUL byte.

    Examples
    --------
    >>> quote_sqlite_identifier('spectra_backup_20250101_120000')
    '"spectra_backup_20250101_120000"'
    """
    if "\x00" in value:
        raise ValueError("SQLite identifiers cannot contain NUL bytes.")
    return '"' + value.replace('"', '""') + '"'


def create_legacy_backup_table(
    connection: sqlite3.Connection,
    backup_table_name: Optional[str] = None,
) -> str:
    """
    Create a full backup copy of the legacy ``spectra`` table.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.
    backup_table_name : str or None, optional
        Explicit backup table name. If None, one is generated automatically.

    Returns
    -------
    str
        Name of the created backup table.

    Raises
    ------
    RuntimeError
        If the source ``spectra`` table does not exist.

    Examples
    --------
    >>> backup_name = create_legacy_backup_table(connection)
    """
    if not has_table(connection, "spectra"):
        raise RuntimeError(
            "Cannot back up legacy spectra table because it does not exist."
        )

    table_name = backup_table_name or _create_backup_table_name()
    cursor = connection.cursor()
    cursor.execute(
        f"CREATE TABLE {quote_sqlite_identifier(table_name)} AS SELECT * FROM spectra"
    )
    return table_name


def create_migrated_spectra_table(connection: sqlite3.Connection) -> None:
    """
    Create the temporary migrated ``spectra_migrated`` table.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    None

    Examples
    --------
    >>> create_migrated_spectra_table(connection)
    """
    cursor = connection.cursor()
    cursor.execute("DROP TABLE IF EXISTS spectra_migrated")
    cursor.execute(
        """
        CREATE TABLE spectra_migrated (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            original_id TEXT,
            name TEXT,
            precursor_mz REAL,
            charge INTEGER,
            ionmode TEXT,
            adduct TEXT,
            category TEXT,
            metadata TEXT,
            mz_array BLOB,
            intensity_array BLOB,
            triage_flags TEXT
        )
        """
    )
    connection.commit()


def _fetch_legacy_rows(connection: sqlite3.Connection) -> Iterator[sqlite3.Row]:
    """
    Fetch all legacy rows from the ``spectra`` table.

    Parameters
    ----------
    connection : sqlite3.Connection
        Open SQLite connection.

    Returns
    -------
    list[sqlite3.Row]
        All legacy rows.

    Examples
    --------
    >>> legacy_rows = _fetch_legacy_rows(connection)
    """
    cursor = connection.cursor()
    cursor.execute("SELECT * FROM spectra")
    return iter(cursor.fetchall())


def migrate_legacy_peaks_database(
    db_path: Union[str, Path],
) -> dict[str, Any]:
    """
    Migrate a legacy ``spectra(peaks)`` database to the current array schema.

    Parameters
    ----------
    db_path : str or Path
        Path to the SQLite database to migrate.

    Returns
    -------
    dict[str, Any]
        Migration summary including backup table name and row counts.

    Raises
    ------
    RuntimeError
        If the database is not legacy or if validation fails.
    ValueError
        If legacy peak payload decoding fails for any row.

    Notes
    -----
    The migration is performed within an explicit SQLite transaction. A backup
    table is created before any schema swap occurs. On failure, the transaction
    is rolled back.

    Examples
    --------
    >>> summary = migrate_legacy_peaks_database("legacy_library.db")
    """
    connection = _create_sqlite_connection(db_path)

    try:
        if is_current_spectra_schema(connection):
            return {
                "status": "already_current",
                "database": str(Path(db_path)),
                "message": "Database already uses the current schema.",
            }

        if not is_legacy_spectra_schema(connection):
            raise RuntimeError(
                "Database schema is neither the recognized legacy schema nor the "
                "current schema."
            )

        cursor = connection.cursor()
        cursor.execute("BEGIN")

        backup_table_name = create_legacy_backup_table(connection)
        create_migrated_spectra_table(connection)

        legacy_rows = _fetch_legacy_rows(connection)

        insert_query = """
            INSERT INTO spectra_migrated (
                original_id,
                name,
                precursor_mz,
                charge,
                ionmode,
                adduct,
                category,
                metadata,
                mz_array,
                intensity_array,
                triage_flags
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """

        migrated_sample_checks: list[dict[str, Any]] = []
        for row_index, row in enumerate(legacy_rows):
            mz_array, intensity_array = _decode_legacy_peaks_payload(row["peaks"])
            _validate_decoded_legacy_arrays(mz_array, intensity_array)
            mz_blob, intensity_blob = _serialize_peak_arrays(mz_array, intensity_array)

            # Fast scan for Tyrosine immonium ion (136.076 Da)
            triage_flags = {}
            target_mz = 136.076
            mz_tolerance = 0.05

            idx = np.searchsorted(mz_array, target_mz)
            has_tyrosine = False
            for i in [idx - 1, idx]:
                if 0 <= i < len(mz_array):
                    if abs(mz_array[i] - target_mz) <= mz_tolerance:
                        if intensity_array[i] > 0:
                            has_tyrosine = True
                            break

            if has_tyrosine:
                triage_flags["has_tyrosine_fragment"] = True

            triage_json = json.dumps(triage_flags)

            cursor.execute(
                insert_query,
                (
                    row["original_id"] if "original_id" in row.keys() else row["id"],
                    row["name"] if "name" in row.keys() else None,
                    row["precursor_mz"] if "precursor_mz" in row.keys() else None,
                    row["charge"] if "charge" in row.keys() else None,
                    row["ionmode"] if "ionmode" in row.keys() else None,
                    row["adduct"] if "adduct" in row.keys() else None,
                    row["category"] if "category" in row.keys() else "default",
                    row["metadata"] if "metadata" in row.keys() else "{}",
                    mz_blob,
                    intensity_blob,
                    triage_json,
                ),
            )

            if row_index < 3:
                migrated_sample_checks.append(
                    {
                        "row_index": row_index,
                        "peak_count": int(mz_array.size),
                        "first_mz": float(mz_array[0]) if mz_array.size > 0 else None,
                        "first_intensity": (
                            float(intensity_array[0])
                            if intensity_array.size > 0
                            else None
                        ),
                    }
                )

        cursor.execute("SELECT COUNT(*) FROM spectra")
        legacy_row_count = int(cursor.fetchone()[0])

        cursor.execute("SELECT COUNT(*) FROM spectra_migrated")
        migrated_row_count = int(cursor.fetchone()[0])

        if migrated_row_count != legacy_row_count:
            raise RuntimeError(
                "Migrated row count does not match legacy row count. "
                f"Legacy={legacy_row_count}, migrated={migrated_row_count}."
            )

        cursor.execute("SELECT mz_array, intensity_array FROM spectra_migrated LIMIT 3")
        validation_rows = cursor.fetchall()
        for validation_row in validation_rows:
            migrated_mz_array = np.frombuffer(
                validation_row["mz_array"], dtype=np.float64
            ).copy()
            migrated_intensity_array = np.frombuffer(
                validation_row["intensity_array"], dtype=np.float64
            ).copy()
            _validate_decoded_legacy_arrays(migrated_mz_array, migrated_intensity_array)

        cursor.execute("DROP TABLE spectra")
        cursor.execute("ALTER TABLE spectra_migrated RENAME TO spectra")

        connection.commit()

        return {
            "status": "migrated",
            "database": str(Path(db_path)),
            "backup_table": backup_table_name,
            "legacy_row_count": legacy_row_count,
            "migrated_row_count": migrated_row_count,
            "sample_checks": migrated_sample_checks,
        }

    except Exception:
        connection.rollback()
        raise
    finally:
        connection.close()


def migrate_legacy_peaks_to_arrays(
    db_path: Union[str, Path],
) -> dict[str, Any]:
    """
    Compatibility wrapper for the explicit legacy peak migration helper.

    Parameters
    ----------
    db_path : str or Path
        Path to the SQLite database to migrate.

    Returns
    -------
    dict[str, Any]
        Migration summary from :func:`migrate_legacy_peaks_database`.

    Examples
    --------
    >>> summary = migrate_legacy_peaks_to_arrays("legacy_library.db")
    """
    return migrate_legacy_peaks_database(db_path)


def migrate_blobs_to_zarr(
    db_path: Union[str, Path],
    zarr_path: Union[str, Path, None] = None,
    peak_chunk_size: int = _DEFAULT_PEAK_CHUNK_SIZE,
    boundary_chunk_size: int = _DEFAULT_BOUNDARY_CHUNK_SIZE,
    compressor: Optional[Any] = None,
    null_blobs: bool = True,
    overwrite: bool = False,
    batch_size: int = 5000,
    verify: bool = True,
) -> dict[str, Any]:
    """
    Migrate SQLite BLOB peak arrays into a chunked Zarr store.

    Reads every spectrum row that still carries BLOB arrays (``zarr_index``
    IS NULL), appends the arrays to a :class:`ZarrPeakArrayStore`, and
    updates each row with the ``zarr_ref`` UUID and its ``zarr_index`` in the
    flat Zarr arrays. After a successful, verified write the BLOB columns are
    NULLed (default) so SQLite retains only metadata plus the Zarr reference.

    The migration is:

    - **append-ordered**: rows are processed in ``id`` order so indices are
      stable and re-runs continue where they left off.
    - **verified**: each appended batch is read back from Zarr and compared
      bit-for-bit against the BLOB data before the row references are
      committed.
    - **idempotent**: rows that already reference the Zarr store are skipped;
      a fully migrated database reports ``"already_migrated"``.

    If a previous run was interrupted between a Zarr append and its SQL
    update, the orphaned Zarr tail is detected and truncated automatically.

    Parameters
    ----------
    db_path : str or Path
        Path to the SQLite database to migrate.
    zarr_path : str or Path or None, optional
        Path for the Zarr array store. Defaults to the database path with a
        ``.zarr`` suffix (e.g. ``library.db`` → ``library.zarr``).
    peak_chunk_size : int, optional
        Float64 elements per chunk in the Zarr peak arrays. Small chunks
        increase metadata overhead; large chunks increase decompression
        memory during parallel reads.
    boundary_chunk_size : int, optional
        Spectra per chunk in the Zarr boundaries array.
    compressor : optional
        Zarr compressor (defaults to Blosc+zstd, clevel=3).
    null_blobs : bool, optional
        If ``True`` (default), NULL out the ``mz_array`` / ``intensity_array``
        columns of migrated rows after verification.
    overwrite : bool, optional
        If ``True``, clear any existing ``zarr_ref`` / ``zarr_index`` values
        and rebuild the Zarr store from scratch. Only meaningful while the
        BLOB columns still hold the source data (i.e. before a previous run
        with ``null_blobs=True``); rows whose BLOBs were already NULLed
        cannot be re-migrated.
    batch_size : int, optional
        Number of rows migrated per Zarr append / SQL commit batch.
    verify : bool, optional
        If ``True`` (default), read every migrated batch back from Zarr and
        compare it bit-for-bit against the source BLOB arrays.

    Returns
    -------
    dict[str, Any]
        Migration summary with ``status`` (``"migrated"`` or
        ``"already_migrated"``), ``database``, ``zarr_path``, ``zarr_ref``,
        ``migrated_row_count``, and ``sample_checks``.

    Raises
    ------
    RuntimeError
        If the database uses the legacy ``peaks`` schema (run migration
        0001 first), if verification fails, or if the Zarr store does not
        match the rows that already reference it.

    Examples
    --------
    >>> summary = migrate_blobs_to_zarr("library.db")
    """
    database_path = Path(db_path)
    target_zarr_path = (
        Path(zarr_path) if zarr_path is not None else database_path.with_suffix(".zarr")
    )

    connection = _create_sqlite_connection(database_path)
    store: Optional[ZarrPeakArrayStore] = None

    try:
        if is_legacy_spectra_schema(connection):
            raise RuntimeError(
                "Legacy 'peaks' schema detected. Run "
                "'scripts/migrations/0001_peaks_to_arrays.py' before "
                "migrating BLOBs to Zarr."
            )

        _ensure_zarr_columns(connection)
        columns = set(get_spectra_table_columns(connection))
        if not {"mz_array", "intensity_array"}.issubset(columns):
            return {
                "status": "already_migrated",
                "database": str(database_path),
                "zarr_path": str(target_zarr_path),
                "zarr_ref": None,
                "migrated_row_count": 0,
                "message": "Database has no BLOB columns to migrate.",
            }

        cursor = connection.cursor()
        if overwrite:
            cursor.execute("UPDATE spectra SET zarr_ref = NULL, zarr_index = NULL")
            connection.commit()
            if target_zarr_path.is_dir():
                shutil.rmtree(target_zarr_path)

        store = ZarrPeakArrayStore(
            target_zarr_path,
            peak_chunk_size=peak_chunk_size,
            boundary_chunk_size=boundary_chunk_size,
            compressor=compressor,
        )
        zarr_ref = store.store_uuid

        # Consistency checks against rows that already reference Zarr.
        cursor.execute(
            "SELECT DISTINCT zarr_ref FROM spectra WHERE zarr_ref IS NOT NULL LIMIT 1"
        )
        existing_ref_row = cursor.fetchone()
        if existing_ref_row is not None and str(existing_ref_row[0]) != zarr_ref:
            raise RuntimeError(
                f"Zarr store identity mismatch: rows reference "
                f"'{existing_ref_row[0]}' but '{target_zarr_path}' reports "
                f"'{zarr_ref}'."
            )

        cursor.execute("SELECT COUNT(*) FROM spectra WHERE zarr_index IS NOT NULL")
        referenced_count = int(cursor.fetchone()[0])

        if store.n_spectra > referenced_count:
            # A previous run was interrupted after a Zarr append but before
            # its SQL update: trim the orphaned trailing arrays and continue.
            logger.warning(
                "Zarr store has %d spectra but only %d rows reference it; "
                "truncating %d orphaned arrays.",
                store.n_spectra,
                referenced_count,
                store.n_spectra - referenced_count,
            )
            store.truncate(referenced_count)
        elif store.n_spectra < referenced_count:
            raise RuntimeError(
                f"Zarr store '{target_zarr_path}' is missing referenced "
                f"spectra: {referenced_count} rows reference it but it holds "
                f"only {store.n_spectra}. Rebuild with overwrite=True."
            )

        cursor.execute(
            "SELECT id, mz_array, intensity_array FROM spectra "
            "WHERE zarr_index IS NULL "
            "AND mz_array IS NOT NULL AND intensity_array IS NOT NULL "
            "ORDER BY id"
        )
        rows = cursor.fetchall()
        if not rows:
            return {
                "status": "already_migrated",
                "database": str(database_path),
                "zarr_path": str(target_zarr_path),
                "zarr_ref": zarr_ref,
                "migrated_row_count": 0,
                "message": "All rows already reference the Zarr store.",
            }

        update_cursor = connection.cursor()
        migrated_count = 0
        total_peak_count = 0
        sample_checks: list[dict[str, Any]] = []

        for batch_start in range(0, len(rows), batch_size):
            batch = rows[batch_start : batch_start + batch_size]
            mz_list = [
                np.frombuffer(row["mz_array"], dtype=np.float64) for row in batch
            ]
            intensity_list = [
                np.frombuffer(row["intensity_array"], dtype=np.float64) for row in batch
            ]

            start_index = store.append_spectra(mz_list, intensity_list)

            if verify:
                read_mz, read_intensity = store.read_spectra(
                    list(range(start_index, start_index + len(batch)))
                )
                for offset, (mz_read, intensity_read) in enumerate(
                    zip(read_mz, read_intensity)
                ):
                    if not np.array_equal(mz_read, mz_list[offset]) or not (
                        np.array_equal(intensity_read, intensity_list[offset])
                    ):
                        raise RuntimeError(
                            "Zarr verification failed for row id="
                            f"{int(batch[offset]['id'])} at index "
                            f"{start_index + offset}."
                        )

            update_cursor.executemany(
                "UPDATE spectra SET zarr_ref = ?, zarr_index = ? WHERE id = ?",
                [
                    (zarr_ref, start_index + offset, int(row["id"]))
                    for offset, row in enumerate(batch)
                ],
            )
            connection.commit()

            migrated_count += len(batch)
            total_peak_count += sum(int(arr.size) for arr in mz_list)
            if len(sample_checks) < 3:
                first_mz = mz_list[0]
                first_intensity = intensity_list[0]
                sample_checks.append(
                    {
                        "row_id": int(batch[0]["id"]),
                        "zarr_index": start_index,
                        "peak_count": int(first_mz.size),
                        "first_mz": (float(first_mz[0]) if first_mz.size > 0 else None),
                        "first_intensity": (
                            float(first_intensity[0])
                            if first_intensity.size > 0
                            else None
                        ),
                    }
                )

        if null_blobs:
            update_cursor.execute(
                "UPDATE spectra SET mz_array = NULL, intensity_array = NULL "
                "WHERE zarr_index IS NOT NULL"
            )
            connection.commit()

        return {
            "status": "migrated",
            "database": str(database_path),
            "zarr_path": str(target_zarr_path),
            "zarr_ref": zarr_ref,
            "migrated_row_count": migrated_count,
            "total_peak_count": total_peak_count,
            "blobs_nulled": null_blobs,
            "sample_checks": sample_checks,
        }
    finally:
        if store is not None:
            store.close()
        connection.close()


class SpectralDatabase(SpectralStore):
    """
    Manage a local SQLite database for persistent storage of mass spectra.

    By default the database stores fragment arrays as ``float64`` BLOBs in the
    ``mz_array`` / ``intensity_array`` columns (BLOB mode). Passing
    ``zarr_path`` switches to hybrid mode: SQLite retains only metadata plus a
    ``zarr_ref`` / ``zarr_index`` reference pair, and the fragment arrays are
    persisted in a chunked, compressed Zarr store (:class:`ZarrPeakArrayStore`)
    that supports concurrent, lock-free reads for multiprocessing.

    Parameters
    ----------
    db_path : str or Path
        File system path to the SQLite database.
    allow_destructive_upgrade : bool, optional
        Legacy compatibility flag. If True and a legacy schema is detected,
        initialization raises a ``RuntimeError`` describing the required
        explicit migration path. This flag exists only to make destructive
        upgrade intent explicit and is not used to perform destructive changes.
    zarr_path : str or Path or None, optional
        Path to the Zarr array store used for ``mz_array`` / ``intensity_array``
        in hybrid mode. When ``None`` (default) the database uses BLOB mode.
    peak_chunk_size : int, optional
        Float64 elements per chunk in the Zarr peak arrays (hybrid mode only).
    boundary_chunk_size : int, optional
        Spectra per chunk in the Zarr boundaries array (hybrid mode only).
    compressor : optional
        Zarr compressor for the peak arrays (hybrid mode only).

    Returns
    -------
    None

    Examples
    --------
    >>> db = SpectralDatabase("library.db")
    >>> db = SpectralDatabase("library.db", zarr_path="library.zarr")
    """

    def __init__(
        self,
        db_path: Union[str, Path],
        allow_destructive_upgrade: bool = False,
        zarr_path: Union[str, Path, None] = None,
        peak_chunk_size: int = _DEFAULT_PEAK_CHUNK_SIZE,
        boundary_chunk_size: int = _DEFAULT_BOUNDARY_CHUNK_SIZE,
        compressor: Optional[Any] = None,
    ):
        # Let SpectralStore.__init__ set self.store_path and call
        # self._initialize() (no-op for SpectralDatabase — SQLite setup
        # happens explicitly below).
        super().__init__(Path(db_path))
        # Keep legacy alias for backward compatibility
        self.db_path = self.store_path
        self.conn: Optional[sqlite3.Connection] = None
        self.allow_destructive_upgrade = allow_destructive_upgrade
        self._zarr_path: Optional[Path] = (
            Path(zarr_path) if zarr_path is not None else None
        )
        self._peak_chunk_size = peak_chunk_size
        self._boundary_chunk_size = boundary_chunk_size
        self._compressor = compressor
        self._zarr_arrays: Optional[ZarrPeakArrayStore] = None
        self._connect()
        self._initialize_tables()
        if self._zarr_path is not None:
            self._attach_zarr_store()

    def _initialize(self) -> None:
        """No-op; SQLite setup is handled in __init__ via _connect/_initialize_tables."""

    def _connect(self) -> None:
        """
        Establish a connection to the SQLite database.

        Returns
        -------
        None

        Examples
        --------
        >>> db._connect()
        """
        self.conn = _create_sqlite_connection(self.db_path)

    def _require_transaction_owner(self, operation: str) -> sqlite3.Connection:
        """Return the connection only when this operation can own its transaction.

        Public database writes commit or roll back their own work. Because
        ``conn`` is exposed for inspection and compatibility, reject a caller's
        pending transaction before a write method can commit or roll it back.
        """
        if self.conn is None:
            raise ConnectionError("Database not connected.")
        if self.conn.in_transaction:
            raise RuntimeError(
                f"{operation} owns its SQLite transaction; commit or roll back "
                "the caller's active transaction before calling it."
            )
        return self.conn

    def _initialize_tables(self) -> None:
        """
        Create the current schema or reject legacy schemas safely.

        Returns
        -------
        None

        Raises
        ------
        ConnectionError
            If the database connection has not been established.
        LegacyDatabaseSchemaError
            If the legacy ``peaks`` schema is detected.

        Examples
        --------
        >>> db._initialize_tables()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")

        if is_legacy_spectra_schema(self.conn):
            raise LegacyDatabaseSchemaError(
                legacy_migration_error_message(self.db_path)
            )

        create_current_spectra_table(
            self.conn,
            include_peak_blobs=self._zarr_path is None,
        )
        if self._zarr_path is not None:
            _ensure_zarr_columns(self.conn)

        # Library-provenance schema (store_meta + library_builds): additive,
        # idempotent, and a no-op on warm opens (see _ensure_provenance_schema).
        _ensure_provenance_schema(self.conn)

    def _attach_zarr_store(self) -> None:
        """
        Open the hybrid-mode Zarr array store and validate its identity.

        Returns
        -------
        None

        Raises
        ------
        ConnectionError
            If the database connection has not been established.
        RuntimeError
            If rows reference a Zarr store whose UUID does not match the
            attached store.

        Examples
        --------
        >>> db._attach_zarr_store()
        """
        if not self.conn or self._zarr_path is None:
            raise ConnectionError("Database not connected or no Zarr path set.")

        self._zarr_arrays = ZarrPeakArrayStore(
            self._zarr_path,
            peak_chunk_size=self._peak_chunk_size,
            boundary_chunk_size=self._boundary_chunk_size,
            compressor=self._compressor,
        )

        # Validate that any referenced rows point at this exact store.
        cursor = self.conn.cursor()
        cursor.execute(
            "SELECT DISTINCT zarr_ref FROM spectra WHERE zarr_ref IS NOT NULL LIMIT 1"
        )
        row = cursor.fetchone()
        if row is not None:
            referenced_uuid = str(row[0])
            if referenced_uuid != self._zarr_arrays.store_uuid:
                actual_uuid = self._zarr_arrays.store_uuid
                self._zarr_arrays.close()
                self._zarr_arrays = None
                raise RuntimeError(
                    f"Zarr store identity mismatch: spectra rows reference "
                    f"'{referenced_uuid}' but '{self._zarr_path}' reports "
                    f"'{actual_uuid}'."
                )

        # Verify the array store actually covers every referenced index.
        cursor.execute(
            "SELECT MAX(zarr_index) FROM spectra WHERE zarr_index IS NOT NULL"
        )
        max_index_row = cursor.fetchone()
        if max_index_row is not None and max_index_row[0] is not None:
            if self._zarr_arrays.n_spectra <= int(max_index_row[0]):
                raise RuntimeError(
                    f"Zarr store '{self._zarr_path}' holds "
                    f"{self._zarr_arrays.n_spectra} spectra but rows reference "
                    f"indices up to {int(max_index_row[0])}. The array store "
                    f"is missing data; rebuild it with "
                    f"migrate_blobs_to_zarr(overwrite=True)."
                )

    @property
    def zarr_ref(self) -> Optional[str]:
        """Return the attached Zarr store UUID in hybrid mode, else ``None``."""
        if self._zarr_arrays is None:
            return None
        return self._zarr_arrays.store_uuid

    @property
    def zarr_path(self) -> Optional[Path]:
        """Return the attached Zarr store path in hybrid mode, else ``None``."""
        return self._zarr_path

    def add_spectra(
        self,
        spectra: Iterator[Spectrum],
        category: str = "default",
        batch_size: int = 5000,
    ) -> int:
        """Append spectra in an operation-owned SQLite transaction.

        Rows from earlier batches are executed but not yet committed, so an
        exception raised mid-stream (e.g. a bad spectrum) must roll them back
        rather than leave them for the next unrelated commit to persist.
        An already-active caller transaction is rejected before any write.
        This preserves the transaction-owning API while preventing this
        method from committing or rolling back caller work.

        In hybrid mode, the external Zarr peak arrays are appended before
        SQLite rows; a failed operation may leave unreferenced trailing arrays.
        The SQLite references still roll back and retry uses the next valid
        array index. This is logical database atomicity, not physical
        SQLite-plus-Zarr atomicity.
        """
        connection = self._require_transaction_owner("add_spectra()")
        try:
            count = self._add_spectra_in_transaction(spectra, category, batch_size)
            connection.commit()
            return count
        except Exception:
            if connection.in_transaction:
                connection.rollback()
            raise

    def _add_spectra_in_transaction(
        self,
        spectra: Iterator[Spectrum],
        category: str = "default",
        batch_size: int = 5000,
    ) -> int:
        """
        Add multiple spectra to the database using batch insertion.

        Existing record identifiers are preserved. When an incoming spectrum
        reuses an id already present in the store, the later record is given a
        unique derived id (see :meth:`disambiguate_record_ids`) so that record
        identity stays unambiguous after an append. The insert and that rewrite
        share one transaction: if either fails, the whole call rolls back and
        the store is left unchanged rather than holding partially-applied or
        ambiguous rows.

        Parameters
        ----------
        spectra : Iterator[Spectrum]
            Iterator yielding ``matchms.Spectrum`` objects to insert.
        category : str, optional
            Category label for inserted spectra.
        batch_size : int, optional
            Number of rows to accumulate before flushing a batch to SQLite.

        Returns
        -------
        int
            Number of successfully added spectra.

        Raises
        ------
        ConnectionError
            If the database connection is not active.

        Examples
        --------
        >>> count = db.add_spectra(iter([spectrum]), category="library")
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")

        if self._zarr_arrays is not None:
            return self._add_spectra_zarr(spectra, category, batch_size)

        count = 0
        batch: list[tuple[Any, ...]] = []
        batch_record_ids: set[str] = set()
        cursor = self.conn.cursor()

        insert_query = """
            INSERT INTO spectra (
                original_id, name, precursor_mz, charge, ionmode, adduct, category, metadata, mz_array, intensity_array, triage_flags
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """

        for spectrum in spectra:
            if spectrum is None:
                continue

            mz_array_raw = np.asarray(spectrum.peaks.mz, dtype=np.float64)
            intensity_array_raw = np.asarray(
                spectrum.peaks.intensities, dtype=np.float64
            )

            # Fast scan for Tyrosine immonium ion (136.076 Da)
            # Triage flags are now pre-calculated in processing.py and stored in metadata
            triage_flags = spectrum.get("triage_flags", {})
            triage_json = json.dumps(triage_flags)

            mz_blob, intensity_blob = _serialize_peak_arrays(
                mz_array_raw,
                intensity_array_raw,
            )
            metadata_json = _json_serialize_metadata(spectrum.metadata.copy())

            row = (
                spectrum.get("id"),
                spectrum.get("compound_name") or spectrum.get("name"),
                spectrum.get("precursor_mz"),
                spectrum.get("charge"),
                spectrum.get("ionmode"),
                spectrum.get("adduct"),
                category,
                metadata_json,
                mz_blob,
                intensity_blob,
                triage_json,
            )
            batch.append(row)
            record_id = spectrum.get("id")
            if _is_record_identity(record_id):
                batch_record_ids.add(str(record_id))
            count += 1

            if len(batch) >= batch_size:
                cursor.executemany(insert_query, batch)
                self._disambiguate_duplicate_record_ids(batch_record_ids)
                batch = []
                batch_record_ids = set()

        if batch:
            cursor.executemany(insert_query, batch)
            self._disambiguate_duplicate_record_ids(batch_record_ids)

        return count

    def _zarr_insert_columns(self) -> list[str]:
        """
        Return the column list used by hybrid-mode INSERT statements.

        Returns
        -------
        list[str]
            Preferred columns that actually exist in the ``spectra`` table.

        Examples
        --------
        >>> columns = db._zarr_insert_columns()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        available = set(get_spectra_table_columns(self.conn))
        preferred = [
            "original_id",
            "name",
            "precursor_mz",
            "charge",
            "ionmode",
            "adduct",
            "category",
            "metadata",
            "triage_flags",
            "zarr_ref",
            "zarr_index",
            "mz_array",
            "intensity_array",
        ]
        return [column for column in preferred if column in available]

    def _add_spectra_zarr(
        self,
        spectra: Iterator[Spectrum],
        category: str,
        batch_size: int,
    ) -> int:
        """
        Insert spectra in hybrid mode: Zarr arrays + metadata rows.

        Fragment arrays are appended to the Zarr store first and the returned
        indices are persisted in the ``zarr_index`` column, so SQLite rows only
        carry metadata plus the ``zarr_ref`` / ``zarr_index`` reference pair.

        If the iterator, SQLite insertion, ID disambiguation, or commit fails
        after a Zarr append, the caller rolls back SQLite while the external
        Zarr arrays remain as unreferenced trailing entries. Reopen and retry
        uses the next physical array index, so existing and retried SQLite
        references remain correct; the orphaned storage is not reclaimed
        automatically. This is logical SQLite atomicity only.

        Parameters
        ----------
        spectra : Iterator[Spectrum]
            Iterator yielding spectra to insert.
        category : str
            Category label for inserted spectra.
        batch_size : int
            Number of rows to accumulate before committing.

        Returns
        -------
        int
            Number of successfully added spectra.

        Examples
        --------
        >>> count = db._add_spectra_zarr(iter([spectrum]), "library", 5000)
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if self._zarr_arrays is None:
            raise RuntimeError("Zarr store is not attached (hybrid mode off).")

        columns = self._zarr_insert_columns()
        insert_query = (
            f"INSERT INTO spectra ({', '.join(columns)}) "
            f"VALUES ({', '.join(['?'] * len(columns))})"
        )
        zarr_ref = self._zarr_arrays.store_uuid

        count = 0
        pending_rows: list[dict[str, Any]] = []
        pending_mz: list[np.ndarray] = []
        pending_intensity: list[np.ndarray] = []
        cursor = self.conn.cursor()

        for spectrum in spectra:
            if spectrum is None:
                continue

            mz_array_raw = np.asarray(spectrum.peaks.mz, dtype=np.float64)
            intensity_array_raw = np.asarray(
                spectrum.peaks.intensities, dtype=np.float64
            )

            # Triage flags are pre-calculated in processing.py and stored in
            # metadata; mirror the BLOB path's storage convention.
            triage_flags = spectrum.get("triage_flags", {})
            triage_json = json.dumps(triage_flags)
            metadata_json = _json_serialize_metadata(spectrum.metadata.copy())

            pending_rows.append(
                {
                    "original_id": spectrum.get("id"),
                    "name": spectrum.get("compound_name") or spectrum.get("name"),
                    "precursor_mz": spectrum.get("precursor_mz"),
                    "charge": spectrum.get("charge"),
                    "ionmode": spectrum.get("ionmode"),
                    "adduct": spectrum.get("adduct"),
                    "category": category,
                    "metadata": metadata_json,
                    "triage_flags": triage_json,
                    "zarr_ref": zarr_ref,
                }
            )
            pending_mz.append(mz_array_raw)
            pending_intensity.append(intensity_array_raw)
            count += 1

            if len(pending_rows) >= batch_size:
                self._flush_zarr_batch(
                    cursor,
                    insert_query,
                    columns,
                    pending_rows,
                    pending_mz,
                    pending_intensity,
                )
                pending_rows = []
                pending_mz = []
                pending_intensity = []

        if pending_rows:
            self._flush_zarr_batch(
                cursor,
                insert_query,
                columns,
                pending_rows,
                pending_mz,
                pending_intensity,
            )

        return count

    def _flush_zarr_batch(
        self,
        cursor: sqlite3.Cursor,
        insert_query: str,
        columns: list[str],
        rows: list[dict[str, Any]],
        mz_arrays: list[np.ndarray],
        intensity_arrays: list[np.ndarray],
    ) -> None:
        """
        Append one batch of arrays to Zarr and persist the metadata rows.

        Parameters
        ----------
        cursor : sqlite3.Cursor
            Active SQLite cursor used for the batch INSERT.
        insert_query : str
            Parameterized INSERT statement with one placeholder per column.
        columns : list[str]
            Column list matching *insert_query*.
        rows : list[dict[str, Any]]
            Per-spectrum metadata dictionaries (already serialized).
        mz_arrays : list[np.ndarray]
            Float64 fragment m/z vectors.
        intensity_arrays : list[np.ndarray]
            Float64 fragment intensity vectors.

        Returns
        -------
        None

        Examples
        --------
        >>> db._flush_zarr_batch(cursor, query, columns, rows, mz, intensities)
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if self._zarr_arrays is None:
            raise RuntimeError("Zarr store is not attached (hybrid mode off).")

        start_index = self._zarr_arrays.append_spectra(mz_arrays, intensity_arrays)

        values: list[tuple[Any, ...]] = []
        for offset, row in enumerate(rows):
            row["zarr_index"] = start_index + offset
            values.append(tuple(row.get(column) for column in columns))

        cursor.executemany(insert_query, values)
        self._disambiguate_duplicate_record_ids(
            {
                str(row["original_id"])
                for row in rows
                if _is_record_identity(row["original_id"])
            }
        )

    def get_spectra(
        self,
        category: Optional[str] = None,
        name_pattern: Optional[str] = None,
    ) -> Iterator[Spectrum]:
        """
        Retrieve spectra from the database matching specific criteria.

        Parameters
        ----------
        category : str or None, optional
            Optional category filter.
        name_pattern : str or None, optional
            Optional SQL ``LIKE`` pattern for spectrum names.

        Yields
        ------
        Spectrum
            Reconstructed ``matchms.Spectrum`` objects.

        Raises
        ------
        ConnectionError
            If the database connection is not active.
        AmbiguousSpectrumIdError
            If the store contains duplicate non-empty record identifiers.

        Examples
        --------
        >>> spectra = list(db.get_spectra(category="library"))
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")

        duplicate = self.conn.execute(
            "SELECT original_id FROM spectra "
            "WHERE original_id IS NOT NULL AND original_id != '' "
            "GROUP BY original_id HAVING COUNT(*) > 1 LIMIT 1"
        ).fetchone()
        if duplicate is not None:
            raise AmbiguousSpectrumIdError(str(duplicate[0]))

        cursor = self.conn.cursor()
        query = "SELECT * FROM spectra"
        conditions: list[str] = []
        params: list[Any] = []

        if category:
            conditions.append("category = ?")
            params.append(category)

        if name_pattern:
            conditions.append("name LIKE ?")
            params.append(name_pattern)

        if conditions:
            query += " WHERE " + " AND ".join(conditions)

        cursor.execute(query, params)

        while True:
            row = cursor.fetchone()
            if row is None:
                break
            yield self._row_to_spectrum(row)

    def _row_to_spectrum(self, row: sqlite3.Row) -> Spectrum:
        """
        Convert a SQLite row into a ``matchms.Spectrum``.

        Rows that reference the Zarr store (``zarr_index`` is not NULL) are
        read from the attached :class:`ZarrPeakArrayStore`; rows that still
        carry BLOBs fall back to the BLOB read path (pre-migration rows).

        Parameters
        ----------
        row : sqlite3.Row
            Row fetched from the ``spectra`` table.

        Returns
        -------
        Spectrum
            Reconstructed spectrum object.

        Raises
        ------
        RuntimeError
            If the row is Zarr-referenced but no Zarr store is attached, or
            if the row has neither BLOBs nor a Zarr reference.

        Examples
        --------
        >>> spectrum = db._row_to_spectrum(row)
        """
        metadata = json.loads(row["metadata"])
        if "triage_flags" in row.keys() and row["triage_flags"]:
            triage = json.loads(row["triage_flags"])
            metadata.update(triage)

        if "zarr_index" in row.keys() and row["zarr_index"] is not None:
            if self._zarr_arrays is None:
                raise RuntimeError(
                    "This row stores its peak arrays in a Zarr store, but this "
                    "SpectralDatabase was opened without one. Reopen with "
                    "SpectralDatabase(db_path, zarr_path=<path to .zarr store>)."
                )
            mz_array, intensity_array = self._zarr_arrays.read_spectrum(
                int(row["zarr_index"])
            )
            spectrum = Spectrum(
                mz=mz_array, intensities=intensity_array, metadata=metadata
            )
            # Generic harmonization must not overwrite already normalized seconds.
            if "retention_time_source" in metadata:
                spectrum.set("retention_time", metadata.get("retention_time"))
            return spectrum

        mz_blob = row["mz_array"]
        intensity_blob = row["intensity_array"]
        if mz_blob is None or intensity_blob is None:
            raise RuntimeError(
                "Spectrum row has neither BLOB peak arrays nor a Zarr reference."
            )
        mz_array = np.frombuffer(mz_blob, dtype=np.float64).copy()
        intensity_array = np.frombuffer(intensity_blob, dtype=np.float64).copy()
        spectrum = Spectrum(mz=mz_array, intensities=intensity_array, metadata=metadata)
        # Preserve canonical time after matchms interprets retained source aliases.
        if "retention_time_source" in metadata:
            spectrum.set("retention_time", metadata.get("retention_time"))
        return spectrum

    def get_total_spectra_count(self) -> int:
        """
        Get the total number of spectra stored in the database.

        Returns
        -------
        int
            Total spectrum count.

        Raises
        ------
        ConnectionError
            If the database connection is not active.

        Examples
        --------
        >>> total = db.get_total_spectra_count()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        cursor = self.conn.cursor()
        cursor.execute("SELECT COUNT(*) FROM spectra")
        return int(cursor.fetchone()[0])

    def get_category_counts(self) -> dict[str, int]:
        """
        Get the number of spectra per category.

        Returns
        -------
        dict[str, int]
            Mapping of category name to count.

        Raises
        ------
        ConnectionError
            If the database connection is not active.

        Examples
        --------
        >>> counts = db.get_category_counts()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        cursor = self.conn.cursor()
        cursor.execute("SELECT category, COUNT(*) FROM spectra GROUP BY category")
        return {str(row[0]): int(row[1]) for row in cursor.fetchall()}

    def get_precursor_mz_range(self) -> tuple[float, float]:
        """
        Get the minimum and maximum precursor m/z values stored in the database.

        Returns
        -------
        tuple[float, float]
            Tuple of ``(min_mz, max_mz)``.

        Raises
        ------
        ConnectionError
            If the database connection is not active.

        Examples
        --------
        >>> mz_min, mz_max = db.get_precursor_mz_range()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        cursor = self.conn.cursor()
        cursor.execute("SELECT MIN(precursor_mz), MAX(precursor_mz) FROM spectra")
        row = cursor.fetchone()
        return (
            float(row[0]) if row[0] is not None else 0.0,
            float(row[1]) if row[1] is not None else 0.0,
        )

    # Metadata-field mapping shared by :meth:`metadata_query` and the
    # per-row reconstruction path.  Mirrors the Zarr backend's field set so
    # both backends expose the SAME metadata contract.
    _METADATA_FIELD_TO_COLUMN: dict[str, str] = {
        "id": "original_id",
        "name": "name",
        "precursor_mz": "precursor_mz",
        "charge": "charge",
        "ionmode": "ionmode",
        "adduct": "adduct",
        "category": "category",
        "extra_metadata": "metadata",
    }

    def metadata_query(
        self,
        fields: list[str],
        indices: Optional[np.ndarray] = None,
        category: Optional[str] = None,
    ) -> dict[str, np.ndarray]:
        """Batch-read metadata fields as flat numpy arrays.

        Implements the unified :class:`MassFlow.storage.SpectralStore`
        metadata-lookup contract: ``category`` filters the store in iteration
        order (``ORDER BY id``), then ``indices`` select positions from that
        result, preserving requested order and duplicates. Unknown fields
        raise ``ValueError`` even for an empty store, and empty results keep
        the field's canonical dtype (``float64`` precursor m/z, ``int64``
        charge, ``object`` strings).

        Parameters
        ----------
        fields : list of str
            Metadata field names to retrieve.
        indices : np.ndarray or None
            Positional spectrum indices (``int64``) after any category filter.
            ``None`` means all.
        category : str or None
            If provided, only return rows whose ``category`` matches.

        Returns
        -------
        dict[str, np.ndarray]
            Mapping of field name to a numpy array aligned by index.

        Raises
        ------
        ValueError
            If any requested field is not present in the store.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        available = sorted(self._METADATA_FIELD_TO_COLUMN)
        for field in fields:
            if field not in self._METADATA_FIELD_TO_COLUMN:
                raise ValueError(
                    f"Unknown metadata field: '{field}'. Available: {available}"
                )

        if self.get_total_spectra_count() == 0:
            return {
                field: np.array(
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

        columns = [self._METADATA_FIELD_TO_COLUMN[f] for f in fields]
        sql = "SELECT " + ", ".join(columns) + " FROM spectra"
        params: list[Any] = []
        if category is not None:
            sql += " WHERE category = ?"
            params.append(category)
        sql += " ORDER BY id"

        cursor = self.conn.cursor()
        cursor.execute(sql, params)
        rows = cursor.fetchall()

        result: dict[str, np.ndarray] = {}
        for position, field in enumerate(fields):
            values = [row[position] for row in rows]
            if field == "precursor_mz":
                result[field] = np.asarray(
                    [float(v) if v is not None else np.nan for v in values],
                    dtype=np.float64,
                )
            elif field == "charge":
                result[field] = np.asarray(
                    [int(v) if v is not None else 0 for v in values], dtype=np.int64
                )
            else:
                result[field] = np.asarray(
                    ["" if v is None else str(v) for v in values], dtype=object
                )

        if indices is not None:
            idx_arr = np.asarray(indices, dtype=np.int64)
            result = {f: arr[idx_arr] for f, arr in result.items()}
        return result

    def backend_provenance(self) -> dict[str, Any]:
        """Describe this backend's identity for run provenance.

        Returns
        -------
        dict
            ``{"backend": "sqlite" | "hybrid", "path": str,
            "spectrum_count": int}``.
        """
        backend = "hybrid" if self._zarr_path is not None else "sqlite"
        return {
            "backend": backend,
            "path": str(self.store_path),
            "spectrum_count": self.get_total_spectra_count(),
        }

    # ------------------------------------------------------------------
    # Library provenance: build history, store metadata, lineage queries
    # ------------------------------------------------------------------

    def get_schema_version(self) -> int:
        """Return the persisted provenance schema version (``PRAGMA
        user_version``); ``0`` marks a pre-provenance database."""
        if not self.conn:
            raise ConnectionError("Database not connected.")
        cursor = self.conn.cursor()
        cursor.execute("PRAGMA user_version")
        return int(cursor.fetchone()[0])

    def get_store_created_at(self) -> Optional[str]:
        """UTC timestamp of the first MassFlow open, or None when unknown."""
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if not has_table(self.conn, STORE_META_TABLE):
            return None
        cursor = self.conn.cursor()
        cursor.execute(
            f"SELECT value FROM {STORE_META_TABLE} WHERE key = ?",
            (STORE_META_CREATED_AT_KEY,),
        )
        row = cursor.fetchone()
        return str(row[0]) if row is not None else None

    def record_library_build(
        self,
        *,
        source_path: Optional[Union[str, Path]] = None,
        spectrum_count: int,
        category: str,
        storage_backend: str,
        processing_config: Optional[Union[dict[str, Any], str]] = None,
        similarity_config: Optional[Union[dict[str, Any], str]] = None,
        processing_fingerprint: Optional[str] = None,
        config_digest_sha256: Optional[str] = None,
        source_sha256: Optional[str] = None,
        massflow_version: Optional[str] = None,
        details: Optional[dict[str, Any]] = None,
    ) -> int:
        """Record one library build / merge event in the provenance history.

        This is the single write path behind ``library_builds`` rows: it
        stores the input file used (with a streaming SHA-256 when available),
        the effective processing and similarity (target-decoy) configuration
        JSON, the processing fingerprint, the effective-config digest, and an
        exact UTC timestamp. Plain ``add_spectra`` calls never create history
        rows, so scientific payload bytes are unaffected by provenance.

        Parameters
        ----------
        source_path : str or Path or None
            The input file this build ingested (None for e.g. merges, whose
            inputs are listed in ``details``).
        spectrum_count : int
            Number of spectra stored by this build.
        category : str
            Category label applied to the stored spectra.
        storage_backend : str
            Effective backend (``sqlite`` / ``hybrid`` / ``zarr``).
        processing_config : dict or str or None
            Processing configuration JSON (dict or serialized string).
        similarity_config : dict or str or None
            Similarity / target-decoy configuration JSON, when available.
        processing_fingerprint : str or None
            SHA-256 of the processing configuration (the library.py cache
            fingerprint).
        config_digest_sha256 : str or None
            SHA-256 of the effective MassFlow configuration that produced the
            build.
        source_sha256 : str or None
            Pre-computed content hash of the source file. When None and
            ``source_path`` exists, the hash is computed here (streaming).
        massflow_version : str or None
            MassFlow version that performed the build (defaults to the
            installed version).
        details : dict or None
            Free-form JSON extras (e.g. ``{"merged_sources": [...]}``).

        Returns
        -------
        int
            The new ``library_builds.id`` row identifier.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        _ensure_provenance_schema(self.conn)

        source = Path(source_path) if source_path is not None else None
        if source_sha256 is None and source is not None and source.is_file():
            source_sha256 = _stream_file_sha256(source)
        version = massflow_version or _installed_massflow_version()

        cursor = self.conn.cursor()
        cursor.execute(
            f"""
            INSERT INTO {LIBRARY_BUILDS_TABLE} (
                built_at, massflow_version, source_path, source_sha256,
                source_size, category, spectrum_count, storage_backend,
                processing_config, similarity_config, processing_fingerprint,
                config_digest_sha256, details
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                datetime.now(timezone.utc).isoformat(),
                version,
                str(source) if source is not None else None,
                source_sha256,
                source.stat().st_size
                if source is not None and source.is_file()
                else None,
                category,
                int(spectrum_count),
                storage_backend,
                _json_value(processing_config),
                _json_value(similarity_config),
                processing_fingerprint,
                config_digest_sha256,
                _json_value(details),
            ),
        )
        self.conn.commit()
        row_id = cursor.lastrowid
        if row_id is None:
            raise RuntimeError("Library build row was not assigned an id.")
        return int(row_id)

    def get_library_builds(self, limit: int = 20) -> list[dict[str, Any]]:
        """Return recorded build-history rows, newest first.

        Parameters
        ----------
        limit : int
            Maximum number of rows to return.

        Returns
        -------
        list of dict
            Each dict carries the ``library_builds`` columns with the JSON
            columns (``processing_config``, ``similarity_config``,
            ``details``) parsed back into objects.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if not has_table(self.conn, LIBRARY_BUILDS_TABLE):
            return []
        cursor = self.conn.cursor()
        cursor.execute(
            f"SELECT * FROM {LIBRARY_BUILDS_TABLE} ORDER BY id DESC LIMIT ?",
            (int(limit),),
        )
        rows = []
        for row in cursor.fetchall():
            parsed = {key: row[key] for key in row.keys()}
            parsed["processing_config"] = _parse_json_column(
                parsed.get("processing_config")
            )
            parsed["similarity_config"] = _parse_json_column(
                parsed.get("similarity_config")
            )
            parsed["details"] = _parse_json_column(parsed.get("details"))
            rows.append(parsed)
        return rows

    def get_latest_library_build(self) -> Optional[dict[str, Any]]:
        """Return the most recent build-history row, or None when the store
        has no recorded history (e.g. built before the provenance schema)."""
        builds = self.get_library_builds(limit=1)
        return builds[0] if builds else None

    def get_spectrum_by_id(self, spectrum_id: str) -> Optional[Spectrum]:
        """
        Retrieve a single spectrum by its unique identifier (``original_id``).

        Parameters
        ----------
        spectrum_id : str
            The ``original_id`` of the desired spectrum. An empty identifier is
            not a record identity and returns ``None`` rather than matching
            rows that carry no id.

        Returns
        -------
        Spectrum or None
            The matching spectrum, or ``None`` if not found.

        Raises
        ------
        AmbiguousSpectrumIdError
            If multiple stored spectra share ``spectrum_id``. Repair is
            explicit; this lookup never selects an arbitrary matching record.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if not _is_record_identity(spectrum_id):
            return None
        cursor = self.conn.cursor()
        cursor.execute(
            "SELECT * FROM spectra WHERE original_id = ? LIMIT 2",
            (spectrum_id,),
        )
        rows = cursor.fetchall()
        if not rows:
            return None
        if len(rows) > 1:
            raise AmbiguousSpectrumIdError(spectrum_id)
        return self._row_to_spectrum(rows[0])

    def _require_unique_record_id(self, spectrum_id: str) -> None:
        """Raise when a stored ID resolves to multiple metadata rows.

        Empty or missing identifiers are not record identities, so they cannot
        be ambiguous and are ignored here.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if not _is_record_identity(spectrum_id):
            return
        rows = self.conn.execute(
            "SELECT 1 FROM spectra WHERE original_id = ? LIMIT 2", (spectrum_id,)
        ).fetchall()
        if len(rows) > 1:
            raise AmbiguousSpectrumIdError(spectrum_id)

    def get_triage_profile(self, spectrum_id: str) -> Optional[TriageProfile]:
        """Retrieve the structured :class:`TriageProfile` for a spectrum.

        Parses the ``triage_flags`` JSON column directly from the database row
        without materialising a full ``matchms.Spectrum``. This is suitable for
        bulk pre-filtering or batch classification where peak arrays are not
        yet needed.

        Parameters
        ----------
        spectrum_id : str
            The ``original_id`` of the spectrum. An empty identifier is not a
            record identity and returns ``None``.

        Returns
        -------
        TriageProfile or None
            Populated profile, or ``None`` if the spectrum is not found.

        Raises
        ------
        AmbiguousSpectrumIdError
            If multiple records share ``spectrum_id``.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if not _is_record_identity(spectrum_id):
            return None
        cursor = self.conn.cursor()
        cursor.execute(
            "SELECT triage_flags FROM spectra WHERE original_id = ? LIMIT 2",
            (spectrum_id,),
        )
        rows = cursor.fetchall()
        if not rows:
            return None
        if len(rows) > 1:
            raise AmbiguousSpectrumIdError(spectrum_id)
        row = rows[0]

        raw = row["triage_flags"]
        if raw and isinstance(raw, str) and raw.strip():
            try:
                flags_dict = json.loads(raw)
            except (json.JSONDecodeError, TypeError):
                flags_dict = {}
        else:
            flags_dict = {}

        return TriageProfile(**flags_dict)

    def merge_from_sqlite(
        self,
        source_db_path: Path,
        category: str = "merged",
    ) -> int:
        """
        Fast-path merge: bulk INSERT from another SQLite database via ATTACH.

        Bypasses the row-by-row ``get_spectra()`` / ``add_spectra()`` iteration
        loop by using SQLite's ``ATTACH DATABASE`` to perform a single
        ``INSERT INTO ... SELECT FROM`` operation. This is orders of magnitude
        faster for merging multi-gigabyte ``.db`` files.

        The source ``id`` (auto-increment) column is intentionally excluded;
        the target database assigns fresh ``id`` values to avoid conflicts.
        Column mismatches between source and target are handled gracefully:
        missing columns in the source are filled with sensible defaults,
        and extra columns in the source are ignored.

        Parameters
        ----------
        source_db_path : Path
            File-system path to the source SQLite ``.db`` file.
        category : str, optional
            Category label applied to all imported spectra rows.

        Returns
        -------
        int
            Number of spectra rows inserted into the target database.

        Raises
        ------
        ConnectionError
            If the database connection is not active.
        sqlite3.Error
            If the source database cannot be attached or queried.

        Notes
        -----
        This method is only available for the SQLite backend. Cross-backend
        merges (e.g. Zarr → SQLite) should use the iterator-based
        ``get_spectra()`` / ``add_spectra()`` fallback path.
        The method owns its transaction and rejects an already-active
        transaction on the target connection before attaching the source.

        Examples
        --------
        >>> target = SpectralDatabase("merged.db")
        >>> count = target.merge_from_sqlite(Path("source.db"), category="merged")
        >>> target.close()
        """
        connection = self._require_transaction_owner("merge_from_sqlite()")

        if self._zarr_arrays is not None:
            raise RuntimeError(
                "merge_from_sqlite cannot be used when the target database "
                "stores peak arrays in a Zarr store. Use the iterator-based "
                "merge (get_spectra()/add_spectra()) instead."
            )

        source_abs = str(source_db_path.resolve())
        cursor = connection.cursor()

        # Determine columns present in the source (attached) database.
        cursor.execute(
            f"ATTACH DATABASE {quote_sqlite_string_literal(source_abs)} "
            "AS _merge_source"
        )

        inserted = 0
        try:
            cursor.execute("PRAGMA _merge_source.table_info(spectra)")
            source_cols = [str(row[1]) for row in cursor.fetchall()]

            # A source whose rows reference a Zarr store cannot be merged via
            # the bulk BLOB copy — fall back to the iterator-based merge.
            if "zarr_index" in source_cols:
                cursor.execute(
                    "SELECT COUNT(*) FROM _merge_source.spectra "
                    "WHERE zarr_index IS NOT NULL"
                )
                if int(cursor.fetchone()[0]) > 0:
                    raise RuntimeError(
                        "Source database stores peak arrays in a Zarr store; "
                        "use the iterator-based merge instead."
                    )

            target_cols = get_spectra_table_columns(connection)

            # Build the column list for the INSERT.
            # - Exclude 'id' (auto-increment; target assigns fresh values).
            # - Include all other target columns that also exist in the source.
            # - Replace 'category' with the literal value provided by the caller.
            # - COALESCE 'triage_flags' to '{}' when the source column is NULL.
            common_cols = [c for c in target_cols if c in source_cols and c != "id"]

            if not common_cols:
                return 0

            # Take the write lock before reading target IDs, so another
            # connection cannot insert a colliding record before the copy.
            cursor.execute("BEGIN IMMEDIATE")
            affected_record_ids: set[str] = set()
            if "original_id" in common_cols:
                cursor.execute(
                    "SELECT source.original_id "
                    "FROM _merge_source.spectra AS source "
                    "WHERE source.original_id IS NOT NULL "
                    "AND source.original_id != '' "
                    "GROUP BY source.original_id "
                    "HAVING COUNT(*) > 1 OR EXISTS ("
                    "SELECT 1 FROM spectra AS target "
                    "WHERE target.original_id = source.original_id)"
                )
                affected_record_ids = {str(row[0]) for row in cursor.fetchall()}

            select_parts: list[str] = []
            for col in common_cols:
                if col == "category":
                    # Use the caller-supplied category literal.
                    select_parts.append(quote_sqlite_string_literal(category))
                elif col == "triage_flags":
                    select_parts.append(
                        "COALESCE(_merge_source.spectra.triage_flags, '{}')"
                    )
                else:
                    select_parts.append(f"_merge_source.spectra.{col}")

            insert_cols = ", ".join(common_cols)
            select_expr = ", ".join(select_parts)

            query = (
                f"INSERT INTO spectra ({insert_cols}) "
                f"SELECT {select_expr} "
                f"FROM _merge_source.spectra"
            )

            cursor.execute(query)
            inserted = cursor.rowcount
            # Keep record identity unambiguous in the SAME transaction as the
            # bulk copy. A source record whose ``original_id`` repeats an id
            # already present in the target would otherwise shadow it
            # (``get_spectrum_by_id`` returns the first row silently, and
            # annotation ``reference_id`` values collide). Running this before
            # the commit means a disambiguation failure rolls the whole merge
            # back instead of persisting ambiguous identities in a store the
            # caller was told failed. This mirrors the raw-ingestion policy in
            # ``io._assign_library_record_ids``: the first occurrence is
            # preserved and every later duplicate is rewritten to a unique id.
            self._disambiguate_duplicate_record_ids(affected_record_ids)
            connection.commit()
        except Exception:
            # A failed merge must leave no partially-applied rows behind.
            if connection.in_transaction:
                connection.rollback()
            raise
        finally:
            # Always detach, even if an error occurred during the merge.
            try:
                cursor.execute("DETACH DATABASE _merge_source")
            except sqlite3.Error:
                pass

        return inserted

    def disambiguate_record_ids(self) -> int:
        """Rewrite duplicate record identifiers so they are unambiguous.

        A store built from a single source keeps unique ``original_id`` values
        (see :func:`MassFlow.io._assign_library_record_ids`), but merging or
        appending stores can reintroduce duplicates when two sources use the
        same explicit record id. A duplicate id makes record identity
        ambiguous: :meth:`get_spectrum_by_id` silently returns the first row,
        and annotation results can carry the same ``reference_id`` for two
        different spectra.

        This applies the same policy as raw ingestion -- the first occurrence
        of an id (lowest ``id``, i.e. earliest inserted) is preserved and each
        later duplicate is rewritten to a unique derived id of the form
        ``<original>#massflow-merge:<row_id>``. Both the ``original_id`` column
        and the JSON metadata ``id`` are updated together so that every read
        path (:meth:`get_spectrum_by_id`, :meth:`get_spectra` and the
        annotation ``reference_id``) resolves to the same unique record. Rows
        with a missing or empty id are left untouched.

        Repair is explicit and transaction-owning: opening a store never
        invokes it automatically. It rejects an already-active caller
        transaction and rolls back all repair updates if any metadata rewrite
        fails. When the provenance key is absent, the pre-rewrite stored ID is
        copied into ``massflow_original_id`` as the earliest available
        identifier, not as an independently verified source-file ID. An
        explicitly null provenance value remains null.

        Returns
        -------
        int
            Number of rows whose identifier was rewritten.

        Examples
        --------
        >>> db.disambiguate_record_ids()
        0
        """
        connection = self._require_transaction_owner("disambiguate_record_ids()")
        try:
            rewritten = self._disambiguate_duplicate_record_ids()
            connection.commit()
            return rewritten
        except Exception:
            if connection.in_transaction:
                connection.rollback()
            raise

    def _disambiguate_duplicate_record_ids(
        self, affected_record_ids: Optional[set[str]] = None
    ) -> int:
        """Rewrite duplicate ids inside the caller-owned write transaction.

        This helper never commits or rolls back. Its public caller owns the
        transaction. Append and merge pass only IDs introduced by that write;
        explicit legacy repair passes ``None`` and checks the whole store.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")

        # Only :class:`SpectralDatabase` owns the SQLite ``spectra`` table.
        # The hybrid (Zarr) backend keeps the same metadata table, so this
        # covers BLOB and hybrid stores alike.
        cursor = self.conn.cursor()
        if affected_record_ids is None:
            duplicate_ids = [
                str(row[0])
                for row in cursor.execute(
                    "SELECT original_id FROM spectra "
                    "WHERE original_id IS NOT NULL AND original_id != '' "
                    "GROUP BY original_id HAVING COUNT(*) > 1"
                ).fetchall()
            ]
        else:
            duplicate_id_set: set[str] = set()
            identifiers = sorted(
                identifier for identifier in affected_record_ids if identifier
            )
            # Keep below SQLite's parameter limit while using the
            # non-unique original_id index for targeted append/merge checks.
            for start in range(0, len(identifiers), 500):
                chunk = identifiers[start : start + 500]
                placeholders = ",".join("?" for _ in chunk)
                duplicate_id_set.update(
                    str(row[0])
                    for row in cursor.execute(
                        "SELECT original_id FROM spectra "
                        f"WHERE original_id IN ({placeholders}) "
                        "GROUP BY original_id HAVING COUNT(*) > 1",
                        chunk,
                    ).fetchall()
                )
            duplicate_ids = sorted(duplicate_id_set)
        if not duplicate_ids:
            return 0

        rewritten = 0
        for duplicate_id in duplicate_ids:
            rows = cursor.execute(
                "SELECT id, metadata FROM spectra WHERE original_id = ? ORDER BY id",
                (duplicate_id,),
            ).fetchall()
            # Keep the earliest-inserted row; disambiguate the rest.
            for row_id, metadata_json in rows[1:]:
                new_id = f"{duplicate_id}#massflow-merge:{int(row_id)}"
                while cursor.execute(
                    "SELECT 1 FROM spectra WHERE original_id = ? LIMIT 1", (new_id,)
                ).fetchone():
                    new_id += "'"
                try:
                    metadata = json.loads(metadata_json) if metadata_json else {}
                except (TypeError, ValueError) as error:
                    raise ValueError(
                        f"Cannot preserve record identity for row {row_id}: "
                        "metadata is not valid JSON."
                    ) from error
                if not isinstance(metadata, dict):
                    raise ValueError(
                        f"Cannot preserve record identity for row {row_id}: "
                        "metadata is not a JSON object."
                    )
                # Current raw ingestion records the source ID explicitly. For
                # older/direct stores without that provenance key, preserve
                # the prior stored ID as the earliest available identifier;
                # this does not assert that it is independently verified as a
                # source-file ID. An explicit null remains explicit.
                if "massflow_original_id" not in metadata:
                    metadata["massflow_original_id"] = duplicate_id
                metadata["id"] = new_id
                cursor.execute(
                    "UPDATE spectra SET original_id = ?, metadata = ? WHERE id = ?",
                    (new_id, _json_serialize_metadata(metadata), int(row_id)),
                )
                rewritten += 1
        if rewritten:
            logger.warning(
                "Disambiguated %d duplicate record identifier(s) across %d "
                "colliding id(s) so merged record identity stays unique.",
                rewritten,
                len(duplicate_ids),
            )
        return rewritten

    def batch_get_arrays(
        self,
        spectrum_ids: Optional[list[str]] = None,
    ) -> tuple[list[np.ndarray], list[np.ndarray]]:
        """
        Retrieve m/z and intensity arrays in batch.

        For the SQLite BLOB backend this iterates over all (or the requested)
        spectra and deserialises each BLOB. The Zarr backend is significantly
        faster for this operation due to zero-copy chunk reads.

        Parameters
        ----------
        spectrum_ids : list of str or None
            Specific spectrum IDs to retrieve. If ``None``, all spectra are
            returned in deterministic store order (``ORDER BY id``). When
            provided, results follow the requested order, repeated IDs return
            repeated arrays, and unknown or empty IDs are skipped. Empty or
            missing identifiers are not record identities and are dropped from
            the request.

        Returns
        -------
        tuple[list[np.ndarray], list[np.ndarray]]
            Aligned lists of ``float64`` m/z and intensity arrays.
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")

        requested_ids: Optional[list[str]] = None
        if spectrum_ids is not None:
            requested_ids = [
                spectrum_id
                for spectrum_id in spectrum_ids
                if _is_record_identity(spectrum_id)
            ]
            if not requested_ids:
                return [], []
            for spectrum_id in set(requested_ids):
                self._require_unique_record_id(spectrum_id)

        if self._zarr_arrays is not None:
            return self._batch_get_arrays_zarr(requested_ids)

        mz_arrays: list[np.ndarray] = []
        intensity_arrays: list[np.ndarray] = []

        cursor = self.conn.cursor()
        if requested_ids is not None:
            unique_ids = list(dict.fromkeys(requested_ids))
            placeholders = ",".join(["?"] * len(unique_ids))
            cursor.execute(
                f"SELECT original_id, mz_array, intensity_array FROM spectra "
                f"WHERE original_id IN ({placeholders}) ORDER BY id",
                unique_ids,
            )
            rows_by_id = {str(row["original_id"]): row for row in cursor.fetchall()}
            ordered_rows = [
                rows_by_id[str(spectrum_id)]
                for spectrum_id in requested_ids
                if str(spectrum_id) in rows_by_id
            ]
        else:
            cursor.execute("SELECT mz_array, intensity_array FROM spectra ORDER BY id")
            ordered_rows = cursor.fetchall()

        for row in ordered_rows:
            mz_arrays.append(np.frombuffer(row["mz_array"], dtype=np.float64).copy())
            intensity_arrays.append(
                np.frombuffer(row["intensity_array"], dtype=np.float64).copy()
            )

        return mz_arrays, intensity_arrays

    def _batch_get_arrays_zarr(
        self,
        spectrum_ids: Optional[list[str]] = None,
    ) -> tuple[list[np.ndarray], list[np.ndarray]]:
        """
        Batch-read peak arrays in hybrid mode.

        Zarr-referenced rows are read in one bulk call against the array
        store; any remaining pre-migration BLOB rows are deserialized
        individually. With ``spectrum_ids=None`` the returned lists follow the
        database row order (``ORDER BY id``); requested IDs follow caller
        order, repeated IDs repeat their arrays, and unknown IDs are skipped.

        Parameters
        ----------
        spectrum_ids : list of str or None
            Specific spectrum IDs to retrieve. If ``None``, all spectra are
            returned.

        Returns
        -------
        tuple[list[np.ndarray], list[np.ndarray]]
            Aligned lists of ``float64`` m/z and intensity arrays.

        Examples
        --------
        >>> mz_arrays, intensity_arrays = db._batch_get_arrays_zarr()
        """
        if not self.conn:
            raise ConnectionError("Database not connected.")
        if self._zarr_arrays is None:
            raise RuntimeError("Zarr store is not attached (hybrid mode off).")

        cursor = self.conn.cursor()
        if spectrum_ids is not None:
            placeholders = ",".join(["?"] * len(spectrum_ids))
            cursor.execute(
                f"SELECT * FROM spectra WHERE original_id IN ({placeholders}) "
                "ORDER BY id",
                spectrum_ids,
            )
            rows_by_id: dict[str, sqlite3.Row] = {
                str(row["original_id"]): row for row in cursor.fetchall()
            }
            # Preserve the requested order and skip unknown ids, matching
            # ZarrSpectralStore.batch_get_arrays semantics.
            ordered_rows = [
                rows_by_id[str(spectrum_id)]
                for spectrum_id in spectrum_ids
                if str(spectrum_id) in rows_by_id
            ]
        else:
            cursor.execute("SELECT * FROM spectra ORDER BY id")
            ordered_rows = cursor.fetchall()

        # Collect row order and classify each row as Zarr- or BLOB-backed.
        order: list[tuple[Any, ...]] = []
        zarr_indices: list[int] = []
        for row in ordered_rows:
            zarr_index = row["zarr_index"] if "zarr_index" in row.keys() else None
            if zarr_index is not None:
                order.append(("zarr", int(zarr_index)))
                zarr_indices.append(int(zarr_index))
                continue

            mz_blob = row["mz_array"] if "mz_array" in row.keys() else None
            intensity_blob = (
                row["intensity_array"] if "intensity_array" in row.keys() else None
            )
            if mz_blob is None or intensity_blob is None:
                raise RuntimeError(
                    "Spectrum row has neither BLOB peak arrays nor a Zarr reference."
                )
            order.append(("blob", mz_blob, intensity_blob))

        zarr_lookup: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        if zarr_indices:
            zarr_mz, zarr_intensity = self._zarr_arrays.read_spectra(zarr_indices)
            zarr_lookup = {
                index: (mz_arr, intensity_arr)
                for index, mz_arr, intensity_arr in zip(
                    zarr_indices, zarr_mz, zarr_intensity
                )
            }

        mz_arrays: list[np.ndarray] = []
        intensity_arrays: list[np.ndarray] = []
        for entry in order:
            if entry[0] == "zarr":
                zarr_mz_arr, zarr_intensity_arr = zarr_lookup[int(entry[1])]
            else:
                zarr_mz_arr = np.frombuffer(entry[1], dtype=np.float64).copy()
                zarr_intensity_arr = np.frombuffer(entry[2], dtype=np.float64).copy()
            mz_arrays.append(zarr_mz_arr)
            intensity_arrays.append(zarr_intensity_arr)

        return mz_arrays, intensity_arrays

    def close(self) -> None:
        """
        Close the database connection and any attached Zarr store.

        Returns
        -------
        None

        Examples
        --------
        >>> db.close()
        """
        if self._zarr_arrays is not None:
            self._zarr_arrays.close()
            self._zarr_arrays = None
        if self.conn:
            self.conn.close()
            self.conn = None


__all__ = [
    "CURRENT_SPECTRA_COLUMNS",
    "LEGACY_PEAKS_COLUMN",
    "LIBRARY_BUILDS_TABLE",
    "PROVENANCE_SCHEMA_VERSION",
    "STORE_META_TABLE",
    "LegacyDatabaseSchemaError",
    "SpectralDatabase",
    "create_current_spectra_table",
    "create_legacy_backup_table",
    "create_migrated_spectra_table",
    "get_spectra_table_columns",
    "has_table",
    "is_current_spectra_schema",
    "is_legacy_spectra_schema",
    "legacy_migration_error_message",
    "migrate_legacy_peaks_database",
    "migrate_legacy_peaks_to_arrays",
    "record_library_build_provenance",
]
