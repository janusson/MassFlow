"""
Abstract storage interface and factory for MassFlow spectral data persistence.

This module defines the formal :class:`SpectralStore` contract that all storage
backends must implement, alongside a factory function that resolves a backend
identifier (``"sqlite"`` or ``"zarr"``) to a concrete store instance.

Storage backends implement:
- Writing spectra (with optional batch insertion).
- Retrieving spectra as ``matchms.Spectrum`` iterators.
- Single-spectrum lookup by identifier.
- High-throughput batch array retrieval for similarity matrix construction.
- Aggregate metadata queries (total counts, category breakdowns, m/z ranges).

The default backend for v0.1 workflows is ``"sqlite"``, which uses the existing
``SpectralDatabase`` class. The ``"zarr"`` backend is opt-in via configuration
and is intended for horizontal-scaling and cloud-native distributed search
scenarios.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Iterator, Optional

import numpy as np
from matchms import Spectrum


class SpectralStore(ABC):
    """
    Single backend interface for spectral data persistence and retrieval.

    This is the ONE interface every MassFlow storage backend (SQLite BLOB,
    Zarr, hybrid, and the raw-file adapter in :mod:`MassFlow.library`)
    implements, and the only interface the annotation layer, the CLI
    database commands, and the streaming server consume.  The annotation
    layer never cares whether the underlying library is SQLite or Zarr.

    The interface supports everything the annotation engine requires:

    * metadata lookup (:meth:`metadata_query`, :meth:`get_spectrum_by_id`)
    * precursor-range filtering (:meth:`get_precursor_mz_range`, plus
      ``precursor_mz`` in :meth:`metadata_query`)
    * sequential spectrum iteration (:meth:`get_spectra` /
      :meth:`iter_spectra`)
    * batched spectrum access (:meth:`batch_get_arrays`,
      :meth:`iter_processed_chunks`)
    * spectrum count (:meth:`get_total_spectra_count` /
      :meth:`spectrum_count`)
    * backend provenance (:meth:`backend_provenance`)

    Parameters
    ----------
    store_path : Path
        File-system path to the underlying store (a ``.db`` file for SQLite, a
        directory for Zarr groups, etc.).

    Notes
    -----
    Implementations are responsible for their own resource lifecycle (open /
    close), schema migrations, and thread-safety guarantees. The contract
    does **not** prescribe transactional semantics—callers must not assume
    that writes within a single ``add_spectra`` call are atomic across all
    backends.
    """

    def __init__(self, store_path: Path) -> None:
        self.store_path = store_path
        self._initialize()

    @abstractmethod
    def _initialize(self) -> None:
        """
        Create or open the underlying storage structures.

        Called once during ``__init__``. Implementations should handle both
        first-time creation and re-opening of an existing store.
        """
        ...

    @abstractmethod
    def add_spectra(
        self,
        spectra: Iterator[Spectrum],
        category: str = "default",
        batch_size: int = 5000,
    ) -> int:
        """
        Persist a stream of spectra into the store.

        Parameters
        ----------
        spectra : Iterator[Spectrum]
            An iterator (potentially streaming/lazy) of ``matchms.Spectrum``
            objects to insert.
        category : str
            A category label to tag all inserted spectra (e.g. ``"library"``,
            ``"merged"``).
        batch_size : int
            Hint for internal batching / commit granularity. Implementations
            may use this to bound memory usage during large inserts.

        Returns
        -------
        int
            The number of spectra successfully persisted.
        """
        ...

    @abstractmethod
    def get_spectra(
        self,
        category: Optional[str] = None,
        name_pattern: Optional[str] = None,
    ) -> Iterator[Spectrum]:
        """
        Stream spectra from the store, optionally filtered.

        Parameters
        ----------
        category : str or None
            If provided, only return spectra whose ``category`` matches.
        name_pattern : str or None
            If provided, only return spectra whose compound name matches the
            SQL ``LIKE``-style pattern.

        Yields
        ------
        Spectrum
            Reconstructed ``matchms.Spectrum`` objects.
        """
        ...

    @abstractmethod
    def get_spectrum_by_id(self, spectrum_id: str) -> Optional[Spectrum]:
        """
        Retrieve a single spectrum by its unique identifier.

        Parameters
        ----------
        spectrum_id : str
            The ``original_id`` or ``id`` of the desired spectrum.

        Returns
        -------
        Spectrum or None
            The spectrum if found, otherwise ``None``.
        """
        ...

    @abstractmethod
    def batch_get_arrays(
        self,
        spectrum_ids: Optional[list[str]] = None,
    ) -> tuple[list[np.ndarray], list[np.ndarray]]:
        """
        Retrieve m/z and intensity arrays in batch for matrix operations.

        This method is designed for high-throughput similarity engines that
        need fast, parallel reads of spectral arrays without reconstructing
        full ``matchms.Spectrum`` objects.

        Parameters
        ----------
        spectrum_ids : list of str or None
            Specific spectrum IDs to retrieve. If ``None``, all spectra in the
            store are returned in deterministic store order. When provided,
            results follow the requested order, repeated IDs return repeated
            arrays, and unknown or empty IDs are skipped. Duplicate stored
            record identities raise ``AmbiguousSpectrumIdError`` on SQLite
            stores rather than selecting an arbitrary row.

        Returns
        -------
        tuple[list[np.ndarray], list[np.ndarray]]
            A 2-tuple of ``(mz_arrays, intensity_arrays)``. Each list element
            is a ``float64`` numpy array for one spectrum. The two lists are
            aligned by index.
        """
        ...

    @abstractmethod
    def get_total_spectra_count(self) -> int:
        """
        Return the total number of spectra stored.

        Returns
        -------
        int
            Spectrum count.
        """
        ...

    def spectrum_count(self) -> int:
        """Alias for :meth:`get_total_spectra_count` (annotation-path naming)."""
        return self.get_total_spectra_count()

    def iter_spectra(self) -> Iterator[Spectrum]:
        """Yield every spectrum in the store, unfiltered.

        Sequential iteration for the annotation engine's lazy chunking
        (see :meth:`iter_processed_chunks`).  Spectra are yielded as stored
        (already processed for MassFlow-built stores).
        """
        yield from self.get_spectra()

    def iter_processed_chunks(
        self, chunk_size: int = 10000
    ) -> Iterator[list[Spectrum]]:
        """Yield processed spectra in bounded chunks.

        The annotation engine chunks the stream internally so per-worker
        memory is bounded by ``chunk_size`` spectra, never the library size.
        """
        chunk: list[Spectrum] = []
        for spectrum in self.get_spectra():
            chunk.append(spectrum)
            if len(chunk) >= chunk_size:
                yield chunk
                chunk = []
        if chunk:
            yield chunk

    @abstractmethod
    def metadata_query(
        self,
        fields: list[str],
        indices: Optional[np.ndarray] = None,
        category: Optional[str] = None,
    ) -> dict[str, np.ndarray]:
        """Batch-read metadata fields as flat numpy arrays.

        This is the primary metadata-lookup primitive: the annotation
        engine can obtain ``precursor_mz`` (precursor-range filtering),
        ``id``, ``name``, ``charge``, ``category`` etc. for a batch of
        spectra without reconstructing ``matchms.Spectrum`` objects.

        Parameters
        ----------
        fields : list of str
            Metadata field names to retrieve.
        indices : np.ndarray or None
            Positional spectrum indices to query (``int64``) after any
            ``category`` filter. ``None`` means all remaining spectra.
            Requested order and duplicates are preserved; negative indices
            follow normal Python/NumPy positional indexing.
        category : str or None
            If provided, filter the store in iteration order before applying
            positional ``indices``.

        Returns
        -------
        dict[str, np.ndarray]
            Mapping of field name to a numpy array aligned by the selected
            positions. Dtypes are canonical across backends: ``precursor_mz``
            is ``float64``, ``charge`` is ``int64``, and string/metadata
            fields are ``object`` arrays. Empty results keep the same dtypes.

        Raises
        ------
        ValueError
            If any requested field is not present in the store. Field
            validation also runs for an empty store.
        """
        ...

    @abstractmethod
    def backend_provenance(self) -> dict[str, Any]:
        """Describe the backend that physically stores this library.

        Returns
        -------
        dict
            ``{"backend": "sqlite" | "zarr" | "hybrid" | ...,
            "path": str, "spectrum_count": int}`` — the unambiguous
            backend identity recorded in run provenance.
        """
        ...

    @abstractmethod
    def get_category_counts(self) -> dict[str, int]:
        """
        Return the number of spectra per category label.

        Returns
        -------
        dict[str, int]
            Mapping of category name to count.
        """
        ...

    @abstractmethod
    def get_precursor_mz_range(self) -> tuple[float, float]:
        """
        Return the minimum and maximum precursor m/z values in the store.

        Returns
        -------
        tuple[float, float]
            ``(min_mz, max_mz)``. Returns ``(0.0, 0.0)`` when the store is
            empty.
        """
        ...

    @abstractmethod
    def close(self) -> None:
        """
        Release any resources held by the store (file handles, connections).

        After calling ``close()`` the instance must not be used.
        """
        ...


def create_spectral_store(
    store_path: Path | str,
    backend: str = "sqlite",
    **kwargs: Any,
) -> SpectralStore:
    """
    Factory that instantiates a :class:`SpectralStore` for the given backend.

    Parameters
    ----------
    store_path : Path or str
        File-system path for the store.
    backend : str
        Backend identifier. Supported values:
        - ``"sqlite"`` — SQLite BLOB-backed store (default, v0.1 stable).
        - ``"zarr"`` — Zarr/Blosc-backed store (cloud-optimized).
        - ``"hybrid"`` — SQLite metadata + Zarr peak arrays; the SQLite
          database retains metadata and a ``zarr_ref``/``zarr_index``
          reference pair while arrays live in a ``<stem>.zarr`` store.
    **kwargs
        Additional keyword arguments forwarded to the store constructor.

    Returns
    -------
    SpectralStore
        A concrete store instance.

    Raises
    ------
    ValueError
        If ``backend`` is not one of the supported identifiers.

    Examples
    --------
    >>> store = create_spectral_store("library.db", backend="sqlite")
    >>> store = create_spectral_store("library.zarr", backend="zarr")
    >>> store = create_spectral_store("library.db", backend="hybrid")
    """
    backend = backend.lower()

    if backend == "sqlite":
        from MassFlow.database import SpectralDatabase

        allow_upgrade = kwargs.pop("allow_destructive_upgrade", False)
        return SpectralDatabase(
            Path(store_path), allow_destructive_upgrade=allow_upgrade
        )

    if backend in ("hybrid", "sqlite-zarr"):
        from MassFlow.database import SpectralDatabase

        zarr_path = kwargs.pop("zarr_path", None)
        if zarr_path is None:
            zarr_path = Path(str(store_path)).with_suffix(".zarr")
        allow_upgrade = kwargs.pop("allow_destructive_upgrade", False)
        return SpectralDatabase(
            Path(store_path),
            allow_destructive_upgrade=allow_upgrade,
            zarr_path=zarr_path,
            **kwargs,
        )

    if backend == "zarr":
        from MassFlow.zarr_store import ZarrSpectralStore

        return ZarrSpectralStore(Path(store_path), **kwargs)

    raise ValueError(
        f"Unsupported storage backend: '{backend}'. "
        f"Supported backends: 'sqlite', 'zarr', 'hybrid'."
    )


__all__ = [
    "SpectralStore",
    "create_spectral_store",
]
