"""
Tests for the worker-owned library backend architecture (MassFlow.library).

Covers the memory-model contract:

* raw libraries are normalized into a worker-openable store exactly once;
* the store round-trips spectra byte-for-byte (float64 peaks + full metadata),
  which is what makes worker results identical to in-memory results;
* the cached store is invalidated when the source or the processing pipeline
  changes; a rebuild publishes a new immutable generation and leaves the one an
  active run opened untouched;
* the compact LibrarySpec is the only object that crosses the process
  boundary;
* results reproduce the pre-refactor golden outputs captured from the previous
  in-memory design (tests/data/golden_multiprocessing), compared row-for-row
  with a tight float tolerance (byte equality is not portable across platforms).
"""

import csv
import hashlib
import math
from pathlib import Path
from typing import Iterator, Literal

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.library import (
    LibrarySourceChangedError,
    LibrarySpec,
    RawFileLibraryStore,
    open_library,
    prepare_library,
)
from MassFlow.storage import SpectralStore

GOLDEN_DIR = Path(__file__).parent / "data" / "golden_multiprocessing"


def _as_float(value: str | None) -> float | None:
    """Return *value* as a float, or ``None`` when it is not numeric."""
    if value is None or value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def assert_csv_rows_equivalent(actual_path: Path, expected_path: Path) -> None:
    """Compare two result CSVs row-for-row, tolerating float round-off.

    Byte-for-byte equality is not portable: scores are exported at full float64
    precision, and the low-order bits differ between platforms (macOS
    Accelerate vs Linux OpenBLAS, FMA contraction, ...), so identical
    scientific results can serialize to different bytes. Categorical and integer
    columns are compared exactly; numeric columns are compared with a tight
    tolerance (still orders of magnitude below any real scoring change).
    """
    with open(actual_path, newline="") as handle:
        actual_reader = csv.DictReader(handle)
        actual_fieldnames = actual_reader.fieldnames
        actual_rows = list(actual_reader)
    with open(expected_path, newline="") as handle:
        expected_reader = csv.DictReader(handle)
        expected_fieldnames = expected_reader.fieldnames
        expected_rows = list(expected_reader)

    additive_columns = {
        "query_source_id",
        "query_source_index",
        "query_metadata",
        "query_retention_time_seconds",
        "query_retention_time_unit",
        "query_retention_time_source",
        "reference_metadata",
        "confidence_state",
        "confidence_q_value",
        "confidence_method",
        "confidence_scope",
        "confidence_limitations",
        "search_domain",
        "similarity_algorithm",
        "peak_assignments",
    }
    assert additive_columns.issubset(set(actual_fieldnames or []))
    legacy_fieldnames = [
        name for name in (actual_fieldnames or []) if name not in additive_columns
    ]
    assert legacy_fieldnames == expected_fieldnames, (
        f"Result CSV columns changed: {actual_fieldnames} != {expected_fieldnames}"
    )
    assert len(actual_rows) == len(expected_rows), (
        f"{len(actual_rows)} rows exported, {len(expected_rows)} expected"
    )

    for index, (actual, expected) in enumerate(zip(actual_rows, expected_rows)):
        assert actual["query_retention_time_seconds"] == actual["query_retention_time"]
        assert actual["query_retention_time_unit"] == "seconds"
        for column, expected_value in expected.items():
            actual_value = actual[column]
            if column == "Annotation_Status" and expected_value in {
                "Matched",
                "Putative",
            }:
                assert actual["confidence_state"] == "estimated_uncalibrated"
                expected_value = "Uncalibrated"
            actual_number = _as_float(actual_value)
            expected_number = _as_float(expected_value)
            if actual_number is None or expected_number is None:
                assert actual_value == expected_value, (
                    f"row {index} column {column!r}: {actual_value!r} != "
                    f"{expected_value!r}"
                )
                continue
            if math.isnan(actual_number) and math.isnan(expected_number):
                continue
            assert actual_number == pytest.approx(
                expected_number, rel=1e-9, abs=1e-12
            ), f"row {index} column {column!r}: {actual_value!r} != {expected_value!r}"


def make_spectrum(spec_id: str, precursor_mz: float = 100.0) -> Spectrum:
    return Spectrum(
        mz=np.array([100.0, 200.0, 300.0], dtype=np.float64),
        intensities=np.array([1.0, 2.0, 3.0], dtype=np.float64),
        metadata={
            "id": spec_id,
            "precursor_mz": float(precursor_mz),
            "charge": 1,
            "adduct": "[M+H]+",
            "compound_name": spec_id,
            "ionmode": "positive",
            "smiles": "CCO",
        },
    )


def write_msp(path: Path, spectra) -> None:
    lines = []
    for spectrum in spectra:
        lines.append(f"NAME: {spectrum.get('compound_name')}")
        lines.append(f"PRECURSOR_MZ: {spectrum.get('precursor_mz')}")
        lines.append("CHARGE: 1")
        lines.append(f"NUM PEAKS: {len(spectrum.peaks.mz)}")
        for mz, intensity in zip(spectrum.peaks.mz, spectrum.peaks.intensities):
            lines.append(f"{mz}\t{intensity}")
        lines.append("")
    path.write_text("\n".join(lines) + "\n")


def make_config(tmp_path: Path, library_path: Path) -> MassFlowConfig:
    return MassFlowConfig(
        project=ProjectConfig(output_directory=tmp_path / "results"),
        input=InputConfig(
            input_path=tmp_path / "q.mgf", library_path=library_path, format="mgf"
        ),
        processing=ProcessingConfig(min_peaks=1),
        similarity=SimilarityConfig(fdr_threshold=1.0, min_score=0.0),
    )


def _stored_names(spec: LibrarySpec, processing: ProcessingConfig) -> list[str]:
    """Return the compound names a library spec resolves to when opened."""
    backend = open_library(spec, processing)
    try:
        return [spectrum.get("compound_name") for spectrum in backend.iter_spectra()]
    finally:
        backend.close()


class TestPrepareLibrary:
    def test_raw_file_is_normalized_to_store(self, tmp_path):
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])

        spec, count = prepare_library(
            make_config(tmp_path, library_path), tmp_path / "results"
        )

        assert spec.kind == "store"
        assert spec.path.name == "lib_library.db"
        assert count == 1
        assert spec.path.exists()

    @pytest.mark.parametrize(
        "backend_name",
        [pytest.param("sqlite", marks=pytest.mark.core), "zarr", "hybrid"],
    )
    def test_store_input_is_used_directly_without_modification(
        self, tmp_path: Path, backend_name: str
    ):
        from MassFlow.storage import create_spectral_store

        store_path = tmp_path / ("lib.zarr" if backend_name == "zarr" else "lib.db")
        store = create_spectral_store(store_path, backend=backend_name)
        store.add_spectra(iter([make_spectrum("ref_1", 200.0)]), category="library")
        store.close()

        store_paths = [store_path]
        if backend_name == "hybrid":
            store_paths.append(store_path.with_suffix(".zarr"))

        def snapshot(paths: list[Path]) -> list[tuple[str, int, int]]:
            files = [
                file_path
                for path in paths
                for file_path in ([path] if path.is_file() else path.rglob("*"))
                if file_path.is_file()
            ]
            return sorted(
                (
                    str(file_path.relative_to(tmp_path)),
                    file_path.stat().st_size,
                    file_path.stat().st_mtime_ns,
                )
                for file_path in files
            )

        before = snapshot(store_paths)

        config = make_config(tmp_path, store_path)
        spec, count = prepare_library(config, tmp_path / "results")

        assert spec.kind == "store"
        assert spec.path == store_path
        assert count == 1
        assert snapshot(store_paths) == before

    def test_cache_reused_when_source_and_config_unchanged(self, tmp_path):
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"

        spec1, _ = prepare_library(make_config(tmp_path, library_path), output_dir)
        first_mtime = spec1.path.stat().st_mtime_ns

        spec2, count2 = prepare_library(make_config(tmp_path, library_path), output_dir)
        assert spec2.path == spec1.path
        assert count2 == 1
        assert spec2.path.stat().st_mtime_ns == first_mtime

    def test_processing_change_publishes_a_new_generation(self, tmp_path):
        """A processing change must not rewrite the store an active run reads."""
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"

        config_a = make_config(tmp_path, library_path)
        spec_a, _ = prepare_library(config_a, output_dir)

        config_b = make_config(tmp_path, library_path)
        config_b.processing.min_peaks = 2  # different pipeline fingerprint
        spec_b, _ = prepare_library(config_b, output_dir)

        assert spec_a.path != spec_b.path
        assert spec_a.managed_generation != spec_b.managed_generation
        assert spec_a.path.exists() and spec_b.path.exists()
        # The generation the first run would hand to its workers is unchanged.
        assert _stored_names(spec_a, config_a.processing) == ["ref_1"]

    @pytest.mark.parametrize(
        "backend_name",
        [pytest.param("sqlite", marks=pytest.mark.core), "zarr", "hybrid"],
    )
    def test_rebuild_keeps_previous_generation_unmixed(
        self,
        tmp_path: Path,
        backend_name: Literal["sqlite", "zarr", "hybrid"],
    ) -> None:
        """Rebuilding must publish new rows separately, not append into the old
        generation."""
        library_path = tmp_path / "lib.msp"
        sparse = Spectrum(
            mz=np.array([100.0, 200.0], dtype=np.float64),
            intensities=np.array([1.0, 2.0], dtype=np.float64),
            metadata={
                "id": "ref_sparse",
                "precursor_mz": 250.0,
                "charge": 1,
                "adduct": "[M+H]+",
                "compound_name": "ref_sparse",
            },
        )
        write_msp(library_path, [make_spectrum("ref_dense", 200.0), sparse])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = backend_name

        first_spec, first_count = prepare_library(config, output_dir)
        assert first_count == 2

        config.processing.filter_min_peaks = True
        config.processing.min_peaks = 3
        rebuilt_spec, rebuilt_count = prepare_library(config, output_dir)

        assert rebuilt_spec.path != first_spec.path
        assert rebuilt_count == 1
        assert _stored_names(rebuilt_spec, config.processing) == ["ref_dense"]
        # The first generation still holds both of its own records.
        assert _stored_names(first_spec, config.processing) == [
            "ref_dense",
            "ref_sparse",
        ]

    @pytest.mark.parametrize(
        "backend_name",
        [pytest.param("sqlite", marks=pytest.mark.core), "zarr", "hybrid"],
    )
    def test_failed_rebuild_preserves_previous_cache(
        self,
        tmp_path: Path,
        backend_name: Literal["sqlite", "zarr", "hybrid"],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        from MassFlow import library as library_module

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        original_config = make_config(tmp_path, library_path)
        original_config.input.storage_backend = backend_name
        original_spec, _ = prepare_library(original_config, output_dir)

        changed_config = make_config(tmp_path, library_path)
        changed_config.input.storage_backend = backend_name
        changed_config.processing.min_peaks = 2
        original_factory = library_module.create_spectral_store

        def create_failing_store(store_path: Path, backend: str) -> SpectralStore:
            store = original_factory(store_path, backend=backend)
            original_add_spectra = store.add_spectra

            def add_one_then_fail(
                spectra: Iterator[Spectrum],
                category: str = "default",
                batch_size: int = 5000,
            ) -> int:
                original_add_spectra(iter([next(iter(spectra))]), category, batch_size)
                raise RuntimeError("simulated interrupted rebuild")

            setattr(store, "add_spectra", add_one_then_fail)
            return store

        monkeypatch.setattr(
            library_module, "create_spectral_store", create_failing_store
        )
        with pytest.raises(RuntimeError, match="simulated interrupted rebuild"):
            prepare_library(changed_config, output_dir)

        backend = open_library(original_spec, original_config.processing)
        try:
            names = [s.get("compound_name") for s in backend.iter_spectra()]
        finally:
            backend.close()

        assert names == ["ref_1"]
        monkeypatch.setattr(library_module, "create_spectral_store", original_factory)
        cached_spec, cached_count = prepare_library(original_config, output_dir)
        assert cached_spec.path == original_spec.path
        assert cached_count == 1

    @pytest.mark.parametrize("backend_name", ["sqlite", "zarr", "hybrid"])
    @pytest.mark.parametrize(
        "failure",
        [
            pytest.param(OSError("simulated publication failure"), id="oserror"),
            pytest.param(KeyboardInterrupt(), id="keyboard-interrupt"),
        ],
    )
    def test_failed_publication_publishes_nothing(
        self,
        tmp_path: Path,
        backend_name: Literal["sqlite", "zarr", "hybrid"],
        failure: BaseException,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """A failed rename must leave the previous generation and publish no new
        one; staging is cleaned up by the next successful attempt."""
        import os

        from MassFlow import io as io_module

        from MassFlow import library as library_module

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = backend_name
        previous_spec, _ = prepare_library(config, output_dir)

        config.processing.min_peaks = 2
        generation_root = output_dir / library_module._MANAGED_LIBRARY_DIRECTORY
        original_replace = os.replace

        def fail_publication(
            source: Path | str,
            destination: Path | str,
            *,
            src_dir_fd: int | None = None,
            dst_dir_fd: int | None = None,
        ) -> None:
            # Only the single publish rename is blocked; zarr's internal
            # atomic writes target files inside the staging directory.
            if Path(destination).parent == generation_root:
                raise failure
            original_replace(
                source, destination, src_dir_fd=src_dir_fd, dst_dir_fd=dst_dir_fd
            )

        monkeypatch.setattr(io_module.os, "replace", fail_publication)
        with pytest.raises(type(failure)):
            prepare_library(config, output_dir)
        monkeypatch.setattr(io_module.os, "replace", original_replace)

        published = [
            path
            for path in generation_root.iterdir()
            if not path.name.startswith(".staging-")
        ]
        assert published == [previous_spec.path.parent]
        assert _stored_names(previous_spec, config.processing) == ["ref_1"]

        retried_spec, retried_count = prepare_library(config, output_dir)
        assert retried_count == 1
        assert retried_spec.managed_generation != previous_spec.managed_generation
        assert _stored_names(retried_spec, config.processing) == ["ref_1"]

    def test_backend_switch_publishes_a_separate_generation(
        self, tmp_path: Path
    ) -> None:
        """Switching backends must not reuse or rewrite the other backend's
        generation (a hybrid store keeps its paired Zarr directory)."""
        from MassFlow.library import _detect_store_backend

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_directory = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = "hybrid"
        hybrid_spec, hybrid_count = prepare_library(config, output_directory)
        hybrid_zarr = hybrid_spec.path.with_suffix(".zarr")
        assert hybrid_count == 1
        assert hybrid_zarr.is_dir()

        config.input.storage_backend = "sqlite"
        sqlite_spec, count = prepare_library(config, output_directory)

        assert count == 1
        assert sqlite_spec.path != hybrid_spec.path
        assert sqlite_spec.path.exists()
        # The SQLite generation owns no Zarr companion, and the hybrid
        # generation it did not touch still resolves to its Zarr arrays.
        assert not sqlite_spec.path.with_suffix(".zarr").exists()
        assert hybrid_zarr.is_dir()
        assert _detect_store_backend(sqlite_spec.path) == "sqlite"
        assert _detect_store_backend(hybrid_spec.path) == "hybrid"
        assert _stored_names(hybrid_spec, config.processing) == ["ref_1"]

    def test_each_backend_keeps_its_own_generation(self, tmp_path: Path) -> None:
        """A pure-Zarr generation survives a later hybrid prepare unchanged."""
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_directory = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = "zarr"
        zarr_spec, zarr_count = prepare_library(config, output_directory)
        assert zarr_count == 1
        zarr_snapshot = {
            path: path.stat().st_mtime_ns
            for path in zarr_spec.path.parent.rglob("*")
            if path.is_file()
        }

        config.input.storage_backend = "hybrid"
        hybrid_spec, hybrid_count = prepare_library(config, output_directory)
        assert hybrid_count == 1
        assert hybrid_spec.path != zarr_spec.path

        # The pure-Zarr generation was neither read from nor rewritten.
        assert zarr_spec.path.parent != hybrid_spec.path.parent
        assert {
            path: path.stat().st_mtime_ns
            for path in zarr_spec.path.parent.rglob("*")
            if path.is_file()
        } == zarr_snapshot
        assert _stored_names(zarr_spec, config.processing) == ["ref_1"]

    @pytest.mark.parametrize("backend_name", ["sqlite", "hybrid"])
    def test_incomplete_generation_is_rejected_without_mutation(
        self,
        tmp_path: Path,
        backend_name: Literal["sqlite", "hybrid"],
    ) -> None:
        """Validation never recreates a missing store inside a generation."""
        import shutil

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = backend_name
        spec, _ = prepare_library(config, output_dir)

        missing = (
            spec.path.with_suffix(".zarr") if backend_name == "hybrid" else spec.path
        )
        if missing.is_dir():
            shutil.rmtree(missing)
        else:
            missing.unlink()
        snapshot = sorted(path.name for path in spec.path.parent.iterdir())

        with pytest.raises(RuntimeError, match="incomplete"):
            prepare_library(config, output_dir)

        # Opening the store would have created it (SQLite file or Zarr group).
        assert not missing.exists()
        assert sorted(path.name for path in spec.path.parent.iterdir()) == snapshot

    @pytest.mark.parametrize("backend_name", ["sqlite", "hybrid"])
    def test_damaged_generation_is_rejected_not_trusted(
        self,
        tmp_path: Path,
        backend_name: Literal["sqlite", "hybrid"],
    ) -> None:
        """Reuse must compare the store against the manifest it published."""
        import sqlite3

        library_path = tmp_path / "lib.msp"
        write_msp(
            library_path,
            [make_spectrum("ref_1", 200.0), make_spectrum("ref_2", 300.0)],
        )
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = backend_name
        spec, count = prepare_library(config, output_dir)
        assert count == 2

        connection = sqlite3.connect(spec.path)
        try:
            connection.execute(
                "DELETE FROM spectra WHERE id = (SELECT MAX(id) FROM spectra)"
            )
            connection.commit()
        finally:
            connection.close()

        with pytest.raises(RuntimeError, match="manifest records 2 spectra"):
            prepare_library(config, output_dir)

    def test_truncated_store_is_not_recreated_in_place(self, tmp_path: Path) -> None:
        """A zero-byte store must fail instead of being re-initialized."""
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        spec, _ = prepare_library(config, output_dir)

        spec.path.write_bytes(b"")

        with pytest.raises(RuntimeError, match="not a usable SQLite database"):
            prepare_library(config, output_dir)
        assert spec.path.stat().st_size == 0
        assert spec.path.parent.joinpath("generation.json").exists()

    def test_long_library_name_uses_bounded_staging_directory_prefix(
        self, tmp_path: Path
    ) -> None:
        library_path = tmp_path / f"{'a' * 230}.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])

        spec, count = prepare_library(
            make_config(tmp_path, library_path), tmp_path / "results"
        )

        assert count == 1
        assert spec.path.exists()

    def test_cache_invalidated_when_source_changes(self, tmp_path):
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"

        spec_a, count_a = prepare_library(
            make_config(tmp_path, library_path), output_dir
        )
        assert count_a == 1

        # Modify the source: the cache must be rebuilt with the new content.
        write_msp(
            library_path,
            [make_spectrum("ref_1", 200.0), make_spectrum("ref_2", 250.0)],
        )
        spec_b, count_b = prepare_library(
            make_config(tmp_path, library_path), output_dir
        )
        assert count_b == 2
        backend = open_library(spec_b, make_config(tmp_path, library_path).processing)
        try:
            names = [s.get("compound_name") for s in backend.iter_spectra()]
        finally:
            backend.close()
        assert "ref_2" in names
        # The pre-edit generation is retained and still reads its own records.
        assert spec_a.path != spec_b.path
        config_a = make_config(tmp_path, library_path)
        assert _stored_names(spec_a, config_a.processing) == ["ref_1"]

    def test_sources_with_identical_basenames_get_distinct_generations(
        self, tmp_path: Path
    ) -> None:
        """Two libraries both named ``library.msp`` must never share a store."""
        first_library = tmp_path / "a" / "library.msp"
        second_library = tmp_path / "b" / "library.msp"
        first_library.parent.mkdir()
        second_library.parent.mkdir()
        write_msp(first_library, [make_spectrum("source_a", 200.0)])
        write_msp(second_library, [make_spectrum("source_b", 300.0)])
        output_dir = tmp_path / "results"

        first_spec, first_count = prepare_library(
            make_config(tmp_path, first_library), output_dir
        )
        second_spec, second_count = prepare_library(
            make_config(tmp_path, second_library), output_dir
        )

        assert first_count == second_count == 1
        assert first_spec.path != second_spec.path
        assert first_spec.path.name == second_spec.path.name
        first_config = make_config(tmp_path, first_library)
        second_config = make_config(tmp_path, second_library)
        assert _stored_names(first_spec, first_config.processing) == ["source_a"]
        assert _stored_names(second_spec, second_config.processing) == ["source_b"]

    def test_generation_manifest_binds_source_semantics_and_backend(
        self, tmp_path: Path
    ) -> None:
        """The published generation records what it was built from."""
        import json

        from MassFlow import library as library_module

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        config = make_config(tmp_path, library_path)
        config.input.storage_backend = "hybrid"

        spec, count = prepare_library(config, tmp_path / "results")

        manifest_path = spec.path.parent / library_module._GENERATION_MANIFEST_NAME
        manifest = json.loads(manifest_path.read_text())
        expected_sha256 = hashlib.sha256(library_path.read_bytes()).hexdigest()
        assert manifest["generation"] == spec.managed_generation
        assert spec.managed_source_sha256 == expected_sha256
        assert manifest["generation"] == spec.path.parent.name
        assert manifest["source_path"] == str(library_path.resolve())
        assert manifest["source_sha256"] == expected_sha256
        assert manifest["source_size"] == library_path.stat().st_size
        assert manifest[
            "processing_fingerprint"
        ] == library_module.processing_fingerprint(config.processing)
        assert (
            manifest["processing_semantics_revision"]
            == library_module.PROCESSING_SEMANTICS_REVISION
        )
        assert manifest["storage_backend"] == "hybrid"
        assert manifest["spectrum_count"] == count
        assert manifest["store_name"] == spec.path.name

    def test_reused_generation_is_not_rewritten(self, tmp_path: Path) -> None:
        """Reusing a generation must not touch its files."""
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)

        first_spec, _ = prepare_library(config, output_dir)
        snapshot = {
            path: (path.stat().st_size, path.stat().st_mtime_ns)
            for path in first_spec.path.parent.rglob("*")
            if path.is_file()
        }

        second_spec, second_count = prepare_library(config, output_dir)

        assert second_spec == first_spec
        assert second_count == 1
        assert {
            path: (path.stat().st_size, path.stat().st_mtime_ns)
            for path in first_spec.path.parent.rglob("*")
            if path.is_file()
        } == snapshot

    def test_source_mutation_during_preparation_publishes_nothing(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A source that changes mid-build must not be published as a generation."""
        from MassFlow import library as library_module

        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        output_dir = tmp_path / "results"
        config = make_config(tmp_path, library_path)
        original_factory = library_module.create_spectral_store

        def create_store_then_mutate(source: Path, backend: str) -> SpectralStore:
            store = original_factory(source, backend=backend)
            original_add_spectra = store.add_spectra

            def add_and_mutate(*args, **kwargs):
                added = original_add_spectra(*args, **kwargs)
                write_msp(
                    library_path,
                    [make_spectrum("ref_1", 200.0), make_spectrum("ref_2", 300.0)],
                )
                return added

            setattr(store, "add_spectra", add_and_mutate)
            return store

        monkeypatch.setattr(
            library_module, "create_spectral_store", create_store_then_mutate
        )
        with pytest.raises(LibrarySourceChangedError):
            prepare_library(config, output_dir)
        monkeypatch.setattr(library_module, "create_spectral_store", original_factory)

        generation_root = output_dir / library_module._MANAGED_LIBRARY_DIRECTORY
        assert not [
            path
            for path in generation_root.iterdir()
            if not path.name.startswith(".staging-")
        ]

        # A rerun against the now-stable source publishes one generation.
        spec, count = prepare_library(config, output_dir)
        assert count == 2
        assert _stored_names(spec, config.processing) == ["ref_1", "ref_2"]


class TestBackendFidelity:
    def test_store_round_trip_is_byte_identical(self, tmp_path):
        """The store must round-trip peaks and metadata exactly, because the
        whole determinism argument rests on it."""
        from MassFlow.storage import create_spectral_store

        original = make_spectrum("ref_1", 200.0)
        store_path = tmp_path / "lib.db"
        store = create_spectral_store(store_path, backend="sqlite")
        store.add_spectra(iter([original]), category="library")
        store.close()

        backend = open_library(
            LibrarySpec(path=store_path, kind="store", storage_backend="sqlite"),
            ProcessingConfig(min_peaks=1),
        )
        try:
            read_back = list(backend.iter_spectra())[0]
        finally:
            backend.close()

        assert np.array_equal(read_back.peaks.mz, original.peaks.mz)
        assert np.array_equal(read_back.peaks.intensities, original.peaks.intensities)
        for key in (
            "id",
            "precursor_mz",
            "charge",
            "adduct",
            "compound_name",
            "ionmode",
            "smiles",
        ):
            assert read_back.get(key) == original.get(key), key

    def test_library_spec_is_compact(self, tmp_path):
        """The only object crossing the process boundary is a path plus two
        strings — constant size regardless of library size."""
        import pickle

        spec = LibrarySpec(
            path=tmp_path / "lib.db", kind="store", storage_backend="sqlite"
        )
        payload = pickle.dumps(spec)
        assert len(payload) < 512

    def test_file_backend_applies_processing(self, tmp_path):
        library_path = tmp_path / "lib.msp"
        write_msp(library_path, [make_spectrum("ref_1", 200.0)])
        spec = LibrarySpec(path=library_path, kind="file")
        backend = open_library(spec, ProcessingConfig(min_peaks=1))
        assert isinstance(backend, RawFileLibraryStore)
        try:
            spectra = list(backend.iter_spectra())
        finally:
            backend.close()
        assert len(spectra) == 1
        assert spectra[0].get("compound_name") == "ref_1"


class TestGoldenDeterminism:
    """Determinism against outputs captured from the PRE-REFACTOR in-memory
    design (tests/data/golden_multiprocessing).

    The comparison is row-for-row with a tight float tolerance rather than byte
    equality: scores are exported at full float64 precision, so identical
    scientific results can serialize differently across platforms. Column order,
    row count, categorical and integer fields are compared exactly.
    """

    @pytest.mark.parametrize("query_index", [0, 1, 2])
    def test_worker_path_matches_pre_refactor_golden(self, tmp_path, query_index):
        """The new backend architecture must reproduce the pre-refactor golden
        results (row-for-row; numeric columns within round-off tolerance)."""
        from MassFlow.workflow import run_annotation_pipeline

        config = MassFlowConfig(
            project=ProjectConfig(output_directory=tmp_path / "results"),
            input=InputConfig(
                input_path=GOLDEN_DIR / f"queries_{query_index}.mgf",
                library_path=GOLDEN_DIR / "golden_library.msp",
                format="mgf",
            ),
            processing=ProcessingConfig(min_peaks=1),
            similarity=SimilarityConfig(
                algorithm="cosine",
                min_score=0.0,
                fdr_threshold=1.0,
                ms1_tolerance=100.0,
                ms2_tolerance=0.5,
            ),
        )

        results = run_annotation_pipeline(config)
        assert len(results) == 1
        assert results[0].status == "success"

        out_file = tmp_path / "results" / f"queries_{query_index}_results.csv"
        golden_file = GOLDEN_DIR / "results" / f"queries_{query_index}_results.csv"
        assert_csv_rows_equivalent(out_file, golden_file)
