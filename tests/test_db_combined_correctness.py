"""Combined database correctness across the CLI, identity repair, and publication.

Each contract in this module was previously tested only in isolation: record
identity against a store API, and publication atomicity against distinct ids.
These tests exercise the combined tree through the real Typer commands and real
SQLite files: duplicate record identifiers across input libraries, append
identity preservation, legacy ambiguity, and rollback of a failed identity
repair while an existing destination is preserved.

Chemical identity, source acquisition identity, and store-local identity stay
distinct: a rewrite changes only the store's record id and leaves the recorded
source identifier untouched.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pytest
import yaml
from matchms import Spectrum
from typer.testing import CliRunner

from MassFlow import cli
from MassFlow.database import SpectralDatabase

pytestmark = pytest.mark.core

runner = CliRunner()


def _spectrum(record_id: str, precursor_mz: float) -> Spectrum:
    return Spectrum(
        mz=np.array([100.0, 150.0, precursor_mz], dtype=np.float64),
        intensities=np.array([10.0, 50.0, 100.0], dtype=np.float64),
        metadata={
            "id": record_id,
            "precursor_mz": precursor_mz,
            "adduct": "[M+H]+",
            "charge": 1,
            "compound_name": f"compound {precursor_mz:.1f}",
            "ionmode": "positive",
        },
    )


def _write_store(
    path: Path, spectra: list[Spectrum], category: str = "library"
) -> Path:
    store = SpectralDatabase(path)
    try:
        store.add_spectra(iter(spectra), category=category)
    finally:
        store.close()
    return path


def _merge(*inputs: Path, output: Path):
    arguments = ["db", "merge"]
    for input_path in inputs:
        arguments += ["--inputs", str(input_path)]
    arguments += ["--output", str(output)]
    return runner.invoke(cli.app, arguments, env={"COLUMNS": "200"})


def _record_ids(path: Path) -> list[str]:
    connection = sqlite3.connect(path)
    try:
        return [
            row[0]
            for row in connection.execute("SELECT original_id FROM spectra ORDER BY id")
        ]
    finally:
        connection.close()


def _library_build_count(path: Path) -> int:
    connection = sqlite3.connect(path)
    try:
        return connection.execute("SELECT COUNT(*) FROM library_builds").fetchone()[0]
    finally:
        connection.close()


def _write_config(tmp_path: Path, *, library: Path, query: Path) -> Path:
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "project": {"output_directory": "results"},
                "input": {
                    "input_path": str(query),
                    "library_path": str(library),
                    "format": "mgf",
                },
                "processing": {"min_peaks": 1},
                "similarity": {
                    "algorithm": "cosine",
                    "fdr_threshold": 1.0,
                    "min_score": 0.0,
                },
            }
        )
    )
    return config


def test_cli_merge_disambiguates_ids_shared_across_inputs(tmp_path: Path) -> None:
    """Two libraries may both call a record ``shared``; the merged store may not."""
    first = _write_store(tmp_path / "first.db", [_spectrum("shared", 200.0)])
    second = _write_store(tmp_path / "second.db", [_spectrum("shared", 300.0)])
    destination = tmp_path / "merged.db"

    result = _merge(first, second, output=destination)

    assert result.exit_code == 0, result.output
    record_ids = _record_ids(destination)
    assert len(record_ids) == 2
    assert len(set(record_ids)) == 2
    assert "shared" in record_ids
    store = SpectralDatabase(destination)
    try:
        # Each surviving store-local id resolves to exactly one record, and
        # the rewritten record keeps its own precursor (no cross-contamination).
        first_spectrum = store.get_spectrum_by_id("shared")
        assert first_spectrum is not None
        rewritten_id = next(
            record_id for record_id in record_ids if record_id != "shared"
        )
        rewritten_spectrum = store.get_spectrum_by_id(rewritten_id)
        assert rewritten_spectrum is not None
        assert {
            first_spectrum.get("precursor_mz"),
            rewritten_spectrum.get("precursor_mz"),
        } == {200.0, 300.0}
        # The worker-facing batch read accepts both ids rather than raising on
        # an ambiguous identity.
        mz_arrays, _ = store.batch_get_arrays(["shared", rewritten_id])
        assert len(mz_arrays) == 2
    finally:
        store.close()


def test_merged_duplicate_ids_still_annotate_end_to_end(tmp_path: Path) -> None:
    """A merged store with repaired identities remains searchable via the CLI."""
    first = _write_store(tmp_path / "first.db", [_spectrum("shared", 200.0)])
    second = _write_store(
        tmp_path / "second.db", [_spectrum("shared", 300.0), _spectrum("unique", 500.0)]
    )
    destination = tmp_path / "merged.db"
    assert _merge(first, second, output=destination).exit_code == 0

    query = tmp_path / "query.mgf"
    query.write_text(
        "BEGIN IONS\nTITLE=query_200\nPEPMASS=200.0\nCHARGE=1+\n"
        "100.0 10\n150.0 50\n200.0 100\nEND IONS\n"
    )
    config = _write_config(tmp_path, library=destination, query=query)

    result = runner.invoke(
        cli.app, ["annotate", "--config", str(config)], env={"COLUMNS": "200"}
    )

    assert result.exit_code == 0, result.output
    results = list((tmp_path / "results").glob("query_results.csv"))
    assert len(results) == 1
    header = results[0].read_text().splitlines()[0].split(",")
    assert "reference_id" in header


def test_cli_append_to_existing_store_keeps_ids_unique(tmp_path: Path) -> None:
    """``db build`` into an existing destination must not duplicate record ids."""
    source = _write_store(tmp_path / "source.db", [_spectrum("shared", 200.0)])
    destination = _write_store(
        tmp_path / "destination.db", [_spectrum("shared", 200.0)]
    )
    config = _write_config(
        tmp_path, library=tmp_path / "unused.msp", query=tmp_path / "unused.mgf"
    )

    result = runner.invoke(
        cli.app,
        [
            "db",
            "build",
            "--input",
            str(source),
            "--output",
            str(destination),
            "--config",
            str(config),
            "--category",
            "appended",
        ],
        env={"COLUMNS": "200"},
    )

    assert result.exit_code == 0, result.output
    record_ids = _record_ids(destination)
    assert len(record_ids) == 2
    assert len(set(record_ids)) == 2
    assert "shared" in record_ids
    store = SpectralDatabase(destination)
    try:
        # Both records survive; the earliest row keeps the plain identifier.
        assert store.get_total_spectra_count() == 2
        assert store.get_spectrum_by_id("shared") is not None
    finally:
        store.close()


def test_cli_merge_identity_failure_preserves_existing_destination(
    tmp_path: Path,
) -> None:
    """A failed duplicate-id repair must publish nothing and keep the destination."""
    destination = _write_store(
        tmp_path / "destination.db", [_spectrum("shared", 200.0)]
    )
    source = _write_store(tmp_path / "source.db", [_spectrum("shared", 300.0)])

    # Corrupt the copied row's metadata so the identity rewrite cannot preserve
    # it. The merge must roll back rather than publish half-repaired rows.
    connection = sqlite3.connect(source)
    try:
        connection.execute("UPDATE spectra SET metadata = ?", ("not a JSON object",))
        connection.commit()
    finally:
        connection.close()

    builds_before = _library_build_count(destination)
    ids_before = _record_ids(destination)

    result = _merge(source, output=destination)

    assert result.exit_code == 1, result.output
    assert _library_build_count(destination) == builds_before
    assert _record_ids(destination) == ids_before
    assert not list(tmp_path.glob("massflow_merge_*.db"))


def test_ambiguous_legacy_store_fails_annotation_closed(tmp_path: Path) -> None:
    """A legacy store with duplicate ids must not be searched arbitrarily."""
    library = _write_store(tmp_path / "legacy.db", [_spectrum("duplicate", 200.0)])
    connection = sqlite3.connect(library)
    try:
        connection.execute(
            "INSERT INTO spectra (original_id, name, precursor_mz, category, "
            "metadata, mz_array, intensity_array, triage_flags) "
            "SELECT original_id, name, precursor_mz, category, metadata, "
            "mz_array, intensity_array, triage_flags FROM spectra WHERE original_id = ?",
            ("duplicate",),
        )
        connection.commit()
    finally:
        connection.close()

    query = tmp_path / "query.mgf"
    query.write_text(
        "BEGIN IONS\nTITLE=query_200\nPEPMASS=200.0\nCHARGE=1+\n"
        "100.0 10\n150.0 50\n200.0 100\nEND IONS\n"
    )
    config = _write_config(tmp_path, library=library, query=query)

    result = runner.invoke(
        cli.app, ["annotate", "--config", str(config)], env={"COLUMNS": "200"}
    )

    assert result.exit_code == 1, result.output
    assert not list((tmp_path / "results").glob("*_results.csv"))
    # Opening a store for inspection never repairs it behind the user's back.
    assert _record_ids(library) == ["duplicate", "duplicate"]
