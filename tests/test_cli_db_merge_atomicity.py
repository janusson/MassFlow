"""Publication-atomicity contract for the ``massflow db merge`` CLI.

Every test drives the real Typer command against real SQLite stores in a
temporary directory. The only non-filesystem behaviour replaced is the
failures under test (an injected lineage or publication error, or a staging
database that disappears), never the filesystem itself.

Contract: a successful merge publishes the destination exactly once, in one
rename, after every input has merged and its lineage row is recorded. A
failed merge leaves an existing destination untouched and publishes nothing.
"""

from __future__ import annotations

import json
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from matchms import Spectrum
from typer.testing import CliRunner

from MassFlow import cli
from MassFlow.database import SpectralDatabase

pytestmark = pytest.mark.core

runner = CliRunner()

# Every staging database a merge creates is named with this prefix.
STAGE_GLOB = "massflow_merge_*.db"

# A writer that dies without closing its connection. SQLite leaves the
# committed frames in the ``-wal`` sidecar, which is exactly the state a
# byte-for-byte file copy loses.
CRASHING_WAL_WRITER = """
import os
import sqlite3
import sys
from array import array

connection = sqlite3.connect(sys.argv[1])
connection.execute("PRAGMA journal_mode=WAL")
connection.execute(
    "INSERT INTO spectra (original_id, name, precursor_mz, category, metadata, "
    "mz_array, intensity_array, triage_flags) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
    (
        "cmpd-900",
        "compound-900",
        900.0,
        "crash-writer",
        "{}",
        array("d", [900.0]).tobytes(),
        array("d", [100.0]).tobytes(),
        "{}",
    ),
)
connection.commit()
os._exit(0)
"""


def _spectrum(precursor_mz: float) -> Spectrum:
    return Spectrum(
        mz=np.array([precursor_mz], dtype=np.float64),
        intensities=np.array([100.0], dtype=np.float64),
        metadata={
            "id": f"cmpd-{precursor_mz:.0f}",
            "precursor_mz": precursor_mz,
            "compound_name": f"compound-{precursor_mz:.0f}",
        },
    )


def _write_store(
    path: Path, precursor_mzs: list[float], category: str = "reference"
) -> Path:
    store = SpectralDatabase(path)
    try:
        store.add_spectra(
            iter([_spectrum(mz) for mz in precursor_mzs]), category=category
        )
    finally:
        store.close()
    return path


def _record_build(path: Path, *, spectrum_count: int, category: str) -> int:
    store = SpectralDatabase(path)
    try:
        return store.record_library_build(
            source_path=None,
            spectrum_count=spectrum_count,
            category=category,
            storage_backend="sqlite",
        )
    finally:
        store.close()


def _query(path: Path, sql: str) -> list[tuple]:
    connection = sqlite3.connect(path)
    try:
        return connection.execute(sql).fetchall()
    finally:
        connection.close()


def _record_ids(path: Path) -> list[tuple[str, str]]:
    return _query(path, "SELECT original_id, category FROM spectra ORDER BY id")


def _library_builds(path: Path) -> list[tuple[str, int, str]]:
    return _query(
        path,
        "SELECT category, spectrum_count, details FROM library_builds ORDER BY id",
    )


def _merge(*inputs: Path, output: Path):
    arguments = ["db", "merge"]
    for input_path in inputs:
        arguments += ["--inputs", str(input_path)]
    arguments += ["--output", str(output)]
    return runner.invoke(cli.app, arguments, env={"COLUMNS": "200"})


def _write_unreadable_store(path: Path) -> Path:
    path.write_bytes(b"not a SQLite database")
    return path


def _assert_no_staging_leftovers(directory: Path) -> None:
    assert [
        path.name
        for path in directory.iterdir()
        if path.name.startswith("massflow_merge_")
    ] == []


def _assert_no_sidecars(database_path: Path) -> None:
    for suffix in ("-wal", "-shm", "-journal"):
        assert not database_path.with_name(database_path.name + suffix).exists()


def test_merge_into_new_destination_publishes_inputs_and_lineage(tmp_path):
    first = _write_store(tmp_path / "first.db", [100.0, 101.0])
    second = _write_store(tmp_path / "second.db", [200.0])
    destination = tmp_path / "merged.db"

    result = _merge(first, second, output=destination)

    assert result.exit_code == 0, result.output
    assert _record_ids(destination) == [
        ("cmpd-100", "merged"),
        ("cmpd-101", "merged"),
        ("cmpd-200", "merged"),
    ]
    builds = _library_builds(destination)
    assert len(builds) == 1
    category, spectrum_count, details = builds[0]
    assert (category, spectrum_count) == ("merged", 3)
    sources = json.loads(details)["merged_sources"]
    assert [source["path"] for source in sources] == [str(first), str(second)]
    assert [source["spectra_added"] for source in sources] == [2, 1]
    _assert_no_staging_leftovers(tmp_path)


def test_merge_into_existing_destination_keeps_records_and_lineage(tmp_path):
    destination = _write_store(tmp_path / "existing.db", [300.0], category="personal")
    _record_build(destination, spectrum_count=1, category="personal")
    added = _write_store(tmp_path / "added.db", [400.0])

    result = _merge(added, output=destination)

    assert result.exit_code == 0, result.output
    assert _record_ids(destination) == [
        ("cmpd-300", "personal"),
        ("cmpd-400", "merged"),
    ]
    builds = _library_builds(destination)
    assert [(category, count) for category, count, _ in builds] == [
        ("personal", 1),
        ("merged", 1),
    ]
    assert json.loads(builds[1][2])["merged_sources"][0]["path"] == str(added)
    _assert_no_staging_leftovers(tmp_path)


def test_second_input_failure_publishes_no_new_destination(tmp_path):
    first = _write_store(tmp_path / "first.db", [100.0])
    unreadable = _write_unreadable_store(tmp_path / "unreadable.db")
    destination = tmp_path / "merged.db"

    result = _merge(first, unreadable, output=destination)

    assert result.exit_code == 1
    assert not destination.exists()
    _assert_no_staging_leftovers(tmp_path)


def test_second_input_failure_preserves_existing_destination_and_lineage(tmp_path):
    destination = _write_store(tmp_path / "existing.db", [300.0], category="personal")
    _record_build(destination, spectrum_count=1, category="personal")
    before_bytes = destination.read_bytes()
    before_records = _record_ids(destination)
    before_builds = _library_builds(destination)
    unreadable = _write_unreadable_store(tmp_path / "unreadable.db")

    result = _merge(
        _write_store(tmp_path / "first.db", [100.0]), unreadable, output=destination
    )

    assert result.exit_code == 1
    assert destination.read_bytes() == before_bytes
    assert _record_ids(destination) == before_records
    assert _library_builds(destination) == before_builds
    _assert_no_staging_leftovers(tmp_path)
    _assert_no_sidecars(destination)


def test_lineage_failure_preserves_existing_destination(tmp_path, monkeypatch):
    destination = _write_store(tmp_path / "existing.db", [300.0], category="personal")
    _record_build(destination, spectrum_count=1, category="personal")
    before_bytes = destination.read_bytes()

    def fail_lineage(*args, **kwargs):
        raise RuntimeError("simulated lineage failure")

    monkeypatch.setattr(
        "MassFlow.database.record_library_build_provenance", fail_lineage
    )

    result = _merge(_write_store(tmp_path / "first.db", [100.0]), output=destination)

    assert result.exit_code == 1
    assert destination.read_bytes() == before_bytes
    assert _record_ids(destination) == [("cmpd-300", "personal")]
    assert len(_library_builds(destination)) == 1
    _assert_no_staging_leftovers(tmp_path)


def test_publication_failure_preserves_existing_destination(tmp_path, monkeypatch):
    destination = _write_store(tmp_path / "existing.db", [300.0], category="personal")
    _record_build(destination, spectrum_count=1, category="personal")
    before_bytes = destination.read_bytes()

    def fail_replace(source, target, *args, **kwargs):
        raise OSError("simulated publication failure")

    monkeypatch.setattr(os, "replace", fail_replace)

    result = _merge(_write_store(tmp_path / "first.db", [100.0]), output=destination)

    assert result.exit_code == 1
    assert destination.read_bytes() == before_bytes
    assert _record_ids(destination) == [("cmpd-300", "personal")]
    assert len(_library_builds(destination)) == 1
    _assert_no_staging_leftovers(tmp_path)


def test_missing_staging_database_cannot_produce_a_successful_merge(
    tmp_path, monkeypatch
):
    first = _write_store(tmp_path / "first.db", [100.0])
    destination = tmp_path / "merged.db"

    from MassFlow import database

    record_build = database.record_library_build_provenance

    def record_build_then_lose_stage(*args, **kwargs):
        build_id = record_build(*args, **kwargs)
        for stage in tmp_path.glob(STAGE_GLOB):
            stage.unlink()
        return build_id

    monkeypatch.setattr(
        database, "record_library_build_provenance", record_build_then_lose_stage
    )

    result = _merge(first, output=destination)

    assert result.exit_code == 1
    assert not destination.exists()
    assert "Staging database is missing" in result.output
    _assert_no_staging_leftovers(tmp_path)


def test_retry_after_failure_records_each_input_exactly_once(tmp_path):
    first = _write_store(tmp_path / "first.db", [100.0])
    second = _write_store(tmp_path / "second.db", [200.0])
    unreadable = _write_unreadable_store(tmp_path / "unreadable.db")
    destination = tmp_path / "merged.db"

    failed = _merge(first, unreadable, output=destination)
    assert failed.exit_code == 1
    assert not destination.exists()

    retried = _merge(first, second, output=destination)

    assert retried.exit_code == 0, retried.output
    assert _record_ids(destination) == [
        ("cmpd-100", "merged"),
        ("cmpd-200", "merged"),
    ]
    builds = _library_builds(destination)
    assert len(builds) == 1
    sources = json.loads(builds[0][2])["merged_sources"]
    assert [source["spectra_added"] for source in sources] == [1, 1]
    _assert_no_staging_leftovers(tmp_path)


def test_staging_files_are_cleaned_up_after_success_and_failure(tmp_path):
    first = _write_store(tmp_path / "first.db", [100.0])
    unreadable = _write_unreadable_store(tmp_path / "unreadable.db")

    succeeded = _merge(first, output=tmp_path / "published.db")
    assert succeeded.exit_code == 0, succeeded.output
    _assert_no_staging_leftovers(tmp_path)
    _assert_no_sidecars(tmp_path / "published.db")

    failed = _merge(first, unreadable, output=tmp_path / "unpublished.db")
    assert failed.exit_code == 1
    assert not (tmp_path / "unpublished.db").exists()
    _assert_no_staging_leftovers(tmp_path)


def test_wal_mode_destination_keeps_committed_frames(tmp_path):
    destination = _write_store(tmp_path / "existing.db", [300.0], category="personal")

    crashed_writer = subprocess.run(
        [sys.executable, "-c", CRASHING_WAL_WRITER, str(destination)],
        capture_output=True,
        text=True,
    )
    assert crashed_writer.returncode == 0, crashed_writer.stderr
    # The writer committed and then died, so its row lives only in the WAL.
    # The test must not read the destination before the merge: any connection
    # close would checkpoint those frames into the main file and hide the bug.
    wal_sidecar = destination.with_name(destination.name + "-wal")
    assert wal_sidecar.exists()
    assert wal_sidecar.stat().st_size > 0

    result = _merge(_write_store(tmp_path / "first.db", [100.0]), output=destination)

    assert result.exit_code == 0, result.output
    assert _record_ids(destination) == [
        ("cmpd-300", "personal"),
        ("cmpd-900", "crash-writer"),
        ("cmpd-100", "merged"),
    ]
    assert _query(destination, "PRAGMA quick_check") == [("ok",)]
    _assert_no_sidecars(destination)
    _assert_no_staging_leftovers(tmp_path)
