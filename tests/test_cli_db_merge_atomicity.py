import sqlite3
import pytest
import numpy as np
from typer.testing import CliRunner
from MassFlow.cli import app
from MassFlow.database import SpectralDatabase

try:
    from matchms import Spectrum
except ImportError:
    Spectrum = None

pytestmark = pytest.mark.core

runner = CliRunner()


def make_spectrum(mz):
    return Spectrum(
        mz=np.array([mz], dtype=np.float64),
        intensities=np.array([100.0], dtype=np.float64),
        metadata={"precursor_mz": mz, "compound_name": f"Compound_{mz}"},
    )


@pytest.fixture
def db1_path(tmp_path):
    path = tmp_path / "valid1.db"
    db = SpectralDatabase(path)
    db.add_spectra([make_spectrum(100.0)], category="source1")
    db.close()
    return path


@pytest.fixture
def db2_path(tmp_path):
    path = tmp_path / "valid2.db"
    db = SpectralDatabase(path)
    db.add_spectra([make_spectrum(200.0)], category="source2")
    db.close()
    return path


@pytest.fixture
def bad_db_path(tmp_path):
    path = tmp_path / "bad.db"
    path.write_text("This is not a valid SQLite database.")
    return path


def test_1_valid_merge(tmp_path, db1_path, db2_path):
    out_path = tmp_path / "out.db"
    result = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(db2_path),
            "--output",
            str(out_path),
        ],
    )
    assert result.exit_code == 0
    assert out_path.exists()

    conn = sqlite3.connect(out_path)
    c = conn.cursor()
    c.execute("SELECT count(*) FROM spectra")
    assert c.fetchone()[0] == 2
    # We won't check provenance table name here directly
    conn.close()


def test_2_valid_then_invalid(tmp_path, db1_path, bad_db_path):
    out_path = tmp_path / "out.db"
    result = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(bad_db_path),
            "--output",
            str(out_path),
        ],
    )
    assert result.exit_code != 0

    # Requirement 3: Failure when destination does not yet exist leaves no newly published output
    assert not out_path.exists()


def test_4_failure_when_destination_has_records(
    tmp_path, db1_path, db2_path, bad_db_path
):
    out_path = tmp_path / "out.db"
    # pre-populate out_path
    db = SpectralDatabase(out_path)
    db.add_spectra([make_spectrum(300.0)], category="existing")
    db.close()

    # Try merging valid and invalid
    result = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(bad_db_path),
            "--output",
            str(out_path),
        ],
    )
    assert result.exit_code != 0

    # out_path should still exist
    assert out_path.exists()
    # It should only contain the original 1 record
    conn = sqlite3.connect(out_path)
    c = conn.cursor()
    c.execute("SELECT count(*) FROM spectra")
    assert c.fetchone()[0] == 1
    conn.close()


def test_5_controlled_failure_during_lineage(tmp_path, db1_path, db2_path, monkeypatch):
    out_path = tmp_path / "out.db"

    # Mock record_library_build_provenance to raise an exception
    def mock_prov(*args, **kwargs):
        raise RuntimeError("Controlled failure")

    monkeypatch.setattr("MassFlow.database.record_library_build_provenance", mock_prov)

    result = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(db2_path),
            "--output",
            str(out_path),
        ],
    )
    assert result.exit_code != 0

    # Should not leave a partial database since it was a new destination
    assert not out_path.exists()


def test_6_successful_retry(tmp_path, db1_path, bad_db_path, db2_path):
    out_path = tmp_path / "out.db"
    # Failed attempt
    res1 = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(bad_db_path),
            "--output",
            str(out_path),
        ],
    )
    assert res1.exit_code != 0
    assert not out_path.exists()

    # Successful retry
    res2 = runner.invoke(
        app,
        [
            "db",
            "merge",
            "--inputs",
            str(db1_path),
            "--inputs",
            str(db2_path),
            "--output",
            str(out_path),
        ],
    )
    assert res2.exit_code == 0
    assert out_path.exists()

    conn = sqlite3.connect(out_path)
    c = conn.cursor()
    c.execute("SELECT count(*) FROM spectra")
    assert c.fetchone()[0] == 2
    conn.close()
