"""
Tests for the MassFlow CLI db subcommands.
"""

import re
import shlex
from pathlib import Path
from unittest.mock import MagicMock, patch

from typer.testing import CliRunner

from MassFlow import cli

import pytest

pytestmark = pytest.mark.core


@patch("MassFlow.database.SpectralDatabase")
def test_run_db_inspect(mock_db_class):
    mock_db = mock_db_class.return_value
    mock_db.get_total_spectra_count.return_value = 100
    mock_db.get_category_counts.return_value = {"ref": 50, "test": 50}
    mock_db.get_precursor_mz_range.return_value = (100.0, 200.0)
    mock_db.backend_provenance.return_value = {
        "backend": "sqlite",
        "path": "dummy.db",
        "spectrum_count": 100,
    }
    mock_db.get_schema_version.return_value = 1
    mock_db.get_store_created_at.return_value = "2026-09-06T00:00:00+00:00"
    mock_db.get_library_builds.return_value = [
        {
            "id": 3,
            "built_at": "2026-09-06T10:00:00+00:00",
            "massflow_version": "0.1.0",
            "source_path": "library.msp",
            "category": "personal",
            "spectrum_count": 100,
            "storage_backend": "sqlite",
            "processing_config": {
                "min_peaks": 5,
                "decoy_min_relative_intensity": 0.01,
                "decoy_mz_shift_da": 1.0,
            },
            "similarity_config": {
                "algorithm": "cosine",
                "fdr_threshold": 0.01,
            },
            "config_digest_sha256": "a" * 64,
            "details": None,
        }
    ]

    runner = CliRunner()
    result = runner.invoke(cli.app, ["db", "inspect", "dummy.db"])

    assert result.exit_code == 0
    assert "Total Spectra" in result.output
    assert "100" in result.output
    # Lineage sections are part of the inspect surface. Rich folds long
    # headers/titles across lines at narrow widths, so assert on fragments
    # that survive wrapping.
    assert "Store Metadata" in result.output
    assert "Library Build History" in result.output
    assert "sha256" in result.output
    assert "Target-Decoy" in result.output
    assert "fdr_threshold" in result.output
    assert "0.01" in result.output
    assert "personal" in result.output


@patch("MassFlow.database.SpectralDatabase", side_effect=Exception("DB Error"))
def test_db_inspect_error(mock_db):
    runner = CliRunner()
    result = runner.invoke(cli.app, ["db", "inspect", "fake.sqlite"])
    assert result.exit_code == 1


def _write_real_store(path, precursor_mzs, category="reference"):
    """Create a real SQLite store so merge publication touches the disk."""
    import numpy as np
    from matchms import Spectrum

    from MassFlow.database import SpectralDatabase

    store = SpectralDatabase(path)
    try:
        store.add_spectra(
            iter(
                [
                    Spectrum(
                        mz=np.array([precursor_mz], dtype=np.float64),
                        intensities=np.array([100.0], dtype=np.float64),
                        metadata={
                            "precursor_mz": precursor_mz,
                            "compound_name": f"Compound_{precursor_mz}",
                        },
                    )
                    for precursor_mz in precursor_mzs
                ]
            ),
            category=category,
        )
    finally:
        store.close()
    return path


def test_run_db_merge(tmp_path, monkeypatch):
    """run_db_merge should merge from two input databases and exit 0.

    Inputs and output are real SQLite stores: the command only succeeds if it
    actually publishes the merged database. The SQLite fast path is disabled
    so the iterator-based fallback is the path under test.
    """
    from MassFlow.database import SpectralDatabase

    input_one = _write_real_store(tmp_path / "in1.db", [100.0])
    input_two = _write_real_store(tmp_path / "in2.db", [200.0])
    output = tmp_path / "out.db"

    def unavailable_fast_path(self, source_db_path, category="merged"):
        raise NotImplementedError("force the iterator fallback")

    monkeypatch.setattr(SpectralDatabase, "merge_from_sqlite", unavailable_fast_path)

    runner = CliRunner()
    result = runner.invoke(
        cli.app,
        [
            "db",
            "merge",
            "--inputs",
            str(input_one),
            "--inputs",
            str(input_two),
            "--output",
            str(output),
        ],
    )

    assert result.exit_code == 0, f"CLI failed: {result.output}"
    merged = SpectralDatabase(output)
    try:
        assert merged.get_total_spectra_count() == 2
    finally:
        merged.close()


def test_documented_db_merge_command_is_accepted(tmp_path):
    """The db merge example in the user guide must run as written.

    The documented multi-database merge previously put both input paths after a
    single ``--inputs`` flag, which Typer rejects as an unexpected extra
    argument. Replacing only the example paths keeps the documented option
    syntax under test.
    """
    docs = Path(__file__).resolve().parents[1] / "docs/user-guide/database.md"
    match = re.search(
        r"```shell\n(uv run massflow db merge .*?)```", docs.read_text(), re.S
    )
    assert match is not None, "db merge example missing from database guide"
    documented_args = shlex.split(match.group(1).replace("\\\n", " "))
    assert documented_args[:3] == ["uv", "run", "massflow"]

    input_one = _write_real_store(tmp_path / "in1.db", [100.0])
    input_two = _write_real_store(tmp_path / "in2.db", [200.0])
    output = tmp_path / "out.db"
    replacements = {
        "results/user_library.db": str(input_one),
        "results/standards.db": str(input_two),
        "results/master_library.db": str(output),
    }
    cli_args = [replacements.get(token, token) for token in documented_args[3:]]

    result = CliRunner().invoke(cli.app, cli_args)

    assert result.exit_code == 0, f"CLI failed: {result.output}"
    assert output.is_file()


def test_run_db_merge_empty(tmp_path):
    """A merge that adds no spectra fails and publishes no destination."""
    input_one = _write_real_store(tmp_path / "in1.db", [])
    output = tmp_path / "out.db"

    runner = CliRunner()
    result = runner.invoke(
        cli.app,
        [
            "db",
            "merge",
            "--inputs",
            str(input_one),
            "--output",
            str(output),
        ],
    )

    assert result.exit_code == 1
    assert not output.exists()


@patch("MassFlow.config.MassFlowConfig.from_yaml")
@patch("MassFlow.storage.create_spectral_store")
@patch("MassFlow.io.load_spectra")
@patch("MassFlow.processing.process_spectra")
def test_run_db_build(
    mock_process, mock_load, mock_store_factory, mock_config, tmp_path
):
    mock_store = mock_store_factory.return_value
    mock_store.add_spectra.return_value = 10

    mock_process.return_value = iter([MagicMock()])
    mock_load.return_value = iter([MagicMock()])

    # The provenance recording path consumes the real config models (to
    # serialize processing/similarity JSON and the config digest).
    from MassFlow.config import ProcessingConfig, SimilarityConfig

    mock_cfg = mock_config.return_value
    mock_cfg.input.storage_backend = "sqlite"
    mock_cfg.processing = ProcessingConfig(min_peaks=1)
    mock_cfg.similarity = SimilarityConfig()
    mock_cfg.normalized_config.return_value = {"config_digest_sha256": "d" * 64}

    # The db-build pre-flight validates the --input source on the real
    # filesystem before the (mocked) store is created.
    source = tmp_path / "dummy.mgf"
    source.touch()

    runner = CliRunner()
    result = runner.invoke(
        cli.app,
        [
            "db",
            "build",
            "--input",
            str(source),
            "--output",
            str(tmp_path / "dummy.db"),
            "--config",
            str(tmp_path / "dummy.yaml"),
            "--category",
            "test",
        ],
    )

    assert result.exit_code == 0, f"CLI failed: {result.output}"
    mock_store.add_spectra.assert_called_once()
    assert mock_store.add_spectra.call_args[1]["category"] == "test"
    # The build is recorded in the store's provenance history.
    mock_store.record_library_build.assert_called_once()
    recorded = mock_store.record_library_build.call_args[1]
    assert recorded["category"] == "test"
    assert recorded["spectrum_count"] == 10
    assert recorded["config_digest_sha256"] == "d" * 64


@patch("MassFlow.config.MassFlowConfig.from_yaml")
@patch("MassFlow.storage.create_spectral_store")
@patch("MassFlow.io.load_spectra")
@patch("MassFlow.processing.process_spectra")
@patch("MassFlow.cli.logger")
def test_run_db_build_empty(
    mock_logger, mock_process, mock_load, mock_store_factory, mock_config, tmp_path
):
    mock_store = mock_store_factory.return_value
    mock_store.add_spectra.return_value = 0

    source = tmp_path / "dummy.mgf"
    source.touch()

    runner = CliRunner()
    result = runner.invoke(
        cli.app,
        [
            "db",
            "build",
            "--input",
            str(source),
            "--output",
            str(tmp_path / "dummy.db"),
            "--config",
            str(tmp_path / "dummy.yaml"),
            "--category",
            "test",
        ],
    )

    assert result.exit_code == 1


def test_db_inspect_empty(tmp_path):
    runner = CliRunner()
    from MassFlow.database import SpectralDatabase

    db_path = tmp_path / "empty.sqlite"
    SpectralDatabase(db_path)  # create empty

    result = runner.invoke(cli.app, ["db", "inspect", str(db_path)])
    assert result.exit_code == 0
    assert "Empty (0 spectra)" in result.output
