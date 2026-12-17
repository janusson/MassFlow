"""
Tests for MassFlow I/O module.
"""

from unittest.mock import patch

import csv
import json
import numpy as np
import pytest
from matchms import Spectrum

from MassFlow import io


@pytest.fixture
def mock_spectrum():
    return Spectrum(
        mz=np.array([100.0, 200.0], dtype="float"),
        intensities=np.array([0.5, 1.0], dtype="float"),
        metadata={"precursor_mz": 150.0, "id": "spec1"},
    )


@pytest.mark.core
def test_load_spectra_mgf(mock_spectrum, tmp_path):
    with patch("MassFlow.io.load_from_mgf") as mock_load:
        # Mock load_from_mgf to return an iterator of spectra
        mock_load.return_value = iter([mock_spectrum])

        p = tmp_path / "test.mgf"
        p.touch()

        # io.load_spectra returns a generator yielding processed spectra
        # load_spectra calls _apply_filters which calls _sanitize_metadata
        # _sanitize_metadata expects a Spectrum object (has .get())
        result = list(io.load_spectra(p, "mgf"))

        assert len(result) == 1
        assert result[0].get("id") == "spec1"


@pytest.mark.core
def test_load_spectra_msp(mock_spectrum, tmp_path):
    with patch("MassFlow.io.load_from_msp") as mock_load:
        mock_load.return_value = iter([mock_spectrum])
        p = tmp_path / "test.msp"
        p.touch()
        result = list(io.load_spectra(p, "msp"))
        assert len(result) == 1
        assert result[0].get("id") == "spec1"


@pytest.mark.core
def test_load_spectra_mzml(mock_spectrum, tmp_path):
    with patch("MassFlow.io._mzml_spectra_with_native_identity") as mock_load:
        mock_load.return_value = iter([mock_spectrum])
        p = tmp_path / "test.mzml"
        p.touch()
        result = list(io.load_spectra(p, "mzml"))
        assert len(result) == 1
        assert result[0].get("id") == "spec1"


@pytest.mark.core
def test_load_spectra_mzxml(mock_spectrum, tmp_path):
    with patch("MassFlow.io.load_from_mzxml") as mock_load:
        mock_load.return_value = iter([mock_spectrum])
        p = tmp_path / "test.mzxml"
        p.touch()
        result = list(io.load_spectra(p, "mzxml"))
        assert len(result) == 1
        assert result[0].get("id") == "spec1"


@pytest.mark.core
def test_load_spectra_db(mock_spectrum, tmp_path):
    # io.load_spectra now uses create_spectral_store factory.
    # Patch the factory to return a mock store.
    with patch("MassFlow.storage.create_spectral_store") as mock_factory:
        mock_store = mock_factory.return_value
        mock_store.get_spectra.return_value = iter([mock_spectrum])

        p = tmp_path / "test.db"
        p.touch()

        result = list(io.load_spectra(p, "db"))

        assert len(result) == 1
        assert result[0].get("id") == "spec1"
        mock_factory.assert_called_with(p, backend="sqlite")


@pytest.mark.core
def test_load_spectra_proprietary_error(tmp_path):
    # Test that it raises error if vendor format is passed
    p = tmp_path / "test.raw"
    p.touch()
    with pytest.raises(
        io.UnsupportedVendorFormatError,
        match="MassFlow requires open data formats. Please convert vendor files to .mzML or .mgf using ProteoWizard or MS-DIAL prior to pipeline ingestion.",
    ):
        list(io.load_spectra(p))


@pytest.mark.core
def test_load_spectra_unsupported_format(tmp_path):
    p = tmp_path / "test.xyz"
    p.touch()
    with pytest.raises(ValueError, match="is not supported"):
        list(io.load_spectra(p, "xyz"))


@pytest.mark.parametrize(
    ("file_name", "loader_name"),
    [
        ("bad.mgf", "load_from_mgf"),
        ("bad.msp", "load_from_msp"),
        ("bad.mzml", "_mzml_spectra_with_native_identity"),
        ("bad.mzxml", "load_from_mzxml"),
    ],
)
@pytest.mark.core
def test_load_spectra_propagates_malformed_loader_errors(
    file_name, loader_name, tmp_path
):
    p = tmp_path / file_name
    p.touch()
    with patch(
        f"MassFlow.io.{loader_name}",
        side_effect=ValueError("Malformed spectral file"),
    ):
        with pytest.raises(ValueError, match="Malformed spectral file"):
            list(io.load_spectra(p))


@pytest.mark.core
def test_save_match_results(tmp_path):
    results = [{"query_id": "q1", "reference_id": "r1", "score": 0.95}]
    out_path = tmp_path / "results.csv"

    io.save_match_results(results, out_path)

    assert out_path.exists()
    with open(out_path, "r") as f:
        content = f.read()
        assert "query_id,reference_id,score" in content
        assert "q1,r1,0.95" in content


@pytest.mark.core
def test_save_match_results_normalizes_list_valued_query_metadata(tmp_path):
    """Real mzML loaders emit list-valued retention times (e.g. ``[0.017]``
    or ``[]``); export must normalize them instead of crashing.

    Regression: a real experimental mzML threw
    ``TypeError: float() argument must be a string or a real number, not
    'list'`` at export time after a successful search.
    """
    queries = [
        Spectrum(
            mz=np.array([100.0], dtype="float"),
            intensities=np.array([1.0], dtype="float"),
            metadata={"id": "q1", "precursor_mz": 180.0, "retention_time": [12.5]},
        ),
        Spectrum(
            mz=np.array([100.0], dtype="float"),
            intensities=np.array([1.0], dtype="float"),
            metadata={"id": "q2", "precursor_mz": 200.0, "retention_time": []},
        ),
    ]
    results = [{"query_id": "q1", "reference_id": "r1", "score": 0.95}]
    out_path = tmp_path / "list_rt_results.csv"

    io.save_match_results(results, out_path, query_spectra=queries)

    with open(out_path, newline="") as f:
        by_id = {row["query_id"]: row for row in csv.DictReader(f)}
    assert by_id["q1"]["query_retention_time"] == "12.5"
    assert by_id["q2"]["query_retention_time"] == ""


@pytest.mark.core
def test_save_match_results_retains_query_metadata_json(tmp_path):
    """Available query acquisition metadata is retained beside query identity."""
    queries = [
        Spectrum(
            mz=np.array([100.0], dtype="float"),
            intensities=np.array([1.0], dtype="float"),
            metadata={
                "id": "q1",
                "precursor_mz": 180.0,
                "instrument_type": "LC-ESI-QTOF",
                "collision_energy": "20 eV",
                "ionmode": "positive",
                "nested": {"missing": float("nan"), "values": np.array([1, 2])},
            },
        )
    ]
    results = [{"query_id": "q1", "reference_id": "r1", "score": 0.95}]
    out_path = tmp_path / "query_metadata_results.csv"

    io.save_match_results(results, out_path, query_spectra=queries)

    with open(out_path, newline="") as f:
        row = next(csv.DictReader(f))
    metadata = json.loads(row["query_metadata"])
    assert metadata["instrument_type"] == "LC-ESI-QTOF"
    assert metadata["collision_energy"] == "20 eV"
    assert metadata["ionmode"] == "positive"
    assert metadata["nested"] == {"missing": None, "values": [1, 2]}


def test_save_match_results_serializes_nested_score_breakdown(tmp_path):
    """Consensus/router results carry a dict ``score_breakdown``; Polars
    cannot write nested data to CSV, so it must be serialized to compact
    deterministic JSON — never dropped, never a crash (regression: the
    consensus engine crashed the whole run at export time)."""
    results = [
        {
            "query_id": "q1",
            "reference_id": "r1",
            "score": 0.5,
            "score_breakdown": {"cosine": 0.0, "modified_cosine": 1.0},
            "is_decoy": False,
        }
    ]
    out_path = tmp_path / "results.csv"

    io.save_match_results(results, out_path)

    assert out_path.exists()
    with open(out_path, newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows[0]["score_breakdown"] == '{"cosine":0.0,"modified_cosine":1.0}'
    assert rows[0]["score"] == "0.5"

    # The same dict must not break the mzTab-shaped exporter either.
    mztab_path = tmp_path / "results.mztab"
    io.save_match_results_to_mztab(results, mztab_path)
    assert '{"cosine":0.0,"modified_cosine":1.0}' in mztab_path.read_text()


@pytest.mark.core
def test_save_spectra_to_msp(tmp_path, mock_spectrum):
    out_path = tmp_path / "test.msp"

    with patch("matchms.exporting.save_as_msp") as mock_save:
        io.save_spectra_to_msp([mock_spectrum], out_path)

        mock_save.assert_called_once()
        args, _ = mock_save.call_args
        assert args[0] == [mock_spectrum]
        assert args[1] == str(out_path)


@pytest.mark.core
def test_save_spectra_to_mgf(tmp_path, mock_spectrum):
    out_path = tmp_path / "test.mgf"

    with patch("matchms.exporting.save_as_mgf") as mock_save:
        io.save_spectra_to_mgf([mock_spectrum], out_path)

        mock_save.assert_called_once()
        args, _ = mock_save.call_args
        assert args[0] == [mock_spectrum]
        assert args[1] == str(out_path)


@pytest.mark.core
def test_save_match_results_to_mztab(tmp_path):
    results = [{"query_id": "q1", "reference_id": "r1", "score": 0.95}]
    out_path = tmp_path / "results.mztab"

    io.save_match_results_to_mztab(results, out_path)

    assert out_path.exists()
    with open(out_path, "r") as f:
        content = f.read()
        assert "mzTab-version" not in content
        assert "NOT mzTab-M standards-conformant" in content
        assert "SMH\tquery_id\treference_id\tscore\tAnnotation_Status" in content
        assert "SML\tq1\tr1\t0.95\tMatched" in content
