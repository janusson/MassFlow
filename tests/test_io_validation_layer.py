import logging
from pathlib import Path

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.diagnostics import DiagnosticReason, DiagnosticStage, RejectionEvent
from MassFlow.io import (
    UnsupportedVendorFormatError,
    _validate_spectra_iterator,
    load_spectra,
)
from MassFlow.log_config import setup_structured_logging

MALFORMED_MGF_CONTENT = """
BEGIN IONS
PEPMASS=100.0
SCANS=1
TITLE=Valid Spectrum 1
101.0 10.0
102.0 20.0
END IONS

BEGIN IONS
PEPMASS=200.0
SCANS=2
TITLE=Invalid Spectrum - Non-positive Intensity
201.0 10.0
202.0 -5.0
END IONS

BEGIN IONS
PEPMASS=300.0
SCANS=3
TITLE=Invalid Spectrum - Empty Peaks
END IONS

BEGIN IONS
PEPMASS=0
SCANS=4
TITLE=Invalid Spectrum - Zero Precursor
401.0 10.0
402.0 20.0
END IONS

BEGIN IONS
SCANS=5
TITLE=Invalid Spectrum - Missing Precursor
501.0 10.0
502.0 20.0
END IONS

BEGIN IONS
PEPMASS=600.0
SCANS=6
TITLE=Valid Spectrum 2
601.0 10.0
602.0 20.0
END IONS
"""


@pytest.fixture
def malformed_mgf_file(tmp_path: Path) -> Path:
    """Creates a temporary MGF file with both valid and invalid spectra."""
    mgf_file = tmp_path / "test.mgf"
    mgf_file.write_text(MALFORMED_MGF_CONTENT)
    return mgf_file


def test_validation_layer_quarantines_junk_spectra(
    malformed_mgf_file: Path, tmp_path: Path
):
    """
    Verify that the I/O validation layer correctly identifies, logs,
    and filters out malformed spectra.
    """
    # Configure logging to capture quarantine logs in the temp directory
    setup_structured_logging()
    quarantine_log_path = tmp_path / "massflow_quarantine.log"
    if quarantine_log_path.exists():
        quarantine_log_path.unlink()

    # Link quarantine logger to a file in the temp directory
    q_logger = logging.getLogger("quarantine")
    # Remove existing handlers to avoid duplicates from previous test runs
    for handler in list(q_logger.handlers):
        q_logger.removeHandler(handler)
    q_handler = logging.FileHandler(quarantine_log_path)
    q_logger.addHandler(q_handler)

    # Load spectra from the malformed file
    spectra = list(load_spectra(malformed_mgf_file))

    # 1. Assert that only the valid spectra were loaded
    assert len(spectra) == 2
    valid_scans = {s.get("scans") for s in spectra}
    assert valid_scans == {"1", "6"}

    # 2. Assert that the quarantine log was created and contains the correct messages
    assert quarantine_log_path.exists()
    log_content = quarantine_log_path.read_text()

    assert "Quarantined Spectrum" in log_content
    assert "SCANS=2 | Reason: Contains non-positive intensity values" in log_content
    assert "SCANS=3 | Reason: Empty peak arrays" in log_content
    assert "SCANS=4 | Reason: Non-positive precursor_mz: 0.0" in log_content
    assert "SCANS=5 | Reason: Missing precursor_mz" in log_content

    # Clean up the log file and handler
    quarantine_log_path.unlink()
    q_logger.removeHandler(q_handler)


def test_unsupported_vendor_format_raises_error(tmp_path):
    """Test that loading a proprietary file format raises the correct error."""
    raw_file = tmp_path / "test.raw"
    raw_file.touch()
    with pytest.raises(UnsupportedVendorFormatError):
        list(load_spectra(raw_file))


@pytest.mark.parametrize(
    "precursor_mz",
    [
        pytest.param(float("nan"), id="nan"),
        pytest.param(float("inf"), id="positive-infinity"),
        pytest.param(float("-inf"), id="negative-infinity"),
    ],
)
def test_validation_quarantines_nonfinite_precursor_and_reports_reason(
    tmp_path: Path, precursor_mz: float
) -> None:
    source = tmp_path / "nonfinite.mgf"
    source.touch()
    spectrum = Spectrum(
        mz=np.array([100.0], dtype=np.float64),
        intensities=np.array([1.0], dtype=np.float64),
        metadata={"id": "nonfinite", "precursor_mz": precursor_mz},
    )
    rejected: list[str] = []

    accepted = list(_validate_spectra_iterator([spectrum], source, rejected.append))

    assert accepted == []
    assert rejected == [f"Non-finite precursor_mz: {precursor_mz}"]


def test_load_spectra_file_not_found():
    """Test that a non-existent file raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError):
        list(load_spectra(Path("nonexistent.mgf")))


@pytest.mark.parametrize(
    "intensities",
    [
        pytest.param([1.0, float("nan"), 2.0], id="nan"),
        pytest.param([1.0, float("inf"), 2.0], id="positive-infinity"),
        pytest.param([1.0, float("-inf"), 2.0], id="negative-infinity"),
    ],
)
def test_validation_quarantines_nonfinite_intensity_and_reports_reason(
    tmp_path: Path, intensities: list[float]
) -> None:
    """A non-finite intensity must never reach base-peak normalization.

    Normalization divides by the largest intensity, so an infinite intensity
    normalized every peak to ``0`` or ``NaN`` and the spectrum then produced
    ``NaN`` similarity scores: no result row, no rejection reason, no count.
    """
    spectrum = Spectrum(
        mz=np.array([100.0, 150.0, 200.0], dtype=np.float64),
        intensities=np.array(intensities, dtype=np.float64),
        metadata={"id": "nonfinite-intensity", "precursor_mz": 250.0},
        metadata_harmonization=False,
    )
    rejected: list[str] = []
    events: list[RejectionEvent] = []

    accepted = list(
        _validate_spectra_iterator(
            [spectrum], tmp_path / "input.msp", rejected.append, events.append
        )
    )

    assert accepted == []
    assert rejected == ["Non-finite intensity values"]
    assert events[0].reason is DiagnosticReason.INTENSITY_NONFINITE
    assert events[0].stage is DiagnosticStage.INPUT_VALIDATION
    assert events[0].spectrum_id == "nonfinite-intensity"


def test_validation_quarantines_nonfinite_fragment_mz(tmp_path: Path) -> None:
    """An infinite fragment m/z is accepted by the monotonic check today.

    ``mz = [100, 150, inf]`` has a non-negative difference array, so ordering
    alone does not reject it (a ``NaN`` m/z cannot even be represented: matchms
    ``Fragments`` rejects the array as out of order).
    """
    spectrum = Spectrum(
        mz=np.array([100.0, 150.0, float("inf")], dtype=np.float64),
        intensities=np.array([1.0, 2.0, 3.0], dtype=np.float64),
        metadata={"id": "nonfinite-mz", "precursor_mz": 250.0},
        metadata_harmonization=False,
    )
    rejected: list[str] = []
    events: list[RejectionEvent] = []

    accepted = list(
        _validate_spectra_iterator(
            [spectrum], tmp_path / "input.msp", rejected.append, events.append
        )
    )

    assert accepted == []
    assert rejected == ["Non-finite fragment m/z values"]
    assert events[0].reason is DiagnosticReason.FRAGMENT_MZ_NONFINITE
    assert events[0].stage is DiagnosticStage.INPUT_VALIDATION
    assert events[0].spectrum_id == "nonfinite-mz"


def test_mgf_quarantines_nonfinite_peaks_without_dropping_valid_records(tmp_path: Path):
    path = tmp_path / "queries.mgf"
    path.write_text(
        "BEGIN IONS\nPEPMASS=250\nID=nonfinite-intensity\n"
        "100 10\n150 inf\n200 20\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=250\nID=nonfinite-mz\n"
        "100 10\n150 30\ninf 20\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=250\nID=valid\n"
        "100 10\n150 30\n200 20\nEND IONS\n"
    )
    rejected: list[str] = []

    accepted = list(load_spectra(path, rejection_reporter=rejected.append))

    assert [spectrum.get("id") for spectrum in accepted] == ["valid"]
    assert accepted[0].get("massflow_source_index") == 2
    assert rejected == [
        "Non-finite intensity values",
        "Non-finite fragment m/z values",
    ]
