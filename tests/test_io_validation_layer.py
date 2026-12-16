import logging
from pathlib import Path

import numpy as np
import pytest
from matchms import Spectrum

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


@pytest.mark.parametrize(
    ("mz_values", "intensities", "expected_reason"),
    [
        pytest.param(
            [float("nan")], [1.0], "Contains non-finite m/z values", id="single-nan-mz"
        ),
        pytest.param(
            [100.0, float("inf")],
            [1.0, 2.0],
            "Contains non-finite m/z values",
            id="multi-inf-mz",
        ),
        pytest.param(
            [0.0], [1.0], "Contains non-positive m/z values", id="single-zero-mz"
        ),
        pytest.param(
            [-5.0, 100.0],
            [1.0, 2.0],
            "Contains non-positive m/z values",
            id="multi-negative-mz",
        ),
        pytest.param(
            [100.0],
            [float("inf")],
            "Contains non-finite intensity values",
            id="single-inf-intensity",
        ),
        pytest.param(
            [100.0, 200.0],
            [float("inf"), 1.0],
            "Contains non-finite intensity values",
            id="multi-inf-intensity",
        ),
        pytest.param(
            [100.0],
            [float("nan")],
            "Contains non-finite intensity values",
            id="single-nan-intensity",
        ),
    ],
)
def test_validation_quarantines_malformed_peak_arrays(
    tmp_path: Path,
    mz_values: list[float],
    intensities: list[float],
    expected_reason: str,
) -> None:
    """Synthetic malformed peaks must be rejected for single- and multi-peak spectra."""
    source = tmp_path / "synthetic_malformed_peaks.mgf"
    source.touch()
    spectrum = Spectrum(
        mz=np.asarray(mz_values, dtype=np.float64),
        intensities=np.asarray(intensities, dtype=np.float64),
        metadata={"id": "malformed-peaks", "precursor_mz": 200.0},
    )
    rejected: list[str] = []

    accepted = list(_validate_spectra_iterator([spectrum], source, rejected.append))

    assert accepted == []
    assert rejected == [expected_reason]


def test_load_spectra_quarantines_malformed_synthetic_peak_arrays(
    tmp_path: Path,
) -> None:
    """Malformed peak values parsed from an open format must not reach search."""
    source = tmp_path / "synthetic_malformed_peaks.mgf"
    source.write_text(
        """
BEGIN IONS
PEPMASS=200.0
SCANS=1
TITLE=Synthetic negative m/z
-5.0 10.0
100.0 20.0
END IONS

BEGIN IONS
PEPMASS=200.0
SCANS=2
TITLE=Synthetic zero m/z
0.0 10.0
END IONS

BEGIN IONS
PEPMASS=200.0
SCANS=3
TITLE=Synthetic infinite m/z
inf 10.0
END IONS

BEGIN IONS
PEPMASS=200.0
SCANS=4
TITLE=Synthetic infinite intensity
100.0 inf
END IONS

BEGIN IONS
PEPMASS=200.0
SCANS=5
TITLE=Synthetic valid spectrum
100.0 10.0
END IONS
"""
    )
    rejected: list[str] = []

    accepted = list(load_spectra(source, rejection_reporter=rejected.append))

    assert [spectrum.get("scans") for spectrum in accepted] == ["5"]
    assert rejected == [
        "Contains non-positive m/z values",
        "Contains non-positive m/z values",
        "Contains non-finite m/z values",
        "Contains non-finite intensity values",
    ]


def test_load_spectra_file_not_found():
    """Test that a non-existent file raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError):
        list(load_spectra(Path("nonexistent.mgf")))
