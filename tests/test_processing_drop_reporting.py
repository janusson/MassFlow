"""Spectra removed by configured processing must be reported, not silently lost.

A file in which only some query spectra are dropped by processing used to record
the loss solely as a merged ``spectra_rejected`` count. That count does not show
that configured filters, rather than input validation, removed searchable data.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml
from matchms import Spectrum
from matchms.exporting import save_as_mgf, save_as_msp

from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.workflow import run_annotation_pipeline


def _spectrum(name: str, intensity: float) -> Spectrum:
    """Build a three-peak spectrum whose peaks all share one intensity."""
    return Spectrum(
        mz=np.array([100.0, 150.0, 200.0], dtype=np.float64),
        intensities=np.full(3, intensity, dtype=np.float64),
        metadata={
            "id": name,
            "compound_name": name,
            "precursor_mz": 250.0,
            "charge": 1,
        },
    )


def _run(tmp_path: Path, query_spectra: list[Spectrum]):
    """Run the cosine pipeline with an intensity filter that empties weak spectra."""
    query = tmp_path / "query.mgf"
    library = tmp_path / "library.msp"
    save_as_mgf(query_spectra, str(query))
    save_as_msp([_spectrum("ref-high", 100.0)], str(library))
    output = tmp_path / "results"
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output),
        input=InputConfig(input_path=query, library_path=library, format="mgf"),
        processing=ProcessingConfig(
            filter_by_intensity=True,
            noise_threshold=10.0,
            filter_min_peaks=True,
            min_peaks=3,
        ),
        similarity=SimilarityConfig(
            algorithm="cosine", fdr_threshold=1.0, min_score=0.1
        ),
    )
    return run_annotation_pipeline(config)[0], output


def test_partial_processing_drop_is_reported_as_a_warning(tmp_path: Path) -> None:
    result, output = _run(tmp_path, [_spectrum("low", 1.0), _spectrum("high", 100.0)])

    assert result.status != "failed"
    assert result.spectra_loaded == 2
    assert result.spectra_rejected == 1
    drop_warnings = [w for w in result.warnings if "dropped by processing" in w]
    assert len(drop_warnings) == 1
    assert drop_warnings[0].startswith("1 of 2 validated query spectra")
    assert "0 input-validation rejection(s)" in drop_warnings[0]

    report = yaml.safe_load((output / "query_results.report.yaml").read_text())
    assert any("dropped by processing" in w for w in report["warnings"])
    assert (output / "query_results.csv").exists()


def test_no_processing_drop_adds_no_drop_warning(tmp_path: Path) -> None:
    result, _ = _run(tmp_path, [_spectrum("high", 100.0)])

    assert result.spectra_rejected == 0
    assert not any("dropped by processing" in w for w in result.warnings)


def test_total_processing_drop_remains_a_file_failure(tmp_path: Path) -> None:
    result, output = _run(tmp_path, [_spectrum("low", 1.0)])

    assert result.status == "failed"
    assert "1 dropped by processing" in result.fatal_errors[0]
    assert not (output / "query_results.csv").exists()
