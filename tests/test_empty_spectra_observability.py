"""Spectra emptied by peak processing must be visible, not silently unmatched.

Release-verification regression: the ``massflow init`` template enables an
absolute ``noise_threshold`` of 1000. Against a library and queries whose
intensities are scaled to a maximum of 999 (a common MSP convention), every
fragment peak was removed, the documented empty-spectrum policy kept the
zero-peak spectra, and the run "completed" with every query reported as
``Unknown`` and no warning that no spectral evidence remained.

The empty-spectrum *policy* (empty spectra survive processing) is unchanged;
these tests require that the loss is counted, warned about and flagged.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path

import numpy as np
import pytest
import yaml
from matchms import Spectrum
from matchms.exporting import save_as_msp
from pyteomics.mass import calculate_mass

from MassFlow.cheminformatics import compute_adduct_offset
from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.workflow import run_annotation_pipeline

pytestmark = [pytest.mark.core, pytest.mark.scientific]

_PROTON_OFFSET = compute_adduct_offset("[M+H]+")
assert _PROTON_OFFSET is not None
CAFFEINE_MH_MZ = calculate_mass(formula="C8H10N4O2") + _PROTON_OFFSET
# Relative intensities scaled to a maximum of 999, as in many MSP libraries.
CAFFEINE_PEAKS_999 = [
    (42.0344, 150.0),
    (83.0608, 420.0),
    (110.0717, 850.0),
    (138.0662, 999.0),
]


def _caffeine(identifier: str) -> Spectrum:
    """A caffeine [M+H]+ record with 999-scaled relative intensities."""
    return Spectrum(
        mz=np.array([mz for mz, _ in CAFFEINE_PEAKS_999], dtype=np.float64),
        intensities=np.array([i for _, i in CAFFEINE_PEAKS_999], dtype=np.float64),
        metadata={
            "id": identifier,
            "compound_name": "caffeine",
            "formula": "C8H10N4O2",
            "precursor_mz": CAFFEINE_MH_MZ,
            "adduct": "[M+H]+",
            "charge": 1,
        },
    )


def _run(tmp_path: Path, noise_threshold: float) -> tuple[list[dict[str, str]], dict]:
    """Annotate one caffeine query against one caffeine reference."""
    query_path = tmp_path / "queries.msp"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    save_as_msp([_caffeine("Q_caffeine")], str(query_path))
    save_as_msp([_caffeine("REF_caffeine")], str(library_path))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="msp"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(
            filter_by_intensity=True, noise_threshold=noise_threshold, min_peaks=1
        ),
    )
    run_annotation_pipeline(config)
    with open(output_dir / "queries_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    report = yaml.safe_load((output_dir / "queries_results.report.yaml").read_text())
    return rows, report


def test_control_threshold_below_intensity_scale_keeps_evidence(tmp_path: Path) -> None:
    """Positive control: a threshold under the intensity scale still matches."""
    rows, report = _run(tmp_path, noise_threshold=100.0)
    hits = [row for row in rows if row.get("reference_name")]
    assert len(hits) == 1
    assert float(hits[0]["score"]) == pytest.approx(1.0, abs=1e-9)
    assert "empty_query_spectra_after_processing" not in report["degraded_mode_flags"]


def test_absolute_threshold_above_scale_is_reported_not_silent(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """noise_threshold 1000 on 999-scaled data empties every spectrum, visibly."""
    with caplog.at_level(logging.WARNING):
        rows, report = _run(tmp_path, noise_threshold=1000.0)

    # Policy unchanged: the query is not rejected and yields no candidate.
    assert report["spectra_rejected"] == 0
    assert [row.get("reference_name") or "" for row in rows] == [""]
    # ...but the loss of all spectral evidence is explicit.
    assert report["status"] == "degraded"
    assert "empty_query_spectra_after_processing" in report["degraded_mode_flags"]
    assert any("no fragment peaks left" in warning for warning in report["warnings"])
    assert "1 of 1 reference spectra have no fragment peaks" in caplog.text


def test_db_build_reports_reference_spectra_emptied_by_processing(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """``massflow db build`` warns and records emptied references in lineage."""
    from typer.testing import CliRunner

    from MassFlow import cli
    from MassFlow.database import SpectralDatabase

    library_path = tmp_path / "library.msp"
    save_as_msp([_caffeine("REF_caffeine")], str(library_path))
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        yaml.safe_dump(
            {
                "project": {"output_directory": str(tmp_path / "results")},
                "input": {
                    "input_path": str(tmp_path / "queries.msp"),
                    "library_path": str(library_path),
                },
                "processing": {"filter_by_intensity": True, "noise_threshold": 1000.0},
            }
        )
    )
    db_path = tmp_path / "library.db"
    with caplog.at_level(logging.WARNING):
        result = CliRunner().invoke(
            cli.app,
            [
                "db",
                "build",
                "--input",
                str(library_path),
                "--output",
                str(db_path),
                "--config",
                str(config_path),
            ],
        )
    assert result.exit_code == 0, result.output
    # The CLI installs its own JSON log handler; accept either sink.
    assert "1 of 1 reference spectra have no fragment peaks" in (
        caplog.text + result.output
    )
    database = SpectralDatabase(db_path)
    try:
        builds = database.get_library_builds()
    finally:
        database.close()
    assert builds[-1]["details"] == {"empty_references_after_processing": 1}


def test_init_template_keeps_evidence_on_999_scaled_data(tmp_path: Path) -> None:
    """The generated ``massflow init`` template no longer empties 999-scaled data.

    This is the original failure: template plus 999-scaled MSP library and
    queries gave an all-``Unknown`` run. The template now leaves absolute
    intensity filtering off (the model default), so the caffeine query matches.
    """
    from typer.testing import CliRunner

    from MassFlow import cli

    template_path = tmp_path / "massflow_config.yaml"
    result = CliRunner().invoke(cli.app, ["init", "--output", str(template_path)])
    assert result.exit_code == 0, result.output

    query_path = tmp_path / "queries.msp"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    save_as_msp([_caffeine("Q_caffeine")], str(query_path))
    save_as_msp([_caffeine("REF_caffeine")], str(library_path))
    raw_config = yaml.safe_load(template_path.read_text())
    raw_config["project"]["output_directory"] = str(output_dir)
    raw_config["input"].update(
        {
            "input_path": str(query_path),
            "library_path": str(library_path),
            "format": "msp",
        }
    )
    config = MassFlowConfig(**raw_config)
    assert config.processing.filter_by_intensity is False
    run_annotation_pipeline(config)

    with open(output_dir / "queries_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    report = yaml.safe_load((output_dir / "queries_results.report.yaml").read_text())
    hits = [row for row in rows if row.get("reference_name")]
    assert len(hits) == 1
    assert float(hits[0]["score"]) == pytest.approx(1.0, abs=1e-9)
    assert "empty_query_spectra_after_processing" not in report["degraded_mode_flags"]


def test_isolated_empty_query_warns_without_degrading_the_file(tmp_path: Path) -> None:
    """One empty scan among evidence-bearing queries warns but is not degradation."""
    query_path = tmp_path / "queries.msp"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    faint = _caffeine("Q_faint")
    faint = Spectrum(
        mz=faint.peaks.mz,
        intensities=np.full(faint.peaks.mz.size, 10.0, dtype=np.float64),
        metadata=faint.metadata,
    )
    save_as_msp([_caffeine("Q_caffeine"), faint], str(query_path))
    save_as_msp([_caffeine("REF_caffeine")], str(library_path))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="msp"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(
            filter_by_intensity=True, noise_threshold=100.0, min_peaks=1
        ),
    )
    run_annotation_pipeline(config)
    report = yaml.safe_load((output_dir / "queries_results.report.yaml").read_text())
    assert any("1 of 2 query spectra" in warning for warning in report["warnings"])
    assert "empty_query_spectra_after_processing" not in report["degraded_mode_flags"]
