"""End-to-end workflow coverage for the entropy search and assignment export.

SYNTHETIC spectra; this is a plumbing and export contract test, not an
identification study.
"""

import json

import numpy as np
import polars as pl
import pytest
import yaml
from matchms import Spectrum
from matchms.exporting import save_as_mgf, save_as_msp

from MassFlow.config import (
    ExportConfig,
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.workflow import run_annotation_pipeline

pytestmark = pytest.mark.scientific


def _spectrum(mz, intensity, name, precursor_mz):
    return Spectrum(
        mz=np.array(mz, dtype=np.float64),
        intensities=np.array(intensity, dtype=np.float64),
        metadata={"compound_name": name, "precursor_mz": precursor_mz},
    )


def test_entropy_workflow_exports_assignments_and_provenance(tmp_path):
    query = _spectrum(
        [100.0, 150.0, 200.0, 250.0, 300.0],
        [1.0, 2.0, 3.0, 2.0, 1.0],
        "query",
        400.0,
    )
    reference = _spectrum(
        [100.0, 150.0, 200.0, 250.0, 300.0],
        [1.0, 2.0, 3.0, 2.0, 1.0],
        "reference",
        400.0,
    )
    query_path = tmp_path / "query.mgf"
    library_path = tmp_path / "library.msp"
    save_as_mgf([query], str(query_path))
    save_as_msp([reference], str(library_path))

    output_directory = tmp_path / "results"
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_directory),
        input=InputConfig(input_path=query_path, library_path=library_path),
        processing=ProcessingConfig(
            filter_min_peaks=False,
            min_peaks=1,
            normalize_intensity=True,
        ),
        similarity=SimilarityConfig(
            algorithm="spectral_entropy",
            search_domain="identity",
            spectral_entropy_weighted=True,
            spectral_entropy_noise_threshold=0.0,
            ms1_tolerance=0.02,
            ms2_tolerance=0.02,
            min_score=0.5,
            min_matched_peaks=3,
            fdr_threshold=1.0,
            peak_assignment_top_n=2,
        ),
        export=ExportConfig(format="csv"),
    )
    results = run_annotation_pipeline(config)

    assert len(results) == 1
    # One synthetic match cannot supply a decoy null; the run is explicitly
    # degraded (uncalibrated), not failed.
    assert results[0].status in {"completed", "degraded"}
    assert results[0].hits_produced >= 1

    frame = pl.read_csv(results[0].output_path)
    row = frame.row(0, named=True)
    assert row["similarity_algorithm"] == "spectral_entropy"
    assert row["search_domain"] == "identity"
    assignments = json.loads(row["peak_assignments"])
    assert assignments["status"] == "available"
    assert assignments["score_reproduced"] is True
    assert assignments["matched_peaks"] == row["matched_peaks"]

    report_path = next(output_directory.glob("*_results.report.yaml"))
    report = yaml.safe_load(report_path.read_text())
    assert report["search_semantics"]["algorithm"] == "spectral_entropy"
    assert report["search_semantics"]["effective_search_domain"] == "identity"
    assert report["search_semantics"]["spectral_entropy"]["weighted"] is True

    provenance = json.loads((output_directory / "run_provenance.json").read_text())
    assert provenance["search_semantics"]["algorithm"] == "spectral_entropy"
    assert provenance["search_semantics"]["effective_search_domain"] == "identity"
