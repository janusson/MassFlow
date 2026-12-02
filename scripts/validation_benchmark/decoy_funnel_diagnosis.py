"""Deterministic zero-decoy funnel diagnosis for issues #68 and #91.

This is analysis-only tooling. It builds real ``matchms`` spectra, runs the
real :class:`MassFlow.similarity.SimilarityEngine`, and reports the engine's
own stage counters (``retrieval_diagnostics``, ``decoy_diagnostics``) plus
:func:`MassFlow.confidence.assess_confidence`. It never changes thresholds,
generates decoy hits, imputes significance, or alters FDR arithmetic.

The cases separate the three hypotheses in #68:

* decoys were never generated or scored (plumbing),
* the precursor gate removed candidate pairs,
* the score or matched-peak gate removed decoys before target-decoy
  competition.

A final pipeline section runs the committed synthetic validation fixture
through ``run_annotation_pipeline`` and the CLI to verify that an empty decoy
null is reported as ``fdr_uncalibrated`` / ``unavailable`` in results, the
report sidecar, the CSV, and terminal output.

Command
-------
::

    uv run python -m scripts.validation_benchmark.decoy_funnel_diagnosis \
        --output /tmp/decoy-diagnosis.json
"""

from __future__ import annotations

import argparse
import json
import math
import tempfile
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import yaml
from matchms import Spectrum
from typer.testing import CliRunner

from MassFlow import cli
from MassFlow.confidence import assess_confidence
from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.similarity import SimilarityEngine, generate_decoys
from MassFlow.workflow import run_annotation_pipeline

REFERENCE_MZ = np.array([100.0, 150.0, 200.0], dtype=np.float64)
REFERENCE_INTENSITIES = np.array([1.0, 0.8, 0.6], dtype=np.float64)


def _spectrum(
    identifier: str,
    mz: np.ndarray | Sequence[float],
    intensities: np.ndarray | Sequence[float],
    precursor_mz: float,
) -> Spectrum:
    """Build a deterministic float64 positive-mode spectrum."""
    order = np.argsort(np.asarray(mz, dtype=np.float64))
    return Spectrum(
        mz=np.asarray(mz, dtype=np.float64)[order],
        intensities=np.asarray(intensities, dtype=np.float64)[order],
        metadata={
            "id": identifier,
            "precursor_mz": float(precursor_mz),
            "ionmode": "positive",
            "charge": 1,
            "adduct": "[M+H]+",
        },
        metadata_harmonization=False,
    )


def _merge_peaks(
    *groups: tuple[np.ndarray | Sequence[float], np.ndarray | Sequence[float]],
) -> tuple[np.ndarray, np.ndarray]:
    """Concatenate peak lists and return them sorted by m/z."""
    mz = np.concatenate([np.asarray(group[0], dtype=np.float64) for group in groups])
    intensities = np.concatenate(
        [np.asarray(group[1], dtype=np.float64) for group in groups]
    )
    order = np.argsort(mz)
    return mz[order], intensities[order]


def _diagnostic_view(spectrum: Spectrum, counters: dict[str, Any]) -> dict[str, Any]:
    """Select the sequential stage counters that explain the funnel."""
    fields = (
        "reference_pairs_total",
        "prefilter_pairs",
        "scored_pairs",
        "score_threshold_pass_pairs",
        "matched_peak_pass_pairs",
        "polarity_compatible_pairs",
        "rt_eligible_pairs",
        "eligible_before_top_n",
        "returned_by_search",
    )
    return {field: int(counters.get(field, 0)) for field in fields}


def _case(
    name: str,
    notes: str,
    query: Spectrum,
    reference: Spectrum,
    *,
    algorithm: str,
    min_score: float,
    min_matched_peaks: int,
    ms1_tolerance: float = 0.02,
    include_decoys: bool = True,
) -> dict[str, Any]:
    """Run one deterministic engine case and capture stage counts."""
    config = SimilarityConfig(
        algorithm=algorithm,  # type: ignore[arg-type]
        min_score=min_score,
        min_matched_peaks=min_matched_peaks,
        ms1_tolerance=ms1_tolerance,
        ms2_tolerance=0.02,
        collect_retrieval_diagnostics=True,
    )
    engine = SimilarityEngine(config)
    results = engine.search([query], [reference], include_decoys=include_decoys)
    funnel = engine.retrieval_diagnostics["queries"][str(query.get("id"))]
    confidence = assess_confidence(results)
    return {
        "case": name,
        "notes": notes,
        "algorithm": algorithm,
        "gates": {
            "min_score": min_score,
            "min_matched_peaks": min_matched_peaks,
            "ms1_tolerance": ms1_tolerance,
            "include_decoys": include_decoys,
        },
        "reference_pairs": {"target": 1, "decoy": 1 if include_decoys else 0},
        "target": _diagnostic_view(reference, funnel["target"]),
        "decoy": _diagnostic_view(reference, funnel["decoy"]),
        "decoy_diagnostics": engine.decoy_diagnostics,
        "returned_hits": {
            "target": sum(1 for result in results if not result["is_decoy"]),
            "decoy": sum(1 for result in results if result["is_decoy"]),
            "scores": sorted(
                [
                    {
                        "is_decoy": bool(result["is_decoy"]),
                        "score": round(float(result["score"]), 6),
                        "matched_peaks": int(result["matched_peaks"]),
                    }
                    for result in results
                ],
                key=lambda item: (item["is_decoy"], -item["score"]),
            ),
        },
        "confidence": {
            "state": confidence.state,
            "summary": confidence.summary,
            "limitations": list(confidence.limitations),
        },
        "terminal_outcome": funnel["terminal_outcome"],
    }


def run_engine_cases() -> list[dict[str, Any]]:
    """Run the deterministic scenario table."""
    reference = _spectrum("ref", REFERENCE_MZ, REFERENCE_INTENSITIES, 250.0)
    decoy = generate_decoys([reference], random_seed=42, mz_shift_da=1.0)[0]
    decoy_mz = np.asarray(decoy.peaks.mz, dtype=np.float64)
    decoy_intensities = np.asarray(decoy.peaks.intensities, dtype=np.float64)

    cases: list[dict[str, Any]] = []

    # 1. Decoys generated and scored, but no decoy survives the default gates.
    cases.append(
        _case(
            "target_survives_decoy_gated_out",
            "Query equals the target; the jittered decoy shares no fragment at 0.02 Da.",
            _spectrum("q1", REFERENCE_MZ, REFERENCE_INTENSITIES, 250.0),
            reference,
            algorithm="cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )

    # 2. Target and decoy both survive: nonzero target-decoy competition.
    compete_mz, compete_int = _merge_peaks(
        (REFERENCE_MZ, REFERENCE_INTENSITIES),
        (decoy_mz, decoy_intensities),
    )
    cases.append(
        _case(
            "target_and_decoy_compete",
            "Query carries the target peaks and the generated-decoy peaks; both survive.",
            _spectrum("q2", compete_mz, compete_int, 250.0),
            reference,
            algorithm="cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )

    # 3. Precursor-ineligible query: the MS1 window removes every pair.
    cases.append(
        _case(
            "precursor_window_removes_pairs",
            "Query precursor 500 vs reference/decoy precursor 250, outside the 0.02 Da window.",
            _spectrum("q3", REFERENCE_MZ, REFERENCE_INTENSITIES, 500.0),
            reference,
            algorithm="cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )

    # 4. Decoy scores above zero but matches fewer than min_matched_peaks.
    query_mz, query_int = _merge_peaks(
        (REFERENCE_MZ, REFERENCE_INTENSITIES),
        (decoy_mz[:2], decoy_intensities[:2]),
    )
    cases.append(
        _case(
            "decoy_fails_matched_peaks",
            "Query contains two of three decoy peaks; target has three matches.",
            _spectrum("q4", query_mz, query_int, 250.0),
            reference,
            algorithm="cosine",
            min_score=0.0,
            min_matched_peaks=3,
        )
    )

    # 5. Decoy matches every peak but scores below min_score.
    query_mz, query_int = _merge_peaks(
        (REFERENCE_MZ, REFERENCE_INTENSITIES),
        (decoy_mz, decoy_intensities * 0.01),
    )
    cases.append(
        _case(
            "decoy_fails_score",
            "Query contains all decoy peaks at 1% intensity; three matches but score < 0.6.",
            _spectrum("q5", query_mz, query_int, 250.0),
            reference,
            algorithm="cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )

    # 6. Target and decoy tie at the same score; tie handling must not invent
    #    a decoy competition that the gates did not create.
    cases.append(
        _case(
            "tied_target_and_decoy",
            "Same construction as case 2; target and decoy scores are equal.",
            _spectrum("q6", compete_mz, compete_int, 250.0),
            reference,
            algorithm="cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )

    # 7. Modified-cosine path: decoys are generated from the target and the
    #    same empty-null handling applies when the decoy does not compete.
    cases.append(
        _case(
            "modified_cosine_target_only",
            "Modified cosine on the target-only query; verify the same funnel and empty-null semantics.",
            _spectrum("q7", REFERENCE_MZ, REFERENCE_INTENSITIES, 250.0),
            reference,
            algorithm="modified_cosine",
            min_score=0.6,
            min_matched_peaks=3,
        )
    )
    return cases


def _json_safe(value: Any) -> Any:
    """Replace NaN/inf with ``None`` for strict JSON output."""
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, (np.floating, float)):
        numeric = float(value)
        return numeric if math.isfinite(numeric) else None
    if isinstance(value, (np.integer,)):
        return int(value)
    return value


def run_pipeline_communication() -> dict[str, Any]:
    """Run the committed synthetic fixture through the pipeline and CLI."""
    fixture = Path("tests/scientific_validation").resolve()
    temporary = Path(tempfile.mkdtemp(prefix="decoy-diagnosis-"))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=temporary),
        input=InputConfig(
            input_path=fixture / "ground_truth_experiment.msp",
            library_path=fixture / "ground_truth_library.msp",
            format="msp",
        ),
        processing=ProcessingConfig(min_peaks=1),
        similarity=SimilarityConfig(
            algorithm="cosine",
            min_score=0.0,
            min_matched_peaks=1,
            fdr_threshold=0.01,
            ms1_tolerance=0.5,
            ms2_tolerance=0.02,
            collect_retrieval_diagnostics=True,
        ),
    )
    config_path = temporary / "config.yaml"
    config_path.write_text(yaml.safe_dump(config.model_dump(mode="json")))

    result = run_annotation_pipeline(config, config_path=str(config_path))[0]
    report_path = temporary / "ground_truth_experiment_results.report.yaml"
    report = yaml.safe_load(report_path.read_text())
    csv_text = (temporary / "ground_truth_experiment_results.csv").read_text()

    rerun = temporary / "cli"
    rerun.mkdir()
    config.project.output_directory = rerun
    config_path.write_text(yaml.safe_dump(config.model_dump(mode="json")))
    cli_result = CliRunner().invoke(cli.app, ["annotate", "--config", str(config_path)])

    return {
        "status": result.status,
        "degraded_mode_flags": result.degraded_mode_flags,
        "warnings": result.warnings,
        "fdr_summary": result.fdr_summary,
        "confidence_summary": result.confidence_summary,
        "report_degraded_mode_flags": report.get("degraded_mode_flags"),
        "report_fdr": report.get("fdr"),
        "report_confidence": report.get("confidence"),
        "csv_has_uncalibrated_label": "Uncalibrated" in csv_text,
        "csv_confidence_state_unavailable": "unavailable" in csv_text,
        "cli_exit_code": cli_result.exit_code,
        "cli_mentions_degraded": "DEGRADED" in cli_result.stdout,
        "cli_mentions_fdr_uncalibrated": "fdr_uncalibrated" in cli_result.stdout,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()

    payload = {
        "schema_version": 1,
        "diagnosis": "issue-68-issue-91-zero-decoy-funnel",
        "measurement_kind": "controlled_synthetic_reproduction",
        "limitations": [
            "Synthetic construction, not the unavailable historical real-world run.",
            "A nonempty decoy null is not proof of exchangeability; empirical calibration remains owned by #126.",
            "No threshold, decoy generator, FDR arithmetic or production default was changed.",
        ],
        "engine_cases": run_engine_cases(),
        "pipeline_communication": run_pipeline_communication(),
    }
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_text(
        json.dumps(_json_safe(payload), indent=2, sort_keys=True, allow_nan=False)
        + "\n"
    )


if __name__ == "__main__":
    main()
