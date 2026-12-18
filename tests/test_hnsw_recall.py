"""Tests for the HNSW recall diagnostic helpers and enforcement (#130)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from MassFlow import hnsw as hnsw_module
from scripts.validation_benchmark import hnsw_recall

_HAS_HNSWLIB = hnsw_module._HAS_HNSWLIB


class TestEvaluateCandidateSets:
    """Recall accounting against exhaustive hit pairs."""

    def test_missed_pairs_are_ranked_and_thresholded(self) -> None:
        """Per-query missed eligible pairs keep exact scores and ranks."""
        exact = {
            "q0": {"r_high": 0.95, "r_mid": 0.72, "r_miss": 0.61, "r_low": 0.4},
            "q1": {"r_other": 0.80},
        }
        retrieved = {
            "q0": ["r_high", "r_high", "r_miss"],
            "q1": ["r_noise"],
        }
        report = hnsw_recall.evaluate_candidate_sets(
            ["q0", "q1"], exact, retrieved, [0.6, 0.9]
        )
        first = report["thresholds"][0]
        assert first["threshold"] == 0.6
        assert first["exact_hit_pairs"] == 4
        assert first["retrieved_hit_pairs"] == 2
        assert first["micro_candidate_recall"] == pytest.approx(0.5)
        assert first["queries_with_exact_hits"] == 2
        assert first["top1_exact_hit_retrieved"] == 1
        assert first["top1_hit_recall"] == pytest.approx(0.5)

        q0, q1 = first["per_query"]
        assert q0["query_id"] == "q0"
        assert q0["exact_hits"] == 3
        assert q0["retrieved_hits"] == 2
        assert q0["missed_pairs"] == [
            {"reference_id": "r_mid", "exact_score": 0.72, "exact_rank": 2}
        ]
        assert q0["top1_retrieved"] is True
        assert q1["exact_hits"] == 1
        assert q1["candidate_recall"] == 0.0
        assert q1["missed_pairs"] == [
            {"reference_id": "r_other", "exact_score": 0.80, "exact_rank": 1}
        ]
        assert q1["top1_retrieved"] is False

        second = report["thresholds"][1]
        assert second["exact_hit_pairs"] == 1
        assert second["retrieved_hit_pairs"] == 1
        assert second["per_query"][0]["exact_hits"] == 1
        assert second["per_query"][0]["missed_pairs"] == []

    def test_zero_exact_hits_yield_null_recall(self) -> None:
        """No exact eligible pairs gives None rates, not a fabricated zero."""
        report = hnsw_recall.evaluate_candidate_sets(
            ["q0"], {"q0": {}}, {"q0": ["r0"]}, [0.6]
        )
        threshold = report["thresholds"][0]
        assert threshold["exact_hit_pairs"] == 0
        assert threshold["micro_candidate_recall"] is None
        assert threshold["mean_query_candidate_recall"] is None
        assert threshold["top1_hit_recall"] is None
        assert threshold["per_query"][0]["candidate_recall"] is None
        assert threshold["per_query"][0]["missed_pairs"] == []


class TestSyntheticCohort:
    """Deterministic synthetic edge cases."""

    def test_covers_mixed_frames_adducts_and_duplicate_identity(self) -> None:
        """Synthetic set has mixed frames/adducts and duplicate identities."""
        queries, references, description = hnsw_recall.build_synthetic_cohort()
        assert len(queries) >= 5
        assert len(references) >= 20
        reference_ids = [str(reference.get("id")) for reference in references]
        assert len(reference_ids) == len(set(reference_ids))
        assert len({str(q.get("id")) for q in queries}) == len(queries)
        adducts = {str(reference.get("adduct")) for reference in references}
        assert {"[M+H]+", "[M+Na]+", "[M-H]-"} <= adducts
        ionmodes = {str(reference.get("ionmode")) for reference in references}
        assert ionmodes == {"positive", "negative"}
        inchikeys = [reference.get("inchikey") for reference in references]
        assert len(inchikeys) > len(set(inchikeys))
        assert (
            "duplicate_chemical_identity_distinct_record_ids"
            in description["edge_cases"]
        )
        assert description["duplicate_record_ids_rejected"] is True
        for spectrum in [*queries, *references]:
            assert spectrum.peaks.mz.dtype == np.float64
            assert spectrum.peaks.intensities.dtype == np.float64


class TestMeasuredCohortGuards:
    """Frozen measured-cohort verification and dev-only sweep guard."""

    def test_measured_sweep_is_rejected(self, tmp_path: Path) -> None:
        """A measured-cohort sweep is refused before any scoring occurs."""
        arguments = hnsw_recall.parse_arguments(
            [
                "measure",
                "--cohort",
                "measured",
                "--query-mgf",
                str(tmp_path / "query.mgf"),
                "--library-msp",
                str(tmp_path / "library.msp"),
                "--bin-widths",
                "1.0",
                "--output",
                str(tmp_path / "out.json"),
            ]
        )
        with pytest.raises(ValueError, match="development cohorts only"):
            hnsw_recall.measure(arguments)

    def test_measured_hash_mismatch_rejected(self, tmp_path: Path) -> None:
        """Pinned cohort hashes are verified before loading spectra."""
        query_path = tmp_path / "query.mgf"
        library_path = tmp_path / "library.msp"
        query_path.write_text("dummy")
        library_path.write_text("dummy")
        with pytest.raises(ValueError, match="query.mgf SHA-256 mismatch"):
            hnsw_recall.load_measured_cohort(
                query_path,
                library_path,
                expected_query_sha256="0" * 64,
            )


@pytest.mark.skipif(not _HAS_HNSWLIB, reason="hnswlib not installed")
@pytest.mark.optional
class TestRecallMeasurementEndToEnd:
    """Synthetic end-to-end output contract."""

    def test_synthetic_output_declares_approximation_scope(
        self, tmp_path: Path
    ) -> None:
        """Output states approximate retrieval and post-retrieval rescoring."""
        output = tmp_path / "recall.json"
        arguments = hnsw_recall.parse_arguments(
            [
                "measure",
                "--cohort",
                "synthetic",
                "--bin-widths",
                "1.0",
                "--k-values",
                "50",
                "--ef-search-values",
                "100",
                "--thresholds",
                "0.6",
                "--output",
                str(output),
            ]
        )
        hnsw_recall.measure(arguments)
        payload = json.loads(output.read_text())
        assert payload["approximate_candidate_retrieval_used"] is True
        assert payload["exact_rescoring_scope"] == "retrieved_candidates_only"
        assert payload["recall_guarantee"].startswith("none")
        assert payload["vector_precision"]["source_dtype"] == "float64"
        assert payload["vector_precision"]["hnswlib_boundary_dtype"] == "float32"
        assert (
            payload["vector_precision"]["max_cosine_perturbation"]
            == hnsw_module.MAX_COSINE_PERTURBATION
        )
        combination = payload["combinations"][0]
        method = combination["methods"][0]
        threshold = method["evaluation"]["thresholds"][0]
        assert len(threshold["per_query"]) == 5
        for row in threshold["per_query"]:
            assert "missed_pairs" in row
