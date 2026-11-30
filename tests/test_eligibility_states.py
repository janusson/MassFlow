"""Analytical known answers separating three states a similarity row must not conflate.

1. **Computed zero.** The pair was submitted to scoring and the similarity is
   genuinely 0.0 (no fragment within tolerance).
2. **Precursor-ineligible.** The engine's MS1 window (Da ``ms1_tolerance`` or
   ``resolution_ppm``) never submitted the pair to scoring. There is no score.
3. **Not evaluated.** A consensus sub-engine failed, so it did not participate.

Contract (0.1.0a1 integration):

- Classical search returns state 1 rows and never returns state 2 rows,
  identically in Da and ppm mode and on the cached and uncached precursor paths.
- Consensus aggregates a pair only when every *participating* sub-engine
  evaluated it. A state 2 pair is excluded; a failed engine (state 3) is
  excluded from participation and flagged.
- Cascade survival is per (query, reference) pair, so results do not depend on
  which other queries share the batch.

All spectra are hand-built with hand-computed cosines (identical fragments
give 1.0; disjoint fragments give 0.0).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.config import SimilarityConfig
from MassFlow.similarity import ConsensusEngine, SimilarityEngine, get_similarity_engine

pytestmark = [pytest.mark.scientific]

QUERY_MZ = 400.0
# Window modes with an eligible inside-edge reference for each.
MODES: dict[str, tuple[dict[str, Any], float]] = {
    # Inclusive Da edge: |400.02 - 400.0| == 0.02 evaluated in float64.
    "da": ({"ms1_tolerance": 0.02}, QUERY_MZ + 0.02),
    # 4.75 ppm (reference-relative), inside the 5 ppm window.
    "ppm": ({"resolution_ppm": 5.0}, 400.0019),
}
INELIGIBLE_MZ = 410.0  # 10 Da / ~24,000 ppm away: outside both windows.
SHARED_FRAGMENTS = [100.0, 200.0]
DISJOINT_FRAGMENTS = [300.0, 310.0]


def _spectrum(identifier: str, precursor_mz: float, fragments: list[float]) -> Spectrum:
    """Unit-intensity spectrum with the given precursor and fragment m/z."""
    return Spectrum(
        mz=np.array(fragments, dtype=np.float64),
        intensities=np.ones(len(fragments), dtype=np.float64),
        metadata={"id": identifier, "precursor_mz": precursor_mz},
    )


def _references(edge_mz: float) -> list[Spectrum]:
    """Computed-zero, precursor-ineligible and inside-edge references."""
    return [
        _spectrum("r_computed_zero", QUERY_MZ, DISJOINT_FRAGMENTS),
        _spectrum("r_ineligible", INELIGIBLE_MZ, SHARED_FRAGMENTS),
        _spectrum("r_inside_edge", edge_mz, SHARED_FRAGMENTS),
    ]


def _config(algorithm: str, window: dict[str, Any], **extra: Any) -> SimilarityConfig:
    """Zero-gate configuration so only eligibility can remove a pair."""
    return SimilarityConfig(
        algorithm=algorithm,
        ms2_tolerance=0.02,
        min_score=0.0,
        min_matched_peaks=0,
        **window,
        **extra,
    )


@pytest.mark.core
@pytest.mark.parametrize("use_cache", [False, True])
@pytest.mark.parametrize("mode", sorted(MODES))
def test_classical_cosine_separates_computed_zero_from_prefilter_rejection(
    mode: str, use_cache: bool
) -> None:
    """Computed 0.0 is returned; the ineligible pair is absent and attributed."""
    window, edge_mz = MODES[mode]
    references = _references(edge_mz)
    engine = SimilarityEngine(
        _config("cosine", window, collect_retrieval_diagnostics=True)
    )
    results = engine.search(
        [_spectrum("query", QUERY_MZ, SHARED_FRAGMENTS)],
        references,
        include_decoys=False,
        ref_precursor_mzs=(
            np.array([r.get("precursor_mz") for r in references], dtype=np.float64)
            if use_cache
            else None
        ),
    )
    by_reference = {r["reference_id"]: r for r in results}

    assert set(by_reference) == {"r_computed_zero", "r_inside_edge"}
    assert by_reference["r_computed_zero"]["score"] == pytest.approx(0.0, abs=1e-12)
    assert by_reference["r_computed_zero"]["matched_peaks"] == 0
    assert by_reference["r_inside_edge"]["score"] == pytest.approx(1.0, abs=1e-12)
    assert by_reference["r_inside_edge"]["matched_peaks"] == 2

    funnel = engine.retrieval_diagnostics["queries"]["query"]["target"]
    assert funnel["prefilter_pairs"] == 2
    assert funnel["scored_pairs"] == 2
    assert funnel["rejection_counts"] == {"prefilter_rejected": 1}
    assert funnel["unattributable_pairs"] == 0
    assert funnel["stage_accounting_consistent"] is True


@pytest.mark.parametrize("mode", sorted(MODES))
def test_consensus_requires_evaluation_by_every_participating_engine(mode: str) -> None:
    """The ineligible pair is excluded, identically in Da and ppm mode.

    Before the integration it scored 0.5 in Da mode (cosine 0.0 sentinel
    averaged in) and 1.0 in ppm mode (cosine missing, weights renormalized).
    """
    window, edge_mz = MODES[mode]
    engine = get_similarity_engine(
        _config(
            "consensus",
            window,
            consensus_weights={"cosine": 0.5, "modified_cosine": 0.5},
        )
    )
    results = engine.search(
        [_spectrum("query", QUERY_MZ, SHARED_FRAGMENTS)],
        _references(edge_mz),
        include_decoys=False,
    )
    by_reference = {r["reference_id"]: r for r in results}

    assert set(by_reference) == {"r_computed_zero", "r_inside_edge"}
    assert by_reference["r_computed_zero"]["score"] == pytest.approx(0.0, abs=1e-12)
    assert by_reference["r_computed_zero"]["score_breakdown"] == pytest.approx(
        {"cosine": 0.0, "modified_cosine": 0.0}, abs=1e-12
    )
    assert by_reference["r_inside_edge"]["score"] == pytest.approx(1.0, abs=1e-12)
    assert by_reference["r_inside_edge"]["score_breakdown"] == pytest.approx(
        {"cosine": 1.0, "modified_cosine": 1.0}, abs=1e-12
    )


@pytest.mark.parametrize("mode", sorted(MODES))
def test_consensus_failed_subengine_is_not_a_zero_score(
    mode: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed sub-engine does not participate. That differs from ineligibility.

    With cosine failing, modified cosine alone evaluates every pair, including
    the one cosine would have rejected. The failure is flagged, and no 0.0 is
    invented for the missing engine.
    """
    window, edge_mz = MODES[mode]
    engine = ConsensusEngine(
        _config(
            "consensus",
            window,
            consensus_weights={"cosine": 0.5, "modified_cosine": 0.5},
        )
    )
    cosine_engine = engine._sub_engines["cosine"]

    def _fail(*_args: Any, **_kwargs: Any) -> list[Any]:
        raise RuntimeError("simulated sub-engine failure")

    monkeypatch.setattr(cosine_engine, "search", _fail)
    results = engine.search(
        [_spectrum("query", QUERY_MZ, SHARED_FRAGMENTS)],
        _references(edge_mz),
        include_decoys=False,
    )
    by_reference = {r["reference_id"]: r for r in results}

    assert "consensus_subengine_failed:cosine" in engine.degraded_mode_flags
    assert set(by_reference) == {"r_computed_zero", "r_ineligible", "r_inside_edge"}
    for result in results:
        breakdown = result["score_breakdown"]
        assert breakdown is not None
        assert set(breakdown) == {"modified_cosine"}
    assert by_reference["r_ineligible"]["score"] == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("mode", sorted(MODES))
def test_cascade_survival_is_per_pair_not_per_batch(mode: str) -> None:
    """A pair ineligible at stage 1 is not rescued by another query in the batch.

    ``q_in`` keeps the reference through stage 1. ``q_out`` (10 Da away,
    identical fragments) is never evaluated by stage-1 cosine, so it must not
    receive a stage-2 modified-cosine row because ``q_in`` shared its batch.
    """
    window, _edge_mz = MODES[mode]
    engine = get_similarity_engine(
        _config(
            "cascade",
            window,
            cascade_stages=["cosine", "modified_cosine"],
            cascade_lower_bound=0.0,
            cascade_upper_bound=0.0,
        )
    )
    reference = _spectrum("r_shared", QUERY_MZ, SHARED_FRAGMENTS)
    q_in = _spectrum("q_in", QUERY_MZ, SHARED_FRAGMENTS)
    q_out = _spectrum("q_out", INELIGIBLE_MZ, SHARED_FRAGMENTS)

    batch = engine.search([q_in, q_out], [reference], include_decoys=False)
    alone_out = engine.search([q_out], [reference], include_decoys=False)
    alone_in = engine.search([q_in], [reference], include_decoys=False)

    assert [(r["query_id"], r["reference_id"]) for r in batch] == [("q_in", "r_shared")]
    assert alone_out == []
    assert [(r["query_id"], r["score"]) for r in alone_in] == [
        ("q_in", pytest.approx(1.0, abs=1e-12))
    ]


@pytest.mark.parametrize("mode", sorted(MODES))
def test_decoy_diagnostics_count_only_scored_decoy_pairs(mode: str) -> None:
    """Zero-filled cells of prefilter-rejected decoys are not 'scored' decoys."""
    window, edge_mz = MODES[mode]
    engine = SimilarityEngine(_config("cosine", window))
    engine.search(
        [_spectrum("query", QUERY_MZ, SHARED_FRAGMENTS)],
        _references(edge_mz),
        include_decoys=True,
    )
    diagnostics = engine._decoy_diagnostics
    # Decoys keep their target's precursor: 2 of 3 decoys are in the window.
    assert diagnostics["n_decoy_pairs_scored"] == 2
