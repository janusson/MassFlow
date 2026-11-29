"""Da-window MS1 eligibility must hold even when score/peak gates are disabled.

Release-verification regression (0.1.0a1): with ``min_score=0`` and
``min_matched_peaks=0`` the cosine sparse path left prefilter-rejected pairs as
zero-filled score cells, and the per-query mask admitted them. A reference 250 Da
from the query precursor was reported as a score-0, 0-matched-peak candidate.
PR #152 closed this for ``resolution_ppm``; this test covers the default Da
window (``ms1_tolerance``) the same way, mirroring
``tests/test_precursor_physics.py::test_cosine_ppm_rejects_boundary_and_unscored_pairs``.

The tolerance policy is unchanged: the Da window stays inclusive at
``query_mz +/- ms1_tolerance`` evaluated in float64.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.config import SimilarityConfig
from MassFlow.similarity import SimilarityEngine

pytestmark = [pytest.mark.core, pytest.mark.scientific]

QUERY_MZ = 400.0
MS1_TOLERANCE_DA = 0.02
# First float64 above the inclusive upper endpoint as evaluated by the prefilter.
JUST_OUTSIDE_MZ = math.nextafter(QUERY_MZ + MS1_TOLERANCE_DA, math.inf)
INSIDE_EDGE_MZ = QUERY_MZ + MS1_TOLERANCE_DA


def _spectrum(precursor_mz: float, identifier: str) -> Spectrum:
    """One-peak positive-mode spectrum (identical fragments for every record)."""
    return Spectrum(
        mz=np.array([100.0], dtype=np.float64),
        intensities=np.array([1.0], dtype=np.float64),
        metadata={"id": identifier, "precursor_mz": precursor_mz},
    )


def _search(
    reference_mzs: list[float],
    identifiers: list[str],
    *,
    score_cutoff: float,
    minimum_matches: int,
    use_cache: bool,
) -> list[str]:
    """Return reference IDs returned for one query at QUERY_MZ under a Da window."""
    references = [
        _spectrum(mz, identifier) for mz, identifier in zip(reference_mzs, identifiers)
    ]
    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm="cosine",
            ms1_tolerance=MS1_TOLERANCE_DA,
            ms2_tolerance=0.02,
            min_score=score_cutoff,
            min_matched_peaks=minimum_matches,
        )
    )
    results = engine.search(
        [_spectrum(QUERY_MZ, "query")],
        references,
        include_decoys=False,
        ref_precursor_mzs=(
            np.array(reference_mzs, dtype=np.float64) if use_cache else None
        ),
    )
    return [result["reference_id"] for result in results]


@pytest.mark.parametrize("use_cache", [False, True])
@pytest.mark.parametrize(
    ("score_cutoff", "minimum_matches"),
    [(0.5, 1), (0.0, 1), (0.5, 0), (0.0, 0)],
)
def test_da_window_rejects_out_of_window_pairs_at_any_gate(
    use_cache: bool, score_cutoff: float, minimum_matches: int
) -> None:
    """Out-of-window references never occupy result slots, even at zero gates."""
    assert JUST_OUTSIDE_MZ - QUERY_MZ > MS1_TOLERANCE_DA
    returned = _search(
        [JUST_OUTSIDE_MZ, 650.0, INSIDE_EDGE_MZ, QUERY_MZ],
        ["a_just_outside", "b_distant_250Da", "c_inside_edge", "d_exact"],
        score_cutoff=score_cutoff,
        minimum_matches=minimum_matches,
        use_cache=use_cache,
    )
    # Identical fragments: both eligible references score 1.0; ties break by ID.
    assert returned == ["c_inside_edge", "d_exact"]


@pytest.mark.parametrize("use_cache", [False, True])
def test_da_window_zero_gates_return_nothing_without_eligible_reference(
    use_cache: bool,
) -> None:
    """Negative control: with no in-window reference, zero gates return no candidate."""
    returned = _search(
        [JUST_OUTSIDE_MZ, 650.0],
        ["a_just_outside", "b_distant_250Da"],
        score_cutoff=0.0,
        minimum_matches=0,
        use_cache=use_cache,
    )
    assert returned == []
