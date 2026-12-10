"""Greedy peak assignments behind MassFlow's cosine scorers.

SYNTHETIC spectra. Every expected score, match count and pairing below is worked
out by hand from the greedy rule (candidates within tolerance, ordered by
descending intensity product, each peak used once), not taken from the code.
"""

import math

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.config import SimilarityConfig
from MassFlow.peak_assignment import AssignmentUnavailable, greedy_assignments
from MassFlow.similarity import SimilarityEngine


def spectrum(peaks, precursor=None):
    metadata = {"precursor_mz": precursor} if precursor is not None else {}
    return Spectrum(
        mz=np.array([p[0] for p in peaks], dtype=float),
        intensities=np.array([p[1] for p in peaks], dtype=float),
        metadata=metadata,
        metadata_harmonization=False,
    )


def scorer(algorithm, tolerance):
    return SimilarityEngine(
        SimilarityConfig(algorithm=algorithm, ms2_tolerance=tolerance)
    ).similarity_function


def test_greedy_takes_the_largest_product_not_the_nearest_peaks():
    # Tolerance 0.5. Candidates: A(100.0,1)–X(100.3,10) product 10,
    # B(100.6,10)–X product 100, B–Y(101.0,1) product 10. Greedy keeps B–X and
    # then cannot use B or X again, so one match. Nearest-m/z pairing would
    # instead give A–X and B–Y (two matches).
    # Score = 100 / (sqrt(1 + 100) * sqrt(100 + 1)) = 100 / 101.
    ref = spectrum([(100.0, 1.0), (100.6, 10.0)])
    query = spectrum([(100.3, 10.0), (101.0, 1.0)])
    result = greedy_assignments(scorer("cosine", 0.5), ref, query)
    assert result.matches == 1
    assert math.isclose(result.score, 100 / 101, rel_tol=1e-12)
    (only,) = result.assignments
    assert (only.reference_index, only.query_index) == (1, 0)
    assert (only.reference_mz, only.query_mz, only.product) == (100.6, 100.3, 100.0)
    assert only.shifted is False


def test_modified_cosine_reports_shifted_and_unshifted_pairs():
    # Precursors 200 and 190: shift 10. Unshifted 50–50 (product 2*2 = 4);
    # shifted 150–(140 + 10) (product 3*3 = 9). Score = 13 / (sqrt(13)*sqrt(13)) = 1.
    ref = spectrum([(50.0, 2.0), (150.0, 3.0)], precursor=200.0)
    query = spectrum([(50.0, 2.0), (140.0, 3.0)], precursor=190.0)
    result = greedy_assignments(scorer("modified_cosine", 0.1), ref, query)
    assert result.matches == 2 and math.isclose(result.score, 1.0, rel_tol=1e-12)
    assert result.shift == 10.0
    pairs = {
        (a.reference_mz, a.query_mz, a.product, a.shifted) for a in result.assignments
    }
    assert pairs == {(150.0, 140.0, 9.0, True), (50.0, 50.0, 4.0, False)}


def test_modified_cosine_within_tolerance_matches_unshifted_only():
    # Precursors differ by 0.01 <= 0.1: matchms falls back to plain greedy cosine.
    # 150–140 no longer pairs; only 50–50 (product 4). Score = 4 / 13.
    ref = spectrum([(50.0, 2.0), (150.0, 3.0)], precursor=200.0)
    query = spectrum([(50.0, 2.0), (140.0, 3.0)], precursor=200.01)
    result = greedy_assignments(scorer("modified_cosine", 0.1), ref, query)
    assert result.shift == 0.0 and result.matches == 1
    assert math.isclose(result.score, 4 / 13, rel_tol=1e-12)


def test_no_candidates_gives_zero_and_no_assignments():
    result = greedy_assignments(
        scorer("cosine", 0.01), spectrum([(100.0, 1.0)]), spectrum([(200.0, 1.0)])
    )
    assert (result.score, result.matches, result.assignments) == (0.0, 0, ())


def test_unsupported_scorer_is_refused():
    from matchms.similarity import CosineHungarian

    with pytest.raises(AssignmentUnavailable):
        greedy_assignments(
            CosineHungarian(tolerance=0.1),
            spectrum([(100.0, 1.0)]),
            spectrum([(100.0, 1.0)]),
        )


def test_disagreement_with_the_scorer_is_refused():
    lying = scorer("cosine", 0.5)
    lying.pair = lambda reference, query: np.asarray(
        (0.5, 1), dtype=[("score", float), ("matches", int)]
    )
    with pytest.raises(AssignmentUnavailable, match="disagree"):
        greedy_assignments(lying, spectrum([(100.0, 1.0)]), spectrum([(100.0, 1.0)]))


def test_contributions_residuals_and_unmatched_peaks_by_hand():
    # Tolerance 0.5. Greedy keeps B(100.6)-X(100.3), product 100; A(100.0) and
    # Y(101.0) stay unmatched. Norms sqrt(101) each, so the contribution is
    # 100 / 101 (the whole score) and the residual is 100.3 - 100.6 = -0.3.
    ref = spectrum([(100.0, 1.0), (100.6, 10.0)])
    query = spectrum([(100.3, 10.0), (101.0, 1.0)])
    result = greedy_assignments(scorer("cosine", 0.5), ref, query)
    (only,) = result.assignments
    assert math.isclose(only.contribution, 100 / 101, rel_tol=1e-12)
    assert math.isclose(only.mz_residual, -0.3, abs_tol=1e-12)
    assert result.unmatched_reference_indices == (0,)
    assert result.unmatched_query_indices == (1,)


def test_shifted_residual_includes_the_precursor_shift():
    # Shift 10.0 (precursors 200 / 190). 150.0 pairs with 140.05 + 10 -> residual
    # +0.05; 50.0-50.0 residual 0. Contributions 9/13.000... and 4/13 sum to score.
    ref = spectrum([(50.0, 2.0), (150.0, 3.0)], precursor=200.0)
    query = spectrum([(50.0, 2.0), (140.05, 3.0)], precursor=190.0)
    result = greedy_assignments(scorer("modified_cosine", 0.1), ref, query)
    by_shift = {a.shifted: a for a in result.assignments}
    assert math.isclose(by_shift[True].mz_residual, 0.05, abs_tol=1e-9)
    assert by_shift[False].mz_residual == 0.0
    assert math.isclose(by_shift[True].contribution, 9 / 13, rel_tol=1e-12)
    assert math.isclose(
        sum(a.contribution for a in result.assignments), result.score, rel_tol=1e-12
    )
    assert result.unmatched_reference_indices == ()
    assert result.unmatched_query_indices == ()


def test_no_candidates_leaves_every_peak_unmatched():
    result = greedy_assignments(
        scorer("cosine", 0.01),
        spectrum([(100.0, 1.0), (150.0, 1.0)]),
        spectrum([(200.0, 1.0)]),
    )
    assert result.unmatched_reference_indices == (0, 1)
    assert result.unmatched_query_indices == (0,)


def test_tied_products_follow_matchms_reversed_stable_order():
    # Tolerance 0.15. Candidates (ref 0 = 100.0, query 0 = 100.1) and
    # (ref 1 = 100.2, query 0) both have product 1. collect_peak_pairs lists them
    # in reference order; matchms sorts stably and reverses, so (1, 0) comes first.
    ref = spectrum([(100.0, 1.0), (100.2, 1.0)])
    query = spectrum([(100.1, 1.0)])
    result = greedy_assignments(scorer("cosine", 0.15), ref, query)
    (only,) = result.assignments
    assert (only.reference_index, only.query_index) == (1, 0)
    assert result.unmatched_reference_indices == (0,)


def test_duplicate_peaks_are_separate_peaks():
    # Two reference peaks at the same m/z; one query peak. Tie -> index 1 taken.
    # Explained intensity: reference 1 / 2, query 2 / 2.
    ref = spectrum([(100.0, 1.0), (100.0, 1.0)])
    query = spectrum([(100.0, 2.0)])
    result = greedy_assignments(scorer("cosine", 0.01), ref, query)
    assert [(a.reference_index, a.query_index) for a in result.assignments] == [(1, 0)]
    assert result.explained_intensity_reference == 0.5
    assert result.explained_intensity_query == 1.0


def test_pair_eligible_unshifted_and_shifted_reports_the_copy_taken():
    # Tolerance 0.1; precursors 200.15 / 200.0 -> shift 0.15 > tolerance.
    # 100.1 vs 100.0: unshifted |100.0 - 100.1| <= 0.1 and shifted
    # |100.0 + 0.15 - 100.1| = 0.05, both product 1. Unshifted candidates are
    # concatenated first, so after the reversal the shifted copy is taken.
    ref = spectrum([(100.1, 1.0)], precursor=200.15)
    query = spectrum([(100.0, 1.0)], precursor=200.0)
    result = greedy_assignments(scorer("modified_cosine", 0.1), ref, query)
    (only,) = result.assignments
    assert only.shifted is True
    assert math.isclose(only.mz_residual, 0.05, abs_tol=1e-9)
    assert result.matches == 1 and math.isclose(result.score, 1.0, rel_tol=1e-12)


def test_tolerance_boundary_agrees_with_the_scorer():
    s = scorer("cosine", 0.5)
    for query_mz in (100.5, np.nextafter(100.5, 200.0), 99.5):
        ref, query = spectrum([(100.0, 1.0)]), spectrum([(float(query_mz), 1.0)])
        expected = s.pair(ref, query)
        result = greedy_assignments(s, ref, query)
        assert result.matches == int(expected["matches"]) == len(result.assignments)


def test_explained_intensity_by_hand():
    # Greedy keeps B(100.6, 10)-X(100.3, 10): reference 10 / 11, query 10 / 11.
    ref = spectrum([(100.0, 1.0), (100.6, 10.0)])
    query = spectrum([(100.3, 10.0), (101.0, 1.0)])
    result = greedy_assignments(scorer("cosine", 0.5), ref, query)
    assert math.isclose(result.explained_intensity_reference, 10 / 11, rel_tol=1e-12)
    assert math.isclose(result.explained_intensity_query, 10 / 11, rel_tol=1e-12)


def test_candidate_pair_bound_refuses_before_materializing():
    ref = spectrum([(100.0, 1.0), (100.1, 1.0)])
    query = spectrum([(100.05, 1.0)])
    with pytest.raises(AssignmentUnavailable, match="candidate peak pairs"):
        greedy_assignments(scorer("cosine", 0.1), ref, query, max_candidate_pairs=1)


def test_degenerate_spectra_are_refused():
    with pytest.raises(AssignmentUnavailable, match="no peaks"):
        greedy_assignments(
            scorer("cosine", 0.1), spectrum([]), spectrum([(100.0, 1.0)])
        )
    # All-zero intensities: the scorer's normalization is undefined.
    with pytest.raises(AssignmentUnavailable):
        greedy_assignments(
            scorer("cosine", 0.1), spectrum([(100.0, 0.0)]), spectrum([(100.0, 1.0)])
        )


def test_changed_matchms_source_is_refused(monkeypatch):
    import MassFlow.peak_assignment as pa

    monkeypatch.setitem(pa.REVIEWED_MATCHMS_SOURCE, "score_best_matches", "0" * 64)
    with pytest.raises(AssignmentUnavailable, match="reviewed source"):
        greedy_assignments(
            scorer("cosine", 0.1), spectrum([(100.0, 1.0)]), spectrum([(100.0, 1.0)])
        )
