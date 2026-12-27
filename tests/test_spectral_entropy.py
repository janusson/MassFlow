"""Spectral entropy and entropy similarity (Li et al., Nat. Methods 2021).

Hand values and an independent cross-check: the reference implementation's
documented form, similarity = 1/2 * sum over merged pairs of
f(a + b) - f(a) - f(b) with f(x) = x log2 x (sum a = sum b = 1), must equal
equation (2) computed through the mixture entropy. Spectra are SYNTHETIC.
"""

import math

import numpy as np
import pytest

from MassFlow.spectral_entropy import (
    SpectralEntropyUndefined,
    _entropy_score_prepared,
    centroid_peaks,
    clean_peaks,
    entropy_similarity,
    entropy_similarity_prepared,
    entropy_weight,
    prepare_spectrum,
    spectral_entropy,
    weighted_intensities,
)

pytestmark = pytest.mark.scientific


def test_equation_1_hand_values():
    assert math.isclose(spectral_entropy([1, 1]), math.log(2))
    assert math.isclose(spectral_entropy([5, 5, 5, 5]), math.log(4))
    assert math.isclose(
        spectral_entropy([3, 1, 0]), -(0.75 * math.log(0.75) + 0.25 * math.log(0.25))
    )
    assert spectral_entropy([7]) == 0.0  # one ion: no information, defined as 0
    with pytest.raises(ValueError):
        spectral_entropy([0, 0])  # undefined, not 0
    with pytest.raises(ValueError):
        spectral_entropy([1, -1])


def test_equation_3_weight():
    assert entropy_weight(0.0) == 0.25
    assert math.isclose(entropy_weight(2.0), 0.75)
    assert entropy_weight(3.0) == 1.0 and entropy_weight(4.2) == 1.0
    q, s, w = weighted_intensities([3, 1])
    p = np.array([0.75, 0.25]) ** (0.25 + 0.25 * s)
    assert np.allclose(q, p / p.sum()) and math.isclose(q.sum(), 1.0)
    high = np.arange(1, 40, dtype=float)  # S > 3: unchanged
    q, s, w = weighted_intensities(high)
    assert s > 3 and w == 1.0 and np.allclose(q, high / high.sum())


def test_identical_disjoint_and_half_shared_spectra():
    a = ([100.0, 200.0], [1.0, 1.0])
    assert math.isclose(
        entropy_similarity(*a, *a, tolerance_da=0.01)["similarity"], 1.0
    )
    disjoint = entropy_similarity(*a, [300.0, 400.0], [1.0, 3.0], tolerance_da=0.01)
    assert math.isclose(disjoint["similarity_unclipped"], 0.0, abs_tol=1e-12)
    # A = {100: 1, 200: 1}, B = {100: 1, 300: 1}: S_AB = 1.5 ln 2, S_A = S_B = ln 2,
    # so 1 - (3 ln 2 - 2 ln 2) / ln 4 = 0.5 (weighting leaves equal ions equal).
    for weighted in (False, True):
        r = entropy_similarity(
            *a, [100.0, 300.0], [1.0, 1.0], tolerance_da=0.01, weighted=weighted
        )
        assert math.isclose(r["similarity"], 0.5)
        assert math.isclose(r["entropy_mixture"], 1.5 * math.log(2))
        assert r["pairs"] == [(0, 0)]


def _f_form(pa, pb, pairs):
    f = lambda x: x * math.log2(x)  # noqa: E731
    return 0.5 * sum(f(pa[k] + pb[j]) - f(pa[k]) - f(pb[j]) for k, j in pairs)


@pytest.mark.parametrize("weighted", [False, True])
def test_equation_2_matches_the_reference_f_form(weighted):
    ma, ia = [100.0, 150.0, 200.0], [3.0, 1.0, 2.0]
    mb, ib = [100.004, 200.0, 250.0], [1.0, 4.0, 1.0]
    r = entropy_similarity(ma, ia, mb, ib, tolerance_da=0.01, weighted=weighted)
    assert r["pairs"] == [(0, 0), (2, 1)]
    pa, pb = np.array(ia) / sum(ia), np.array(ib) / sum(ib)
    if weighted:  # computed here from the published formula, not the module
        for name in ("a", "b"):
            p = pa if name == "a" else pb
            s = -sum(x * math.log(x) for x in p)
            w = 0.25 + 0.25 * s if s < 3 else 1.0
            q = p**w
            if name == "a":
                pa = q / q.sum()
            else:
                pb = q / q.sum()
        assert r["weight_a"] < 1 and r["weight_b"] < 1
    assert math.isclose(r["similarity"], _f_form(pa, pb, r["pairs"]), rel_tol=1e-12)


def test_prepared_scoring_without_assignments_matches_hand_mixture():
    # SYNTHETIC peaks. Unweighted prepared probabilities:
    # A = {100: 0.25, 200: 0.50, 250: 0.25}, B = {100: 0.50, 150: 0.50}.
    # Only 100 matches, so the 1:1 mixture is
    # [(0.25 + 0.50)/2, 0.50/2, 0.25/2, 0.50/2] = [0.375, 0.25, 0.125, 0.25].
    reference = prepare_spectrum([100.0, 200.0, 250.0], [1.0, 2.0, 1.0], weighted=False)
    query = prepare_spectrum([100.0, 150.0], [1.0, 1.0], weighted=False)
    mixture = [0.375, 0.25, 0.125, 0.25]
    assert math.isclose(sum(mixture), 1.0)
    entropy_mixture = -sum(value * math.log(value) for value in mixture)
    entropy_a = -(0.25 * math.log(0.25) + 0.5 * math.log(0.5) + 0.25 * math.log(0.25))
    entropy_b = math.log(2.0)
    expected = 1.0 - (2.0 * entropy_mixture - entropy_a - entropy_b) / math.log(4.0)

    fast = entropy_similarity_prepared(
        reference, query, tolerance_da=0.02, with_assignments=False
    )
    full = entropy_similarity_prepared(
        reference, query, tolerance_da=0.02, with_assignments=True
    )
    assert fast["matched_peaks"] == full["matched_peaks"] == 1
    assert math.isclose(fast["similarity"], expected, rel_tol=1e-12)
    assert math.isclose(fast["similarity"], full["similarity"], rel_tol=1e-12)
    assert math.isclose(fast["entropy_mixture"], entropy_mixture, rel_tol=1e-12)
    assert fast["assignments"] == () and len(full["assignments"]) == 1
    assert fast["unmatched_reference_indices"] == (1, 2)
    assert fast["unmatched_query_indices"] == (1,)


def test_score_only_path_matches_full_prepared_payload():
    """Exhaustive search's score-only helper must reproduce the public payload."""
    rng = np.random.default_rng(20261218)
    for case in range(60):
        count = 1 + (case * 5) % 24
        reference_mz = np.sort(rng.uniform(80.0, 400.0, count))
        query_mz = np.sort(rng.uniform(80.0, 400.0, 1 + (case * 3) % 20))
        if case % 4 == 0 and count > 2:
            reference_mz[1] = reference_mz[0]
        if case % 6 == 0:
            reference_mz = reference_mz + 0.005 * np.arange(count)
            query_mz = query_mz + 0.005 * np.arange(query_mz.size)
        if case % 7 == 0:
            reference_intensity = 10.0 ** rng.uniform(-40.0, 40.0, count)
        else:
            reference_intensity = rng.uniform(0.1, 100.0, count)
        query_intensity = rng.uniform(0.1, 100.0, query_mz.size)
        for weighted in (False, True):
            reference = prepare_spectrum(
                reference_mz, reference_intensity, weighted=weighted
            )
            query = prepare_spectrum(query_mz, query_intensity, weighted=weighted)
            full = entropy_similarity_prepared(
                reference, query, tolerance_da=0.02, with_assignments=False
            )
            similarity, matched_peaks = _entropy_score_prepared(
                reference, query, tolerance_da=0.02
            )
            assert matched_peaks == full["matched_peaks"]
            assert similarity == full["similarity"]


def test_dense_peaks_are_matched_one_to_one_without_refusal_or_merging():
    # Two reference peaks inside one tolerance window of the query peak. The
    # deterministic leftmost rule takes 100.00 only; 100.03 stays unmatched.
    r = entropy_similarity([100.0, 100.03], [3, 1], [100.0], [1], tolerance_da=0.02)
    assert r["pairs"] == [(0, 0)]
    assert r["matched_peaks"] == 1
    # With two query peaks both can pair, one-to-one, in m/z order.
    r = entropy_similarity(
        [100.0, 100.03], [3, 1], [100.01, 100.04], [1, 1], tolerance_da=0.02
    )
    assert r["pairs"] == [(0, 0), (1, 1)]
    assert r["matched_peaks"] == 2
    # Centroiding remains an explicitly requested pretreatment, not a hidden
    # step: the merged peak scores against the merged query peak.
    m, i = centroid_peaks([100.0, 100.03, 150.0], [3.0, 1.0, 2.0], 0.05)
    assert np.allclose(m, [(100.0 * 3 + 100.03) / 4, 150.0]) and np.allclose(
        i, [4.0, 2.0]
    )
    r = entropy_similarity(m, i, [100.0, 150.0], [4.0, 2.0], tolerance_da=0.02)
    assert len(r["pairs"]) == 2


def test_cleaning_applies_only_stated_filters():
    m, i = clean_peaks([50.0, 100.0, 199.0, 201.0], [0.5, 100.0, 10.0, 20.0])
    assert m.tolist() == [50.0, 100.0, 199.0, 201.0]
    m, i = clean_peaks(
        [50.0, 100.0, 199.0, 201.0],
        [0.5, 100.0, 10.0, 20.0],
        noise_threshold=0.01,
        precursor_mz=201.0,
        remove_within_da_of_precursor=1.6,
    )
    assert m.tolist() == [100.0, 199.0]
    with pytest.raises(ValueError):
        clean_peaks([1.0], [1.0], remove_within_da_of_precursor=1.6)


@pytest.mark.parametrize("window", [float("nan"), float("inf"), float("-inf"), -0.1])
def test_clean_peaks_rejects_invalid_precursor_removal_window(window):
    with pytest.raises(ValueError, match="remove_within_da_of_precursor"):
        clean_peaks(
            [50.0, 100.0],
            [1.0, 2.0],
            precursor_mz=150.0,
            remove_within_da_of_precursor=window,
        )


@pytest.mark.parametrize("weighted", [False, True])
def test_rescaling_peak_permutation_and_symmetry_invariance(weighted):
    ma, ia = [100.0, 150.0, 200.0], [3.0, 1.0, 2.0]
    mb, ib = [100.004, 200.0, 250.0], [1.0, 4.0, 1.0]
    baseline = entropy_similarity(ma, ia, mb, ib, tolerance_da=0.01, weighted=weighted)
    for scale_a, scale_b in ((1e-4, 7.3), (7.3, 1e-4), (1e6, 1e6)):
        scaled = entropy_similarity(
            [150.0, 200.0, 100.0],
            [1.0 * scale_a, 2.0 * scale_a, 3.0 * scale_a],
            [250.0, 100.004, 200.0],
            [1.0 * scale_b, 1.0 * scale_b, 4.0 * scale_b],
            tolerance_da=0.01,
            weighted=weighted,
        )
        assert math.isclose(
            scaled["similarity"], baseline["similarity"], rel_tol=1e-12, abs_tol=1e-12
        )
        assert scaled["pairs"] == baseline["pairs"]
    swapped = entropy_similarity(mb, ib, ma, ia, tolerance_da=0.01, weighted=weighted)
    assert math.isclose(
        swapped["similarity"], baseline["similarity"], rel_tol=1e-12, abs_tol=1e-12
    )
    assert swapped["matched_peaks"] == baseline["matched_peaks"]


def test_symmetry_bounds_and_numeric_stability_on_dense_peaks():
    rng = np.random.default_rng(20261214)
    for _ in range(50):
        size_a, size_b = rng.integers(1, 6, size=2)
        ma = np.sort(rng.uniform(99.0, 101.0, size=size_a))
        mb = np.sort(rng.uniform(99.0, 101.0, size=size_b))
        ia = rng.uniform(0.05, 10.0, size=size_a)
        ib = rng.uniform(0.05, 10.0, size=size_b)
        tolerance = float(rng.uniform(0.002, 0.08))
        for weighted in (False, True):
            forward = entropy_similarity(
                ma, ia, mb, ib, tolerance_da=tolerance, weighted=weighted
            )
            reverse = entropy_similarity(
                mb, ib, ma, ia, tolerance_da=tolerance, weighted=weighted
            )
            assert math.isfinite(forward["similarity"])
            assert 0.0 <= forward["similarity"] <= 1.0
            assert math.isclose(
                forward["similarity"],
                reverse["similarity"],
                rel_tol=1e-12,
                abs_tol=1e-12,
            )
            assert forward["matched_peaks"] == reverse["matched_peaks"]
    # Extreme but finite intensity scales remain finite and bounded.
    extreme = entropy_similarity(
        [100.0, 200.0],
        [1e-200, 1e200],
        [100.0, 200.0],
        [1e-200, 1e200],
        tolerance_da=0.01,
    )
    assert math.isfinite(extreme["similarity"])
    assert 0.0 <= extreme["similarity"] <= 1.0
    assert math.isclose(extreme["similarity"], 1.0, abs_tol=1e-12)


@pytest.mark.parametrize("weighted", [False, True])
def test_extreme_finite_intensities_have_hand_derived_similarity(weighted):
    """Finite intensities whose sum exceeds float max are still defined.

    For two equal peaks, p = [1/2, 1/2], so S = ln 2 and, for S < 3,
    w = 0.25 + 0.25 ln 2. With one of two equal peaks matched, the 1:1
    mixture is [1/2, 1/4, 1/4], giving similarity 1/2 and explained
    intensity 1/2 per spectrum (published equations 1-3).
    """
    max_float = np.finfo(np.float64).max
    expected_entropy = math.log(2)
    expected_weight = 0.25 + 0.25 * expected_entropy

    assert math.isclose(
        spectral_entropy([max_float, max_float]),
        expected_entropy,
        rel_tol=1e-12,
        abs_tol=0.0,
    )
    q, s, w = weighted_intensities([max_float, max_float])
    assert math.isclose(s, expected_entropy, rel_tol=1e-12, abs_tol=0.0)
    assert math.isclose(w, expected_weight, rel_tol=1e-12, abs_tol=0.0)
    assert np.allclose(q, [0.5, 0.5], rtol=0.0, atol=1e-15)

    prepared = prepare_spectrum(
        [100.0, 200.0], [max_float, max_float], weighted=weighted
    )
    assert np.allclose(prepared.normalised_intensity, [0.5, 0.5], rtol=0.0, atol=1e-15)
    assert np.allclose(prepared.weighted_intensity, [0.5, 0.5], rtol=0.0, atol=1e-15)
    assert math.isclose(prepared.entropy, expected_entropy, rel_tol=1e-12, abs_tol=0.0)

    result = entropy_similarity(
        [100.0, 200.0],
        [max_float, max_float],
        [100.0, 300.0],
        [max_float, max_float],
        tolerance_da=0.01,
        weighted=weighted,
    )
    assert result["pairs"] == [(0, 0)]
    assert math.isclose(result["similarity"], 0.5, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(
        result["explained_intensity_reference"], 0.5, rel_tol=1e-12, abs_tol=1e-12
    )
    assert math.isclose(
        result["explained_intensity_query"], 0.5, rel_tol=1e-12, abs_tol=1e-12
    )


@pytest.mark.parametrize("weighted", [False, True])
def test_extreme_finite_intensity_scale_matches_ordinary_scale(weighted):
    """Multiplying finite intensities by 1e308 preserves entropy statistics.

    Every scaled input is finite below float max, but their sum overflows.
    Results must match the same intensity ratios at unit scale.
    """
    mz_a = [100.0, 200.0, 300.0]
    base_a = [1.0, 1.2, 0.9]
    mz_b = [100.004, 200.0, 400.0]
    base_b = [0.8, 1.1, 1.0]
    extreme_a = [value * 1e308 for value in base_a]
    extreme_b = [value * 1e308 for value in base_b]

    assert all(math.isfinite(value) for value in extreme_a + extreme_b)
    assert math.isclose(
        spectral_entropy(extreme_a), spectral_entropy(base_a), rel_tol=1e-12
    )
    q_extreme, s_extreme, w_extreme = weighted_intensities(extreme_a)
    q_base, s_base, w_base = weighted_intensities(base_a)
    assert math.isclose(s_extreme, s_base, rel_tol=1e-12)
    assert math.isclose(w_extreme, w_base, rel_tol=1e-12)
    assert np.allclose(q_extreme, q_base, rtol=1e-12, atol=1e-15)

    ordinary = entropy_similarity(
        mz_a, base_a, mz_b, base_b, tolerance_da=0.01, weighted=weighted
    )
    extreme = entropy_similarity(
        mz_a, extreme_a, mz_b, extreme_b, tolerance_da=0.01, weighted=weighted
    )
    assert math.isfinite(extreme["similarity"])
    for key in (
        "similarity",
        "entropy_reference",
        "entropy_query",
        "entropy_mixture",
        "explained_intensity_reference",
        "explained_intensity_query",
    ):
        assert math.isclose(
            extreme[key], ordinary[key], rel_tol=1e-12, abs_tol=1e-15
        ), key
    assert extreme["pairs"] == ordinary["pairs"]
    assert extreme["matched_peaks"] == ordinary["matched_peaks"]


def test_duplicate_mz_peaks_are_matched_one_to_one_in_stable_order():
    result = entropy_similarity(
        [100.0, 100.0, 200.0],
        [1.0, 2.0, 1.0],
        [100.0, 200.0],
        [1.0, 2.0],
        tolerance_da=0.02,
        weighted=False,
        noise_threshold=None,
    )
    assert result["pairs"] == [(0, 0), (2, 1)]
    assert result["matched_peaks"] == 2
    assert result["unmatched_reference_indices"] == (1,)


def test_empty_zero_and_invalid_entropy_inputs_are_explicit():
    with pytest.raises(SpectralEntropyUndefined):
        spectral_entropy([])
    with pytest.raises(SpectralEntropyUndefined):
        spectral_entropy([0.0, 0.0])
    with pytest.raises(SpectralEntropyUndefined):
        entropy_similarity([], [], [100.0], [1.0], tolerance_da=0.02)
    with pytest.raises(SpectralEntropyUndefined):
        entropy_similarity([100.0], [0.0], [100.0], [1.0], tolerance_da=0.02)
    with pytest.raises(ValueError):
        entropy_similarity([100.0], [1.0], [100.0], [1.0], tolerance_da=0.0)
    with pytest.raises(ValueError):
        entropy_similarity(
            [100.0], [1.0], [100.0], [1.0], tolerance_da=0.02, noise_threshold=1.0
        )
    with pytest.raises(ValueError):
        entropy_similarity([100.0], [-1.0], [100.0], [1.0], tolerance_da=0.02)
