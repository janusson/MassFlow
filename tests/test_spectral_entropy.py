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
    centroid_peaks,
    clean_peaks,
    entropy_similarity,
    entropy_weight,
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
