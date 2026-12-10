"""Spectral entropy and entropy similarity (Li et al., Nat. Methods 2021).

Conventions, as published in the Methods of Li, Y., Kind, T., Folz, J. et al.
"Spectral entropy outperforms MS/MS dot product similarity for small-molecule
compound identification", Nat. Methods 18, 1524–1531 (2021),
https://doi.org/10.1038/s41592-021-01331-z:

* equation (1), spectral entropy: on centroided peaks whose intensities are
  divided by their total (sum = 1), ``S = -sum(I * ln(I))``, in nats;
* equation (2), unweighted entropy similarity: spectrum ``AB`` is the 1:1
  mixture of the sum-normalised spectra A and B, ions with m/z within the MS/MS
  tolerance merged, intensities divided by 2 (sum = 1 again);
  ``similarity = 1 - (2 * S_AB - S_A - S_B) / ln(4)``;
* equation (3), entropy similarity: every spectrum with ``S < 3`` is first
  transformed ``I -> I ** w`` with ``w = 0.25 + 0.25 * S`` and renormalised to
  sum 1; a spectrum with ``S >= 3`` is unchanged (``w = 1``).

Preprocessing is stated, never implied. :func:`clean_peaks` applies only what
the caller asks for: a noise threshold relative to the base peak (the paper's
benchmark removed ions below 1 %, :data:`LI2021_NOISE_THRESHOLD`) and removal
of ions near or above the precursor (the reference implementation's
documentation advises removing m/z above ``precursor - 1.6``). The paper
matched ions at 0.05 Da (:data:`LI2021_TOLERANCE_DA`).

Merging rule: the paper does not specify how several ions within tolerance are
merged. Here the merge is made unique instead of chosen: within each spectrum,
neighbouring peaks must be separated by more than twice the tolerance, so every
peak has at most one partner in the other spectrum. Spectra that violate this
are refused; :func:`centroid_peaks` (stated merging rule) can be applied first.

Note: :func:`MassFlow.similarity.spectral_entropy`, used by the decoy
diagnostics, weights every spectrum by ``I ** 0.5`` before normalising and
removes peaks below 1 % of the base peak. That is a different quantity from
equation (1) and is not used here.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

LI2021_NOISE_THRESHOLD = 0.01
LI2021_TOLERANCE_DA = 0.05
LI2021_WEIGHT_CUTOFF = 3.0
LN4 = math.log(4.0)

CONVENTIONS = {
    "reference": "Li et al., Nat. Methods 18, 1524-1531 (2021), doi:10.1038/s41592-021-01331-z",
    "spectral_entropy": "S = -sum(I ln I), I divided by the total intensity; nats (eq. 1)",
    "unweighted_similarity": "1 - (2 S_AB - S_A - S_B) / ln 4; AB = 1:1 mixture, ions within tolerance merged, intensities / 2 (eq. 2)",
    "weighting": "S < 3: I -> I**(0.25 + 0.25 S), renormalised; S >= 3 unchanged (eq. 3)",
    "matching": "peaks within each spectrum separated by more than 2 x tolerance, so each peak has at most one partner",
}


def _peaks(mz: Any, intensity: Any) -> tuple[np.ndarray, np.ndarray]:
    m = np.asarray(mz, dtype=np.float64)
    i = np.asarray(intensity, dtype=np.float64)
    if m.ndim != 1 or m.shape != i.shape:
        raise ValueError("m/z and intensity must be one-dimensional and paired")
    if not (np.all(np.isfinite(m)) and np.all(np.isfinite(i))):
        raise ValueError("m/z and intensity must be finite")
    if np.any(i < 0):
        raise ValueError("intensities must not be negative")
    keep = i > 0
    m, i = m[keep], i[keep]
    order = np.argsort(m, kind="stable")
    return m[order], i[order]


def spectral_entropy(intensity: Any) -> float:
    """Equation (1): ``S = -sum(I ln I)`` after dividing by the total, in nats.

    Zero intensities carry no information and are ignored. Raises
    ``ValueError`` when no positive intensity remains (S is undefined, not 0).
    """
    i = np.asarray(intensity, dtype=np.float64)
    if i.ndim != 1 or not np.all(np.isfinite(i)) or np.any(i < 0):
        raise ValueError("intensities must be finite, non-negative and one-dimensional")
    i = i[i > 0]
    if i.size == 0:
        raise ValueError("spectral entropy is undefined without a positive intensity")
    p = i / math.fsum(i)
    return float(-math.fsum(p * np.log(p)))


def entropy_weight(entropy: float) -> float:
    """Equation (3) exponent: ``0.25 + 0.25 * S`` when ``S < 3``, otherwise 1."""
    return 1.0 if entropy >= LI2021_WEIGHT_CUTOFF else 0.25 + 0.25 * entropy


def weighted_intensities(intensity: Any) -> tuple[np.ndarray, float, float]:
    """Equation (3): (normalised weighted intensities, S before weighting, w)."""
    i = np.asarray(intensity, dtype=np.float64)
    s = spectral_entropy(i)
    w = entropy_weight(s)
    p = i / math.fsum(i)
    q = np.where(p > 0, p**w, 0.0)
    return q / math.fsum(q), s, w


def clean_peaks(
    mz: Any,
    intensity: Any,
    *,
    noise_threshold: float | None = None,
    precursor_mz: float | None = None,
    remove_within_da_of_precursor: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Drop non-positive peaks, then only the stated filters.

    ``noise_threshold``: remove peaks below this fraction of the base peak.
    ``remove_within_da_of_precursor``: with ``precursor_mz``, remove peaks with
    m/z above ``precursor_mz - remove_within_da_of_precursor``.
    """
    m, i = _peaks(mz, intensity)
    if noise_threshold is not None:
        if not 0 <= noise_threshold < 1:
            raise ValueError("noise_threshold must be in [0, 1)")
        if i.size:
            keep = i >= noise_threshold * float(i.max())
            m, i = m[keep], i[keep]
    if remove_within_da_of_precursor is not None:
        if precursor_mz is None or not math.isfinite(precursor_mz):
            raise ValueError("precursor removal needs a finite precursor m/z")
        keep = m <= precursor_mz - remove_within_da_of_precursor
        m, i = m[keep], i[keep]
    return m, i


def centroid_peaks(
    mz: Any, intensity: Any, min_separation_da: float
) -> tuple[np.ndarray, np.ndarray]:
    """Merge peaks closer than ``min_separation_da`` (stated rule, repeated until stable).

    Rule: take the most intense remaining peak, absorb every remaining peak
    within ``min_separation_da`` of it (intensity summed, m/z the intensity-
    weighted mean), and continue with the next most intense; repeat the pass
    until all neighbours are at least ``min_separation_da`` apart.
    """
    if not (math.isfinite(min_separation_da) and min_separation_da > 0):
        raise ValueError("min_separation_da must be finite and positive")
    m, i = _peaks(mz, intensity)
    while m.size > 1 and np.min(np.diff(m)) < min_separation_da:
        used = np.zeros(m.size, dtype=bool)
        out_m, out_i = [], []
        for k in np.argsort(-i, kind="stable"):
            if used[k]:
                continue
            near = (~used) & (np.abs(m - m[k]) < min_separation_da)
            used |= near
            total = math.fsum(i[near])
            out_m.append(math.fsum(m[near] * i[near]) / total)
            out_i.append(total)
        order = np.argsort(out_m, kind="stable")
        m, i = np.asarray(out_m)[order], np.asarray(out_i)[order]
    return m, i


def _pairs(
    ma: np.ndarray, mb: np.ndarray, tolerance_da: float
) -> list[tuple[int, int]]:
    for name, m in (("A", ma), ("B", mb)):
        if m.size > 1 and np.min(np.diff(m)) <= 2 * tolerance_da:
            raise ValueError(
                f"spectrum {name} has peaks within 2 x tolerance of each other; the "
                "merge would be ambiguous. Centroid it first (centroid_peaks with "
                "min_separation_da > 2 x tolerance)."
            )
    pairs = []
    j = 0
    for k, x in enumerate(ma):
        while j < mb.size and mb[j] < x - tolerance_da:
            j += 1
        if j < mb.size and abs(mb[j] - x) <= tolerance_da:
            pairs.append((k, j))
    return pairs


def entropy_similarity(
    mz_a: Any,
    intensity_a: Any,
    mz_b: Any,
    intensity_b: Any,
    *,
    tolerance_da: float,
    weighted: bool = True,
) -> dict[str, Any]:
    """Equation (2) (with equation (3) weighting when ``weighted``).

    Returns the similarity, S of A, B and the mixture (after weighting when
    weighted), the unweighted S of A and B, the weight exponents, and the
    merged peak pairs as indices into the m/z-sorted positive peaks.
    """
    if not (math.isfinite(tolerance_da) and tolerance_da > 0):
        raise ValueError("tolerance_da must be finite and positive")
    ma, ia = _peaks(mz_a, intensity_a)
    mb, ib = _peaks(mz_b, intensity_b)
    pairs = _pairs(ma, mb, tolerance_da)
    s_a0, s_b0 = spectral_entropy(ia), spectral_entropy(ib)
    if weighted:
        pa, _, wa = weighted_intensities(ia)
        pb, _, wb = weighted_intensities(ib)
    else:
        pa, pb, wa, wb = ia / math.fsum(ia), ib / math.fsum(ib), 1.0, 1.0
    s_a, s_b = spectral_entropy(pa), spectral_entropy(pb)
    matched_a = {k for k, _ in pairs}
    matched_b = {j for _, j in pairs}
    mixture = (
        [(pa[k] + pb[j]) / 2 for k, j in pairs]
        + [pa[k] / 2 for k in range(pa.size) if k not in matched_a]
        + [pb[j] / 2 for j in range(pb.size) if j not in matched_b]
    )
    s_ab = spectral_entropy(np.asarray(mixture))
    similarity = 1.0 - (2.0 * s_ab - s_a - s_b) / LN4
    return {
        "similarity": min(1.0, max(0.0, similarity)),
        "similarity_unclipped": similarity,
        "weighted": weighted,
        "entropy_a": s_a0,
        "entropy_b": s_b0,
        "weight_a": wa,
        "weight_b": wb,
        "entropy_a_used": s_a,
        "entropy_b_used": s_b,
        "entropy_mixture": s_ab,
        "tolerance_da": tolerance_da,
        "pairs": pairs,
        "peaks_a": int(ma.size),
        "peaks_b": int(mb.size),
        "conventions": CONVENTIONS,
    }
