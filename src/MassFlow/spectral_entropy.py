"""Spectral entropy and entropy similarity (Li et al., Nat. Methods 2021).

Conventions, as published in the Methods of Li, Y., Kind, T., Folz, J. et al.
"Spectral entropy outperforms MS/MS dot product similarity for small-molecule
compound identification", Nat. Methods 18, 1524-1531 (2021),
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
benchmark removed ions below 1 %, :data:`LI2021_NOISE_THRESHOLD`). The engine
passes its configured noise threshold explicitly and records it in provenance.
No centroiding, precursor removal, spectrum rejection or candidate loss is
implicit.

Matching is deterministic and one-to-one: both peak lists are sorted by m/z and
scanned from low to high; each query peak is paired with the lowest-m/z
unmatched reference peak inside the inclusive tolerance window, and a peak can
participate in at most one pair. This is the earliest-deadline greedy matching
for equal-width intervals and maximises the number of one-to-one pairs. Dense
or ambiguous peaks are therefore matched deterministically rather than refused
or silently merged.

The authoritative reference implementation (Yuanyue Li, ``ms_entropy`` 1.6.2,
``calculate_entropy_similarity``) uses the same left-to-right one-to-one
two-pointer matching and the same equations, but its default cleaning first
centroids peaks within ``2 * tolerance`` and then applies the noise threshold,
so its cleaned peak list can differ from the submitted one. MassFlow does not
centroid implicitly: it applies the stated noise filter and equation
(2)/(3) directly to the sorted submitted peak list. On spectra whose within-
spectrum peak spacing already exceeds ``2 * tolerance`` the two implementations
agree to the reference implementation's float32 precision; on dense peak lists
the difference is the documented implicit centroiding step, not the matching or
scoring equation. :func:`centroid_peaks` is available when explicit merging is
wanted. Equation (2) is also cross-checked against the reference
implementation's documented ``f(x) = x log2 x`` form in the tests.

Note: :func:`MassFlow.similarity.spectral_entropy`, used by the decoy
diagnostics, weights every spectrum by ``I ** 0.5`` before normalising and
removes peaks below 1 % of the base peak. That is a different quantity from
equation (1) and is not used here.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = [
    "LI2021_NOISE_THRESHOLD",
    "LI2021_TOLERANCE_DA",
    "LI2021_WEIGHT_CUTOFF",
    "CONVENTIONS",
    "PreparedSpectrum",
    "EntropyPeakAssignment",
    "SpectralEntropyUndefined",
    "centroid_peaks",
    "clean_peaks",
    "entropy_similarity",
    "entropy_similarity_prepared",
    "entropy_weight",
    "match_peaks_one_to_one",
    "prepare_spectrum",
    "spectral_entropy",
    "weighted_intensities",
]

LI2021_NOISE_THRESHOLD = 0.01
LI2021_TOLERANCE_DA = 0.05
LI2021_WEIGHT_CUTOFF = 3.0
LN4 = math.log(4.0)

CONVENTIONS = {
    "reference": "Li et al., Nat. Methods 18, 1524-1531 (2021), doi:10.1038/s41592-021-01331-z",
    "reference_implementation": "Yuanyue Li, ms_entropy 1.6.2 (PyPI), equations and two-pointer matching",
    "spectral_entropy": "S = -sum(I ln I), I divided by the total intensity; nats (eq. 1)",
    "unweighted_similarity": "1 - (2 S_AB - S_A - S_B) / ln 4; AB = 1:1 mixture, ions within tolerance merged, intensities / 2 (eq. 2)",
    "weighting": "S < 3: I -> I**(0.25 + 0.25 S), renormalised; S >= 3 unchanged (eq. 3)",
    "matching": "deterministic one-to-one, lowest-m/z unmatched partner within the inclusive tolerance",
}


class SpectralEntropyUndefined(ValueError):
    """The entropy or entropy similarity is undefined for the supplied peaks."""


@dataclass(frozen=True)
class PreparedSpectrum:
    """One spectrum after stated cleaning, normalisation and weighting.

    ``mz`` and ``intensity`` are sorted by m/z; ``intensity`` retains the
    cleaned raw scale, ``normalised_intensity`` sums to 1, and
    ``weighted_intensity`` is the equation (3) spectrum that enters the score.
    ``original_indices`` maps each retained peak back to its position in the
    input arrays. ``f2`` is ``weighted_intensity * log2(weighted_intensity)``,
    the per-peak term of the reference implementation's equivalent form.
    """

    mz: np.ndarray
    intensity: np.ndarray
    original_indices: np.ndarray
    normalised_intensity: np.ndarray
    weighted_intensity: np.ndarray
    entropy: float
    used_entropy: float
    weight: float
    weighted: bool
    f2: np.ndarray


@dataclass(frozen=True)
class EntropyPeakAssignment:
    """One matched peak pair and its additive contribution to the score."""

    reference_index: int
    query_index: int
    reference_mz: float
    query_mz: float
    reference_intensity: float
    query_intensity: float
    reference_weighted_intensity: float
    query_weighted_intensity: float
    contribution: float
    mz_residual: float


def _validate_peak_arrays(mz: Any, intensity: Any) -> tuple[np.ndarray, np.ndarray]:
    m = np.asarray(mz, dtype=np.float64)
    i = np.asarray(intensity, dtype=np.float64)
    if m.ndim != 1 or m.shape != i.shape:
        raise ValueError("m/z and intensity must be one-dimensional and paired")
    if not (np.all(np.isfinite(m)) and np.all(np.isfinite(i))):
        raise ValueError("m/z and intensity must be finite")
    if np.any(i < 0):
        raise ValueError("intensities must not be negative")
    return m, i


def _normalised_probabilities(i: np.ndarray) -> np.ndarray:
    """Normalise positive finite intensities without overflow.

    A finite but extreme intensity scale can overflow ``sum(i)``; rescaling by
    the maximum before summing avoids that and preserves scale invariance.
    Small probabilities may legitimately underflow to 0 and are masked by the
    entropy/contribution helpers rather than evaluated as ``0 * log(0)``.
    """
    try:
        total = math.fsum(i)
    except OverflowError:
        # ``math.fsum`` raises rather than returning infinity when finite
        # summands overflow its intermediate sum; rescale below.
        total = math.inf
    if math.isfinite(total) and total > 0:
        return i / total
    scale = float(np.max(i))
    if not (math.isfinite(scale) and scale > 0):
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    scaled = i / scale
    scaled_total = math.fsum(scaled)
    if not (math.isfinite(scaled_total) and scaled_total > 0):
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive total intensity"
        )
    return scaled / scaled_total


def _entropy_from_probabilities(p: np.ndarray) -> float:
    """``-sum(p ln p)`` in nats, masking zero probabilities."""
    if p.ndim != 1 or not np.all(np.isfinite(p)) or np.any(p < 0):
        raise ValueError(
            "probabilities must be finite, non-negative and one-dimensional"
        )
    positive = p > 0
    if not np.any(positive):
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    q = p[positive]
    return float(-math.fsum(q * np.log(q)))


def _xlog2(value: float) -> float:
    """``x log2(x)`` with the continuous limit 0 at ``x = 0``."""
    return float(value * math.log2(value)) if value > 0 else 0.0


def spectral_entropy(intensity: Any) -> float:
    """Equation (1): ``S = -sum(I ln I)`` after dividing by the total, in nats.

    Zero intensities carry no information and are ignored. Raises
    :class:`SpectralEntropyUndefined` when no positive intensity remains
    (``S`` is undefined, not 0).
    """
    i = np.asarray(intensity, dtype=np.float64)
    if i.ndim != 1 or not np.all(np.isfinite(i)) or np.any(i < 0):
        raise ValueError("intensities must be finite, non-negative and one-dimensional")
    i = i[i > 0]
    if i.size == 0:
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    return _entropy_from_probabilities(_normalised_probabilities(i))


def entropy_weight(entropy: float) -> float:
    """Equation (3) exponent: ``0.25 + 0.25 * S`` when ``S < 3``, otherwise 1."""
    return 1.0 if entropy >= LI2021_WEIGHT_CUTOFF else 0.25 + 0.25 * entropy


def weighted_intensities(intensity: Any) -> tuple[np.ndarray, float, float]:
    """Equation (3): (normalised weighted intensities, S before weighting, w)."""
    i = np.asarray(intensity, dtype=np.float64)
    if i.ndim != 1 or not np.all(np.isfinite(i)) or np.any(i < 0):
        raise ValueError("intensities must be finite, non-negative and one-dimensional")
    i = i[i > 0]
    if i.size == 0:
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    # Keep the historical normalization/rounding for ordinary finite scales:
    # spectral_entropy normalizes ``i`` and is itself overflow/zero safe.
    s = spectral_entropy(i)
    w = entropy_weight(s)
    p = _normalised_probabilities(i)
    q = np.where(p > 0, p**w, 0.0)
    return q / math.fsum(q), s, w


def prepare_spectrum(
    mz: Any,
    intensity: Any,
    *,
    weighted: bool = True,
    noise_threshold: float | None = None,
) -> PreparedSpectrum:
    """Clean, sort, normalise and (optionally) equation (3)-weight one spectrum.

    Parameters
    ----------
    mz, intensity : array-like
        Peak arrays, in any order, with finite non-negative intensities.
    weighted : bool, optional
        Apply equation (3) intensity weighting (default True).
    noise_threshold : float or None, optional
        Remove peaks below this fraction of the base peak. ``None`` keeps all
        positive peaks. Must lie in ``[0, 1)`` when given.

    Raises
    ------
    SpectralEntropyUndefined
        When no positive peak remains or a threshold removes every peak.
    """
    m, i = _validate_peak_arrays(mz, intensity)
    keep = i > 0
    m, i = m[keep], i[keep]
    original_indices = np.flatnonzero(keep)
    if m.size == 0:
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    if noise_threshold is not None:
        if not (math.isfinite(noise_threshold) and 0.0 <= noise_threshold < 1.0):
            raise ValueError("noise_threshold must be finite and in [0, 1)")
        keep = i >= noise_threshold * float(i.max())
        m, i = m[keep], i[keep]
        original_indices = original_indices[keep]
    if m.size == 0:
        raise SpectralEntropyUndefined("noise filtering removed every peak")
    order = np.argsort(m, kind="stable")
    m, i, original_indices = m[order], i[order], original_indices[order]
    p = _normalised_probabilities(i)
    # Preserve the pre-existing normalization/rounding of the public entropy
    # path for ordinary finite scales; it is also zero/overflow safe.
    s0 = spectral_entropy(p)
    w = entropy_weight(s0) if weighted else 1.0
    q = np.where(p > 0, p**w, 0.0) if weighted else p
    q = q / math.fsum(q)
    s_used = spectral_entropy(q)
    f2 = np.zeros_like(q)
    positive = q > 0
    f2[positive] = q[positive] * np.log2(q[positive])
    return PreparedSpectrum(
        mz=m,
        intensity=i,
        original_indices=original_indices,
        normalised_intensity=p,
        weighted_intensity=q,
        entropy=s0,
        used_entropy=s_used,
        weight=w,
        weighted=weighted,
        f2=f2,
    )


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
    m, i = _validate_peak_arrays(mz, intensity)
    keep = i > 0
    m, i = m[keep], i[keep]
    if noise_threshold is not None:
        if not (math.isfinite(noise_threshold) and 0.0 <= noise_threshold < 1.0):
            raise ValueError("noise_threshold must be finite and in [0, 1)")
        if i.size:
            keep = i >= noise_threshold * float(i.max())
            m, i = m[keep], i[keep]
    if remove_within_da_of_precursor is not None:
        if not (
            math.isfinite(remove_within_da_of_precursor)
            and remove_within_da_of_precursor >= 0.0
        ):
            raise ValueError(
                "remove_within_da_of_precursor must be finite and non-negative"
            )
        if precursor_mz is None or not math.isfinite(precursor_mz):
            raise ValueError("precursor removal needs a finite precursor m/z")
        keep = m <= precursor_mz - remove_within_da_of_precursor
        m, i = m[keep], i[keep]
    order = np.argsort(m, kind="stable")
    return m[order], i[order]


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
    m, i = _validate_peak_arrays(mz, intensity)
    keep = i > 0
    m, i = m[keep], i[keep]
    order = np.argsort(m, kind="stable")
    m, i = m[order], i[order]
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


def match_peaks_one_to_one(
    mz_a: Any, mz_b: Any, tolerance_da: float
) -> tuple[tuple[int, int], ...]:
    """Deterministic maximum-cardinality one-to-one matching within tolerance.

    Both arrays must be sorted ascending. For each peak of ``a`` the lowest-m/z
    still-unmatched peak of ``b`` inside the inclusive window
    ``[a - tolerance, a + tolerance]`` is taken. Because the intervals have
    equal width and are processed by ascending end point, this is the
    earliest-deadline greedy rule and yields the maximum number of pairs; ties
    are resolved by m/z order, never by intensity, so the result is reproducible.
    """
    if not (math.isfinite(tolerance_da) and tolerance_da > 0):
        raise ValueError("tolerance_da must be finite and positive")
    a = np.asarray(mz_a, dtype=np.float64)
    b = np.asarray(mz_b, dtype=np.float64)
    if a.ndim != 1 or b.ndim != 1:
        raise ValueError("m/z arrays must be one-dimensional")
    # Plain Python floats avoid per-peak NumPy scalar indexing in the hot
    # exhaustive-search loop; values and float64 comparisons are unchanged.
    a_values = a.tolist()
    b_values = b.tolist()
    n_b = len(b_values)
    pairs: list[tuple[int, int]] = []
    j = 0
    for i, value in enumerate(a_values):
        lower = value - tolerance_da
        upper = value + tolerance_da
        while j < n_b and b_values[j] < lower:
            j += 1
        if j < n_b and b_values[j] <= upper:
            pairs.append((i, j))
            j += 1
    return tuple(pairs)


def _explained_intensity(intensity: np.ndarray, used: set[int]) -> float | None:
    try:
        total = math.fsum(float(v) for v in intensity)
        if not total > 0:
            return None
        return math.fsum(float(intensity[i]) for i in used) / total
    except OverflowError:
        # Same finite-scale overflow as ``_normalised_probabilities``.
        scale = float(np.max(intensity)) if intensity.size else 0.0
        if not (math.isfinite(scale) and scale > 0):
            return None
        scaled = intensity / scale
        total = math.fsum(float(v) for v in scaled)
        if not total > 0:
            return None
        return math.fsum(float(scaled[i]) for i in used) / total


def _mixture_entropy(mixture: np.ndarray) -> float:
    """Entropy of a mixture already built from validated prepared spectra.

    Performs the same normalization and summation as :func:`spectral_entropy`
    without repeating the finite/non-negative input validation for every
    candidate pair in the exhaustive search path.
    """
    total = math.fsum(mixture)
    if not (math.isfinite(total) and total > 0):
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive total intensity"
        )
    probabilities = mixture / total
    positive = probabilities[probabilities > 0]
    if positive.size == 0:
        raise SpectralEntropyUndefined(
            "spectral entropy is undefined without a positive intensity"
        )
    return float(-math.fsum(positive * np.log(positive)))


def _equation_2(
    reference: PreparedSpectrum,
    query: PreparedSpectrum,
    pairs: tuple[tuple[int, int], ...],
) -> tuple[float, float]:
    """Return ``(entropy_mixture, equation_2_similarity)`` for matched pairs."""
    if pairs:
        matched_reference_indices = np.fromiter(
            (i for i, _ in pairs), dtype=np.intp, count=len(pairs)
        )
        matched_query_indices = np.fromiter(
            (j for _, j in pairs), dtype=np.intp, count=len(pairs)
        )
        matched_reference_mask = np.zeros(reference.mz.size, dtype=bool)
        matched_reference_mask[matched_reference_indices] = True
        matched_query_mask = np.zeros(query.mz.size, dtype=bool)
        matched_query_mask[matched_query_indices] = True
        # Same element order and arithmetic as the former Python-list
        # construction, without per-peak interpreter loops in the exhaustive
        # search path. ``math.fsum`` in spectral_entropy is order-insensitive.
        mixture = np.concatenate(
            (
                (
                    reference.weighted_intensity[matched_reference_indices]
                    + query.weighted_intensity[matched_query_indices]
                )
                / 2.0,
                reference.weighted_intensity[~matched_reference_mask] / 2.0,
                query.weighted_intensity[~matched_query_mask] / 2.0,
            )
        )
    else:
        mixture = np.concatenate(
            (
                reference.weighted_intensity / 2.0,
                query.weighted_intensity / 2.0,
            )
        )
    entropy_mixture = _mixture_entropy(mixture)
    equation_2 = (
        1.0
        - (2.0 * entropy_mixture - reference.used_entropy - query.used_entropy) / LN4
    )
    return entropy_mixture, equation_2


def _entropy_score_prepared(
    reference: PreparedSpectrum,
    query: PreparedSpectrum,
    *,
    tolerance_da: float,
) -> tuple[float, int]:
    """Equation (2) score and match count only, for exhaustive pair scoring.

    Computes the same clipped similarity and matched-peak count as
    :func:`entropy_similarity_prepared` without building the assignment or
    unexplained-peak payload used for retained result rows.
    """
    if not (math.isfinite(tolerance_da) and tolerance_da > 0):
        raise ValueError("tolerance_da must be finite and positive")
    pairs = match_peaks_one_to_one(reference.mz, query.mz, tolerance_da)
    _, equation_2 = _equation_2(reference, query, pairs)
    return min(1.0, max(0.0, equation_2)), len(pairs)


def entropy_similarity_prepared(
    reference: PreparedSpectrum,
    query: PreparedSpectrum,
    *,
    tolerance_da: float,
    with_assignments: bool = True,
) -> dict[str, Any]:
    """Equation (2) on two prepared spectra.

    ``with_assignments=True`` (the default) also returns per-pair assignments
    and requires ``sum(contribution) == similarity_unclipped`` and agreement
    with the independently computed equation (2) value; disagreement raises
    rather than reporting assignments that do not reproduce the score.
    ``with_assignments=False`` omits assignment objects but retains the
    matched/unmatched and explained-intensity summary.
    """
    if not (math.isfinite(tolerance_da) and tolerance_da > 0):
        raise ValueError("tolerance_da must be finite and positive")
    pairs = match_peaks_one_to_one(reference.mz, query.mz, tolerance_da)
    entropy_mixture, equation_2 = _equation_2(reference, query, pairs)
    matched_reference = {i for i, _ in pairs}
    matched_query = {j for _, j in pairs}
    assignments: tuple[EntropyPeakAssignment, ...] = ()
    similarity_unclipped = equation_2
    if with_assignments:
        # Contributions use f(x) = x log2 x of the merged pair; the factor 1/2
        # and the cancellation of unmatched peaks are derived from equation (2)
        # and cross-checked against the independently computed S_AB above.
        assignments = tuple(
            EntropyPeakAssignment(
                reference_index=int(reference.original_indices[i]),
                query_index=int(query.original_indices[j]),
                reference_mz=float(reference.mz[i]),
                query_mz=float(query.mz[j]),
                reference_intensity=float(reference.intensity[i]),
                query_intensity=float(query.intensity[j]),
                reference_weighted_intensity=float(reference.weighted_intensity[i]),
                query_weighted_intensity=float(query.weighted_intensity[j]),
                contribution=0.5
                * (
                    _xlog2(
                        float(reference.weighted_intensity[i])
                        + float(query.weighted_intensity[j])
                    )
                    - float(reference.f2[i])
                    - float(query.f2[j])
                ),
                mz_residual=float(query.mz[j] - reference.mz[i]),
            )
            for i, j in pairs
        )
        similarity_unclipped = math.fsum(
            assignment.contribution for assignment in assignments
        )
        if not math.isclose(
            equation_2, similarity_unclipped, rel_tol=1e-12, abs_tol=1e-10
        ):
            raise RuntimeError(
                "entropy similarity decomposition disagrees with equation (2): "
                f"{similarity_unclipped!r} vs {equation_2!r}"
            )
    similarity = min(1.0, max(0.0, similarity_unclipped))
    return {
        "similarity": similarity,
        "similarity_unclipped": similarity_unclipped,
        "weighted": reference.weighted,
        # ``entropy_a``/``weight_a`` are retained aliases for the original
        # reference/query naming used by the first release of this module.
        "entropy_reference": reference.entropy,
        "entropy_query": query.entropy,
        "entropy_a": reference.entropy,
        "entropy_b": query.entropy,
        "weight_reference": reference.weight,
        "weight_query": query.weight,
        "weight_a": reference.weight,
        "weight_b": query.weight,
        "entropy_reference_used": reference.used_entropy,
        "entropy_query_used": query.used_entropy,
        "entropy_mixture": entropy_mixture,
        "tolerance_da": tolerance_da,
        "pairs": [(int(i), int(j)) for i, j in pairs],
        "matched_peaks": len(pairs),
        "assignments": assignments,
        "unmatched_reference_indices": tuple(
            int(reference.original_indices[i])
            for i in sorted(set(range(reference.mz.size)) - matched_reference)
        ),
        "unmatched_query_indices": tuple(
            int(query.original_indices[j])
            for j in sorted(set(range(query.mz.size)) - matched_query)
        ),
        "explained_intensity_reference": _explained_intensity(
            reference.intensity, matched_reference
        ),
        "explained_intensity_query": _explained_intensity(
            query.intensity, matched_query
        ),
        "peaks_reference": int(reference.mz.size),
        "peaks_query": int(query.mz.size),
        "conventions": CONVENTIONS,
    }


def entropy_similarity(
    mz_a: Any,
    intensity_a: Any,
    mz_b: Any,
    intensity_b: Any,
    *,
    tolerance_da: float,
    weighted: bool = True,
    noise_threshold: float | None = None,
) -> dict[str, Any]:
    """Equation (2) (with equation (3) weighting when ``weighted``).

    Convenience wrapper that prepares both spectra with only the stated
    preprocessing. The engine prepares spectra once per search and calls
    :func:`entropy_similarity_prepared` directly.
    """
    reference = prepare_spectrum(
        mz_a, intensity_a, weighted=weighted, noise_threshold=noise_threshold
    )
    query = prepare_spectrum(
        mz_b, intensity_b, weighted=weighted, noise_threshold=noise_threshold
    )
    return entropy_similarity_prepared(reference, query, tolerance_da=tolerance_da)
