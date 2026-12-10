"""Peak assignments behind a greedy cosine score.

``SimilarityEngine.similarity_function.pair`` (matchms ``CosineGreedy`` or the
greedy branch of ``ModifiedCosine``) returns only ``(score, matches)``. A
caller that shows which peaks were paired needs the assignments the scorer
actually used, not a re-derivation by proximity.

:func:`greedy_assignments` rebuilds the scorer's own candidate list with
matchms ``collect_peak_pairs`` (same tolerance, shift, ``mz_power`` and
``intensity_power``), orders it exactly as matchms does (stable mergesort by
descending intensity product), applies the same one-peak-one-pair greedy rule
and normalization, and then requires that the resulting score and match count
equal ``pair()`` on the same spectra. If they do not, it raises instead of
returning assignments that might not be the scorer's.

Only greedy scorers are supported (``CosineGreedy`` and ``ModifiedCosineGreedy``,
which MassFlow imports as ``ModifiedCosine`` on matchms 0.33); any other scorer
raises ``AssignmentUnavailable``. With ``ModifiedCosineGreedy``, a precursor
difference within the tolerance means unshifted matching only, as in matchms.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = [
    "AssignmentUnavailable",
    "PairAssignments",
    "PeakAssignment",
    "greedy_assignments",
]


class AssignmentUnavailable(ValueError):
    """The scorer's assignments cannot be reported for this pair."""


@dataclass(frozen=True)
class PeakAssignment:
    reference_index: int
    query_index: int
    reference_mz: float
    query_mz: float
    #: ``(ref m/z ** mz_power * ref intensity ** intensity_power) * (same for query)``
    product: float
    #: True when the pair was matched after the precursor shift (modified cosine).
    shifted: bool
    #: This pair's share of the score: ``product / (norm_reference * norm_query)``.
    #: The contributions of all assignments sum to the score.
    contribution: float
    #: Signed m/z difference ``query_mz + applied_shift - reference_mz`` in the
    #: scorer's m/z unit (Da); ``applied_shift`` is ``shift`` for shifted pairs, else 0.
    mz_residual: float


@dataclass(frozen=True)
class PairAssignments:
    score: float
    matches: int
    assignments: tuple[PeakAssignment, ...]
    algorithm: str
    tolerance: float
    shift: float
    mz_power: float
    intensity_power: float
    #: Peak indices that are in no assignment, ascending.
    unmatched_reference_indices: tuple[int, ...]
    unmatched_query_indices: tuple[int, ...]


def _peaks(spectrum: Any) -> np.ndarray:
    return np.asarray(spectrum.peaks.to_numpy, dtype=np.float64)


def greedy_assignments(
    similarity_function: Any, reference: Any, query: Any
) -> PairAssignments:
    """Score ``reference`` against ``query`` and return the greedy assignments used.

    ``similarity_function`` is ``SimilarityEngine(...).similarity_function``.
    Indices refer to the peak order of ``reference.peaks`` and ``query.peaks``
    (matchms keeps peaks sorted by m/z).
    """
    from matchms.similarity.spectrum_similarity_functions import collect_peak_pairs

    name = type(similarity_function).__name__
    tolerance = float(similarity_function.tolerance)
    mz_power = float(similarity_function.mz_power)
    intensity_power = float(similarity_function.intensity_power)
    spec1, spec2 = _peaks(reference), _peaks(query)

    shift = 0.0
    if name == "CosineGreedy":
        shifts = [0.0]
    elif name in ("ModifiedCosine", "ModifiedCosineGreedy"):
        ref_precursor = reference.get("precursor_mz")
        query_precursor = query.get("precursor_mz")
        if ref_precursor is None or query_precursor is None:
            raise AssignmentUnavailable(
                "modified cosine needs both precursor m/z values"
            )
        difference = float(ref_precursor) - float(query_precursor)
        # matchms ModifiedCosineGreedy falls back to plain CosineGreedy when the
        # precursor difference is within the tolerance.
        if abs(difference) > tolerance:
            shift = difference
            shifts = [0.0, shift]
        else:
            shifts = [0.0]
    else:
        raise AssignmentUnavailable(f"assignments are not reported for {name}")

    blocks = []
    for s in shifts:
        pairs = collect_peak_pairs(
            spec1,
            spec2,
            tolerance,
            shift=s,
            mz_power=mz_power,
            intensity_power=intensity_power,
        )
        if pairs is not None and pairs.shape[0]:
            flagged = np.zeros((pairs.shape[0], 4))
            flagged[:, :3] = pairs
            flagged[:, 3] = 1.0 if s != 0.0 else 0.0
            blocks.append(flagged)
    expected = similarity_function.pair(reference, query)
    expected_score, expected_matches = (
        float(expected["score"]),
        int(expected["matches"]),
    )
    if not blocks:
        if expected_matches != 0:
            raise AssignmentUnavailable(
                "scorer reports matches but no candidate pairs were found"
            )
        return PairAssignments(
            expected_score,
            0,
            (),
            name,
            tolerance,
            shift,
            mz_power,
            intensity_power,
            tuple(range(spec1.shape[0])),
            tuple(range(spec2.shape[0])),
        )
    candidates = np.concatenate(blocks, axis=0)
    # matchms: matching_pairs[np.argsort(matching_pairs[:, 2], kind="mergesort")[::-1], :]
    candidates = candidates[np.argsort(candidates[:, 2], kind="mergesort")[::-1], :]

    used1: set[int] = set()
    used2: set[int] = set()
    picked: list[tuple[int, int, float, bool]] = []
    total = 0.0
    for i1, i2, product, shifted in candidates:
        a, b = int(i1), int(i2)
        if a in used1 or b in used2:
            continue
        used1.add(a)
        used2.add(b)
        total += product
        picked.append((a, b, float(product), bool(shifted)))
    norm1 = float(
        np.sum((spec1[:, 0] ** mz_power * spec1[:, 1] ** intensity_power) ** 2) ** 0.5
    )
    norm2 = float(
        np.sum((spec2[:, 0] ** mz_power * spec2[:, 1] ** intensity_power) ** 2) ** 0.5
    )
    score = total / (norm1 * norm2)
    chosen = [
        PeakAssignment(
            a,
            b,
            float(spec1[a, 0]),
            float(spec2[b, 0]),
            product,
            shifted,
            product / (norm1 * norm2),
            float(spec2[b, 0]) + (shift if shifted else 0.0) - float(spec1[a, 0]),
        )
        for a, b, product, shifted in picked
    ]
    if len(chosen) != expected_matches or not math.isclose(
        score, expected_score, rel_tol=1e-9, abs_tol=1e-12
    ):
        raise AssignmentUnavailable(
            f"reconstructed assignments disagree with the scorer "
            f"({score!r}, {len(chosen)}) vs ({expected_score!r}, {expected_matches})"
        )
    return PairAssignments(
        expected_score,
        expected_matches,
        tuple(chosen),
        name,
        tolerance,
        shift,
        mz_power,
        intensity_power,
        tuple(i for i in range(spec1.shape[0]) if i not in used1),
        tuple(i for i in range(spec2.shape[0]) if i not in used2),
    )
