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

Exactness: the candidate generation, ordering and greedy rule mirror the
matchms source reviewed for this module (``CosineGreedy.pair``,
``ModifiedCosineGreedy.pair`` and ``score_best_matches`` of matchms 0.33). Their
source is fingerprinted (:data:`REVIEWED_MATCHMS_SOURCE`); if the installed
matchms differs, assignments are refused rather than inferred. Score and match
count equality is checked in addition, not relied on alone.

Ties: matchms sorts candidates with a stable mergesort on the product and then
reverses the order, so among equal products later candidates come first (for
modified cosine, shifted candidates before unshifted ones, and higher peak
indices before lower). A peak pair that is eligible both unshifted and shifted
appears twice; the copy the greedy rule takes first is the one reported.

Only greedy scorers are supported (``CosineGreedy`` and ``ModifiedCosineGreedy``,
which MassFlow imports as ``ModifiedCosine`` on matchms 0.33); any other scorer
raises ``AssignmentUnavailable``. With ``ModifiedCosineGreedy``, a precursor
difference within the tolerance means unshifted matching only, as in matchms.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import numpy as np

__all__ = [
    "DEFAULT_MAX_CANDIDATE_PAIRS",
    "REVIEWED_MATCHMS_SOURCE",
    "AssignmentUnavailable",
    "PairAssignments",
    "PeakAssignment",
    "greedy_assignments",
]


class AssignmentUnavailable(ValueError):
    """The scorer's assignments cannot be reported for this pair."""


#: SHA-256 of ``inspect.getsource`` of the matchms functions this module mirrors.
REVIEWED_MATCHMS_SOURCE = {
    "CosineGreedy.pair": "5367c02abf67cab99ce706e07a865ad25ab90c9f0d4fe66369bd5a7721c9ea27",
    "ModifiedCosineGreedy.pair": "54480c3ae1eff1b0bd8d0d604c9db948e7ab11ee0fa9556ab4f48c59476187bf",
    "score_best_matches": "8b2b5c519645f1381c29f5fd19f985a051437e63e8965200071d5c188ec3614a",
}
#: Refuse before materializing more candidate pairs than this.
DEFAULT_MAX_CANDIDATE_PAIRS = 2_000_000


@lru_cache(maxsize=1)
def matchms_source_fingerprint() -> dict[str, str]:
    """SHA-256 of the installed matchms source of the mirrored functions."""
    import hashlib
    import inspect

    from matchms.similarity import CosineGreedy, ModifiedCosineGreedy
    from matchms.similarity.spectrum_similarity_functions import score_best_matches

    def digest(obj: Any) -> str:
        # numba-compiled functions expose the Python function as ``py_func``.
        return hashlib.sha256(
            inspect.getsource(getattr(obj, "py_func", obj)).encode("utf-8")
        ).hexdigest()

    return {
        "CosineGreedy.pair": digest(CosineGreedy.pair),
        "ModifiedCosineGreedy.pair": digest(ModifiedCosineGreedy.pair),
        "score_best_matches": digest(score_best_matches),
    }


@dataclass(frozen=True)
class PeakAssignment:
    reference_index: int
    query_index: int
    reference_mz: float
    query_mz: float
    reference_intensity: float
    query_intensity: float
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
    #: Intensity of assigned peaks / total intensity, per spectrum, on the
    #: intensities as passed (``None`` when the total is not positive).
    explained_intensity_reference: float | None
    explained_intensity_query: float | None


def _peaks(spectrum: Any) -> np.ndarray:
    return np.asarray(spectrum.peaks.to_numpy, dtype=np.float64)


def _explained(peaks: np.ndarray, used: set[int]) -> float | None:
    total = math.fsum(float(v) for v in peaks[:, 1])
    if not total > 0:
        return None
    return math.fsum(float(peaks[i, 1]) for i in used) / total


def greedy_assignments(
    similarity_function: Any,
    reference: Any,
    query: Any,
    max_candidate_pairs: int = DEFAULT_MAX_CANDIDATE_PAIRS,
) -> PairAssignments:
    """Score ``reference`` against ``query`` and return the greedy assignments used.

    ``similarity_function`` is ``SimilarityEngine(...).similarity_function``.
    Indices refer to the peak order of ``reference.peaks`` and ``query.peaks``
    (matchms keeps peaks sorted by m/z).
    """
    from matchms.similarity.spectrum_similarity_functions import collect_peak_pairs

    if matchms_source_fingerprint() != REVIEWED_MATCHMS_SOURCE:
        raise AssignmentUnavailable(
            "the installed matchms greedy scorer differs from the reviewed source; "
            "its assignments are not inferred"
        )
    from matchms.similarity import CosineGreedy, ModifiedCosineGreedy

    if type(similarity_function) not in (CosineGreedy, ModifiedCosineGreedy):
        raise AssignmentUnavailable(
            f"assignments are not reported for {type(similarity_function).__name__}"
        )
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

    if spec1.shape[0] == 0 or spec2.shape[0] == 0:
        raise AssignmentUnavailable("a spectrum has no peaks")
    if not (np.any(spec1[:, 1] > 0) and np.any(spec2[:, 1] > 0)):
        raise AssignmentUnavailable(
            "a spectrum has no positive intensity; the score is undefined"
        )
    # Bound the candidate list before materializing it (same tolerance test as
    # matchms: |query m/z + shift - reference m/z| <= tolerance, inclusive).
    estimate = 0
    for s in shifts:
        low = np.searchsorted(
            spec2[:, 0], np.nextafter(spec1[:, 0] - s - tolerance, -np.inf), "left"
        )
        high = np.searchsorted(
            spec2[:, 0], np.nextafter(spec1[:, 0] - s + tolerance, np.inf), "right"
        )
        estimate += int(np.sum(high - low))
    if estimate > max_candidate_pairs:
        raise AssignmentUnavailable(
            f"more than {max_candidate_pairs} candidate peak pairs; use a smaller "
            "tolerance (no peaks were filtered)"
        )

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
            _explained(spec1, set()),
            _explained(spec2, set()),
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
    if not (norm1 * norm2 > 0 and math.isfinite(norm1 * norm2)):
        raise AssignmentUnavailable(
            "a spectrum has no positive intensity; the score is undefined"
        )
    score = total / (norm1 * norm2)
    chosen = [
        PeakAssignment(
            a,
            b,
            float(spec1[a, 0]),
            float(spec2[b, 0]),
            float(spec1[a, 1]),
            float(spec2[b, 1]),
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
        _explained(spec1, used1),
        _explained(spec2, used2),
    )
