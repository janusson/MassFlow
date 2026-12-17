"""Cross-check MassFlow spectral entropy against the reference implementation.

This is a validation harness, not a production dependency. It requires
``ms_entropy==1.6.2`` (Yuanyue Li, the published Li et al. 2021 reference
implementation) in a separate environment. Run from the repository root:

    uv venv /tmp/ms-entropy-1.6.2 --python 3.13
    uv pip install --python /tmp/ms-entropy-1.6.2/bin/python \
        ms_entropy==1.6.2 numpy==2.2.6
    PYTHONPATH=src /tmp/ms-entropy-1.6.2/bin/python \
        scripts/compare_entropy_reference.py

The sparse comparison checks weighted and unweighted equation (2)/(3) results
against ``ms_entropy`` on spectra whose within-spectrum peak spacing already
exceeds ``2 * tolerance``, where the reference implementation's default
centroiding is a no-op. The dense example records the documented difference
when a submitted spectrum contains closer peaks: the reference implementation
centroids them implicitly; MassFlow retains the submitted peak list and applies
the same deterministic one-to-one matcher directly.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.metadata
import json
from pathlib import Path
from typing import Any

import numpy as np

from MassFlow.spectral_entropy import entropy_similarity

REFERENCE_VERSION = "1.6.2"


def _sparse_spectrum(
    rng: np.random.Generator,
    size: int,
    *,
    min_separation: float,
    low: float = 100.0,
    high: float = 400.0,
) -> tuple[np.ndarray, np.ndarray]:
    mz: list[float] = []
    attempts = 0
    while len(mz) < size and attempts < 10000:
        attempts += 1
        candidate = float(rng.uniform(low, high))
        if all(abs(candidate - existing) >= min_separation for existing in mz):
            mz.append(candidate)
    mz.sort()
    return np.asarray(mz, dtype=np.float64), rng.uniform(0.05, 100.0, size=len(mz))


def _pairs(
    rng: np.random.Generator,
    count: int,
    *,
    tolerance: float,
) -> list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    min_separation = 2.0 * tolerance + 0.01
    pairs: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
    while len(pairs) < count:
        size_a = int(rng.integers(2, 10))
        size_b = int(rng.integers(2, 10))
        ma, ia = _sparse_spectrum(rng, size_a, min_separation=min_separation)
        mb, ib = _sparse_spectrum(rng, size_b, min_separation=min_separation)
        if len(pairs) % 2 == 0:
            i = int(rng.integers(0, size_a))
            j = int(rng.integers(0, size_b))
            mb[j] = ma[i] + float(rng.uniform(-0.95 * tolerance, 0.95 * tolerance))
            others = np.delete(mb, j)
            if np.any(np.abs(others - mb[j]) < min_separation):
                continue
        pairs.append((ma, ia, mb, ib))
    return pairs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261214)
    parser.add_argument("--tolerance-da", type=float, default=0.02)
    parser.add_argument("--noise-threshold", type=float, default=0.01)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    version = importlib.metadata.version("ms-entropy")
    if version != REFERENCE_VERSION:
        raise SystemExit(
            f"Expected ms_entropy=={REFERENCE_VERSION} for the pinned cross-check; "
            f"found {version}"
        )
    reference: Any = importlib.import_module("ms_entropy")
    rng = np.random.default_rng(args.seed)
    max_diff_weighted = 0.0
    max_diff_unweighted = 0.0
    for ma, ia, mb, ib in _pairs(rng, args.pairs, tolerance=args.tolerance_da):
        pa = np.column_stack([ma, ia]).astype(np.float32)
        pb = np.column_stack([mb, ib]).astype(np.float32)
        ref_weighted = float(
            reference.calculate_entropy_similarity(
                pa,
                pb,
                ms2_tolerance_in_da=args.tolerance_da,
                noise_threshold=args.noise_threshold,
            )
        )
        ref_unweighted = float(
            reference.calculate_unweighted_entropy_similarity(
                pa,
                pb,
                ms2_tolerance_in_da=args.tolerance_da,
                noise_threshold=args.noise_threshold,
            )
        )
        ours_weighted = entropy_similarity(
            ma,
            ia,
            mb,
            ib,
            tolerance_da=args.tolerance_da,
            weighted=True,
            noise_threshold=args.noise_threshold,
        )["similarity"]
        ours_unweighted = entropy_similarity(
            ma,
            ia,
            mb,
            ib,
            tolerance_da=args.tolerance_da,
            weighted=False,
            noise_threshold=args.noise_threshold,
        )["similarity"]
        max_diff_weighted = max(max_diff_weighted, abs(ref_weighted - ours_weighted))
        max_diff_unweighted = max(
            max_diff_unweighted, abs(ref_unweighted - ours_unweighted)
        )

    dense_a_mz = np.asarray([100.0, 100.03, 150.0], dtype=np.float64)
    dense_a_intensity = np.asarray([3.0, 1.0, 2.0], dtype=np.float64)
    dense_b_mz = np.asarray([100.01, 150.0], dtype=np.float64)
    dense_b_intensity = np.asarray([1.0, 4.0], dtype=np.float64)
    dense_reference = float(
        reference.calculate_entropy_similarity(
            np.column_stack([dense_a_mz, dense_a_intensity]).astype(np.float32),
            np.column_stack([dense_b_mz, dense_b_intensity]).astype(np.float32),
            ms2_tolerance_in_da=args.tolerance_da,
            noise_threshold=args.noise_threshold,
        )
    )
    dense_ours = entropy_similarity(
        dense_a_mz,
        dense_a_intensity,
        dense_b_mz,
        dense_b_intensity,
        tolerance_da=args.tolerance_da,
        weighted=True,
        noise_threshold=args.noise_threshold,
    )["similarity"]

    payload = {
        "reference_software": {
            "distribution": "ms-entropy",
            "version": version,
            "source": "https://github.com/YuanyueLi/MSEntropy",
            "pypi_sdist_sha256": "e8848a08c1cc54836db9c562de33d1838cf4a7959dda96ea37fd101519a2aafb",
        },
        "parameters": {
            "seed": args.seed,
            "tolerance_da": args.tolerance_da,
            "noise_threshold": args.noise_threshold,
            "sparse_pairs": args.pairs,
            "minimum_within_spectrum_spacing_da": 2.0 * args.tolerance_da + 0.01,
        },
        "sparse_cross_check": {
            "max_abs_diff_weighted": max_diff_weighted,
            "max_abs_diff_unweighted": max_diff_unweighted,
            "tolerance": 1e-6,
            "passed": bool(max_diff_weighted <= 1e-6 and max_diff_unweighted <= 1e-6),
            "note": (
                "ms_entropy computes in float32; MassFlow retains float64 peaks "
                "and scores."
            ),
        },
        "dense_peak_example": {
            "spectrum_a": {
                "mz": dense_a_mz.tolist(),
                "intensity": dense_a_intensity.tolist(),
            },
            "spectrum_b": {
                "mz": dense_b_mz.tolist(),
                "intensity": dense_b_intensity.tolist(),
            },
            "ms_entropy_default_score": dense_reference,
            "massflow_score": dense_ours,
            "abs_diff": abs(dense_reference - dense_ours),
            "interpretation": (
                "The reference implementation's default cleaning centroids the "
                "100.00/100.03 peaks within 2 x tolerance before matching; "
                "MassFlow retains the submitted peak list and applies the "
                "deterministic one-to-one matcher directly."
            ),
        },
    }
    if not payload["sparse_cross_check"]["passed"]:
        raise SystemExit(json.dumps(payload, indent=2))
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
