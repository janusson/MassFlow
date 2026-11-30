"""Measure runtime and peak memory of the zero-gate eligibility mask.

Synthetic, seeded spectra (not scientific data): ``n_refs`` references and
``n_queries`` queries with precursors uniform in 100-1000 m/z and 20 random
fragments each. The same search runs with the default gates (min_score 0.6, 3
matched peaks: no mask allocated) and with both gates at zero (mask allocated).
Peak memory is measured with tracemalloc around ``SimilarityEngine.search``.

Usage: python eligibility_overhead.py <n_refs> <n_queries> [repeats]
"""

from __future__ import annotations

import sys
import time
import tracemalloc

import numpy as np
from matchms import Spectrum

from MassFlow.config import SimilarityConfig
from MassFlow.similarity import SimilarityEngine


def _spectra(count: int, prefix: str, rng: np.random.Generator) -> list[Spectrum]:
    """Seeded random spectra with sorted unique fragments below the precursor."""
    spectra = []
    for index in range(count):
        precursor_mz = float(rng.uniform(100.0, 1000.0))
        fragments = np.unique(np.round(rng.uniform(50.0, precursor_mz, 20), 4))
        spectra.append(
            Spectrum(
                mz=fragments.astype(np.float64),
                intensities=rng.uniform(0.01, 1.0, fragments.size).astype(np.float64),
                metadata={"id": f"{prefix}{index}", "precursor_mz": precursor_mz},
            )
        )
    return spectra


def _measure(
    engine: SimilarityEngine,
    queries: list[Spectrum],
    refs: list[Spectrum],
    cutoff: float,
    ref_mzs: np.ndarray,
) -> tuple[float, float, int]:
    tracemalloc.start()
    start = time.perf_counter()
    results = engine.search(
        queries, refs, min_score=cutoff, include_decoys=False, ref_precursor_mzs=ref_mzs
    )
    elapsed = time.perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return elapsed, peak / 2**20, len(results)


def main() -> None:
    n_refs, n_queries = int(sys.argv[1]), int(sys.argv[2])
    repeats = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    rng = np.random.default_rng(42)
    refs = _spectra(n_refs, "r", rng)
    queries = _spectra(n_queries, "q", rng)
    ref_mzs = np.array([r.get("precursor_mz") for r in refs], dtype=np.float64)
    for label, cutoff, minimum in (
        ("default_gates", 0.6, 3),
        ("zero_gates_mask", 0.0, 0),
    ):
        engine = SimilarityEngine(
            SimilarityConfig(
                algorithm="cosine",
                ms1_tolerance=0.02,
                ms2_tolerance=0.02,
                min_score=cutoff,
                min_matched_peaks=minimum,
            )
        )
        runs = [
            _measure(engine, queries, refs, cutoff, ref_mzs) for _ in range(repeats)
        ]
        times = sorted(r[0] for r in runs)
        print(
            f"{label}: n_refs={n_refs} n_queries={n_queries} median_s={times[len(times) // 2]:.3f} peak_MiB={max(r[1] for r in runs):.1f} results={runs[0][2]} dense_cells={n_refs * n_queries} mask_MiB={n_refs * n_queries / 2**20:.1f}"
        )


if __name__ == "__main__":
    main()
