"""Measure peak RSS and wall time of a full annotate run on seeded synthetic data.

Synthetic, seeded spectra (not scientific data): ``n_refs`` library spectra (MSP)
and ``n_queries`` query spectra (MGF), precursors uniform in 100-1000 m/z,
20 fragments each. Each configuration runs ``run_annotation_pipeline`` in a
fresh child process, and the child's peak resident set size
(``resource.getrusage(RUSAGE_SELF).ru_maxrss``, KiB on Linux) is reported.
The child also prints the theoretical dense per-chunk allocation:
(references + generated decoys) x queries x score itemsize.

Usage: python memory_envelope.py <algorithm> <n_refs> <n_queries> <min_score> <min_matched_peaks>
"""

from __future__ import annotations

import json
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np


def _child(
    algorithm: str, n_refs: int, n_queries: int, min_score: float, min_matched: int
) -> None:
    from matchms import Spectrum
    from matchms.exporting import save_as_mgf, save_as_msp
    from matchms.similarity import CosineGreedy

    from MassFlow.config import (
        InputConfig,
        MassFlowConfig,
        ProcessingConfig,
        ProjectConfig,
        SimilarityConfig,
    )
    from MassFlow.workflow import run_annotation_pipeline

    rng = np.random.default_rng(42)

    def spectra(count: int, prefix: str) -> list[Spectrum]:
        out = []
        for index in range(count):
            precursor = float(rng.uniform(100.0, 1000.0))
            fragments = np.unique(np.round(rng.uniform(50.0, precursor, 20), 4))
            out.append(
                Spectrum(
                    mz=fragments.astype(np.float64),
                    intensities=rng.uniform(0.01, 1.0, fragments.size).astype(
                        np.float64
                    ),
                    metadata={
                        "id": f"{prefix}{index}",
                        "compound_name": f"{prefix}{index}",
                        "precursor_mz": precursor,
                        "charge": 1,
                    },
                )
            )
        return out

    work = Path(tempfile.mkdtemp())
    save_as_msp(spectra(n_refs, "r"), str(work / "library.msp"))
    save_as_mgf(spectra(n_queries, "q"), str(work / "queries.mgf"))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=work / "out"),
        input=InputConfig(
            input_path=work / "queries.mgf",
            library_path=work / "library.msp",
            format="mgf",
        ),
        similarity=SimilarityConfig(
            algorithm=algorithm,
            min_score=min_score,
            min_matched_peaks=min_matched,
            fdr_threshold=1.0,
        ),
        processing=ProcessingConfig(min_peaks=1),
    )
    rss_before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = time.perf_counter()
    run_annotation_pipeline(config)
    elapsed = time.perf_counter() - start
    itemsize = np.dtype(CosineGreedy(0.02).score_datatype).itemsize
    chunk_refs = 2 * min(n_refs, 10_000)  # targets + generated decoys per chunk
    print(
        json.dumps(
            {
                "algorithm": algorithm,
                "n_refs": n_refs,
                "n_queries": n_queries,
                "min_score": min_score,
                "min_matched_peaks": min_matched,
                "wall_s": round(elapsed, 1),
                "peak_rss_mib": round(
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1
                ),
                # Largest joined worker process (the pipeline scores in a
                # spawn-context ProcessPoolExecutor).
                "peak_worker_rss_mib": round(
                    resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1
                ),
                "rss_before_run_mib": round(rss_before / 1024, 1),
                "dense_scores_mib_per_chunk": round(
                    chunk_refs * n_queries * itemsize / 2**20, 1
                ),
                "eligibility_mask_mib_per_chunk": round(
                    chunk_refs * n_queries / 2**20, 1
                )
                if min_score <= 0 and min_matched <= 0
                else 0.0,
            }
        )
    )


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        _child(
            sys.argv[2],
            int(sys.argv[3]),
            int(sys.argv[4]),
            float(sys.argv[5]),
            int(sys.argv[6]),
        )
    else:
        result = subprocess.run(
            [sys.executable, __file__, "--child", *sys.argv[1:6]],
            capture_output=True,
            text=True,
            check=True,
        )
        print(result.stdout.strip().splitlines()[-1])
