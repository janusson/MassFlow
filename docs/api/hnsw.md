# HNSW Candidate Indexing

The `MassFlow.hnsw` module is an experimental hnswlib-backed approximate
candidate-retrieval stage for `CascadeEngine`. Spectral vectors use a two-channel
representation — `[binned exact m/z, binned neutral losses]` — to support shifted
analogues. Approximate retrieval has no general recall guarantee and requires the
`hnsw` extra.

Raw m/z and intensities remain `float64` through binning and normalization. The
only lossy conversion is hnswlib's `float32` vector boundary in
`HNSWSpectralIndex.add_items`/`query`; for unit-normalized vectors the
relative rounding error per component is at most `2**-24` and the resulting
cosine-similarity perturbation is bounded by `2**-23` (~1.2e-7). This bounds
representation error, not retrieval recall. `SimilarityConfig.search_semantics()`
records whether candidate retrieval was exhaustive or approximate and that exact
rescoring applies only to retrieved candidates. The index cache is keyed by a
digest of the exact float64 binned vectors, record id order and binning
configuration, so swapping peak arrays under stable ids rebuilds the graph.

Recall is measured with `scripts/validation_benchmark/hnsw_recall.py`: it compares
HNSW candidates with exhaustive production scoring on identical processed sets,
records per-query missed eligible pairs and states that exact rescoring applies
only to retrieved pairs. Parameter sweeps are rejected for the frozen measured
test cohort; they run on development/synthetic cohorts only.

::: MassFlow.hnsw
