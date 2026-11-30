# Consensus Scoring

Consensus scoring is implemented by the `ConsensusEngine` class in
`MassFlow.similarity`. It computes scores from multiple independent
sub-engines (cosine, modified_cosine, and — when the `[ml]` extra is
installed — spec2vec and ms2deepscore) and produces a weighted consensus
score, improving annotation confidence by leveraging orthogonal scoring
approaches.

Configure it in YAML with `similarity.algorithm: "consensus"`; per-engine
weights live under `similarity.consensus_weights` and the minimum number
of sub-engines that must agree under `similarity.consensus_min_engines`.
If no sub-engine can be built (ML dependencies missing, remote endpoints
unreachable), scoring falls back to `modified_cosine` — a failed ML call
can never crash the run.

## Eligibility and missing scores (experimental engines)

Consensus and cascade are experimental and outside the qualified 0.1.0a1
surface. Their eligibility contract keeps three states distinct:

| State | Meaning | Consensus | Cascade |
| --- | --- | --- | --- |
| Computed score (including 0.0) | The sub-engine scored the pair | Contributes to the weighted mean | Pair may pass the stage threshold |
| Ineligible | A sub-engine that ran did not evaluate the pair under its own gates (cosine's Da or ppm MS1 window, polarity, adduct, RT) | Pair is **not** a consensus candidate | Pair does not survive the stage |
| Not evaluated | The sub-engine failed | Engine does not participate; `consensus_subengine_failed:<engine>` flag | Stage failure falls back to classical scoring |

A pair is a consensus candidate only when **every participating sub-engine**
evaluated it. The consensus score is the weight-normalized mean of those
computed scores, and `consensus_min_engines` still applies. With cosine
among the sub-engines, consensus therefore inherits cosine's precursor window:
a precursor-shifted analogue is neither diluted by an invented 0.0 nor
re-weighted to modified cosine's score alone. Analogue retrieval is the role
of `modified_cosine` on its own. Da and ppm windows behave identically.
Cascade survival is judged per (query, reference) pair on the exact-scoring path,
so a result does not depend on which other queries share a batch. Two experimental
paths are not covered by that guarantee: optional HNSW candidate retrieval takes
the union of candidates over a batch's queries, and the classical fallback after a
stage failure scores the remaining references without per-pair survival.

!!! note "Standalone `MassFlow.consensus` module removed"

    The standalone orchestrator module `MassFlow.consensus` (with
    `generate_consensus` / `ConsensusResult`) is not part of the current
    codebase. Consensus *scoring* now lives in
    `MassFlow.similarity.ConsensusEngine`, and the engine-agnostic data
    contracts (`ConsensusInput`, `ConsensusResult`, `ConsensusConfig`)
    live in `MassFlow.models`. See the [Similarity page](similarity.md)
    for the full engine family (consensus, cascade, router).

::: MassFlow.similarity.ConsensusEngine
